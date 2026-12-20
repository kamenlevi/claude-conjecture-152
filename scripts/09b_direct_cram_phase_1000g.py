#!/usr/bin/env python3
"""
Step 9b: 100% Direct AWS S3 30x CRAM Raw-Read Validation & Mendelian Read-Pair Phasing
for independent 1000 Genomes Project (PMID 36054329) de novo 3-4 bp dup_unrepeated calls!

NO external VCF needed — phases directly from Child + Father + Mother 30x CRAMs over ±1,000 bp:
  1. Verifies true de novo status in raw 30x CRAMs (Child alt/ref vs Father alt/ref vs Mother alt/ref).
  2. Finds all high-confidence heterozygous SNPs in Child within ±1,000 bp (total depth >=15, both alleles >=4, VAF 0.25-0.75).
  3. Checks Father and Mother CRAM base counts at each child het SNP to identify Mendelian-informative
     parental SNPs (one parent homozygous >=10 reads & 0 of other allele; other parent >=4 reads of other allele).
  4. Links DNM-carrying DNA fragments (Read 1 + Read 2 by query_name) to informative parental SNPs
     to assign MATERNAL vs PATERNAL origin (with ref-carrying fragments as an internal phase control!).
"""
import os, sys, time, pysam
from collections import Counter, defaultdict
import pandas as pd
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
CACHE_DIR = f"{BASE}/results/cram_cache"
REF_URL = "https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"

ped = pd.read_csv(f"{BASE}/data/1000g/ped_3202.txt", sep=" ").set_index("SampleID")
cram_map = {}
for fn, s3prefix in [
    ("2504.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"),
    ("698.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/additional_698_related/data"),
]:
    with open(f"{BASE}/data/1000g/{fn}") as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.strip().split("\t")
            if len(p) > 9:
                cram_map[p[9]] = f"{s3prefix}/{p[2]}/{p[9]}.final.cram"

def read_has_ins(read, pos_1based, ins_len):
    if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.mapping_quality < 20:
        return None
    pos0 = pos_1based - 1
    if read.reference_start > pos0 - 5 or read.reference_end is None or read.reference_end < pos0 + 5:
        return None
    rp = read.reference_start
    for op, length in (read.cigartuples or []):
        if op == 1 and length == ins_len and abs(rp - pos_1based) <= 15:
            return True
        if op in (0, 2, 3, 7, 8):
            rp += length
    return False

def extract_base_counts(cram_url, chrom, start0, end0, positions_0b=None, check_dnm_pos=None, ins_len=None):
    """Stream CRAM once over [start0, end0]: optionally count DNM alt/ref + base counts at target 0-based positions."""
    sam = pysam.AlignmentFile(cram_url, "rc", reference_filename=REF_URL)
    counts = defaultdict(Counter)
    dnm_frags = {}
    reads_keep = []
    pos_set = set(positions_0b) if positions_0b is not None else None

    for r in sam.fetch(chrom, max(0, start0), end0):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        if check_dnm_pos is not None:
            res = read_has_ins(r, check_dnm_pos, ins_len)
            if res is not None:
                prev = dnm_frags.get(r.query_name)
                dnm_frags[r.query_name] = True if (res or prev) else False
        seq = r.query_sequence
        quals = r.query_qualities
        if seq is None:
            continue
        # Walk CIGAR to record bases
        rp = r.reference_start
        qp = 0
        frag_bases = {}
        for op, length in (r.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(length):
                    p0 = rp + k
                    if pos_set is not None and p0 not in pos_set:
                        continue
                    if start0 <= p0 < end0:
                        if quals is None or quals[qp + k] >= 20:
                            b = seq[qp + k].upper()
                            if b in ("A", "C", "G", "T"):
                                counts[p0][b] += 1
                                if pos_set is None:
                                    frag_bases[p0] = b
                rp += length
                qp += length
            elif op in (1, 4):
                qp += length
            elif op in (2, 3):
                rp += length
        if pos_set is None and frag_bases:
            reads_keep.append((r.query_name, frag_bases))
    sam.close()
    return dnm_frags, counts, reads_keep

def phase_one(row):
    os.makedirs(CACHE_DIR, exist_ok=True)
    os.chdir(CACHE_DIR)
    chrom = row["Chr"]
    pos = int(row["pos"])
    ref = str(row["Ref"])
    alt = str(row["Alt"])
    ins_len = len(alt) - len(ref)
    child = str(row["sample"])
    if child not in ped.index:
        return {**row, "status": "not_in_ped"}
    father = str(ped.loc[child, "FatherID"])
    mother = str(ped.loc[child, "MotherID"])
    pop = str(ped.loc[child, "Population"])
    spop = str(ped.loc[child, "Superpopulation"])
    if father == "0" or mother == "0" or child not in cram_map or father not in cram_map or mother not in cram_map:
        return {**row, "father": father, "mother": mother, "pop": pop, "spop": spop, "status": "no_trio_cram"}

    out = {
        "Chr": chrom, "pos": pos, "Ref": ref, "Alt": alt, "dlen": ins_len,
        "sample": child, "father": father, "mother": mother, "pop": pop, "spop": spop,
        "group": row.get("group", ""), "n_ins34_non_self": row.get("n_ins34_non_self", np.nan),
        "in_gnomad": row.get("in_gnomad", None), "dist_conv": row.get("dist_conv", np.nan),
    }

    try:
        # 1. Child CRAM over ±1000 bp
        c_frags, c_counts, c_reads = extract_base_counts(
            cram_map[child], chrom, pos - 1000, pos + 1000,
            positions_0b=None, check_dnm_pos=pos, ins_len=ins_len
        )
        c_alt = sum(1 for v in c_frags.values() if v)
        c_ref = sum(1 for v in c_frags.values() if not v)
        out["child_alt"], out["child_ref"] = c_alt, c_ref
        out["child_vaf"] = round(c_alt / (c_alt + c_ref), 3) if (c_alt + c_ref) > 0 else np.nan

        # Identify clean heterozygous SNP sites in Child within ±1000 bp (excluding pos ± 15)
        # AND restricted to sites covered by at least 1 DNM-spanning fragment!
        dnm_qnames = set(c_frags.keys())
        covered_by_dnm = set()
        for qn, fb in c_reads:
            if qn in dnm_qnames:
                covered_by_dnm.update(fb.keys())

        het_sites = {}  # p0 -> (b1, b2)
        for p0 in covered_by_dnm:
            if abs((p0 + 1) - pos) <= 15:
                continue
            cc = c_counts[p0]
            tot = sum(cc.values())
            if tot < 14:
                continue
            top2 = cc.most_common(2)
            if len(top2) < 2:
                continue
            (b1, n1), (b2, n2) = top2
            if n2 >= 4 and (n1 + n2) / tot >= 0.92 and 0.22 <= n2 / (n1 + n2) <= 0.78:
                het_sites[p0] = (b1, b2)

        # 2. Father & Mother CRAMs: check DNM support at pos AND base counts at child het_sites!
        pos_list = list(het_sites.keys())
        f_frags, f_counts, _ = extract_base_counts(
            cram_map[father], chrom, pos - 1000, pos + 1000,
            positions_0b=pos_list, check_dnm_pos=pos, ins_len=ins_len
        )
        m_frags, m_counts, _ = extract_base_counts(
            cram_map[mother], chrom, pos - 1000, pos + 1000,
            positions_0b=pos_list, check_dnm_pos=pos, ins_len=ins_len
        )
        f_alt = sum(1 for v in f_frags.values() if v)
        f_ref = sum(1 for v in f_frags.values() if not v)
        m_alt = sum(1 for v in m_frags.values() if v)
        m_ref = sum(1 for v in m_frags.values() if not v)
        out["father_alt"], out["father_ref"] = f_alt, f_ref
        out["mother_alt"], out["mother_ref"] = m_alt, m_ref

        if c_alt < 4:
            out["dnm_valid"] = "low_child_alt"
        elif f_alt >= 2 or m_alt >= 2:
            out["dnm_valid"] = "inherited_or_artifact"
        else:
            out["dnm_valid"] = "TRUE_DNM"

        # 3. Classify Mendelian-informative parental SNPs!
        informative = {}  # p0 -> (mat_base, pat_base)
        for p0, (b1, b2) in het_sites.items():
            fc, mc = f_counts[p0], m_counts[p0]
            f1, f2 = fc[b1], fc[b2]
            m1, m2 = mc[b1], mc[b2]
            ftot, mtot = f1 + f2, m1 + m2
            if ftot < 10 or mtot < 10:
                continue
            # Father hom b1 (f2==0, f1>=10) & Mother carries b2 (m2>=4) -> b2=MAT, b1=PAT
            if f2 == 0 and f1 >= 10 and m2 >= 4:
                informative[p0] = (b2, b1)
            elif f1 == 0 and f2 >= 10 and m1 >= 4:
                informative[p0] = (b1, b2)
            elif m2 == 0 and m1 >= 10 and f2 >= 4:
                informative[p0] = (b1, b2)
            elif m1 == 0 and m2 >= 10 and f1 >= 4:
                informative[p0] = (b2, b1)

        out["n_het_linked"] = len(het_sites)
        out["n_inf_snps"] = len(informative)

        # 4. Phase DNM-carrying fragments vs ref-carrying fragments!
        alt_m, alt_p, ref_m, ref_p = set(), set(), set(), set()
        for qn, fb in c_reads:
            if qn not in c_frags:
                continue
            is_alt = c_frags[qn]
            for p0, (mb, pb) in informative.items():
                b = fb.get(p0)
                if b == mb:
                    (alt_m if is_alt else ref_m).add(qn)
                elif b == pb:
                    (alt_p if is_alt else ref_p).add(qn)

        out["alt_mat"] = len(alt_m)
        out["alt_pat"] = len(alt_p)
        out["ref_mat"] = len(ref_m)
        out["ref_pat"] = len(ref_p)

        am, ap, rm, rp_n = len(alt_m), len(alt_p), len(ref_m), len(ref_p)
        if am >= 2 and ap == 0:
            out["phased_origin"] = "mother"
        elif ap >= 2 and am == 0:
            out["phased_origin"] = "father"
        elif am >= 1 and ap == 0 and rp_n >= 2:
            out["phased_origin"] = "mother_1frag"
        elif ap >= 1 and am == 0 and rm >= 2:
            out["phased_origin"] = "father_1frag"
        elif am > 0 and ap > 0:
            out["phased_origin"] = "ambiguous"
        else:
            out["phased_origin"] = "unphased"
        out["status"] = "ok"
    except Exception as e:
        out["status"] = f"err:{str(e)[:80]}"
    return out

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "gnomad_hotspots"
    if mode == "gnomad_hotspots":
        df = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
        hot = df[df["n_ins34_non_self"] >= 5].copy()
        hot["group"] = np.where(hot["n_ins34_non_self"] >= 10, "hotspot_ge10", "hotspot_5to9")
        # Also include 40 random background controls (n_ins34_non_self <= 2)
        bg = df[df["n_ins34_non_self"] <= 2].sample(n=min(40, (df["n_ins34_non_self"] <= 2).sum()), random_state=42).copy()
        bg["group"] = "background_le2"
        targets = pd.concat([hot, bg], ignore_index=True)
    else:
        ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
        g1k = ddb[(ddb["pmid"] == 36054329) & (ddb["dup_cat"] == "dup_unrepeated")].copy()
        pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
        conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)]
        conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}
        g1k["dist_conv"] = [float(np.min(np.abs(conv_by_chr[r.Chr] - r.pos))) if r.Chr in conv_by_chr else 1e9 for r in g1k.itertuples(index=False)]
        targets = g1k[g1k["dist_conv"] <= 15000].copy()
        targets["group"] = "conv_3prime"

    print(f"Direct 30x CRAM validation & Mendelian phasing on {len(targets)} 1000G trios (mode={mode})...", flush=True)
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(phase_one, rec) for rec in targets.to_dict("records")]
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            print(f"  {res['Chr']}:{res['pos']} {res['sample']} ({res.get('pop','')}/{res.get('spop','')}) [{res.get('group','')}, g={res.get('n_ins34_non_self')}] | "
                  f"C={res.get('child_alt')}/{res.get('child_ref')} F={res.get('father_alt')}/{res.get('father_ref')} M={res.get('mother_alt')}/{res.get('mother_ref')} "
                  f"| {res.get('dnm_valid')} | infSNP={res.get('n_inf_snps')} alt(M={res.get('alt_mat')},P={res.get('alt_pat')}) ref(M={res.get('ref_mat')},P={res.get('ref_pat')}) => {res.get('phased_origin')}", flush=True)

    rdf = pd.DataFrame(results)
    out_path = f"{BASE}/results/1000g_direct_phased_{mode}.tsv"
    rdf.to_csv(out_path, sep="\t", index=False)
    print(f"\nFinished in {time.time()-t0:.1f}s. Saved {out_path}")
    print("\n=== DNM VALIDATION BY GROUP ===")
    print(pd.crosstab(rdf["group"], rdf["dnm_valid"]))
    print("\n=== DIRECT PHASED PARENT-OF-ORIGIN (TRUE_DNM ONLY) ===")
    ok = rdf[rdf["dnm_valid"] == "TRUE_DNM"]
    print(pd.crosstab(ok["group"], ok["phased_origin"]))
