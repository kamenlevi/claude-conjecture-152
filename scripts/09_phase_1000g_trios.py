#!/usr/bin/env python3
"""
Step 9: Direct 30x CRAM raw-read validation & read-pair parent-of-origin phasing
for independent 1000 Genomes Project (PMID 36054329) de novo 3-4 bp dup_unrepeated calls!

For each candidate (chrom, pos, Ref, Alt, sample):
  1. Looks up FatherID and MotherID from 1000G pedigree (ped_3202.txt).
  2. Streams a tiny ±1 kb slice of Child, Father, and Mother 30x CRAMs (NYGC GRCh38)
     to verify true de novo status (alt/ref read counts in Child vs Father vs Mother).
  3. Streams a tiny ±1.5 kb slice of the 1000G trio-phased VCF to find Mendelian-informative
     heterozygous SNPs in the child (unambiguously telling which allele is Maternal vs Paternal).
  4. Links reads/read-pairs (by fragment query_name, covering ~450-800 bp!) spanning both
     the de novo insertion and informative parental SNPs to directly assign MATERNAL vs PATERNAL origin!
"""
import os, sys, time, json, pysam
import pandas as pd
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
CACHE_DIR = f"{BASE}/results/cram_cache"
os.makedirs(CACHE_DIR, exist_ok=True)
os.chdir(CACHE_DIR)

REF_URL = "https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
VCF_TMPL = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_{chrom}.filtered.shapeit2-duohmm-phased.vcf.gz"

# Load pedigree & AWS S3 CRAM URLs (zero rate-limiting!)
ped = pd.read_csv(f"{BASE}/data/1000g/ped_3202.txt", sep=" ").set_index("SampleID")
cram_map = {}
for fn, s3prefix in [
    ("2504.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"),
    ("698.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/additional_698_related/data"),
]:
    with open(f"{BASE}/data/1000g/{fn}") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.strip().split("\t")
            if len(p) > 9:
                err = p[2]
                samp = p[9]
                cram_map[samp] = f"{s3prefix}/{err}/{samp}.final.cram"

def read_has_ins(read, pos_1based, ins_len, ins_seq=None):
    """Check if a read carries an insertion of length ins_len within ±15 bp of pos_1based (1-based VCF pos)."""
    if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
        return None
    if read.mapping_quality < 20:
        return None
    # Does read span [pos-5, pos+5]? (pysam reference_start is 0-based)
    pos0 = pos_1based - 1
    if read.reference_start > pos0 - 5 or read.reference_end is None or read.reference_end < pos0 + 5:
        return None
    rp = read.reference_start
    qp = 0
    for op, length in (read.cigartuples or []):
        if op == 1:  # INS
            if length == ins_len and abs(rp - pos_1based) <= 15:
                return True
            qp += length
        elif op in (0, 7, 8):
            rp += length
            qp += length
        elif op in (2, 3):
            rp += length
        elif op == 4:
            qp += length
    return False

def get_base_at_pos(read, pos_1based):
    """Return read base (uppercase) aligned at 1-based reference position, or None."""
    if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.mapping_quality < 20:
        return None
    pos0 = pos_1based - 1
    if read.reference_start > pos0 or read.reference_end is None or read.reference_end <= pos0:
        return None
    # Use get_aligned_pairs? Faster manual walk through CIGAR
    rp = read.reference_start
    qp = 0
    seq = read.query_sequence
    quals = read.query_qualities
    if seq is None:
        return None
    for op, length in (read.cigartuples or []):
        if op in (0, 7, 8):
            if rp <= pos0 < rp + length:
                qi = qp + (pos0 - rp)
                if quals is not None and quals[qi] < 20:
                    return None
                return seq[qi].upper()
            rp += length
            qp += length
        elif op in (1, 4):
            qp += length
        elif op in (2, 3):
            if rp <= pos0 < rp + length:
                return "-"
            rp += length
    return None

def count_cram_support(cram_url, chrom, pos, ins_len):
    """Count alt (insertion) and ref reads at (chrom, pos) in a CRAM slice."""
    sam = pysam.AlignmentFile(cram_url, "rc", reference_filename=REF_URL)
    n_alt, n_ref = 0, 0
    for r in sam.fetch(chrom, max(0, pos - 20), pos + 20):
        res = read_has_ins(r, pos, ins_len)
        if res is True:
            n_alt += 1
        elif res is False:
            n_ref += 1
    sam.close()
    return n_alt, n_ref

def phase_one_variant(row):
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
        "dist_conv": row.get("dist_conv", np.nan),
    }

    try:
        # 1. Fetch child CRAM reads in ±1000 bp (captures all read pairs spanning pos!)
        sam_c = pysam.AlignmentFile(cram_map[child], "rc", reference_filename=REF_URL)
        frag_dnm = {}  # qname -> True (alt) / False (ref)
        reads_window = []
        for r in sam_c.fetch(chrom, max(0, pos - 1200), pos + 1200):
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
                continue
            reads_window.append(r)
            res = read_has_ins(r, pos, ins_len)
            if res is not None:
                # If both mates cover pos, prefer True if either sees ins
                prev = frag_dnm.get(r.query_name)
                frag_dnm[r.query_name] = True if (res or prev) else False
        sam_c.close()

        c_alt = sum(1 for v in frag_dnm.values() if v)
        c_ref = sum(1 for v in frag_dnm.values() if not v)
        out["child_alt"] = c_alt
        out["child_ref"] = c_ref
        out["child_vaf"] = round(c_alt / (c_alt + c_ref), 3) if (c_alt + c_ref) > 0 else np.nan

        # 2. Check Father & Mother CRAMs at pos
        f_alt, f_ref = count_cram_support(cram_map[father], chrom, pos, ins_len)
        m_alt, m_ref = count_cram_support(cram_map[mother], chrom, pos, ins_len)
        out["father_alt"], out["father_ref"] = f_alt, f_ref
        out["mother_alt"], out["mother_ref"] = m_alt, m_ref

        if c_alt < 3:
            out["dnm_valid"] = "low_child_alt"
        elif f_alt >= 2 or m_alt >= 2:
            out["dnm_valid"] = "inherited_or_artifact"
        else:
            out["dnm_valid"] = "TRUE_DNM"

        # 3. Fetch informative parental SNPs from 1000G trio-phased VCF within ±1200 bp
        vcf_url = VCF_TMPL.format(chrom=chrom)
        vcf = pysam.VariantFile(vcf_url)
        informative = []  # (snp_pos, mat_base, pat_base)
        for rec in vcf.fetch(chrom, max(0, pos - 1200), pos + 1200):
            if len(rec.ref) != 1 or not rec.alts or len(rec.alts[0]) != 1:
                continue  # clean biallelic SNPs only
            if rec.pos == pos:
                continue
            try:
                gc = rec.samples[child]["GT"]
                gf = rec.samples[father]["GT"]
                gm = rec.samples[mother]["GT"]
            except KeyError:
                continue
            if gc not in ((0, 1), (1, 0)):
                continue
            if None in gf or None in gm:
                continue
            sf, sm = set(gf), set(gm)
            # Determine unambiguously which allele (0 or 1) came from Mother vs Father!
            mat_allele, pat_allele = None, None
            if sf == {0} and (1 in sm):
                pat_allele, mat_allele = 0, 1
            elif sf == {1} and (0 in sm):
                pat_allele, mat_allele = 1, 0
            elif sm == {0} and (1 in sf):
                mat_allele, pat_allele = 0, 1
            elif sm == {1} and (0 in sf):
                mat_allele, pat_allele = 1, 0
            if mat_allele is not None:
                bases = (rec.ref.upper(), rec.alts[0].upper())
                informative.append((rec.pos, bases[mat_allele], bases[pat_allele]))
        vcf.close()
        out["n_inf_snps"] = len(informative)

        # 4. Link DNM-spanning fragments to informative parental SNPs!
        alt_mat, alt_pat, ref_mat, ref_pat = 0, 0, 0, 0
        alt_mat_q, alt_pat_q = set(), set()
        ref_mat_q, ref_pat_q = set(), set()
        for r in reads_window:
            qn = r.query_name
            if qn not in frag_dnm:
                continue
            is_alt = frag_dnm[qn]
            for sp, mb, pb in informative:
                b = get_base_at_pos(r, sp)
                if b is None:
                    continue
                if b == mb:
                    if is_alt: alt_mat_q.add(qn)
                    else: ref_mat_q.add(qn)
                elif b == pb:
                    if is_alt: alt_pat_q.add(qn)
                    else: ref_pat_q.add(qn)

        alt_mat, alt_pat = len(alt_mat_q), len(alt_pat_q)
        ref_mat, ref_pat = len(ref_mat_q), len(ref_pat_q)
        out["alt_mat_frags"] = alt_mat
        out["alt_pat_frags"] = alt_pat
        out["ref_mat_frags"] = ref_mat
        out["ref_pat_frags"] = ref_pat

        if alt_mat >= 2 and alt_pat == 0:
            out["phased_origin"] = "mother"
        elif alt_pat >= 2 and alt_mat == 0:
            out["phased_origin"] = "father"
        elif alt_mat >= 1 and alt_pat == 0 and ref_pat >= 2:
            out["phased_origin"] = "mother_1frag"
        elif alt_pat >= 1 and alt_mat == 0 and ref_mat >= 2:
            out["phased_origin"] = "father_1frag"
        elif alt_mat > 0 and alt_pat > 0:
            out["phased_origin"] = "ambiguous_both"
        else:
            out["phased_origin"] = "unphased"
        out["status"] = "ok"
    except Exception as e:
        out["status"] = f"err:{str(e)[:80]}"
    return out

if __name__ == "__main__":
    # Load targets from command line mode: 'conv' or 'gnomad_hotspots'
    mode = sys.argv[1] if len(sys.argv) > 1 else "conv"
    ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
    g1k = ddb[(ddb["pmid"] == 36054329) & (ddb["dup_cat"] == "dup_unrepeated")].copy()

    if mode == "gnomad_hotspots" and os.path.exists(f"{BASE}/results/denovodb_dup_gnomad_scored.tsv"):
        gs = pd.read_csv(f"{BASE}/results/denovodb_dup_gnomad_scored.tsv", sep="\t")
        g1k = gs[gs["pmid"] == 36054329].copy()
        hot = g1k[g1k["n_ins34_non_self"] >= 10].copy()
        hot["group"] = "gnomad_hotspot"
        ctrl = g1k[g1k["n_ins34_non_self"] <= 3].head(30).copy()
        ctrl["group"] = "gnomad_background"
        targets = pd.concat([hot, ctrl], ignore_index=True)
    else:
        # Use convergent 3' ends!
        pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
        conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)]
        conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}
        dists = []
        for r in g1k.itertuples(index=False):
            arr = conv_by_chr.get(r.Chr)
            if arr is None or len(arr) == 0:
                dists.append(1e9)
            else:
                dists.append(float(np.min(np.abs(arr - r.pos))))
        g1k["dist_conv"] = dists
        hot = g1k[g1k["dist_conv"] <= 15000].copy()
        hot["group"] = "conv_3prime"
        targets = hot

    print(f"Phasing {len(targets)} 1000G trio 3-4 bp dup_unrepeated calls (mode={mode})...", flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(phase_one_variant, rec) for rec in targets.to_dict("records")]
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            print(f"  {res['Chr']}:{res['pos']} {res['sample']} ({res.get('pop','')}) [{res.get('group','')}] | "
                  f"C={res.get('child_alt')}/{res.get('child_ref')} F={res.get('father_alt')}/{res.get('father_ref')} M={res.get('mother_alt')}/{res.get('mother_ref')} "
                  f"| {res.get('dnm_valid')} | snps={res.get('n_inf_snps')} altM={res.get('alt_mat_frags')} altP={res.get('alt_pat_frags')} refM={res.get('ref_mat_frags')} refP={res.get('ref_pat_frags')} => {res.get('phased_origin')}", flush=True)

    rdf = pd.DataFrame(results)
    out_path = f"{BASE}/results/1000g_phased_{mode}.tsv"
    rdf.to_csv(out_path, sep="\t", index=False)
    print(f"\nSaved {out_path}")
    print(pd.crosstab(rdf["group"], rdf["phased_origin"]))
