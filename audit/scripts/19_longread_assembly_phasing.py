#!/usr/bin/env python3
"""
Fix 4 (follow-up): parent-of-origin of 1000 Genomes hotspot de novo duplications that short reads
could not phase, using PUBLIC TRIO-PHASED LONG-READ ASSEMBLIES (HPRC release 2).

HPRC release-2 assemblies of 1000 Genomes trio children are haplotype-resolved with parental
k-mers (files *_mat_* / *_pat_*), and their contigs are aligned to GRCh38_no_alt (winnowmap,
indexed BAM: hap1 / hap2). For each de novo insertion we stream only the +/-200 bp region from
both haplotype BAMs, identify which haplotype's contig carries an insertion of the expected
length within +/-15 bp of the call (same tolerance as scripts/09b), and label that haplotype
maternal or paternal by matching contig names against the mat/pat FASTA indexes (no assumption
about hap1/hap2 convention).

Run over EVERY 1000G 3-4 bp duplication whose child has an HPRC release-2 trio assembly (hotspot,
moderate and background calls alike), so the background maternal rate is measured in the same cohort
with the same method. Immunoglobulin-locus calls (LCL artifacts) are excluded.

Output: audit/results/19_longread_assembly_phasing.tsv
"""
import urllib.request
import pysam
import pandas as pd

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
S3 = "https://human-pangenomics.s3.amazonaws.com/working/HPRC"

# All 1000G 3-4 bp dup_unrepeated calls (results/1000g_gnomad_scored.tsv) whose child has an HPRC
# release-2 trio assembly with GRCh38 alignments (discovered by listing s3://human-pangenomics).
def is_ig_locus(chrom, pos):  # identical to scripts/12_verify_all_numbers.py
    return ((chrom == "chr2" and 88.8e6 <= pos <= 90.3e6) or
            (chrom == "chr14" and 105.5e6 <= pos <= 106.9e6) or
            (chrom == "chr22" and 22.0e6 <= pos <= 23.0e6))


def s3_has(prefix):
    u = f"https://human-pangenomics.s3.amazonaws.com/?list-type=2&prefix={prefix}&max-keys=5"
    return "<Key>" in urllib.request.urlopen(u, timeout=60).read().decode()


g1k = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
TARGETS = []
for s in sorted(g1k["sample"].unique()):
    rel = f"working/HPRC/{s}/assemblies/release2/"
    if s3_has(f"{rel}{s}_mat_hprc_r2") and s3_has(f"{rel}alignments/winnowmap/GRCh38_no_alt/"):
        for r in g1k[g1k["sample"] == s].itertuples(index=False):
            if is_ig_locus(r.Chr, r.pos):
                continue
            g = int(r.n_ins34_non_self)
            grp = "hotspot_ge10" if g >= 10 else ("moderate_5to9" if g >= 5 else "background_0to4")
            TARGETS.append((s, r.Chr, int(r.pos), r.Ref, r.Alt, f"{grp} (g={g})"))
print(f"Targets with HPRC release-2 trio assemblies: {len(TARGETS)} calls in {len({t[0] for t in TARGETS})} children")


def fai_names(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return {line.split("\t")[0] for line in r.read().decode().splitlines() if line}


def scan_hap(bam_url, chrom, pos, ins_seq):
    L = len(ins_seq)
    out = []
    with pysam.AlignmentFile(bam_url, "rb") as bam:
        for a in bam.fetch(chrom, pos - 200, pos + 200):
            if a.is_unmapped or a.reference_end is None:
                continue
            if not (a.reference_start <= pos - 5 and a.reference_end >= pos + 5):
                continue
            rp, qp, hit, hit_seq, near = a.reference_start, 0, False, "", False
            for op, ln in a.cigartuples:
                if op == 1:
                    if ln == L and abs(rp - pos) <= 60:
                        near = True
                    if ln == L and abs(rp - pos) <= 15:
                        hit = True
                        hit_seq = a.query_sequence[qp:qp + ln] if a.query_sequence else ""
                    qp += ln
                elif op in (0, 7, 8):
                    rp += ln; qp += ln
                elif op in (2, 3):
                    rp += ln
                elif op == 4:
                    qp += ln
            out.append(dict(contig=a.query_name, mapq=a.mapping_quality, supp=a.is_supplementary, has_ins=hit, ins_seq=hit_seq, near60=near))
    return out


rows = []
import re
_keys_cache = {}


def release2_files(sample):
    """Actual file names (versions differ between samples) from the S3 listing."""
    if sample not in _keys_cache:
        u = f"https://human-pangenomics.s3.amazonaws.com/?list-type=2&prefix=working/HPRC/{sample}/assemblies/release2/&max-keys=1000"
        keys = re.findall(r"<Key>([^<]+)</Key>", urllib.request.urlopen(u, timeout=60).read().decode())
        pick = lambda pat: next((k for k in keys if re.search(pat, k)), None)
        _keys_cache[sample] = dict(
            mat=pick(rf"/{sample}_mat_[^/]*\.fa\.gz\.fai$"), pat=pick(rf"/{sample}_pat_[^/]*\.fa\.gz\.fai$"),
            hap1=pick(r"GRCh38_no_alt/[^/]*hap1[^/]*\.bam$"), hap2=pick(r"GRCh38_no_alt/[^/]*hap2[^/]*\.bam$"))
    return _keys_cache[sample]


def run_target(sample, chrom, pos, ref, alt, group):
    f = release2_files(sample)
    if None in f.values():
        raise RuntimeError(f"missing release2 files: {f}")
    mat = fai_names(f"https://human-pangenomics.s3.amazonaws.com/{f['mat']}")
    pat = fai_names(f"https://human-pangenomics.s3.amazonaws.com/{f['pat']}")
    ins = alt[1:]
    res = {}
    for hap in ("hap1", "hap2"):
        bam_url = f"https://human-pangenomics.s3.amazonaws.com/{f[hap]}"
        alns = scan_hap(bam_url, chrom, pos, ins)
        for a in alns:
            a["parent"] = "mother" if a["contig"] in mat else ("father" if a["contig"] in pat else "unknown")
        res[hap] = alns
    def summ(alns):
        if not alns:
            return "no spanning contig", None
        par = sorted({a["parent"] for a in alns})
        ins_any = any(a["has_ins"] for a in alns)
        return f"{'/'.join(par)}: {'INSERTION' if ins_any else 'reference'} (n={len(alns)}, MAPQ {','.join(str(a['mapq']) for a in alns)})", (par, ins_any)
    s1, r1 = summ(res["hap1"])
    s2, r2 = summ(res["hap2"])
    carriers = [p for r in (r1, r2) if r and r[1] for p in r[0]]
    noncarriers = [p for r in (r1, r2) if r and not r[1] for p in r[0]]
    if len(carriers) == 1 and len(noncarriers) == 1 and carriers[0] != noncarriers[0] and "unknown" not in carriers + noncarriers:
        origin = carriers[0]
    elif carriers and not noncarriers:
        origin = "both haplotypes carry insertion (inconsistent with de novo)"
    elif not carriers:
        origin = "insertion absent from assembly"
    else:
        origin = "ambiguous"
    seqs = sorted({a["ins_seq"] for r in res.values() for a in r if a["has_ins"]})
    near60 = sorted({a["parent"] for r in res.values() for a in r if a["near60"] and not a["has_ins"]})
    rec = (dict(sample=sample, chrom=chrom, pos=pos, ref=ref, alt=alt, group=group, hap1=s1, hap2=s2,
                     inserted_seq_in_assembly=",".join(seqs), expected_ins=ins, assembly_origin=origin,
                     same_length_ins_15to60bp_on=",".join(near60)))
    print(f"{sample} {chrom}:{pos} {ref}>{alt} [{group}]\n   hap1 -> {s1}\n   hap2 -> {s2}\n   inserted seq {seqs} (expected {ins}) => ORIGIN: {origin}")
    return rec


rows = []
for t in TARGETS:
    try:
        rows.append(run_target(*t))
    except Exception as e:
        rows.append(dict(sample=t[0], chrom=t[1], pos=t[2], ref=t[3], alt=t[4], group=t[5], assembly_origin=f"error: {str(e)[:80]}"))
        print(f"{t[0]} {t[1]}:{t[2]} ERROR {e}")

pd.DataFrame(rows).to_csv(f"{FIX}/results/19_longread_assembly_phasing.tsv", sep="\t", index=False)
print(f"Saved {FIX}/results/19_longread_assembly_phasing.tsv")
