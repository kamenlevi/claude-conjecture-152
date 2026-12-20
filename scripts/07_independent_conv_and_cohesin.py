#!/usr/bin/env python3
"""
Step 7:
  1. Independent non-Icelandic replication (1000G, SSC An 2018, SSC Turner 2017, MSSNG Yuen 2017)
     of 3-4 bp dup_unrepeated enrichment at GENCODE v44 convergent gene 3' ends (zero gnomAD circularity!).
  2. Overlap of Palsson maternal vs paternal 3-4 bp duplications with ENCODE RAD21 (cohesin) & CTCF peaks
     AND convergent orientation vs gene length!
  3. List all 1000G (PMID 36054329) 3-4 bp dup_unrepeated calls near convergent 3' ends for direct
     30x CRAM read validation & parental phasing!
"""
import gzip
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
pal = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")

conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy()
conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}

# Divergent pairs control
div_pairs = []
for chrom, sub in genes.groupby("Chr"):
    sub = sub.reset_index(drop=True)
    for i in range(len(sub) - 1):
        if sub.loc[i, "strand"] == "-" and sub.loc[i+1, "strand"] == "+":
            gap = sub.loc[i+1, "start"] - sub.loc[i, "end"]
            if -5000 <= gap <= 20000:
                div_pairs.append((chrom, (sub.loc[i, "end"] + sub.loc[i+1, "start"]) // 2))
div_df = pd.DataFrame(div_pairs, columns=["Chr", "mid"])
div_by_chr = {c: np.sort(g["mid"].values) for c, g in div_df.groupby("Chr")}

def load_bed_midpoints(path):
    d = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.split("\t")
            c = p[0]
            mid = (int(p[1]) + int(p[2])) // 2
            d.setdefault(c, []).append(mid)
    return {c: np.sort(np.array(v)) for c, v in d.items()}

rad21_k562 = load_bed_midpoints(f"{BASE}/data/encode/RAD21_K562.bed.gz")
rad21_gm = load_bed_midpoints(f"{BASE}/data/encode/RAD21_GM12878.bed.gz")
ctcf_hct = load_bed_midpoints(f"{BASE}/data/encode/CTCF_HCT116.bed.gz")

def min_dist(df_in, pos_dict):
    out = np.full(len(df_in), 1e9)
    for chrom, idx in df_in.groupby("Chr").groups.items():
        arr = pos_dict.get(chrom)
        if arr is None or len(arr) == 0:
            continue
        p = df_in.loc[idx, "pos"].values
        i = np.searchsorted(arr, p)
        d1 = np.where(i < len(arr), np.abs(arr[np.minimum(i, len(arr)-1)] - p), 1e9)
        d2 = np.where(i > 0, np.abs(arr[np.maximum(i-1, 0)] - p), 1e9)
        out[df_in.index.get_indexer(idx)] = np.minimum(d1, d2)
    return out

ddb["dist_conv"] = min_dist(ddb, conv_by_chr)
ddb["dist_div"] = min_dist(ddb, div_by_chr)

# Genome baseline fraction within ±10 kb of convergent pairs (from SNVs in Palsson: 13014 / 618192 = 2.105%)
SNV_CONV_FRAC = 13014 / 618192.0
SNV_DIV_FRAC = 0.0175  # approximate

print("=== 1. INDEPENDENT NON-ICELANDIC COHORTS: ENRICHMENT AT CONVERGENT 3' ENDS (±10 kb) ===")
print(f"Expected genomic baseline (Palsson SNVs <=10kb of conv 3' ends): {100*SNV_CONV_FRAC:.2f}%\n")
for pmid, name in [(30545852, "SSC An 2018"), (28965761, "SSC Turner 2017"), (28263302, "MSSNG Yuen 2017"), (36054329, "1000G Ng 2022")]:
    for cat in ["dup_unrepeated", "non_dup"]:
        sub = ddb[(ddb["pmid"] == pmid) & (ddb["dup_cat"] == cat)].drop_duplicates(subset=["Chr", "pos", "Alt"])
        if len(sub) == 0: continue
        k = (sub["dist_conv"] <= 10000).sum()
        kd = (sub["dist_div"] <= 10000).sum()
        enr = (k / len(sub)) / SNV_CONV_FRAC
        pv = stats.binomtest(k, len(sub), SNV_CONV_FRAC, alternative="two-sided").pvalue
        print(f"  {name:16s} | {cat:15s} (n={len(sub):3d}): Conv<=10kb={k:2d} ({100*k/len(sub):4.1f}%, {enr:4.2f}x, p={pv:.3g}) | Div<=10kb={kd:2d} ({100*kd/len(sub):4.1f}%)")

# Pooled non-Icelandic dup_unrepeated
u_all = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt"])
k_all = (u_all["dist_conv"] <= 10000).sum()
kd_all = (u_all["dist_div"] <= 10000).sum()
enr_all = (k_all / len(u_all)) / SNV_CONV_FRAC
pv_all = stats.binomtest(k_all, len(u_all), SNV_CONV_FRAC, alternative="two-sided").pvalue
print(f"\n  POOLED NON-ICELANDIC dup_unrepeated (n={len(u_all)}): Conv<=10kb={k_all} ({100*k_all/len(u_all):.2f}%, {enr_all:.2f}x, p={pv_all:.3g}) | Div<=10kb={kd_all} ({100*kd_all/len(u_all):.2f}%)")

# Compare Palsson dup_unrepeated against ENCODE RAD21 (cohesin) & CTCF!
u34 = pal[(pal["dup_cat"] == "dup_unrepeated") & (pal["dlen"].isin([3, 4]))].copy()
u34["dist_conv"] = min_dist(u34, conv_by_chr)
u34["dist_rad21_k"] = min_dist(u34, rad21_k562)
u34["dist_rad21_g"] = min_dist(u34, rad21_gm)
u34["dist_ctcf"] = min_dist(u34, ctcf_hct)

print("\n=== 2. PALSSON 3-4 bp dup_unrepeated OVERLAP WITH COHESIN (RAD21) & CTCF (±2 kb) ===")
for col, name in [("dist_rad21_k", "RAD21 K562"), ("dist_rad21_g", "RAD21 GM12878"), ("dist_ctcf", "CTCF HCT116")]:
    near = u34[u34[col] <= 2000]
    far = u34[u34[col] > 10000]
    mn, pn = (near["mut_orig"]=="mother").sum(), (near["mut_orig"]=="father").sum()
    mf, pf = (far["mut_orig"]=="mother").sum(), (far["mut_orig"]=="father").sum()
    _, pv = stats.fisher_exact([[mn, pn], [mf, pf]])
    print(f"  {name:15s} <=2kb: n={len(near):3d} (M={mn:2d}, P={pn:2d}, M%={100*mn/(mn+pn+1e-9):5.1f}%) vs >10kb: M={mf:3d}, P={pf:3d} (M%={100*mf/(mf+pf+1e-9):5.1f}%) | p={pv:.3g}")

# Check 1000G (PMID 36054329) dup_unrepeated near convergent 3' ends!
g1k = ddb[(ddb["pmid"] == 36054329) & (ddb["dup_cat"] == "dup_unrepeated") & (ddb["dist_conv"] <= 15000)].copy()
print(f"\n=== 3. 1000 GENOMES (PMID 36054329) 3-4 bp dup_unrepeated WITHIN ±15 kb OF CONVERGENT 3' ENDS (n={len(g1k)}) ===")
print(g1k[["Chr", "pos", "Ref", "Alt", "sample", "motif", "dist_conv"]].to_string(index=False))
