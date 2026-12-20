#!/usr/bin/env python3
"""
Step 8: Deep local statistical audit of Palsson 2024 3-4 bp dup_unrepeated:
  1. Maternal & paternal age effects INSIDE vs OUTSIDE convergent 3' ends (exact MWU & logistic regression).
  2. Gene length vs convergent orientation confounding test (Anthropic's explicit Limitation #1!).
  3. Exact nucleotide & sequence-motif composition of maternal vs paternal 3-4 bp duplications
     (testing TOP2B cleavage consensus: e.g. AT-rich / 4-bp overhang preference / GC content / CpG).
  4. Overlap with Palsson maternal/paternal oNCOs and recombination rate!
"""
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"

ins = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
u34 = ins[(ins["dup_cat"] == "dup_unrepeated") & (ins["dlen"].isin([3, 4]))].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy().reset_index(drop=True)
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
oncos = pd.read_csv(f"{PALSSON}/oNCOs/oNCOs.tsv", sep="\t", comment="#")
pinfo = pd.read_csv(f"{PALSSON}/cohort/proband.info.tsv", sep="\t", comment="#")

# Map each u34 site to: (a) overlapping gene (and its length, relative position 0=5', 1=3'), (b) nearest convergent 3' end
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy()
conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}

def min_dist_arr(df_in, pos_dict):
    out = np.full(len(df_in), 1e9)
    for c, idx in df_in.groupby("Chr").groups.items():
        arr = pos_dict.get(c)
        if arr is None or len(arr) == 0: continue
        p = df_in.loc[idx, "pos"].values
        i = np.searchsorted(arr, p)
        d1 = np.where(i < len(arr), np.abs(arr[np.minimum(i, len(arr)-1)] - p), 1e9)
        d2 = np.where(i > 0, np.abs(arr[np.maximum(i-1, 0)] - p), 1e9)
        out[df_in.index.get_indexer(idx)] = np.minimum(d1, d2)
    return out

u34["dist_conv"] = min_dist_arr(u34, conv_by_chr)

# Annotate overlapping gene length and relative 5'->3' position inside gene!
in_gene = []
gene_len = []
rel_pos_3p = []  # 0 = 5' TSS, 1 = 3' TES
dist_3p = []
dist_5p = []

genes_by_chr = {c: g.reset_index(drop=True) for c, g in genes.groupby("Chr")}
for r in u34.itertuples(index=False):
    g = genes_by_chr.get(r.Chr)
    if g is None:
        in_gene.append(False); gene_len.append(np.nan); rel_pos_3p.append(np.nan); dist_3p.append(1e9); dist_5p.append(1e9)
        continue
    d3 = np.min(np.abs(g["three_prime"].values - r.pos))
    d5 = np.min(np.abs(g["five_prime"].values - r.pos))
    dist_3p.append(d3); dist_5p.append(d5)
    ov = g[(g["start"] <= r.pos) & (g["end"] >= r.pos)]
    if len(ov) > 0:
        # pick longest overlapping gene
        best = ov.sort_values("length", ascending=False).iloc[0]
        in_gene.append(True)
        gene_len.append(best["length"])
        rp = (r.pos - best["start"]) / best["length"] if best["strand"] == "+" else (best["end"] - r.pos) / best["length"]
        rel_pos_3p.append(rp)
    else:
        in_gene.append(False); gene_len.append(np.nan); rel_pos_3p.append(np.nan)

u34["in_gene"] = in_gene
u34["gene_len"] = gene_len
u34["rel_pos_3p"] = rel_pos_3p
u34["dist_3p"] = dist_3p
u34["dist_5p"] = dist_5p

print("=== 1. MATERNAL FRACTION BY POSITION ALONG PROTEIN-CODING GENES (5' -> 3') ===")
ig = u34[u34["in_gene"]].copy()
ig["quintile"] = pd.cut(ig["rel_pos_3p"], bins=[0, 0.2, 0.4, 0.6, 0.8, 1.0], labels=["0-20% (5')", "20-40%", "40-60%", "60-80%", "80-100% (3')"])
for q, g in ig.groupby("quintile", observed=False):
    m = (g["mut_orig"] == "mother").sum()
    p = (g["mut_orig"] == "father").sum()
    print(f"  {str(q):14s}: n={len(g):3d} | M={m:2d}, P={p:2d} | M%={100*m/(m+p+1e-9):5.1f}% | med_gene_len={g['gene_len'].median()/1e3:6.1f}kb | matAge(M)={g[g['mut_orig']=='mother']['mat_age'].mean():.2f}")

print("\n=== 2. ANY 3' END (<=10kb) vs CONVERGENT 3' END (<=10kb) vs 5' END (<=10kb) ===")
for name, mask in [
    ("Convergent 3' end <=10kb", u34["dist_conv"] <= 10000),
    ("Non-convergent 3' end <=10kb", (u34["dist_3p"] <= 10000) & (u34["dist_conv"] > 10000)),
    ("5' TSS end <=10kb (non-conv)", (u34["dist_5p"] <= 10000) & (u34["dist_conv"] > 10000)),
    ("Gene body (>10kb from ends)", u34["in_gene"] & (u34["dist_3p"] > 10000) & (u34["dist_5p"] > 10000)),
    ("Intergenic (>10kb from ends)", (~u34["in_gene"]) & (u34["dist_3p"] > 10000) & (u34["dist_5p"] > 10000)),
]:
    g = u34[mask]
    m = (g["mut_orig"] == "mother").sum()
    p = (g["mut_orig"] == "father").sum()
    print(f"  {name:32s}: n={len(g):3d} | M={m:2d}, P={p:3d} | M%={100*m/(m+p+1e-9):5.1f}% | matAge(M)={g[g['mut_orig']=='mother']['mat_age'].mean():.2f}")

print("\n=== 3. MATERNAL AGE EFFECT: CONVERGENT 3' END (<=10kb) vs OUTSIDE (>10kb) ===")
m_in = u34[(u34["dist_conv"] <= 10000) & (u34["mut_orig"] == "mother")]["mat_age"].dropna()
m_out = u34[(u34["dist_conv"] > 10000) & (u34["mut_orig"] == "mother")]["mat_age"].dropna()
base_m = pinfo[pinfo["ptype"] == "M"]["paab"].dropna()
print(f"  Maternal inside conv<=10kb (n={len(m_in)}): mean={m_in.mean():.2f}, median={m_in.median():.1f}, values={sorted(m_in.tolist())}")
print(f"  Maternal outside >10kb    (n={len(m_out)}): mean={m_out.mean():.2f}, median={m_out.median():.1f}")
print(f"  MWU in vs out (2-sided): p={stats.mannwhitneyu(m_in, m_out, alternative='two-sided').pvalue:.4g} | in vs cohort ({base_m.mean():.2f}): p={stats.mannwhitneyu(m_in, base_m, alternative='two-sided').pvalue:.4g}")

print("\n=== 4. SEQUENCE MOTIF & GC CONTENT OF MATERNAL CONVERGENT vs PATERNAL 3-4 bp DUPS ===")
u34["gc"] = u34["motif"].astype(str).apply(lambda s: (s.count("G")+s.count("C"))/len(s))
u34["ctx_gc"] = u34["context21"].astype(str).apply(lambda s: (s.count("G")+s.count("C"))/len(s))
for name, mask in [
    ("Maternal Conv<=10kb", (u34["dist_conv"]<=10000) & (u34["mut_orig"]=="mother")),
    ("Maternal Outside", (u34["dist_conv"]>10000) & (u34["mut_orig"]=="mother")),
    ("Paternal All", u34["mut_orig"]=="father"),
]:
    g = u34[mask]
    print(f"  {name:22s} (n={len(g):3d}): motif_GC={g['gc'].mean():.3f}, ctx21_GC={g['ctx_gc'].mean():.3f}, 4bp_frac={(g['dlen']==4).mean():.3f}")

print("\n=== 5. OVERLAP WITH PALSSON oNCOs (SAME PROBAND WITHIN 10 kb) ===")
onco_by_pid = {pid: g[["Chr", "Begin", "End", "ptype"]].values for pid, g in oncos[oncos["pid"].isin(set(u34["pid"]))].groupby("pid")}
ov_onco = []
for r in u34.itertuples(index=False):
    hit = False
    for c, b, e, pt in onco_by_pid.get(r.pid, []):
        if c == r.Chr and (b - 10000 <= r.pos <= e + 10000):
            hit = True; break
    ov_onco.append(hit)
u34["near_same_pid_onco"] = ov_onco
print(pd.crosstab(u34["mut_orig"], u34["near_same_pid_onco"]))
