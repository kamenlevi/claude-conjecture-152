#!/usr/bin/env python3
"""
Step 6: Test local Palsson 2024 DNMs (SNVs, 1-5bp deletions, 2-6bp dup_unrepeated, non-dup insertions)
against GENCODE v44 convergent gene 3' ends (ZERO dependence on gnomAD — 100% out-of-sample!).
Also tests:
  - Maternal vs paternal fraction specifically at convergent gene 3' ends vs divergent 5' ends vs gene bodies vs intergenic!
  - Maternal age specifically at convergent 3' ends!
  - Whether OTHER indel types (deletions, 2bp/5bp/6bp dups) ALSO become maternal at convergent 3' ends!
"""
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"

dnms = pd.read_csv(f"{PALSSON}/DNMs/dnms.tsv", sep="\t", comment="#")
pinfo = pd.read_csv(f"{PALSSON}/cohort/proband.info.tsv", sep="\t", comment="#")
mat_age = pinfo[pinfo["ptype"] == "M"].set_index("pid")["paab"]
pat_age = pinfo[pinfo["ptype"] == "P"].set_index("pid")["paab"]
dnms["mat_age"] = dnms["pid"].map(mat_age)
dnms["pat_age"] = dnms["pid"].map(pat_age)

ins = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")

# Build sorted arrays of convergent 3'-end midpoints (gap <= 20kb) per chromosome
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy()
conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}
# Also build 3' ends of ALL genes, and 5' ends of ALL genes, and divergent pairs (- followed by +)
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

def min_dist_to_set(df_in, pos_dict):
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

# Test across ALL Palsson DNM classes!
dnms["rlen"] = dnms["Ref"].astype(str).str.len()
dnms["alen"] = dnms["Alt"].astype(str).str.len()
dnms["dlen"] = dnms["alen"] - dnms["rlen"]
dnms["dist_conv"] = min_dist_to_set(dnms, conv_by_chr)
dnms["dist_div"] = min_dist_to_set(dnms, div_by_chr)

ins["dist_conv"] = min_dist_to_set(ins, conv_by_chr)
ins["dist_div"] = min_dist_to_set(ins, div_by_chr)

print("=== ZERO-GNOMAD TEST: MATERNAL FRACTION WITHIN ±10 kb OF CONVERGENT GENE 3' ENDS ===")
print(f"(Convergent pairs with -5kb <= gap <= 20kb: N={len(conv)}; Divergent pairs control: N={len(div_df)})\n")

def report(label, sub):
    in_c = sub[sub["dist_conv"] <= 10000]
    out_c = sub[sub["dist_conv"] > 50000]
    in_d = sub[sub["dist_div"] <= 10000]
    def stats_str(g):
        m = (g["mut_orig"] == "mother").sum()
        f = (g["mut_orig"] == "father").sum()
        mf = 100 * m / (m + f) if (m + f) > 0 else np.nan
        ma = g[g["mut_orig"] == "mother"]["mat_age"].mean()
        return f"n={len(g):5d} (M={m:4d}, P={f:5d}, M%={mf:5.1f}%, matAgeM={ma:4.1f})"
    m_in, f_in = (in_c["mut_orig"]=="mother").sum(), (in_c["mut_orig"]=="father").sum()
    m_out, f_out = (out_c["mut_orig"]=="mother").sum(), (out_c["mut_orig"]=="father").sum()
    _, pv = stats.fisher_exact([[m_in, f_in], [m_out, f_out]]) if (m_in+f_in)>0 and (m_out+f_out)>0 else (0, np.nan)
    print(f"{label:28s} | Conv<=10kb: {stats_str(in_c)} | Out>50kb: {stats_str(out_c)} | Div<=10kb M%={100*(in_d['mut_orig']=='mother').sum()/((in_d['mut_orig'].isin(['mother','father'])).sum()+1e-9):4.1f}% | p={pv:.3g}")

report("SNVs (all)", dnms[(dnms["rlen"]==1)&(dnms["alen"]==1)])
report("1-bp Deletions", dnms[(dnms["alen"]==1)&(dnms["dlen"]==-1)])
report("2-bp Deletions", dnms[(dnms["alen"]==1)&(dnms["dlen"]==-2)])
report("3-4 bp Deletions", dnms[(dnms["alen"]==1)&(dnms["dlen"].isin([-3,-4]))])
report("5-bp Deletions", dnms[(dnms["alen"]==1)&(dnms["dlen"]==-5)])
report("1-bp Insertions", dnms[(dnms["rlen"]==1)&(dnms["dlen"]==1)])
report("2-bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"]==2)])
report("3-bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"]==3)])
report("4-bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"]==4)])
report("3-4 bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"].isin([3,4]))])
report("5-bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"]==5)])
report("6-bp dup_unrepeated", ins[(ins["dup_cat"]=="dup_unrepeated")&(ins["dlen"]==6)])
report("3-4 bp dup_existing_repeat", ins[(ins["dup_cat"]=="dup_existing_repeat")&(ins["dlen"].isin([3,4]))])
report("3-4 bp non_dup insertion", ins[(ins["dup_cat"]=="non_dup")&(ins["dlen"].isin([3,4]))])
