#!/usr/bin/env python3
"""
Step 2: Deep forensic audit of Palsson 2024 de novo 2-6 bp unrepeated duplications:
  1. Maternal & paternal age effects (key biological test for dictyate-arrested oocyte accumulation!)
  2. Overlap with Palsson maternal/paternal non-crossovers (oNCOs) & recombination rates
  3. Within-Iceland spatial clustering (exact recurrence, 1kb/5kb/100kb clusters, chr distribution)
  4. Comparison to deletions of same lengths (3-5 bp) and SNVs in same genomic regions!
"""
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"

ins = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
pinfo = pd.read_csv(f"{PALSSON}/cohort/proband.info.tsv", sep="\t", comment="#")
oncos = pd.read_csv(f"{PALSSON}/oNCOs/oNCOs.tsv", sep="\t", comment="#")
print("oNCOs columns:", list(oncos.columns), "shape:", oncos.shape)
print(oncos.head(3))

# Baseline cohort parental ages
base_m_age = pinfo[pinfo["ptype"] == "M"]["paab"].mean()
base_p_age = pinfo[pinfo["ptype"] == "P"]["paab"].mean()
print(f"\nCohort baseline mean ages: Mother={base_m_age:.2f}, Father={base_p_age:.2f} (N_M={len(pinfo[pinfo['ptype']=='M'])})")

print("\n=== 1. MATERNAL & PATERNAL AGE EFFECTS BY CATEGORY (dup_unrepeated vs dup_existing_repeat vs non_dup) ===")
for cat in ["dup_unrepeated", "dup_existing_repeat", "non_dup"]:
    print(f"\n--- {cat} ---")
    sub = ins[ins["dup_cat"] == cat]
    for L in [2, 3, 4, 5, 6]:
        g = sub[sub["dlen"] == L]
        gm = g[g["mut_orig"] == "mother"]["mat_age"].dropna()
        gp = g[g["mut_orig"] == "father"]["mat_age"].dropna()
        gp_pat = g[g["mut_orig"] == "father"]["pat_age"].dropna()
        gm_pat = g[g["mut_orig"] == "mother"]["pat_age"].dropna()
        # Mann-Whitney test of maternal age (mother-origin vs cohort baseline / father-origin)
        _, pm = stats.mannwhitneyu(gm, gp) if len(gm) >= 5 and len(gp) >= 5 else (0, np.nan)
        _, pm_base = stats.mannwhitneyu(gm, pinfo[pinfo["ptype"] == "M"]["paab"].dropna()) if len(gm) >= 5 else (0, np.nan)
        print(f"  L={L}: M={len(gm):3d} P={len(gp):3d} (M%={100*len(gm)/(len(gm)+len(gp)+1e-9):4.1f}%) | "
              f"matAge(M)={gm.mean():5.2f} vs matAge(P)={gp.mean():5.2f} (p_MvP={pm:.4g}, p_MvBase={pm_base:.4g}) | "
              f"patAge(P)={gp_pat.mean():5.2f} vs patAge(M)={gm_pat.mean():5.2f}")

# Check pooled 3-4 bp dup_unrepeated vs 3-5 bp dup_unrepeated
print("\n=== POOLED 3-4 bp dup_unrepeated AGE TEST ===")
u34 = ins[(ins["dup_cat"] == "dup_unrepeated") & (ins["dlen"].isin([3, 4]))].copy()
for orig in ["mother", "father", "unknown"]:
    g = u34[u34["mut_orig"] == orig]
    print(f"  {orig:8s}: n={len(g):3d} | mean mat_age={g['mat_age'].mean():.2f} (median {g['mat_age'].median():.1f}) | "
          f"mean pat_age={g['pat_age'].mean():.2f} | mean mat_oNCOs={g['mat_onco'].mean():.2f}")

# Compare mat_age of M 3-4bp dup_unrepeated against M SNVs (from dnms.tsv)
dnms = pd.read_csv(f"{PALSSON}/DNMs/dnms.tsv", sep="\t", comment="#")
mat_age_map = pinfo[pinfo["ptype"] == "M"].set_index("pid")["paab"]
pat_age_map = pinfo[pinfo["ptype"] == "P"].set_index("pid")["paab"]
snv_m = dnms[(dnms["mut_class"] != "Indel") & (dnms["mut_orig"] == "mother")]["pid"].map(mat_age_map).dropna()
u34_m_age = u34[u34["mut_orig"] == "mother"]["mat_age"].dropna()
_, p_vs_snv = stats.mannwhitneyu(u34_m_age, snv_m)
_, p_vs_base = stats.mannwhitneyu(u34_m_age, pinfo[pinfo["ptype"] == "M"]["paab"].dropna())
print(f"  M 3-4bp dup_unrepeated mat_age={u34_m_age.mean():.2f} vs M SNVs={snv_m.mean():.2f} (MW p={p_vs_snv:.4g}) vs Cohort={base_m_age:.2f} (MW p={p_vs_base:.4g})")

# 2. Check within-Palsson spatial clustering of u34!
print("\n=== 2. WITHIN-PALSSON SPATIAL CLUSTERING OF 3-4 bp dup_unrepeated ===")
u34s = u34.sort_values(["Chr", "pos"]).reset_index(drop=True)
dists = []
for i in range(len(u34s)):
    d_prev = (u34s.loc[i, "pos"] - u34s.loc[i-1, "pos"]) if i > 0 and u34s.loc[i, "Chr"] == u34s.loc[i-1, "Chr"] else 1e12
    d_next = (u34s.loc[i+1, "pos"] - u34s.loc[i, "pos"]) if i < len(u34s)-1 and u34s.loc[i, "Chr"] == u34s.loc[i+1, "Chr"] else 1e12
    dists.append(min(d_prev, d_next))
u34s["nearest_u34_bp"] = dists

for thresh in [50, 500, 2000, 5000, 20000]:
    sub = u34s[u34s["nearest_u34_bp"] <= thresh]
    vc = sub["mut_orig"].value_counts().to_dict()
    m, f = vc.get("mother", 0), vc.get("father", 0)
    print(f"  Within {thresh:6d} bp of another Palsson 3-4bp dup: n={len(sub):3d} | M={m:2d}, P={f:2d}, U={vc.get('unknown',0):2d} | M%={100*m/(m+f+1e-9):5.1f}% | mean mat_age(M)={sub[sub['mut_orig']=='mother']['mat_age'].mean():.2f}")

# Print the tightly clustered loci (<= 5kb)
print("\n=== Tightly clustered Palsson 3-4bp dup_unrepeated (<= 5 kb) ===")
cl = u34s[u34s["nearest_u34_bp"] <= 5000][["Chr", "pos", "Ref", "Alt", "dlen", "pid", "mut_orig", "mat_age", "pat_age", "motif", "nearest_u34_bp"]]
print(cl.to_string(index=False))

# 3. Check overlap with Palsson oNCOs (same proband & within 10kb, or ANY proband within 5kb)
print("\n=== 3. OVERLAP WITH PALSSON oNCOs ===")
# Check column names first
onco_chr = [c for c in oncos.columns if c.lower().startswith("chr")][0]
onco_pos_cols = [c for c in oncos.columns if "pos" in c.lower() or "start" in c.lower() or "end" in c.lower()]
print("oNCO chr col:", onco_chr, "pos cols:", onco_pos_cols)

# 4. Check maternal-biased chromosome arms / known maternal hypermutable regions (chr8p, chr16p, etc.)
print("\n=== 4. CHROMOSOME DISTRIBUTION OF 3-4 bp dup_unrepeated ===")
ct_chr = pd.crosstab(u34s["Chr"], u34s["mut_orig"])
ct_chr["M_frac"] = (ct_chr["mother"] / (ct_chr["mother"] + ct_chr["father"])).round(3)
print(ct_chr.sort_values("mother", ascending=False).head(12))

# 5. Check probands with >1 3-4bp dup_unrepeated
print("\n=== 5. PROBAND RECURRENCE ===")
print(u34s["pid"].value_counts().value_counts().to_dict())
print("Top probands:", u34s["pid"].value_counts().head(5).to_dict())

# 6. Check if maternal 3-4bp duplications cluster with OTHER maternal DNMs in the SAME proband (clustered DNMs / cDNMs!)
print("\n=== 6. CHECK CLUSTERED DNMs (SAME PROBAND, WITHIN 20 kb) ===")
dnms_by_pid = {pid: g[["Chr", "pos", "mut_orig", "mut_class"]].values for pid, g in dnms[dnms["pid"].isin(set(u34s["pid"]))].groupby("pid")}
near_same_pid = []
for r in u34s.itertuples(index=False):
    arr = dnms_by_pid.get(r.pid, [])
    dmin = 1e12
    for c, p, mo, mc in arr:
        if c == r.Chr and p != r.pos:
            d = abs(p - r.pos)
            if d < dmin:
                dmin = d
    near_same_pid.append(dmin)
u34s["nearest_same_pid_dnm"] = near_same_pid
for orig in ["mother", "father", "unknown"]:
    g = u34s[u34s["mut_orig"] == orig]
    n20k = (g["nearest_same_pid_dnm"] <= 20000).sum()
    n1k = (g["nearest_same_pid_dnm"] <= 1000).sum()
    print(f"  {orig:8s}: n={len(g):3d} | another DNM in SAME child <=1kb: {n1k} ({100*n1k/len(g):.1f}%), <=20kb: {n20k} ({100*n20k/len(g):.1f}%)")
