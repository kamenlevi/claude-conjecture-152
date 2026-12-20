#!/usr/bin/env python3
"""
Step 10: Directly resolve Anthropic's Limitation #1:
  "The link to oocyte transcription is uncertain because gene length predicted hotspot overlap about as well."

Uses purified human oocyte scRNA-seq across folliculogenesis (Zhang et al. 2018 Mol Cell, GSE107746:
Primordial, Primary, Secondary, Antral, Preovulatory oocytes) + GTEx v8 (Testis, Ovary, Brain, Liver)
to test whether OOCYTE EXPRESSION predicts maternal 3-4 bp duplications at convergent 3' ends
INDEPENDENTLY OF GENE LENGTH (via stratified matching + multivariable logistic regression)!
"""
import gzip
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root

# 1. Load purified human oocyte expression (GSE107746)
ooc = pd.read_csv(f"{BASE}/data/gtex/human_oocyte_GSE107746.txt.gz", sep="\t", index_col=0)
# Separate oocyte columns (ending in O or ORO, not G=granulosa!)
ooc_cols = [c for c in ooc.columns if "O" in c.split("_")[-1] and not c.endswith("G") and "granulosa" not in c.lower()]
prim_cols = [c for c in ooc_cols if c.startswith("Primordial")]
grow_cols = [c for c in ooc_cols if any(c.startswith(p) for p in ("Primary", "Secondary", "Antral", "Preovulatory"))]
print(f"GSE107746: {len(ooc)} genes | {len(ooc_cols)} oocyte cells (primordial={len(prim_cols)}, growing={len(grow_cols)})")

ooc_expr = pd.DataFrame({
    "ooc_all": ooc[ooc_cols].mean(axis=1),
    "ooc_primordial": ooc[prim_cols].mean(axis=1),
    "ooc_growing": ooc[grow_cols].mean(axis=1),
})

# 2. Load GTEx v8 Testis, Ovary, Brain, Liver median TPM (log2(TPM+1))
gtex = pd.read_csv(f"{BASE}/data/gtex/gtex_v8_median_tpm.gct.gz", sep="\t", skiprows=2)
gtex = gtex.groupby("Description")[["Testis", "Ovary", "Liver", "Brain - Cortex"]].mean()
gtex_log = np.log2(gtex + 1.0)

# 3. Annotate GENCODE v44 convergent gene pairs (gap in [-5kb, 20kb])
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy().reset_index(drop=True)

for col in ["ooc_all", "ooc_primordial", "ooc_growing"]:
    m = ooc_expr[col]
    conv[f"g1_{col}"] = conv["g1_name"].map(m)
    conv[f"g2_{col}"] = conv["g2_name"].map(m)
    conv[f"min_{col}"] = np.minimum(conv[f"g1_{col}"], conv[f"g2_{col}"])
    conv[f"mean_{col}"] = 0.5 * (conv[f"g1_{col}"] + conv[f"g2_{col}"])

for col in ["Testis", "Ovary", "Liver", "Brain - Cortex"]:
    m = gtex_log[col]
    conv[f"min_{col}"] = np.minimum(conv["g1_name"].map(m), conv["g2_name"].map(m))

conv["mean_log_len"] = 0.5 * (np.log10(conv["g1_len"]) + np.log10(conv["g2_len"]))
conv["min_log_len"] = np.minimum(np.log10(conv["g1_len"]), np.log10(conv["g2_len"]))

# 4. Count Palsson maternal / paternal / unknown 3-4 bp dup_unrepeated AND independent non-Icelandic denovo-db 3-4 bp dup_unrepeated
#    within ±10 kb of each convergent pair midpoint!
pal = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
u34_pal = pal[(pal["dup_cat"] == "dup_unrepeated") & (pal["dlen"].isin([3, 4]))].drop_duplicates(subset=["Chr", "pos", "Alt"])
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
u34_ddb = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt"])

def count_near(conv_df, var_df, win=10000):
    by_c = {c: g["pos"].values for c, g in var_df.groupby("Chr")}
    cnts = []
    for r in conv_df.itertuples(index=False):
        arr = by_c.get(r.Chr)
        if arr is None:
            cnts.append(0)
        else:
            cnts.append(int(np.sum(np.abs(arr - r.mid) <= win)))
    return np.array(cnts)

conv["pal_all"] = count_near(conv, u34_pal)
conv["pal_mat"] = count_near(conv, u34_pal[u34_pal["mut_orig"] == "mother"])
conv["pal_pat"] = count_near(conv, u34_pal[u34_pal["mut_orig"] == "father"])
conv["ddb_all"] = count_near(conv, u34_ddb)
conv["any_dnm"] = (conv["pal_all"] + conv["ddb_all"]) > 0
conv["any_mat_or_ddb"] = (conv["pal_mat"] + conv["ddb_all"]) > 0

sub = conv.dropna(subset=["min_ooc_all", "min_Testis", "mean_log_len"]).copy()
print(f"\nConvergent pairs with complete expression + length annotations: N={len(sub)}")
print(f"  Pairs with >=1 Palsson mat 3-4bp dup: {(sub['pal_mat']>0).sum()} (total events={sub['pal_mat'].sum()})")
print(f"  Pairs with >=1 non-Icelandic ddb dup: {(sub['ddb_all']>0).sum()} (total events={sub['ddb_all'].sum()})")
print(f"  Pairs with >=1 Palsson OR ddb dup:    {sub['any_dnm'].sum()} (total events={(sub['pal_all']+sub['ddb_all']).sum()})")

print("\n=== 1. UNIVARIATE COMPARISONS (Pairs WITH vs WITHOUT de novo 3-4 bp dup at ±10 kb) ===")
hit = sub[sub["any_dnm"]]
noh = sub[~sub["any_dnm"]]
for col in ["min_ooc_all", "min_ooc_primordial", "min_ooc_growing", "min_Ovary", "min_Testis", "min_Liver", "min_Brain - Cortex", "mean_log_len", "min_log_len"]:
    _, p = stats.mannwhitneyu(hit[col], noh[col])
    print(f"  {col:20s}: HIT mean={hit[col].mean():6.3f} vs NO-HIT mean={noh[col].mean():6.3f} (diff={hit[col].mean()-noh[col].mean():+6.3f}, MW p={p:.3g})")

print("\n=== 2. STRATIFIED BY GENE LENGTH TERTILES (CONTROLLING FOR GENE LENGTH!) ===")
sub["len_q"] = pd.qcut(sub["mean_log_len"], 3, labels=["Short genes", "Medium genes", "Long genes"])
sub["ooc_hi"] = sub["min_ooc_all"] >= sub["min_ooc_all"].median()
for lq, g in sub.groupby("len_q", observed=False):
    hi = g[g["ooc_hi"]]
    lo = g[~g["ooc_hi"]]
    a, b = hi["any_dnm"].sum(), len(hi) - hi["any_dnm"].sum()
    c, d = lo["any_dnm"].sum(), len(lo) - lo["any_dnm"].sum()
    or_val, pv = stats.fisher_exact([[a, b], [c, d]])
    # Also Palsson maternal specifically!
    am, cm = hi["pal_mat"].sum(), lo["pal_mat"].sum()
    print(f"  {str(lq):13s}: High-oocyte={a:2d}/{len(hi):3d} ({100*a/len(hi):4.1f}%, palM={am:2d}) vs Low-oocyte={c:2d}/{len(lo):3d} ({100*c/len(lo):4.1f}%, palM={cm:2d}) | OR={or_val:4.2f}, p={pv:.3g}")

print("\n=== 3. MULTIVARIABLE LOGISTIC REGRESSION (Standardized predictors -> any_dnm) ===")
# Fit clean Newton-Raphson logistic regression with scipy (zero extra deps!)
from scipy.optimize import minimize

feats = ["min_ooc_all", "min_Testis", "min_Liver", "mean_log_len"]
X_raw = sub[feats].values.astype(float)
X_std = (X_raw - X_raw.mean(axis=0)) / X_raw.std(axis=0)
X = np.column_stack([np.ones(len(X_std)), X_std])
y = sub["any_dnm"].astype(float).values

def nll(beta):
    z = np.clip(X @ beta, -30, 30)
    return np.sum(np.log1p(np.exp(z)) - y * z)

def grad(beta):
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ beta, -30, 30)))
    return X.T @ (p - y)

res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
beta = res.x
p_hat = 1.0 / (1.0 + np.exp(-np.clip(X @ beta, -30, 30)))
W = p_hat * (1.0 - p_hat)
H = (X.T * W) @ X
se = np.sqrt(np.diag(np.linalg.inv(H)))
z_scores = beta / se
p_vals = 2 * stats.norm.sf(np.abs(z_scores))
for name, b, s, z, pv in zip(["Intercept"] + feats, beta, se, z_scores, p_vals):
    print(f"  {name:18s}: beta={b:+6.3f} ± {s:.3f} (OR per SD={np.exp(b):.2f}), z={z:+5.2f}, p={pv:.3g}")
