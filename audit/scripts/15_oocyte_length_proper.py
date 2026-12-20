#!/usr/bin/env python3
"""
Fix 3 (audit): proper test of the "Long-Gene x Oocyte-Transcription interaction".

Problems in scripts/10 + 10b that this replaces:
  (1) The headline OR=7.25 pooled Icelandic AND denovo-db calls, so the "non-Icelandic replication"
      (OR=5.99) was a subset of the data used to choose the design (tertiles, median split, min-of-pair).
  (2) No interaction was ever tested: one significant stratum (long tertile) out of three was reported.
  (3) The oocyte median split was taken over ALL pairs, so within the long tertile high-oocyte pairs are
      longer than low-oocyte pairs (residual length confounding).
  (4) Tissue specificity was checked only against testis (and liver/brain in a model without the
      stratified design); other tissues were not run through the same design.
  (5) No negative-control outcome (other DNM classes) was run through the same design.

This script:
  A. Separates DISCOVERY (Iceland only) from REPLICATION (non-Icelandic denovo-db only).
  B. Tests the interaction formally (likelihood-ratio test) with continuous standardized predictors
     and with the original tertile x median-split design.
  C. Adjusts for expression breadth (# GTEx tissues TPM>1) and GTEx median expression.
  D. Ranks oocyte against ALL 54 GTEx tissues in the original long-tertile design (specificity check).
  E. Runs the same design on negative-control outcomes (Icelandic 3-4 bp deletions, 1-bp indels,
     non-duplication 3-4 bp insertions).
  F. Length-matched Mantel-Haenszel test (oocyte median split within gene-length deciles).
No new dependencies: logistic regression by IRLS in numpy.
"""
import numpy as np
import pandas as pd
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
PAL_DNMS = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv"
WIN = 10000
rng = np.random.default_rng(152)


# ------------------------------------------------------------------ logistic regression (IRLS)
def logit_fit(y, X, max_iter=100):
    beta = np.zeros(X.shape[1])
    for _ in range(max_iter):
        eta = np.clip(X @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        H = (X.T * W) @ X
        step = np.linalg.solve(H + 1e-10 * np.eye(len(beta)), X.T @ (y - p))
        beta += step
        if np.max(np.abs(step)) < 1e-9:
            break
    eta = np.clip(X @ beta, -30, 30)
    p = 1 / (1 + np.exp(-eta))
    ll = np.sum(y * np.log(p + 1e-300) + (1 - y) * np.log(1 - p + 1e-300))
    se = np.sqrt(np.diag(np.linalg.inv((X.T * (p * (1 - p))) @ X)))
    return beta, se, ll


def design(df, terms):
    cols = [np.ones(len(df))]
    for t in terms:
        if ":" in t:
            a, b = t.split(":")
            cols.append(df[a].values * df[b].values)
        else:
            cols.append(df[t].values)
    return np.column_stack(cols).astype(float)


def fit(df, y, terms):
    d = df.dropna(subset=[c for t in terms for c in t.split(":")])
    b, se, ll = logit_fit(d[y].values.astype(float), design(d, terms))
    return dict(zip(["Intercept"] + terms, zip(b, se))), ll, len(d)


def lrt(df, y, base_terms, extra_terms):
    d = df.dropna(subset=[c for t in base_terms + extra_terms for c in t.split(":")])
    _, _, ll0 = logit_fit(d[y].values.astype(float), design(d, base_terms))
    coefs, _, ll1 = logit_fit(d[y].values.astype(float), design(d, base_terms + extra_terms))
    stat = 2 * (ll1 - ll0)
    return stats.chi2.sf(stat, len(extra_terms)), stat


def zp(b, se):
    return 2 * stats.norm.sf(abs(b / se))


# ------------------------------------------------------------------ data (identical to scripts/10, 10b)
ooc = pd.read_csv(f"{BASE}/data/gtex/human_oocyte_GSE107746.txt.gz", sep="\t", index_col=0)
ooc_cols = [c for c in ooc.columns if "O" in c.split("_")[-1] and not c.endswith("G") and "granulosa" not in c.lower()]
ooc_mean = ooc[ooc_cols].mean(axis=1)
gt = pd.read_csv(f"{BASE}/data/gtex/gtex_v8_median_tpm.gct.gz", sep="\t", skiprows=2)
tissues = [c for c in gt.columns if c not in ("Name", "Description")]
gt = gt.groupby("Description")[tissues].mean()
glog = np.log2(gt + 1.0)
breadth = (gt > 1).sum(axis=1)

pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy().reset_index(drop=True)


def min_pair(m):
    return np.minimum(conv["g1_name"].map(m), conv["g2_name"].map(m))


conv["ooc"] = min_pair(ooc_mean)
conv["ooc_meanpair"] = 0.5 * (conv["g1_name"].map(ooc_mean) + conv["g2_name"].map(ooc_mean))
for t in tissues:
    conv[f"gtex::{t}"] = min_pair(glog[t])
conv["breadth"] = min_pair(breadth)
conv["gtex_median"] = min_pair(glog.median(axis=1))
conv["len"] = 0.5 * (np.log10(conv["g1_len"]) + np.log10(conv["g2_len"]))

pal = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
u34p = pal[(pal["dup_cat"] == "dup_unrepeated") & pal["dlen"].isin([3, 4])].drop_duplicates(["Chr", "pos", "Alt"])
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
u34d = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(["Chr", "pos", "Alt"])
nond = ddb[ddb["dup_cat"] == "non_dup"].drop_duplicates(["Chr", "pos", "Alt"])
dn = pd.read_csv(PAL_DNMS, sep="\t", comment="#")
rl, al = dn["Ref"].str.len(), dn["Alt"].str.len()
neg = {
    "ICE_del34": dn[(al == 1) & rl.isin([4, 5])].drop_duplicates(["Chr", "pos", "Ref"]),
    "ICE_del1": dn[(al == 1) & (rl == 2)].drop_duplicates(["Chr", "pos", "Ref"]),
    "ICE_ins1": dn[(rl == 1) & (al == 2)].drop_duplicates(["Chr", "pos", "Alt"]),
    "DDB_nondup_ins34": nond,
}


def count_near(var_df):
    byc = {c: np.sort(g["pos"].values) for c, g in var_df.groupby("Chr")}
    out = np.zeros(len(conv), dtype=int)
    for i, r in enumerate(conv.itertuples(index=False)):
        a = byc.get(r.Chr)
        if a is not None:
            out[i] = np.searchsorted(a, r.mid + WIN, side="right") - np.searchsorted(a, r.mid - WIN, side="left")
    return out


conv["y_ice"] = (count_near(u34p) > 0).astype(int)
conv["y_ddb"] = (count_near(u34d) > 0).astype(int)
conv["y_pool"] = ((conv["y_ice"] + conv["y_ddb"]) > 0).astype(int)
for k, v in neg.items():
    conv[f"y_{k}"] = (count_near(v) > 0).astype(int)

sub = conv.dropna(subset=["ooc", "len", "gtex::Testis"]).copy()
for c in ["ooc", "ooc_meanpair", "len", "breadth", "gtex_median"]:
    sub[c + "_z"] = (sub[c] - sub[c].mean()) / sub[c].std()
sub["lq"] = pd.qcut(sub["len"], 3, labels=["S", "M", "L"])
sub["ooc_hi"] = (sub["ooc"] >= sub["ooc"].median()).astype(int)
sub["lqM"] = (sub["lq"] == "M").astype(int)
sub["lqL"] = (sub["lq"] == "L").astype(int)
sub["lqM_hi"] = sub["lqM"] * sub["ooc_hi"]
sub["lqL_hi"] = sub["lqL"] * sub["ooc_hi"]
print(f"Convergent pairs analysed: {len(sub)} | hits: Iceland={sub.y_ice.sum()}, non-Icelandic={sub.y_ddb.sum()}, pooled={sub.y_pool.sum()}")
print(f"Overlapping +/-10 kb windows (midpoints <20 kb apart): "
      f"{int((sub.sort_values(['Chr','mid']).groupby('Chr').mid.diff() < 20000).sum())} pairs (not independent; minor)")

rows = []
OUTCOMES = [("y_ice", "Iceland only (discovery)"), ("y_ddb", "Non-Icelandic only (replication)"), ("y_pool", "Pooled (original analysis)")]

# ------------------------------------------------------------------ A/B: original stratified design + formal interaction
print("\n=== A. Original design (length tertile x overall oocyte median split), with formal interaction LRT ===")
for y, lab in OUTCOMES:
    strata = []
    for lq in ["S", "M", "L"]:
        g = sub[sub.lq == lq]
        a, n1 = g[g.ooc_hi == 1][y].sum(), (g.ooc_hi == 1).sum()
        c, n0 = g[g.ooc_hi == 0][y].sum(), (g.ooc_hi == 0).sum()
        o, p = stats.fisher_exact([[a, n1 - a], [c, n0 - c]])
        strata.append(f"{lq}: {a}/{n1} vs {c}/{n0} OR={o:.2f} p={p:.2g}")
        rows.append(dict(analysis="A_stratum", outcome=lab, term=f"tertile_{lq}", estimate=o, p=p, note=f"{a}/{n1} vs {c}/{n0}"))
    p_int, _ = lrt(sub, y, ["lqM", "lqL", "ooc_hi"], ["lqM_hi", "lqL_hi"])
    rows.append(dict(analysis="A_interaction_LRT_2df", outcome=lab, term="tertile x ooc_hi", estimate=np.nan, p=p_int, note=""))
    print(f"  {lab:34s} " + " | ".join(strata) + f" || interaction LRT (2 df) p={p_int:.3g}")

print("\n=== B. Continuous model: y ~ ooc_z + len_z + ooc_z:len_z (Wald for mains, LRT for interaction) ===")
for y, lab in OUTCOMES:
    co, _, n = fit(sub, y, ["ooc_z", "len_z", "ooc_z:len_z"])
    p_int, _ = lrt(sub, y, ["ooc_z", "len_z"], ["ooc_z:len_z"])
    co2, _, _ = fit(sub, y, ["ooc_z", "len_z"])
    b, s = co2["ooc_z"]
    bl, sl = co2["len_z"]
    print(f"  {lab:34s} additive: oocyte OR/SD={np.exp(b):.2f} (p={zp(b,s):.3g}), length OR/SD={np.exp(bl):.2f} (p={zp(bl,sl):.3g}) "
          f"| interaction b={co['ooc_z:len_z'][0]:+.3f}, LRT p={p_int:.3g}")
    rows += [dict(analysis="B_additive", outcome=lab, term="ooc_z", estimate=np.exp(b), p=zp(b, s), note="OR per SD, adj length"),
             dict(analysis="B_additive", outcome=lab, term="len_z", estimate=np.exp(bl), p=zp(bl, sl), note="OR per SD, adj oocyte"),
             dict(analysis="B_interaction_LRT", outcome=lab, term="ooc_z:len_z", estimate=co["ooc_z:len_z"][0], p=p_int, note="beta")]

# ------------------------------------------------------------------ C: adjustment for breadth / generic expression
print("\n=== C. Oocyte effect adjusted for length + expression breadth / GTEx median (additive) ===")
for y, lab in OUTCOMES:
    parts = []
    for adj in ["breadth_z", "gtex_median_z"]:
        co, _, _ = fit(sub, y, ["ooc_z", "len_z", adj])
        b, s = co["ooc_z"]
        parts.append(f"adj {adj}: oocyte OR/SD={np.exp(b):.2f} p={zp(b,s):.3g}")
        rows.append(dict(analysis="C_adjusted", outcome=lab, term=f"ooc_z | len_z + {adj}", estimate=np.exp(b), p=zp(b, s), note=""))
    co, _, _ = fit(sub, y, ["ooc_meanpair_z", "len_z"])
    b, s = co["ooc_meanpair_z"]
    parts.append(f"mean-of-pair metric: OR/SD={np.exp(b):.2f} p={zp(b,s):.3g}")
    rows.append(dict(analysis="C_metric", outcome=lab, term="ooc_meanpair_z | len_z", estimate=np.exp(b), p=zp(b, s), note=""))
    print(f"  {lab:34s} " + " | ".join(parts))

# ------------------------------------------------------------------ D: tissue specificity (all GTEx tissues, same design)
print("\n=== D. Specificity: long-tertile median-split OR for oocyte vs all 54 GTEx tissues (same design) ===")
L = sub[sub.lq == "L"]
spec_rows = []
for y, lab in OUTCOMES:
    for name, col in [("Oocyte (GSE107746)", "ooc")] + [(t, f"gtex::{t}") for t in tissues]:
        s_all = sub.dropna(subset=[col])
        thr = s_all[col].median()
        g = L.dropna(subset=[col])
        hi = g[col] >= thr
        if hi.all() or (~hi).all():
            continue
        a, n1, c, n0 = g[hi][y].sum(), hi.sum(), g[~hi][y].sum(), (~hi).sum()
        o, p = stats.fisher_exact([[a, n1 - a], [c, n0 - c]])
        # additive continuous effect of this tissue adjusted for length (all pairs)
        zc = (s_all[col] - s_all[col].mean()) / s_all[col].std()
        tmp = s_all.assign(_e=zc)
        co, _, _ = fit(tmp, y, ["_e", "len_z"])
        b, s = co["_e"]
        spec_rows.append(dict(outcome=lab, tissue=name, long_OR=o, long_p=p, n_hi=int(n1), n_lo=int(n0),
                              cont_OR_per_SD_adj_len=np.exp(b), cont_p=zp(b, s)))
spec = pd.DataFrame(spec_rows)
for y, lab in OUTCOMES:
    s = spec[spec.outcome == lab].sort_values("long_OR", ascending=False).reset_index(drop=True)
    r_or = int(s.index[s.tissue == "Oocyte (GSE107746)"][0]) + 1
    s2 = s.sort_values("cont_OR_per_SD_adj_len", ascending=False).reset_index(drop=True)
    r_c = int(s2.index[s2.tissue == "Oocyte (GSE107746)"][0]) + 1
    oc = s[s.tissue == "Oocyte (GSE107746)"].iloc[0]
    top = ", ".join(f"{t} {o:.2f}" for t, o in s[["tissue", "long_OR"]].head(5).values)
    print(f"  {lab:34s} oocyte long-OR={oc.long_OR:.2f} ranks {r_or}/{len(s)}; continuous adj-length rank {r_c}/{len(s)} "
          f"| GTEx tissues with p<0.05 (long split): {int(((s.long_p<0.05)&(s.tissue!='Oocyte (GSE107746)')).sum())} | top5: {top}")
spec.to_csv(f"{FIX}/results/15_tissue_specificity_all_gtex.tsv", sep="\t", index=False)

# within-long-tertile length imbalance
mw = stats.mannwhitneyu(L[L.ooc_hi == 1]["len"], L[L.ooc_hi == 0]["len"]).pvalue
print(f"\n  Long tertile: n high/low oocyte = {int(L.ooc_hi.sum())}/{int((1-L.ooc_hi).sum())}; median pair length "
      f"{10**L[L.ooc_hi==1]['len'].median()/1e3:.1f} vs {10**L[L.ooc_hi==0]['len'].median()/1e3:.1f} kb (MW p={mw:.3g})")
rows.append(dict(analysis="length_imbalance_long_tertile", outcome="-", term="len hi vs lo oocyte", estimate=np.nan, p=mw, note=""))

# ------------------------------------------------------------------ E: negative-control outcomes, same design
print("\n=== E. Negative-control outcomes through the identical design ===")
for k in neg:
    y = f"y_{k}"
    g = L
    a, n1, c, n0 = g[g.ooc_hi == 1][y].sum(), int(g.ooc_hi.sum()), g[g.ooc_hi == 0][y].sum(), int((1 - g.ooc_hi).sum())
    o, p = stats.fisher_exact([[a, n1 - a], [c, n0 - c]])
    co, _, _ = fit(sub, y, ["ooc_z", "len_z"])
    b, s = co["ooc_z"]
    p_int, _ = lrt(sub, y, ["lqM", "lqL", "ooc_hi"], ["lqM_hi", "lqL_hi"])
    print(f"  {k:18s} hits={int(sub[y].sum()):4d} | long split {a}/{n1} vs {c}/{n0} OR={o:.2f} p={p:.2g} | "
          f"continuous oocyte OR/SD={np.exp(b):.2f} p={zp(b,s):.3g} | tertile x hi LRT p={p_int:.3g}")
    rows += [dict(analysis="E_negctrl_long_split", outcome=k, term="ooc_hi", estimate=o, p=p, note=f"{a}/{n1} vs {c}/{n0}"),
             dict(analysis="E_negctrl_continuous", outcome=k, term="ooc_z | len_z", estimate=np.exp(b), p=zp(b, s), note="")]

# ------------------------------------------------------------------ F: length-matched Mantel-Haenszel (deciles)
print("\n=== F. Length-matched Mantel-Haenszel: oocyte split WITHIN each gene-length decile ===")
sub["ldec"] = pd.qcut(sub["len"], 10, labels=False)


def mantel_haenszel(df, y):
    num = den = 0.0
    a_sum = e_sum = v_sum = 0.0
    for _, g in df.groupby("ldec"):
        hi = g["ooc"] >= g["ooc"].median()  # median WITHIN decile -> balanced length
        a = g[hi][y].sum(); b = hi.sum() - a
        c = g[~hi][y].sum(); d = (~hi).sum() - c
        n = a + b + c + d
        if n < 2:
            continue
        num += a * d / n; den += b * c / n
        m1, n1 = a + c, a + b
        e_sum += n1 * m1 / n
        v_sum += n1 * (n - n1) * m1 * (n - m1) / (n * n * (n - 1)) if n > 1 else 0
        a_sum += a
    or_mh = num / den if den > 0 else np.inf
    chi = (abs(a_sum - e_sum) - 0.5) ** 2 / v_sum
    return or_mh, stats.chi2.sf(chi, 1)


for y, lab in OUTCOMES + [(f"y_{k}", k) for k in neg]:
    o, p = mantel_haenszel(sub, y)
    print(f"  {lab:34s} MH OR={o:.2f}, p={p:.3g}")
    rows.append(dict(analysis="F_MH_length_deciles", outcome=lab, term="ooc_hi within decile", estimate=o, p=p, note=""))

pd.DataFrame(rows).to_csv(f"{FIX}/results/15_oocyte_length_proper.tsv", sep="\t", index=False)
print(f"\nSaved {FIX}/results/15_oocyte_length_proper.tsv and 15_tissue_specificity_all_gtex.tsv")
