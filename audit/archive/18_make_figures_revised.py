#!/usr/bin/env python3
"""
Step 18 (audit fix): REVISED Figure 1. Panels A/B unchanged from scripts/11.
Panel C now uses SAME-COHORT de novo SNV baselines (fixes_claude/results/17_*.tsv, two-sided Fisher).
Panel D replaces the stratified "interaction" bars with length-adjusted effect estimates by cohort
(fixes_claude/results/15_oocyte_length_proper.tsv).
Original docstring: Generate publication-grade 4-panel summary figure for our independent audit,
replication, and mechanistic resolution of Anthropic Conjecture #152.
"""
import os
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "."
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
FIX = f"{BASE}/fixes_claude"
FIG_OUT = f"{FIX}/figures/fig1_conjecture152_summary_revised.png"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
})

# Load all scored datasets
pal_gn = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")
g1k_ph = pd.read_csv(f"{BASE}/results/1000g_direct_phased_gnomad_hotspots.tsv", sep="\t")
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
pinfo = pd.read_csv(f"{PALSSON}/cohort/proband.info.tsv", sep="\t", comment="#")
ooc = pd.read_csv(f"{BASE}/data/gtex/human_oocyte_GSE107746.txt.gz", sep="\t", index_col=0)
ooc_cols = [c for c in ooc.columns if "O" in c.split("_")[-1] and not c.endswith("G") and "granulosa" not in c.lower()]
ooc_mean = ooc[ooc_cols].mean(axis=1)
gtex = pd.read_csv(f"{BASE}/data/gtex/gtex_v8_median_tpm.gct.gz", sep="\t", skiprows=2).groupby("Description")[["Testis"]].mean()
testis_log = np.log2(gtex["Testis"] + 1.0)

def wilson_ci(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / denom
    return p, max(0.0, center - half), min(1.0, center + half)

# Annotate Palsson intra-gene quintiles
g_by_c = {c: g.reset_index(drop=True) for c, g in genes.groupby("Chr")}
rps = []
for r in pal_gn.itertuples(index=False):
    g = g_by_c.get(r.Chr)
    if g is None:
        rps.append(np.nan); continue
    ov = g[(g["start"] <= r.pos) & (g["end"] >= r.pos)]
    if len(ov) > 0:
        best = ov.sort_values("length", ascending=False).iloc[0]
        rp = (r.pos - best["start"]) / best["length"] if best["strand"] == "+" else (best["end"] - r.pos) / best["length"]
        rps.append(rp)
    else:
        rps.append(np.nan)
pal_gn["rel_pos_3p"] = rps

fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), dpi=200)
fig.suptitle("Independent Audit, Multi-Cohort Hotspot Replication & Mechanistic Analysis of Conjecture #152\n(3–4 bp Tandem Duplication Hotspots in the Human Germline)", fontsize=12.5, fontweight="bold", y=0.98)

# ==================== PANEL A: Intra-gene 5'->3' Maternal Gradient ====================
ax = axes[0, 0]
ig = pal_gn.dropna(subset=["rel_pos_3p"]).copy()
labels_q = ["0–20%\n(5' end)", "20–40%", "40–60%", "60–80%", "80–100%\n(3' end)"]
ig["q"] = pd.cut(ig["rel_pos_3p"], bins=[0, 0.2, 0.4, 0.6, 0.8, 1.0], labels=labels_q)
xs = np.arange(len(labels_q))
ps, los, his, ns = [], [], [], []
for lab in labels_q:
    sub = ig[ig["q"] == lab]
    m = (sub["mut_orig"] == "mother").sum()
    p = (sub["mut_orig"] == "father").sum()
    frac, lo, hi = wilson_ci(m, m + p)
    ps.append(100 * frac); los.append(100 * (frac - lo)); his.append(100 * (hi - frac)); ns.append(f"{m}/{m+p}")

colors_a = ["#4C72B0", "#4C72B0", "#4C72B0", "#8172B3", "#C44E52"]
bars = ax.bar(xs, ps, yerr=[los, his], capsize=4, color=colors_a, edgecolor="black", linewidth=0.7, alpha=0.9)
ax.axhline(21.0, color="gray", linestyle="--", linewidth=1.1, label="Genome-wide SNV maternal % (21.0%)")
for x, y, hi_e, txt in zip(xs, ps, his, ns):
    ax.text(x, y + hi_e + 2.5, txt, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax.set_xticks(xs)
ax.set_xticklabels(labels_q, fontsize=9)
ax.set_ylabel("Maternal Share of Traced 3–4 bp Dups (%)")
ax.set_ylim(0, 92)
ax.set_title("A. Sharp 5'→3' Maternal Surge Within Genes\n(Same Gene Length Across Quintiles)", fontweight="bold", pad=8)
ax.legend(frameon=False, loc="upper left", fontsize=8.5)

# ==================== PANEL B: gnomAD Hotspot Bins + Maternal Age Effect ====================
ax = axes[0, 1]
bins_g = [
    ("Background\n(0–4)", pal_gn["n_ins34_non_self"] <= 4),
    ("Moderate\n(5–9)", (pal_gn["n_ins34_non_self"] >= 5) & (pal_gn["n_ins34_non_self"] <= 9)),
    ("Hotspot\n(≥10)", pal_gn["n_ins34_non_self"] >= 10),
    ("Hotspot ≥10\n(Novel only)", (pal_gn["n_ins34_non_self"] >= 10) & (~pal_gn["in_gnomad"])),
]
xb = np.arange(len(bins_g))
b_ps, b_los, b_his, b_ns, b_ages, b_ages_se = [], [], [], [], [], []
for _, mask in bins_g:
    sub = pal_gn[mask]
    m = (sub["mut_orig"] == "mother").sum()
    p = (sub["mut_orig"] == "father").sum()
    frac, lo, hi = wilson_ci(m, m + p)
    b_ps.append(100 * frac); b_los.append(100 * (frac - lo)); b_his.append(100 * (hi - frac))
    b_ns.append(f"{m}/{m+p}")
    ages = sub[sub["mut_orig"] == "mother"]["mat_age"].dropna()
    b_ages.append(ages.mean() if len(ages) else np.nan)
    b_ages_se.append(ages.std(ddof=1) / np.sqrt(len(ages)) if len(ages) > 1 else 0.0)

ax.bar(xb - 0.16, b_ps, width=0.32, yerr=[b_los, b_his], capsize=3, color="#C44E52", edgecolor="black", linewidth=0.7, label="Maternal Share (%)")
for x, y, hi_e, txt in zip(xb - 0.16, b_ps, b_his, b_ns):
    ax.text(x, y + hi_e + 2.0, txt, ha="center", va="bottom", fontsize=8, fontweight="bold", color="#8B1A1A")
ax.set_ylabel("Maternal Share (%)", color="#C44E52")
ax.set_ylim(0, 112)
ax.set_xticks(xb)
ax.set_xticklabels([b[0] for b in bins_g], fontsize=8.8)

ax2 = ax.twinx()
ax2.spines["top"].set_visible(False)
ax2.errorbar(xb + 0.18, b_ages, yerr=b_ages_se, fmt="o-", color="#1F4E79", linewidth=2, markersize=7, capsize=4, label="Mean Maternal Age (yrs)")
ax2.axhline(pinfo[pinfo["ptype"] == "M"]["paab"].mean(), color="#1F4E79", linestyle=":", linewidth=1.1, alpha=0.8)
ax2.set_ylabel("Mean Maternal Age at Birth (yrs)", color="#1F4E79")
ax2.set_ylim(23, 35)
ax.set_title("B. Icelandic gnomAD v4.1.1 Hotspots: Maternal Share\n& Nominal Maternal Age Shift (Palsson, n=818)", fontweight="bold", pad=8)
# combined legend
l1, lab1 = ax.get_legend_handles_labels()
l2, lab2 = ax2.get_legend_handles_labels()
ax.legend(l1 + l2, lab1 + lab2, frameon=False, loc="upper left", fontsize=8)

# ==================== PANEL C (REVISED): same-cohort SNV baselines ====================
ax = axes[1, 0]
b17 = pd.read_csv(f"{FIX}/results/17_convergent_same_cohort_baselines.tsv", sep="\t")
cohorts = [("SSC\n(dedup)", "SSC dedup (An 2018 + Turner 2017)"), ("MSSNG", "MSSNG Yuen 2017"),
           ("1000G", "1000G Ng 2022"), ("Pooled\nnon-Iceland", "Pooled non-Icelandic")]
xc = np.arange(len(cohorts))
dup_enr, nd_enr, del_enr, dup_p, dup_n = [], [], [], [], []
for _, g in cohorts:
    d = b17[(b17.group == g) & (b17.cat == "dup_unrepeated")].iloc[0]
    n = b17[(b17.group == g) & (b17.cat == "non_dup")].iloc[0]
    dup_enr.append(d.enr_vs_snv); nd_enr.append(n.enr_vs_snv); del_enr.append(d.del34_frac / d.snv_frac)
    dup_p.append(d.p_vs_snv_2s); dup_n.append(int(d.n))
ax.bar(xc - 0.26, dup_enr, width=0.25, color="#DD8452", edgecolor="black", linewidth=0.7, label="3–4 bp tandem duplications")
ax.bar(xc, del_enr, width=0.25, color="#4C72B0", edgecolor="black", linewidth=0.7, label="3–4 bp deletions (same cohort)")
ax.bar(xc + 0.26, nd_enr, width=0.25, color="#8C8C8C", edgecolor="black", linewidth=0.7, label="3–4 bp non-dup insertions")
ax.axhline(1.0, color="black", linestyle="--", linewidth=1.0)
for x, y, pv, n in zip(xc - 0.26, dup_enr, dup_p, dup_n):
    ax.text(x, y + 0.08, f"{y:.2f}×\np={pv:.1e}\nn={n}", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
ax.set_xticks(xc)
ax.set_xticklabels([c[0] for c in cohorts], fontsize=9)
ax.set_ylabel("Enrichment at convergent 3' ends (±10 kb)\nrelative to same-cohort de novo SNVs")
ax.set_ylim(0, 5.4)
ax.set_title("C. Non-Icelandic convergent 3'-end enrichment\n(same-cohort SNV baseline; two-sided Fisher)", fontweight="bold", pad=8)
ax.legend(frameon=False, loc="upper left", fontsize=7.5)

# ==================== PANEL D (REVISED): oocyte effect, length-adjusted, by cohort ====================
ax = axes[1, 1]
r15 = pd.read_csv(f"{FIX}/results/15_oocyte_length_proper.tsv", sep="\t")
def get(an, oc, term=None):
    s = r15[(r15.analysis == an) & (r15.outcome == oc)]
    if term is not None:
        s = s[s.term == term]
    return s.iloc[0]
OUT = [("Iceland only (discovery)", "#C44E52"), ("Non-Icelandic only (replication)", "#4C72B0"), ("Pooled (original analysis)", "#555555")]
rows_d = []
for oc, col in OUT:
    rows_d.append((f"{oc.split(' (')[0]}: oocyte, adj. length (per SD)", get("B_additive", oc, "ooc_z"), col))
    rows_d.append((f"{oc.split(' (')[0]}: length-matched MH (deciles)", get("F_MH_length_deciles", oc), col))
rows_d.append(("Neg. ctrl, Iceland 3–4 bp deletions: MH", get("F_MH_length_deciles", "ICE_del34"), "#999999"))
rows_d.append(("Neg. ctrl, Iceland 1-bp deletions: MH", get("F_MH_length_deciles", "ICE_del1"), "#999999"))
yy = np.arange(len(rows_d))[::-1]
for y, (lab, r, col) in zip(yy, rows_d):
    est, p = float(r.estimate), float(r.p)
    z = stats.norm.isf(max(p, 1e-300) / 2)
    se = abs(np.log(est)) / z if z > 0 and est != 1 else 0.0
    lo, hi = np.exp(np.log(est) - 1.96 * se), np.exp(np.log(est) + 1.96 * se)
    ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, capsize=3, markersize=6)
    ax.text(1.01, y, f"OR={est:.2f}\np={p:.2g}", va="center", ha="left", fontsize=7.2, transform=ax.get_yaxis_transform())
ax.axvline(1.0, color="black", linestyle="--", linewidth=1.0)
ax.set_xscale("log")
ax.set_xlim(0.5, 8)
ax.minorticks_off()
ax.set_xticks([0.5, 1, 2, 4, 8])
ax.set_xticklabels(["0.5", "1", "2", "4", "8"])
ax.set_ylim(-0.6, len(rows_d) - 0.4)
ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in rows_d], fontsize=7.6)
pi_ice = get("B_interaction_LRT", "Iceland only (discovery)").p
pi_ddb = get("B_interaction_LRT", "Non-Icelandic only (replication)").p
ax.set_xlabel("Odds ratio (95% Wald CI) for ≥1 de novo 3–4 bp dup within ±10 kb")
ax.set_title("D. Oocyte expression and convergent-pair hits, length-controlled\n"
             f"(continuous oocyte×length interaction: Iceland p={pi_ice:.2f}, non-Iceland p={pi_ddb:.2f})", fontweight="bold", pad=8, fontsize=9.5)

plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(FIG_OUT, dpi=300)
plt.savefig(FIG_OUT.replace(".png", ".pdf"))
print(f"Saved figure to {FIG_OUT} and PDF")
