#!/usr/bin/env python3
"""
Step 11: Generate publication-grade 4-panel summary figure for our independent audit,
replication, and mechanistic resolution of Anthropic Conjecture #152.
"""
import os
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
FIG_OUT = f"{BASE}/figures/fig1_conjecture152_summary.png"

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

fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2), dpi=200)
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

# ==================== PANEL C: Independent Non-Icelandic Replication ====================
ax = axes[1, 0]
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)]
conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}
ddb["dist_conv"] = [float(np.min(np.abs(conv_by_chr[r.Chr] - r.pos))) if r.Chr in conv_by_chr else 1e9 for r in ddb.itertuples(index=False)]
SNV_BASE = 13014 / 618192.0

cohorts = [
    ("SSC\n(dedup, n=413)", [30545852, 28965761]),
    ("MSSNG\n(n=565)", [28263302]),
    ("1000G\n(n=205)", [36054329]),
    ("Pooled\nNon-Iceland", None),
]
xc = np.arange(len(cohorts))
dup_enr, nd_enr, dup_p = [], [], []
for name, pm in cohorts:
    sub = ddb if pm is None else ddb[ddb["pmid"].isin(pm)]
    u = sub[sub["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt"])
    n = sub[sub["dup_cat"] == "non_dup"].drop_duplicates(subset=["Chr", "pos", "Alt"])
    ku = (u["dist_conv"] <= 10000).sum()
    kn = (n["dist_conv"] <= 10000).sum()
    dup_enr.append((ku / len(u)) / SNV_BASE)
    nd_enr.append((kn / len(n)) / SNV_BASE)
    dup_p.append(stats.binomtest(ku, len(u), SNV_BASE, alternative="two-sided").pvalue)

ax.bar(xc - 0.18, dup_enr, width=0.35, color="#DD8452", edgecolor="black", linewidth=0.7, label="3–4 bp Tandem Duplications")
ax.bar(xc + 0.18, nd_enr, width=0.35, color="#8C8C8C", edgecolor="black", linewidth=0.7, label="3–4 bp Non-Dup Insertions (Ctrl)")
ax.axhline(1.0, color="black", linestyle="--", linewidth=1.0)
for x, y, pv in zip(xc - 0.18, dup_enr, dup_p):
    lbl = f"{y:.2f}×\n(p={pv:.1e})" if pv < 0.01 else f"{y:.2f}×\n(p={pv:.2f})"
    ax.text(x, y + 0.12, lbl, ha="center", va="bottom", fontsize=7.8, fontweight="bold")
ax.set_xticks(xc)
ax.set_xticklabels([c[0] for c in cohorts], fontsize=9)
ax.set_ylabel("Enrichment at Convergent 3' Ends (±10 kb)")
ax.set_ylim(0, 4.3)
ax.set_title("C. Independent Non-Icelandic Hotspot Replication\n(3 WGS Cohorts; Zero Iceland / gnomAD Input)", fontweight="bold", pad=8)
ax.legend(frameon=False, loc="upper right", fontsize=8)

# ==================== PANEL D: Long-Gene x Oocyte-Transcription Interaction ====================
ax = axes[1, 1]
u_ddb = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt"])
conv_d = conv.copy().reset_index(drop=True)
conv_d["min_ooc"] = np.minimum(conv_d["g1_name"].map(ooc_mean), conv_d["g2_name"].map(ooc_mean))
conv_d["min_tes"] = np.minimum(conv_d["g1_name"].map(testis_log), conv_d["g2_name"].map(testis_log))
conv_d["mean_log_len"] = 0.5 * (np.log10(conv_d["g1_len"]) + np.log10(conv_d["g2_len"]))
by_pal = {c: g["pos"].values for c, g in pal_gn.groupby("Chr")}
by_ddb = {c: g["pos"].values for c, g in u_ddb.groupby("Chr")}
conv_d["hit"] = [
    ((np.sum(np.abs(by_pal.get(r.Chr, np.array([])) - r.mid) <= 10000) +
      np.sum(np.abs(by_ddb.get(r.Chr, np.array([])) - r.mid) <= 10000)) > 0)
    for r in conv_d.itertuples(index=False)
]
sub_d = conv_d.dropna(subset=["min_ooc", "min_tes", "mean_log_len"]).copy()
sub_d["len_q"] = pd.qcut(sub_d["mean_log_len"], 3, labels=["Short\nGenes", "Medium\nGenes", "Long\nGenes"])
sub_d["ooc_hi"] = sub_d["min_ooc"] >= sub_d["min_ooc"].median()

xd = np.arange(3)
hi_r, lo_r, hi_err, lo_err, ors = [], [], [], [], []
for lab in ["Short\nGenes", "Medium\nGenes", "Long\nGenes"]:
    g = sub_d[sub_d["len_q"] == lab]
    gh, gl = g[g["ooc_hi"]], g[~g["ooc_hi"]]
    ph, loh, hih = wilson_ci(gh["hit"].sum(), len(gh))
    pl, lol, hil = wilson_ci(gl["hit"].sum(), len(gl))
    hi_r.append(100 * ph); hi_err.append([100*(ph-loh), 100*(hih-ph)])
    lo_r.append(100 * pl); lo_err.append([100*(pl-lol), 100*(hil-pl)])
    or_v, pv = stats.fisher_exact([[gh["hit"].sum(), len(gh)-gh["hit"].sum()], [gl["hit"].sum(), len(gl)-gl["hit"].sum()]])
    ors.append((or_v, pv))

hi_err = np.array(hi_err).T
lo_err = np.array(lo_err).T
ax.bar(xd - 0.18, lo_r, width=0.35, yerr=lo_err, capsize=3, color="#A6BDD7", edgecolor="black", linewidth=0.7, label="Low Human Oocyte Expression")
ax.bar(xd + 0.18, hi_r, width=0.35, yerr=hi_err, capsize=3, color="#C44E52", edgecolor="black", linewidth=0.7, label="High Human Oocyte Expression")
for x, y, e_hi, (or_v, pv) in zip(xd + 0.18, hi_r, hi_err[1], ors):
    if pv < 0.001:
        ax.text(x, y + e_hi + 0.6, f"OR={or_v:.1f}×\np={pv:.1e}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#8B1A1A")
ax.set_xticks(xd)
ax.set_xticklabels(["Short\nConvergent Pairs", "Medium\nConvergent Pairs", "Long\nConvergent Pairs"], fontsize=9)
ax.set_ylabel("Convergent Pairs with De Novo 3–4 bp Dup (%)")
ax.set_ylim(0, 16.5)
ax.set_title("D. Long-Gene × Oocyte-Transcription Interaction\n(Resolving Gene-Length Confounding; GSE107746)", fontweight="bold", pad=8)
ax.legend(frameon=False, loc="upper left", fontsize=8.5)

plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(FIG_OUT, dpi=300)
plt.savefig(FIG_OUT.replace(".png", ".pdf"))
print(f"Saved figure to {FIG_OUT} and PDF")
