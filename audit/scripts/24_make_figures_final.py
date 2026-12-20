#!/usr/bin/env python3
"""
Final figures for the unified manuscript (Claude x Antigravity merge).

Figure 1 (main): the four claims the paper rests on
  A  Iceland (discovery): maternal share by gnomAD v4.1.1 rare 3-4-bp insertion density (no self-counting)
  B  hotspot (>=10/kb) fraction of de novo duplications vs the pooled empirical same-cohort SNV background
     (two independent draws, ~1,000 SNVs/cohort; script 22)
  C  convergent 3'-end enrichment relative to same-cohort de novo SNVs (script 17)
  D  parent of origin outside Iceland (long-read assemblies + one short-read call; script 19c, which also
     folds in HG01887 from script 21 when that run has finished)
Figure S1 (supplementary): intra-gene 5'->3' maternal share in Iceland; oocyte-expression models (script 15).
"""
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
OUT = f"{BASE}/figures"

plt.rcParams.update({"font.family": "sans-serif", "font.size": 9.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.9})
RED, BLUE, GREY, ORANGE = "#C44E52", "#4C72B0", "#8C8C8C", "#DD8452"


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def bar_ci(ax, x, k, n, color, width, label=None, txt=True, fs=7.5):
    p, lo, hi = wilson(k, n)
    ax.bar(x, 100 * p, width=width, color=color, edgecolor="black", linewidth=0.6, label=label,
           yerr=[[100 * (p - lo)], [100 * (hi - p)]], capsize=3, error_kw=dict(linewidth=0.8))
    if txt:
        ax.text(x, 100 * hi + 1.5, f"{k}/{n}", ha="center", va="bottom", fontsize=fs)
    return p


pal = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")

# ======================================================================= Figure 1
fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.0), dpi=200)

# A. Iceland maternal share by gnomAD density
ax = axes[0, 0]
strata = [("Background\n0–4/kb", pal.n_ins34_non_self <= 4), ("Moderate\n5–9/kb", pal.n_ins34_non_self.between(5, 9)),
          ("Hotspot\n≥10/kb", pal.n_ins34_non_self >= 10),
          ("Hotspot ≥10/kb,\nnot in gnomAD", (pal.n_ins34_non_self >= 10) & (~pal.in_gnomad))]
for i, (lab, m) in enumerate(strata):
    s = pal[m]
    km, kp = int((s.mut_orig == "mother").sum()), int((s.mut_orig == "father").sum())
    bar_ci(ax, i, km, km + kp, [GREY, "#B07AA1", RED, RED][i], 0.62)
ax.axhline(21.0, color="black", ls="--", lw=0.9, label="Maternal share of SNVs genome-wide (21%)")
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.set_xticks(range(4)); ax.set_xticklabels([s[0] for s in strata], fontsize=8.5)
ax.set_ylim(0, 112); ax.set_ylabel("Maternal share of phased de novo\n3–4-bp duplications (%)")
ax.set_title("A  Iceland (discovery cohort): maternal share rises\nwith local gnomAD rare-insertion density", loc="left", fontweight="bold", fontsize=9.5)

# B. hotspot fraction vs pooled empirical background
ax = axes[0, 1]
r22 = pd.read_csv(f"{FIX}/results/22_pooled_background_tests.tsv", sep="\t")
r22 = r22[(r22.background == "pooled") & (r22.threshold == ">=10/kb") & r22.dup_n.notna()]
order = [("Iceland (Palsson 2025)", "Iceland\n(discovery)"), ("SSC An 2018", "SSC"), ("1000G Ng 2022 (non-IG)", "1000 Genomes\n(non-IG)")]
for i, (c, lab) in enumerate(order):
    r = r22[r22.cohort == c].iloc[0]
    bar_ci(ax, i - 0.19, int(r.dup_k), int(r.dup_n), ORANGE, 0.36, "De novo 3–4-bp duplications" if i == 0 else None)
    bar_ci(ax, i + 0.19, int(r.snv_k), int(r.snv_n), GREY, 0.36, "De novo SNVs, same cohort (empirical)" if i == 0 else None)
    ax.text(i, 14.6, f"OR {r.OR:.0f}\np={r.p_fisher_2s:.0e}".replace("e-0", "e-"), ha="center", fontsize=7.5, fontweight="bold")
ax.set_xticks(range(3)); ax.set_xticklabels([o[1] for o in order], fontsize=8.5)
ax.set_ylim(0, 21); ax.set_ylabel("In gnomAD hotspot windows, ≥10 rare\n3–4-bp insertions per kb (%)")
ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2)
ax.set_title("B  Hotspot enrichment replicates against\nmeasured same-cohort backgrounds", loc="left", fontweight="bold", fontsize=9.5)

# C. convergent 3' end enrichment
ax = axes[1, 0]
b17 = pd.read_csv(f"{FIX}/results/17_convergent_same_cohort_baselines.tsv", sep="\t")
cohorts = [("SSC", "SSC dedup (An 2018 + Turner 2017)"), ("MSSNG", "MSSNG Yuen 2017"),
           ("1000 Genomes", "1000G Ng 2022"), ("Pooled\nnon-Icelandic", "Pooled non-Icelandic")]
for i, (lab, g) in enumerate(cohorts):
    d = b17[(b17.group == g) & (b17.cat == "dup_unrepeated")].iloc[0]
    nd = b17[(b17.group == g) & (b17.cat == "non_dup")].iloc[0]
    ax.bar(i - 0.26, d.enr_vs_snv, 0.25, color=ORANGE, edgecolor="black", lw=0.6, label="3–4-bp duplications" if i == 0 else None)
    ax.bar(i, d.del34_frac / d.snv_frac, 0.25, color=BLUE, edgecolor="black", lw=0.6, label="3–4-bp deletions" if i == 0 else None)
    ax.bar(i + 0.26, nd.enr_vs_snv, 0.25, color=GREY, edgecolor="black", lw=0.6, label="Non-duplication 3–4-bp insertions" if i == 0 else None)
    ax.text(i - 0.26, d.enr_vs_snv + 0.08, f"{d.enr_vs_snv:.1f}×\np={d.p_vs_snv_2s:.0e}".replace("e-0", "e-"), ha="center", va="bottom", fontsize=7)
ax.axhline(1, color="black", ls="--", lw=0.9)
ax.set_xticks(range(4)); ax.set_xticklabels([c[0] for c in cohorts], fontsize=8.5)
ax.set_ylim(0, 5.2); ax.set_ylabel("Fraction within ±10 kb of a convergent\n3′ end, relative to same-cohort SNVs")
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.set_title("C  Convergent 3′-end enrichment replicates\nin three non-Icelandic cohorts", loc="left", fontweight="bold", fontsize=9.5)

# D. parent of origin outside Iceland (1000 Genomes assemblies + Noyes 2026 long-read callset; 19c)
ax = axes[1, 1]
t = pd.read_csv(f"{FIX}/results/19c_TableS5_longread_parent_of_origin.tsv", sep="\t")
t = t[t.parent_of_origin.isin(["mother", "father"])]
cnt = lambda cls, par: int(((t.density_class == cls) & (t.parent_of_origin == par)).sum())
hm, hf, bm, bf = cnt("hotspot_ge10", "mother"), cnt("hotspot_ge10", "father"), cnt("background_0to4", "mother"), cnt("background_0to4", "father")
ice = {"bg": (int(((pal.n_ins34_non_self <= 4) & (pal.mut_orig == "mother")).sum()), int(((pal.n_ins34_non_self <= 4) & pal.mut_orig.isin(["mother", "father"])).sum())),
       "hot": (int(((pal.n_ins34_non_self >= 10) & (pal.mut_orig == "mother")).sum()), int(((pal.n_ins34_non_self >= 10) & pal.mut_orig.isin(["mother", "father"])).sum()))}
bar_ci(ax, 0, bm, bm + bf, GREY, 0.36)
bar_ci(ax, 0.42, hm, hm + hf, RED, 0.36)
bar_ci(ax, 1.4, *ice["bg"], GREY, 0.36)
bar_ci(ax, 1.82, *ice["hot"], RED, 0.36)
o, p = stats.fisher_exact([[hm, hf], [bm, bf]])
ax.text(0.21, 104, f"OR {o:.1f}, p={p:.3f}", ha="center", fontsize=7.8, fontweight="bold")
ax.set_xticks([0, 0.42, 1.4, 1.82]); ax.set_xticklabels(["Background\n0–4/kb", "Hotspot\n≥10/kb", "Background\n0–4/kb", "Hotspot\n≥10/kb"], fontsize=8.2)
ax.text(0.21, -27, "1000 Genomes + Noyes 2026 SSC\n(independent; long-read phasing)", ha="center", fontsize=7.6, transform=ax.transData)
ax.text(1.61, -27, "Iceland (discovery; short-read\npedigree phasing)", ha="center", fontsize=7.6, transform=ax.transData)
ax.set_ylim(0, 112); ax.set_ylabel("Maternal share of phased de novo\n3–4-bp duplications (%)")
ax.set_title("D  Maternal bias at hotspots: independent test\noutside Iceland (small n)", loc="left", fontweight="bold", fontsize=9.5)

plt.tight_layout(h_pad=3.2)
plt.savefig(f"{OUT}/fig1_main.png", dpi=300)
plt.savefig(f"{OUT}/fig1_main.pdf")
print(f"Figure 1: hotspot outside Iceland {hm}M/{hf}F vs background {bm}M/{bf}F, Fisher OR={o:.2f} p={p:.4f}")

# ======================================================================= Figure S1
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
g_by_c = {c: g.reset_index(drop=True) for c, g in genes.groupby("Chr")}
rps = []
for r in pal.itertuples(index=False):
    g = g_by_c.get(r.Chr)
    ov = g[(g.start <= r.pos) & (g.end >= r.pos)] if g is not None else []
    if len(ov):
        b = ov.sort_values("length", ascending=False).iloc[0]
        rps.append((r.pos - b.start) / b.length if b.strand == "+" else (b.end - r.pos) / b.length)
    else:
        rps.append(np.nan)
pal["rel"] = rps
fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8), dpi=200)
ax = axes[0]
labs = ["0–20%\n(5′)", "20–40%", "40–60%", "60–80%", "80–100%\n(3′)"]
q = pd.cut(pal.rel, [0, .2, .4, .6, .8, 1.0], labels=labs)
for i, lab in enumerate(labs):
    s = pal[q == lab]
    km, kp = int((s.mut_orig == "mother").sum()), int((s.mut_orig == "father").sum())
    bar_ci(ax, i, km, km + kp, RED if i == 4 else BLUE, 0.62)
ax.axhline(21.0, color="black", ls="--", lw=0.9)
ax.set_xticks(range(5)); ax.set_xticklabels(labs, fontsize=8.5); ax.set_ylim(0, 92)
ax.set_ylabel("Maternal share (%)")
ax.set_title("A  Iceland: maternal share by relative position in gene", loc="left", fontweight="bold", fontsize=9.5)

ax = axes[1]
r15 = pd.read_csv(f"{FIX}/results/15_oocyte_length_proper.tsv", sep="\t")
get = lambda an, oc, term=None: (r15[(r15.analysis == an) & (r15.outcome == oc) & ((r15.term == term) if term else True)]).iloc[0]
OUTC = [("Iceland only (discovery)", RED), ("Non-Icelandic only (replication)", BLUE), ("Pooled (original analysis)", "#555555")]
rows = []
for oc, col in OUTC:
    rows.append((f"{oc.split(' (')[0]}: oocyte per SD, length-adjusted", get("B_additive", oc, "ooc_z"), col))
    rows.append((f"{oc.split(' (')[0]}: length-matched MH", get("F_MH_length_deciles", oc), col))
rows.append(("Control: Iceland 3–4-bp deletions, MH", get("F_MH_length_deciles", "ICE_del34"), GREY))
rows.append(("Control: Iceland 1-bp deletions, MH", get("F_MH_length_deciles", "ICE_del1"), GREY))
yy = np.arange(len(rows))[::-1]
for y, (lab, r, col) in zip(yy, rows):
    est, p = float(r.estimate), float(r.p)
    z = stats.norm.isf(max(p, 1e-300) / 2)
    se = abs(np.log(est)) / z if z > 0 and est != 1 else 0.0
    ax.errorbar(est, y, xerr=[[est - np.exp(np.log(est) - 1.96 * se)], [np.exp(np.log(est) + 1.96 * se) - est]],
                fmt="o", color=col, capsize=3, ms=5)
    ax.text(1.01, y, f"{est:.2f} (p={p:.2g})", va="center", fontsize=7.2, transform=ax.get_yaxis_transform())
ax.axvline(1, color="black", ls="--", lw=0.9); ax.set_xscale("log"); ax.minorticks_off()
ax.set_xticks([0.5, 1, 2, 4, 8]); ax.set_xticklabels(["0.5", "1", "2", "4", "8"]); ax.set_xlim(0.5, 8)
ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rows], fontsize=7.6)
ax.set_xlabel("Odds ratio (95% CI) for ≥1 de novo 3–4-bp duplication within ±10 kb of a convergent pair")
ax.set_title("B  Oocyte expression of convergent gene pairs (length-controlled)", loc="left", fontweight="bold", fontsize=9.5)
plt.tight_layout()
plt.savefig(f"{OUT}/figS1_supplementary.png", dpi=300)
plt.savefig(f"{OUT}/figS1_supplementary.pdf")
print("Figure S1 saved")
