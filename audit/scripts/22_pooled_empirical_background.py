#!/usr/bin/env python3
"""
Merge (Claude x Antigravity): pool the two independent empirical gnomAD v4.1.1 SNV background draws.

  draw A  audit/scripts/16_empirical_gnomad_background.py   seed 152, 500/cohort
          (SSC An 2018, MSSNG Yuen 2017, 1000G Ng 2022, Iceland Palsson 2025)
  draw B  scripts/15_empirical_controls_and_model_audit.py (Antigravity)  seed 42, 500/cohort
          (SSC An 2018, 1000G Ng 2022 non-IG, Iceland Palsson 2025)

Both use the identical window counter (PASS, AC 1-5, 1-bp REF -> 4/5-bp ALT, +/-500 bp; copied from
scripts/03c). This script
  1. applies ONE immunoglobulin mask (scripts/12 definition) to every 1000G SNV in both draws
     (draw A had not masked its 1000G SNVs; draw B used a 107.0 Mb chr14 bound instead of 106.9 Mb);
  2. finds SNVs drawn in both (same cohort, Chr, pos), checks that the two pipelines gave the same count
     (cross-validation), and keeps one copy;
  3. re-tests duplication hotspot fractions against the pooled ~1,000-SNV/cohort background
     (two-sided Fisher, Wilson 95% CIs) and gives a Mantel-Haenszel OR across cohorts.
Output: audit/results/22_pooled_background_tests.tsv, 22_pooled_background_snvs.tsv
"""
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"


def is_ig_locus(chrom, pos):  # identical to scripts/12_verify_all_numbers.py
    return ((chrom == "chr2" and 88.8e6 <= pos <= 90.3e6) or
            (chrom == "chr14" and 105.5e6 <= pos <= 106.9e6) or
            (chrom == "chr22" and 22.0e6 <= pos <= 23.0e6))


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)


a = pd.read_csv(f"{FIX}/results/gnomad_background_snv_scored.tsv", sep="\t")
a = a.dropna(subset=["n_ins34_non_self"])[["Chr", "pos", "cohort", "n_ins34_non_self"]].rename(columns={"n_ins34_non_self": "n"})
a["draw"] = "A_claude_seed152"
b = pd.read_csv(f"{BASE}/results/empirical_snv_gnomad_controls.tsv", sep="\t").rename(columns={"n_ins34": "n"})
b["cohort"] = b["cohort"].map({"SSC_An2018": "SSC_An2018", "1000G_nonIG": "1000G_Ng2022", "Palsson_Iceland": "Iceland_Palsson2025"})
b["draw"] = "B_antigravity_seed42"
both = pd.concat([a, b[["Chr", "pos", "cohort", "n", "draw"]]], ignore_index=True)

ig = np.array([c == "1000G_Ng2022" and is_ig_locus(ch, p) for ch, p, c in zip(both.Chr, both.pos, both.cohort)])
print(f"1000G SNVs removed by the IG mask: draw A {int((ig & (both.draw.str[0] == 'A')).sum())}, "
      f"draw B {int((ig & (both.draw.str[0] == 'B')).sum())}")
both = both[~ig]

dup_keys = both.groupby(["cohort", "Chr", "pos"]).filter(lambda g: g["draw"].nunique() == 2)
agree = dup_keys.groupby(["cohort", "Chr", "pos"])["n"].nunique().eq(1)
print(f"SNVs drawn in both draws: {len(agree)}; window counts identical in {int(agree.sum())}/{len(agree)}")
pooled = both.drop_duplicates(["cohort", "Chr", "pos"]).reset_index(drop=True)
pooled.to_csv(f"{FIX}/results/22_pooled_background_snvs.tsv", sep="\t", index=False)

pal = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")
ssc = pd.read_csv(f"{BASE}/results/ssc_gnomad_scored.tsv", sep="\t")
g1k = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
g1k = g1k[[not is_ig_locus(r.Chr, r.pos) for r in g1k.itertuples(index=False)]]
dups = {"Iceland_Palsson2025": ("Iceland (Palsson 2025)", pal), "SSC_An2018": ("SSC An 2018", ssc),
        "1000G_Ng2022": ("1000G Ng 2022 (non-IG)", g1k), "MSSNG_Yuen2017": ("MSSNG Yuen 2017 (SNV background only)", None)}

rows, tables = [], {10: {}, 5: {}}
for key, (label, dup) in dups.items():
    for thr in (10, 5):
        for draw in ("A_claude_seed152", "B_antigravity_seed42", "pooled"):
            bg = pooled if draw == "pooled" else both[both.draw == draw]
            bg = bg[bg.cohort == key]
            if not len(bg):
                continue
            kb, nb = int((bg.n >= thr).sum()), len(bg)
            lo_b, hi_b = wilson(kb, nb)
            rec = dict(cohort=label, threshold=f">={thr}/kb", background=draw, snv_k=kb, snv_n=nb,
                       snv_pct=100 * kb / nb, snv_ci_lo=100 * lo_b, snv_ci_hi=100 * hi_b)
            if dup is not None:
                kd, nd = int((dup.n_ins34_non_self >= thr).sum()), len(dup)
                o, p = stats.fisher_exact([[kd, nd - kd], [kb, nb - kb]])
                lo_d, hi_d = wilson(kd, nd)
                rec.update(dup_k=kd, dup_n=nd, dup_pct=100 * kd / nd, dup_ci_lo=100 * lo_d, dup_ci_hi=100 * hi_d,
                           fold=(kd / nd) / (kb / nb) if kb else np.inf, OR=o, p_fisher_2s=p)
                if draw == "pooled":
                    tables[thr][key] = np.array([[kd, nd - kd], [kb, nb - kb]])
            rows.append(rec)

for thr in (10, 5):
    for label, keys in [("Non-Icelandic (SSC + 1000G), MH", ["SSC_An2018", "1000G_Ng2022"]),
                        ("All three cohorts, MH", ["Iceland_Palsson2025", "SSC_An2018", "1000G_Ng2022"])]:
        st = StratifiedTable([tables[thr][k] + 0.0 for k in keys])
        rows.append(dict(cohort=label, threshold=f">={thr}/kb", background="pooled", OR=st.oddsratio_pooled,
                         OR_ci_lo=st.oddsratio_pooled_confint()[0], OR_ci_hi=st.oddsratio_pooled_confint()[1],
                         p_fisher_2s=st.test_null_odds().pvalue, note="Mantel-Haenszel; p = CMH test",
                         p_breslow_day_homogeneity=st.test_equal_odds().pvalue))

res = pd.DataFrame(rows)
res.to_csv(f"{FIX}/results/22_pooled_background_tests.tsv", sep="\t", index=False)
res.to_csv(f"{BASE}/tables/TableS6_empirical_background.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
show = res[res.background == "pooled"][["cohort", "threshold", "dup_k", "dup_n", "dup_pct", "snv_k", "snv_n", "snv_pct",
                                          "snv_ci_lo", "snv_ci_hi", "OR", "p_fisher_2s"]]
print(show.round(4).to_string(index=False))
print("\nPer-draw backgrounds (>=10/kb):")
print(res[(res.threshold == ">=10/kb") & (res.background != "pooled")][["cohort", "background", "snv_k", "snv_n", "snv_pct", "p_fisher_2s"]].round(5).to_string(index=False))
