#!/usr/bin/env python3
"""
Fix 1b (audit): test duplication hotspot fractions against the EMPIRICAL same-cohort background
produced by 16_empirical_gnomad_background.py (replaces binomtest vs an assumed 0.5% in scripts/12).

For each cohort with gnomAD-scored duplications (Iceland, SSC An 2018, 1000G non-immunoglobulin):
  dup fraction in >=10/kb (and >=5/kb) windows  vs  same-cohort de novo SNV fraction,
  two-sided Fisher exact test, Wilson 95% CIs. MSSNG duplications were never gnomAD-scored, so only
  its SNV background is reported.
Output: audit/results/16b_hotspot_vs_empirical_background.tsv
"""
import numpy as np
import pandas as pd
from scipy import stats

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


bg = pd.read_csv(f"{FIX}/results/gnomad_background_snv_scored.tsv", sep="\t")
n_missing = int(bg["n_ins34_non_self"].isna().sum())
bg = bg.dropna(subset=["n_ins34_non_self"])

pal = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")
ssc = pd.read_csv(f"{BASE}/results/ssc_gnomad_scored.tsv", sep="\t")
g1k = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
g1k = g1k[[not is_ig_locus(r.Chr, r.pos) for r in g1k.itertuples(index=False)]]

pairs = [("Iceland (Palsson 2025)", pal, "Iceland_Palsson2025"),
         ("SSC An 2018", ssc, "SSC_An2018"),
         ("1000G Ng 2022 (non-IG)", g1k, "1000G_Ng2022"),
         ("MSSNG Yuen 2017 (SNV background only)", None, "MSSNG_Yuen2017")]

rows = []
print(f"Background windows with failed fetch (excluded, not zero-filled): {n_missing}")
for label, dup, bgc in pairs:
    b = bg[bg["cohort"] == bgc]
    for thr in (10, 5):
        kb, nb = int((b.n_ins34_non_self >= thr).sum()), len(b)
        lo_b, hi_b = wilson(kb, nb)
        rec = dict(cohort=label, threshold=f">={thr}/kb", snv_k=kb, snv_n=nb, snv_frac=kb / nb, snv_ci_lo=lo_b, snv_ci_hi=hi_b,
                   snv_mean_rare_snv_per_kb=b.n_snv.mean())
        if dup is not None:
            kd, nd = int((dup.n_ins34_non_self >= thr).sum()), len(dup)
            o, p = stats.fisher_exact([[kd, nd - kd], [kb, nb - kb]])
            lo_d, hi_d = wilson(kd, nd)
            rec.update(dup_k=kd, dup_n=nd, dup_frac=kd / nd, dup_ci_lo=lo_d, dup_ci_hi=hi_d,
                       fold=(kd / nd) / (kb / nb) if kb else np.inf, OR=o, p_fisher_2s=p,
                       p_binom_vs_snv_rate_2s=stats.binomtest(kd, nd, max(kb, 0.5) / nb).pvalue)
        rows.append(rec)
        if dup is not None:
            print(f"  {label:38s} {rec['threshold']:7s} dup {kd}/{nd} ({100*kd/nd:.1f}%) vs SNV {kb}/{nb} "
                  f"({100*kb/nb:.2f}%, 95% CI {100*lo_b:.2f}-{100*hi_b:.2f}%) | OR={o:.2f}, two-sided Fisher p={p:.3g}")
        else:
            print(f"  {label:38s} {rec['threshold']:7s} SNV {kb}/{nb} ({100*kb/nb:.2f}%, 95% CI {100*lo_b:.2f}-{100*hi_b:.2f}%)")
out = pd.DataFrame(rows)
out.to_csv(f"{FIX}/results/16b_hotspot_vs_empirical_background.tsv", sep="\t", index=False)
print(f"Saved {FIX}/results/16b_hotspot_vs_empirical_background.tsv")
