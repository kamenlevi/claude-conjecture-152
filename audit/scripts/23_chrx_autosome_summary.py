#!/usr/bin/env python3
"""
Merge (Claude x Antigravity): reproducible, overdispersion-aware summary of Antigravity's chrX vs autosome
(Miyata-type) test, from its window table results/miyata_chrx_windows.tsv (scripts/16_miyata_chrx_test.py;
gnomAD v4.1.1 genomes, PASS, AC 1-5).

Why a re-summary: scripts/16 reports pooled-count Fisher tests and Woolf SEs, which treat every rare variant
as independent although variants cluster by locus (overdispersion), and the per-locus Mann-Whitney numbers
quoted in the Antigravity summary are not produced by any saved script. Here every interval is a LOCUS-level
bootstrap (pairs/genes resampled with replacement, 10,000 draws, seed 152).

Expectation (Miyata 1987): a non-PAR X spends 2/3 of generations in females, an autosome 1/2, so for a class
with maternal fraction f the X:A rate ratio is (2/3)(1+f)/(1/2)... normalised to SNVs (f_SNV ~0.2) in the same
windows:  X:A[(class)/(SNV)] = (1+f)/(1+0.2)  -> 1.08 if f = 0.3, 1.42 if f = 0.7, 1.58 if f = 0.9.
Rare gnomAD 3-4-bp insertions are a MIX of hotspot duplications and other insertions (e.g. STR changes), so the
expected shift for all rare insertions is smaller than for hotspot duplications alone.
Output: audit/results/23_chrx_autosome_summary.tsv
"""
import numpy as np
import pandas as pd
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
rng = np.random.default_rng(152)
B = 10_000

d = pd.read_csv(f"{BASE}/results/miyata_chrx_windows.tsv", sep="\t")
d["locus"] = d["wid"].str.rsplit("_", n=1).str[0]        # e.g. A_chrX_12
d["part"] = d["wid"].str.rsplit("_", n=1).str[1]         # conv3p / 3p / mid
d["part"] = d["part"].replace({"conv3p": "3p"})
d["set"] = d["locus"].str.split("_").str[1]              # chrX / Auto
d["design"] = d["locus"].str[0].map({"A": "convergent pairs", "B": "long genes >=100 kb"})

rows = []
for design, g in d.groupby("design"):
    for stratum in ("all", "noneur", "xx", "sing"):
        cols = [f"{stratum}_{c}" for c in ("snv", "ins34", "del34")]
        w = g.pivot_table(index=["set", "locus"], columns="part", values=cols, aggfunc="sum")
        w.columns = [f"{a.split('_', 1)[1]}_{b}" for a, b in w.columns]
        X, A = w.loc["chrX"].to_numpy(dtype=float), w.loc["Auto"].to_numpy(dtype=float)
        ci = {c: i for i, c in enumerate(w.columns)}

        def stats_of(x, a):
            s = lambda m, k: m[:, ci[k]].sum()
            out = {}
            for cls in ("ins34", "del34"):
                rx3, ra3 = s(x, f"{cls}_3p") / s(x, "snv_3p"), s(a, f"{cls}_3p") / s(a, "snv_3p")
                rxm, ram = s(x, f"{cls}_mid") / s(x, "snv_mid"), s(a, f"{cls}_mid") / s(a, "snv_mid")
                out[f"{cls}_XA_3p"] = rx3 / ra3
                out[f"{cls}_3p_over_mid_X"] = rx3 / rxm
                out[f"{cls}_3p_over_mid_A"] = ra3 / ram
            # insertion vs deletion on X relative to autosomes, 3' windows (cancels the SNV normaliser)
            out["ins_over_del_XA_3p"] = (s(x, "ins34_3p") / s(x, "del34_3p")) / (s(a, "ins34_3p") / s(a, "del34_3p"))
            return out

        est = stats_of(X, A)
        boots = {k: [] for k in est}
        for _ in range(B):
            bx = X[rng.integers(0, len(X), len(X))]
            ba = A[rng.integers(0, len(A), len(A))]
            for k, v in stats_of(bx, ba).items():
                boots[k].append(v)
        # per-locus Mann-Whitney on ins34/SNV in 3' windows (as in the Antigravity summary)
        px = X[:, ci["ins34_3p"]] / np.maximum(1, X[:, ci["snv_3p"]])
        pa = A[:, ci["ins34_3p"]] / np.maximum(1, A[:, ci["snv_3p"]])
        p_mwu = stats.mannwhitneyu(px, pa, alternative="two-sided").pvalue
        for k, v in est.items():
            lo, hi = np.percentile(boots[k], [2.5, 97.5])
            rows.append(dict(design=design, stratum=stratum, n_chrX_loci=len(X), n_auto_loci=len(A), statistic=k,
                             estimate=v, ci95_lo=lo, ci95_hi=hi,
                             p_mwu_per_locus_ins34_3p=p_mwu if k == "ins34_XA_3p" else np.nan))

res = pd.DataFrame(rows)
res.to_csv(f"{FIX}/results/23_chrx_autosome_summary.tsv", sep="\t", index=False)
res.to_csv(f"{BASE}/tables/TableS7_chrX_autosome.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print("Expected X:A (class/SNV) if the class is 30% / 70% / 90% maternal: 1.08 / 1.42 / 1.58\n")
show = res[res.stratum.isin(["all", "noneur"])]
print(show[["design", "stratum", "n_chrX_loci", "n_auto_loci", "statistic", "estimate", "ci95_lo", "ci95_hi",
            "p_mwu_per_locus_ins34_3p"]].round(3).to_string(index=False))
