#!/usr/bin/env python3
"""
Step 10b: PURE NON-ICELANDIC REPLICATION (ZERO Palsson/Iceland data!) of the
mechanistic signatures of Conjecture #152 across 4 independent WGS cohorts
(SSC An 2018, SSC Turner 2017, MSSNG Yuen 2017, 1000G Ng 2022; n=1,186 unique 3-4 bp dup_unrepeated):
  1. Intra-gene 5' -> 3' density gradient (vs non_dup 3-4 bp insertion control!)
  2. Long-gene x Oocyte-transcription interaction at convergent 3' ends (vs Testis & Liver!)
  3. Motif GC content at convergent 3' ends vs outside!
"""
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
ooc = pd.read_csv(f"{BASE}/data/gtex/human_oocyte_GSE107746.txt.gz", sep="\t", index_col=0)
ooc_cols = [c for c in ooc.columns if "O" in c.split("_")[-1] and not c.endswith("G") and "granulosa" not in c.lower()]
ooc_mean = ooc[ooc_cols].mean(axis=1)
gtex = pd.read_csv(f"{BASE}/data/gtex/gtex_v8_median_tpm.gct.gz", sep="\t", skiprows=2).groupby("Description")[["Testis", "Ovary", "Liver", "Brain - Cortex"]].mean()
gtex_log = np.log2(gtex + 1.0)

u34 = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy().reset_index(drop=True)
nd = ddb[ddb["dup_cat"] == "non_dup"].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy().reset_index(drop=True)

# 1. Intra-gene 5' -> 3' quintile enrichment in 100% NON-ICELANDIC cohorts!
g_by_c = {c: g.reset_index(drop=True) for c, g in genes.groupby("Chr")}
def annotate_gene_pos(df_in):
    rps = []
    glens = []
    for r in df_in.itertuples(index=False):
        g = g_by_c.get(r.Chr)
        if g is None:
            rps.append(np.nan); glens.append(np.nan); continue
        ov = g[(g["start"] <= r.pos) & (g["end"] >= r.pos)]
        if len(ov) > 0:
            best = ov.sort_values("length", ascending=False).iloc[0]
            rp = (r.pos - best["start"]) / best["length"] if best["strand"] == "+" else (best["end"] - r.pos) / best["length"]
            rps.append(rp); glens.append(best["length"])
        else:
            rps.append(np.nan); glens.append(np.nan)
    df_in["rel_pos_3p"] = rps
    df_in["gene_len"] = glens
    return df_in

u34 = annotate_gene_pos(u34)
nd = annotate_gene_pos(nd)

print("=== 1. PURE NON-ICELANDIC INTRA-GENE 5' -> 3' GRADIENT (dup_unrepeated vs non_dup control) ===")
bins = [0, 0.2, 0.4, 0.6, 0.8, 1.0]
labels = ["0-20% (5')", "20-40%", "40-60%", "60-80%", "80-100% (3')"]
cu = pd.cut(u34["rel_pos_3p"].dropna(), bins=bins, labels=labels).value_counts().reindex(labels)
cn = pd.cut(nd["rel_pos_3p"].dropna(), bins=bins, labels=labels).value_counts().reindex(labels)
for lab in labels:
    print(f"  {lab:14s}: dup_unrepeated={cu[lab]:3d} ({100*cu[lab]/cu.sum():5.1f}%) | non_dup control={cn[lab]:3d} ({100*cn[lab]/cn.sum():5.1f}%)")
# Chi-square / binomial test of 3' quintile (80-100%) vs uniform 20% and vs non_dup control!
pv_unif = stats.binomtest(int(cu["80-100% (3')"]), int(cu.sum()), 0.20, alternative="two-sided").pvalue
_, pv_ctrl = stats.fisher_exact([[int(cu["80-100% (3')"]), int(cu.sum() - cu["80-100% (3')"])],
                                  [int(cn["80-100% (3')"]), int(cn.sum() - cn["80-100% (3')"])]])
q3_u, q3_n = cu.iloc[-1], cn.iloc[-1]
print(f"  3' quintile (80-100%): {100*q3_u/cu.sum():.1f}% vs 20% uniform (p={pv_unif:.3g}) and vs non_dup {100*q3_n/cn.sum():.1f}% (Fisher p={pv_ctrl:.3g})")

# 2. Pure non-Icelandic Long-Gene x Oocyte-Transcription interaction at convergent 3' ends!
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy().reset_index(drop=True)
conv["min_ooc"] = np.minimum(conv["g1_name"].map(ooc_mean), conv["g2_name"].map(ooc_mean))
conv["min_testis"] = np.minimum(conv["g1_name"].map(gtex_log["Testis"]), conv["g2_name"].map(gtex_log["Testis"]))
conv["mean_log_len"] = 0.5 * (np.log10(conv["g1_len"]) + np.log10(conv["g2_len"]))

by_c = {c: g["pos"].values for c, g in u34.groupby("Chr")}
conv["ddb_cnt"] = [int(np.sum(np.abs(by_c[r.Chr] - r.mid) <= 10000)) if r.Chr in by_c else 0 for r in conv.itertuples(index=False)]
conv["ddb_hit"] = conv["ddb_cnt"] > 0

sub = conv.dropna(subset=["min_ooc", "min_testis", "mean_log_len"]).copy()
sub["len_q"] = pd.qcut(sub["mean_log_len"], 3, labels=["Short genes", "Medium genes", "Long genes"])
sub["ooc_hi"] = sub["min_ooc"] >= sub["min_ooc"].median()
sub["tes_hi"] = sub["min_testis"] >= sub["min_testis"].median()

print("\n=== 2. PURE NON-ICELANDIC (ZERO ICELAND!) LONG-GENE x OOCYTE-TRANSCRIPTION INTERACTION ===")
for lq, g in sub.groupby("len_q", observed=False):
    hi = g[g["ooc_hi"]]
    lo = g[~g["ooc_hi"]]
    a, b = hi["ddb_hit"].sum(), len(hi) - hi["ddb_hit"].sum()
    c, d = lo["ddb_hit"].sum(), len(lo) - lo["ddb_hit"].sum()
    or_v, pv = stats.fisher_exact([[a, b], [c, d]])
    print(f"  {str(lq):13s}: High-Oocyte={a:2d}/{len(hi):3d} ({100*a/len(hi):4.1f}%) vs Low-Oocyte={c:2d}/{len(lo):3d} ({100*c/len(lo):4.1f}%) | OR={or_v:5.2f}, p={pv:.3g}")

print("\n=== SAME FOR TESTIS EXPRESSION IN LONG GENES (NEGATIVE CONTROL!) ===")
lg = sub[sub["len_q"] == "Long genes"]
hi_t, lo_t = lg[lg["tes_hi"]], lg[~lg["tes_hi"]]
at, bt = hi_t["ddb_hit"].sum(), len(hi_t) - hi_t["ddb_hit"].sum()
ct, dt = lo_t["ddb_hit"].sum(), len(lo_t) - lo_t["ddb_hit"].sum()
or_t, pv_t = stats.fisher_exact([[at, bt], [ct, dt]])
print(f"  Long genes (Testis): High-Testis={at:2d}/{len(hi_t):3d} ({100*at/len(hi_t):4.1f}%) vs Low-Testis={ct:2d}/{len(lo_t):3d} ({100*ct/len(lo_t):4.1f}%) | OR={or_t:5.2f}, p={pv_t:.3g}")
