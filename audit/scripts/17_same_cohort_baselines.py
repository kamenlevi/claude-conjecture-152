#!/usr/bin/env python3
"""
Fix 2 (audit): SAME-COHORT baselines and strictly two-sided tests for the non-Icelandic
convergent 3'-end and intra-gene 3'-quintile replication.

Original issues:
  * scripts/07 and scripts/13 used the ICELANDIC de novo SNV fraction near convergent 3' ends
    (13014/618192 = 2.105%) as the expected rate for NON-Icelandic duplications, and 07 used
    alternative="greater".
  * scripts/10b tested the 3'-quintile share against 20% with alternative="greater", although the
    manuscript states all tests are two-sided.

Here every cohort's duplications are compared with that SAME cohort's de novo SNVs (denovo-db v1.8,
genome, autosomal), and with same-cohort 3-4 bp deletions as an indel control, using two-sided
Fisher exact tests (dup vs SNV, near vs far). The convergent-pair definition and distance code are
unchanged from scripts/07 (GENCODE v44 convergent pairs, gap -5 kb..+20 kb, distance to pair midpoint).
"""
import gzip
import numpy as np
import pandas as pd
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
DDB = f"{BASE}/data/denovodb_v18/v.1.8_files"
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
PMIDS = {"30545852": "SSC_An2018", "28965761": "SSC_Turner2017", "28263302": "MSSNG_Yuen2017", "36054329": "1000G_Ng2022"}
EXCLUDE_PMIDS = {"28959963", "22914163"}
WIN = 10000

ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
ddb["pmid"] = ddb["pmid"].astype(str)
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)]
conv_by_chr = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}


def min_dist(chroms, poss):
    out = np.full(len(poss), 1e12)
    for i, (c, p) in enumerate(zip(chroms, poss)):
        a = conv_by_chr.get(c)
        if a is None:
            continue
        j = np.searchsorted(a, p)
        best = 1e12
        if j < len(a):
            best = min(best, abs(a[j] - p))
        if j > 0:
            best = min(best, abs(a[j - 1] - p))
        out[i] = best
    return out


# ---- same-cohort de novo SNVs and 3-4 bp deletions from denovo-db ----
rows = []
for fn in ["denovo-db_1.8_ssc.annotated.final.tab.gz", "denovo-db_1.8_not_ssc.annotated.final.tab.gz"]:
    with gzip.open(f"{DDB}/{fn}", "rt") as f:
        f.readline()
        for line in f:
            p = line.split("\t", 15)
            chrom, pos, ref, alt, pmid, st = p[0], p[1], p[2], p[3], p[6], p[13]
            if st != "genome" or pmid in EXCLUDE_PMIDS or pmid not in PMIDS or chrom not in AUTOSOMES:
                continue
            if len(ref) == 1 and len(alt) == 1:
                cls = "snv"
            elif len(alt) == 1 and len(ref) in (4, 5):
                cls = "del34"
            else:
                continue
            rows.append((chrom, int(pos), ref, alt, pmid, cls))
bg = pd.DataFrame(rows, columns=["Chr", "pos", "Ref", "Alt", "pmid", "cls"])
bg["dist_conv"] = min_dist(bg["Chr"].values, bg["pos"].values)
ddb["dist_conv"] = min_dist(ddb["Chr"].values, ddb["pos"].values)

ICE_SNV_FRAC = 13014 / 618192.0  # the original (Icelandic) baseline, for comparison only

groups = [
    ("SSC dedup (An 2018 + Turner 2017)", ["30545852", "28965761"]),
    ("SSC An 2018 only", ["30545852"]),
    ("MSSNG Yuen 2017", ["28263302"]),
    ("1000G Ng 2022", ["36054329"]),
    ("Pooled non-Icelandic", list(PMIDS)),
]
out = []
print("=== Convergent 3'-end (+/-10 kb) enrichment vs SAME-COHORT de novo SNVs (two-sided Fisher) ===")
for label, pm in groups:
    snv = bg[(bg.pmid.isin(pm)) & (bg.cls == "snv")].drop_duplicates(["Chr", "pos", "Alt"])
    dl = bg[(bg.pmid.isin(pm)) & (bg.cls == "del34")].drop_duplicates(["Chr", "pos", "Alt"])
    for cat in ["dup_unrepeated", "non_dup"]:
        d = ddb[(ddb.pmid.isin(pm)) & (ddb.dup_cat == cat)].drop_duplicates(["Chr", "pos", "Alt"])
        k, n = int((d.dist_conv <= WIN).sum()), len(d)
        ks, ns = int((snv.dist_conv <= WIN).sum()), len(snv)
        kd, nd = int((dl.dist_conv <= WIN).sum()), len(dl)
        or_s, p_s = stats.fisher_exact([[k, n - k], [ks, ns - ks]])
        or_d, p_d = stats.fisher_exact([[k, n - k], [kd, nd - kd]]) if nd else (np.nan, np.nan)
        p_ice = stats.binomtest(k, n, ICE_SNV_FRAC, alternative="two-sided").pvalue
        rec = dict(group=label, cat=cat, n=n, k_conv=k, frac=k / n if n else np.nan,
                   snv_n=ns, snv_k=ks, snv_frac=ks / ns, enr_vs_snv=(k / n) / (ks / ns) if n else np.nan,
                   OR_vs_snv=or_s, p_vs_snv_2s=p_s, del34_n=nd, del34_k=kd, del34_frac=kd / nd if nd else np.nan,
                   OR_vs_del34=or_d, p_vs_del34_2s=p_d, p_vs_icelandic_snv_rate_2s=p_ice)
        out.append(rec)
        print(f"  {label:34s} {cat:15s} dup {k:3d}/{n:4d} ({100*k/max(n,1):4.1f}%) | same-cohort SNV {ks}/{ns} ({100*ks/ns:.2f}%) "
              f"-> {rec['enr_vs_snv']:.2f}x, OR={or_s:.2f}, p={p_s:.3g} | vs del34 {kd}/{nd} ({100*kd/max(nd,1):.2f}%) p={p_d:.3g}")
res = pd.DataFrame(out)
res.to_csv(f"{FIX}/results/17_convergent_same_cohort_baselines.tsv", sep="\t", index=False)

# ---- intra-gene 3'-quintile spike, two-sided (fixes 10b alternative="greater") ----
g_by_c = {c: g.reset_index(drop=True) for c, g in genes.groupby("Chr")}


def rel_pos(df_in):
    rp = []
    for r in df_in.itertuples(index=False):
        g = g_by_c.get(r.Chr)
        if g is None:
            rp.append(np.nan); continue
        ov = g[(g["start"] <= r.pos) & (g["end"] >= r.pos)]
        if len(ov) == 0:
            rp.append(np.nan); continue
        b = ov.sort_values("length", ascending=False).iloc[0]
        rp.append((r.pos - b["start"]) / b["length"] if b["strand"] == "+" else (b["end"] - r.pos) / b["length"])
    return np.array(rp)


u34 = ddb[ddb.dup_cat == "dup_unrepeated"].drop_duplicates(["Chr", "pos", "Alt"]).copy()
nd = ddb[ddb.dup_cat == "non_dup"].drop_duplicates(["Chr", "pos", "Alt"]).copy()
snv_all = bg[bg.cls == "snv"].drop_duplicates(["Chr", "pos", "Alt"])
snv_s = snv_all.sample(n=min(40000, len(snv_all)), random_state=152).copy()  # subsample for speed
rp_u, rp_n, rp_s = rel_pos(u34), rel_pos(nd), rel_pos(snv_s)


def q3(rp):
    rp = rp[~np.isnan(rp)]
    return int((rp >= 0.8).sum()), len(rp)


(ku, nu), (kn, nn), (ks, ns) = q3(rp_u), q3(rp_n), q3(rp_s)
print("\n=== Non-Icelandic intra-gene 3' quintile (80-100%), two-sided ===")
print(f"  dup_unrepeated {ku}/{nu} ({100*ku/nu:.1f}%) | vs 20% uniform binomial p={stats.binomtest(ku, nu, 0.2).pvalue:.3g}")
print(f"  vs non_dup {kn}/{nn} ({100*kn/nn:.1f}%) Fisher p={stats.fisher_exact([[ku, nu-ku], [kn, nn-kn]])[1]:.3g}")
print(f"  vs same-cohort SNVs (n={len(snv_s)} subsample) {ks}/{ns} ({100*ks/ns:.1f}%) Fisher p={stats.fisher_exact([[ku, nu-ku], [ks, ns-ks]])[1]:.3g}")
pd.DataFrame([dict(dup_k=ku, dup_n=nu, nondup_k=kn, nondup_n=nn, snv_k=ks, snv_n=ns,
                   p_vs_uniform_2s=stats.binomtest(ku, nu, 0.2).pvalue,
                   p_vs_nondup_2s=stats.fisher_exact([[ku, nu-ku], [kn, nn-kn]])[1],
                   p_vs_snv_2s=stats.fisher_exact([[ku, nu-ku], [ks, ns-ks]])[1])]).to_csv(
    f"{FIX}/results/17_three_prime_quintile_two_sided.tsv", sep="\t", index=False)
