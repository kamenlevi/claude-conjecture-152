#!/usr/bin/env python3
"""
Step 12: End-to-end machine verification of EVERY statistic reported in the manuscript,
plus export of clean Supplementary Tables S1, S2, S3 into tables/.
"""
import os, json
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PAL_RAW = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
os.makedirs(f"{BASE}/tables", exist_ok=True)

pal_gn = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")
g1k_gn = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
ssc_gn = pd.read_csv(f"{BASE}/results/ssc_gnomad_scored.tsv", sep="\t")
g1k_ph = pd.read_csv(f"{BASE}/results/1000g_direct_phased_gnomad_hotspots.tsv", sep="\t")
g1k_conv_ph = pd.read_csv(f"{BASE}/results/1000g_direct_phased_conv.tsv", sep="\t")
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
pinfo = pd.read_csv(f"{PAL_RAW}/cohort/proband.info.tsv", sep="\t", comment="#")

conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy()
conv_by_c = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}

def dist_conv(df):
    return [float(np.min(np.abs(conv_by_c[r.Chr] - r.pos))) if r.Chr in conv_by_c else 1e9 for r in df.itertuples(index=False)]

def nearest_genes(df):
    out = []
    for r in df.itertuples(index=False):
        ov = genes[(genes["Chr"] == r.Chr) & (genes["start"] - 10000 <= r.pos) & (genes["end"] + 10000 >= r.pos)]
        out.append(",".join(ov["gene_name"].tolist()[:3]) if len(ov) else "intergenic")
    return out

def is_ig_locus(chrom, pos):
    return ((chrom == "chr2" and 88.8e6 <= pos <= 90.3e6) or
            (chrom == "chr14" and 105.5e6 <= pos <= 106.9e6) or
            (chrom == "chr22" and 22.0e6 <= pos <= 23.0e6))

print("=== 1. SSC An 2018 & 1000G gnomAD v4.1.1 HOTSPOT REPLICATION ===")
# Note: 0.23% of autosomal genome is in Anthropic's 2,785 hotspots (6.65 Mb / 2.87 Gb)
# Also check exact empirical background rate from our cached flanking windows in gnomad_v41_tabix_scores.json!
cache = json.load(open(f"{BASE}/results/gnomad_v41_tabix_scores.json"))
flanks = [v["flank_ins34"] for v in cache.values() if "flank_ins34" in v and v["flank_ins34"] is not None]
print(f"Empirical +50kb flanking windows cached: n={len(flanks)}, >=10: {sum(x>=10 for x in flanks)}, >=5: {sum(x>=5 for x in flanks)}")

for name, df in [("Iceland (Palsson 2025)", pal_gn), ("SSC (An 2018)", ssc_gn), ("1000G (Ng 2022, all)", g1k_gn)]:
    ig_mask = [is_ig_locus(r.Chr, r.pos) for r in df.itertuples(index=False)]
    df_noig = df[~np.array(ig_mask)]
    n10 = (df_noig["n_ins34_non_self"] >= 10).sum()
    n10_nov = ((df_noig["n_ins34_non_self"] >= 10) & (~df_noig["in_gnomad"])).sum()
    n5 = (df_noig["n_ins34_non_self"] >= 5).sum()
    n5_nov = ((df_noig["n_ins34_non_self"] >= 5) & (~df_noig["in_gnomad"])).sum()
    n_ig10 = (df[np.array(ig_mask)]["n_ins34_non_self"] >= 10).sum()
    # Binomial p against conservative 0.5% background (Anthropic hotspots cover 0.23% of genome)
    pv10 = stats.binomtest(n10, len(df_noig), 0.005, alternative="two-sided").pvalue
    print(f"  {name:24s} (non-IG n={len(df_noig):3d}, IG_ge10={n_ig10}): >=10: {n10:2d} ({100*n10/len(df_noig):4.1f}%, novel={n10_nov:2d}, p_vs_0.5%={pv10:.2e}) | >=5: {n5:3d} ({100*n5/len(df_noig):4.1f}%, novel={n5_nov:2d})")

# Check SSC gnomAD SNV flatness inside >=10 vs <=4
s_h = ssc_gn[ssc_gn["n_ins34_non_self"] >= 10]
s_b = ssc_gn[ssc_gn["n_ins34_non_self"] <= 4]
print(f"  SSC gnomAD 1kb ratios (>=10 vs <=4): ins34={s_h['n_ins34_non_self'].mean():.2f}/{s_b['n_ins34_non_self'].mean():.2f}, ins5={s_h['n_ins5'].mean():.2f}/{s_b['n_ins5'].mean():.2f} ({s_h['n_ins5'].mean()/s_b['n_ins5'].mean():.1f}x), del34={s_h['n_del34'].mean():.2f}/{s_b['n_del34'].mean():.2f} ({s_h['n_del34'].mean()/s_b['n_del34'].mean():.2f}x), SNV={s_h['n_snv'].mean():.1f}/{s_b['n_snv'].mean():.1f} ({s_h['n_snv'].mean()/s_b['n_snv'].mean():.2f}x)")

# Export Table S1: All 64 1000G trios raw 30x CRAM validation + phasing (+ conv_3prime NA19202 etc.)
g1k_ph["is_ig_lcl"] = [is_ig_locus(r.Chr, r.pos) for r in g1k_ph.itertuples(index=False)]
g1k_ph["nearby_genes"] = nearest_genes(g1k_ph)
g1k_ph["dist_conv_bp"] = dist_conv(g1k_ph)
cols_s1 = ["Chr", "pos", "Ref", "Alt", "dlen", "sample", "father", "mother", "pop", "spop", "group",
           "n_ins34_non_self", "in_gnomad", "is_ig_lcl", "dist_conv_bp", "nearby_genes",
           "child_alt", "child_ref", "child_vaf", "father_alt", "father_ref", "mother_alt", "mother_ref",
           "dnm_valid", "n_inf_snps", "alt_mat", "alt_pat", "ref_mat", "ref_pat", "phased_origin"]
g1k_ph.sort_values(["group", "n_ins34_non_self"], ascending=[False, False])[cols_s1].to_csv(
    f"{BASE}/tables/TableS1_1000G_CRAM_validation_phasing.tsv", sep="\t", index=False
)

# Export Table S2: Cross-continent collisions (<=5 kb)
u_ddb = ddb[ddb["dup_cat"] == "dup_unrepeated"].drop_duplicates(subset=["Chr", "pos", "Alt", "pmid"])
pmid_name = {30545852: "SSC_An2018", 28965761: "SSC_Turner2017", 28263302: "MSSNG_Yuen2017", 36054329: "1000G_Ng2022", 29700473: "Werling2018"}
coll = []
for r in pal_gn.itertuples(index=False):
    sub = u_ddb[(u_ddb["Chr"] == r.Chr) & (np.abs(u_ddb["pos"] - r.pos) <= 5000)]
    for s in sub.itertuples(index=False):
        ov = genes[(genes["Chr"] == r.Chr) & (genes["start"] - 10000 <= r.pos) & (genes["end"] + 10000 >= r.pos)]
        gn = ",".join(ov["gene_name"].tolist()[:3]) if len(ov) else "intergenic"
        coll.append({
            "Chr": r.Chr, "iceland_pos": r.pos, "iceland_ref": r.Ref, "iceland_alt": r.Alt,
            "iceland_parent_origin": r.mut_orig, "iceland_maternal_age": r.mat_age,
            "gnomad_1kb_ins34_non_self": r.n_ins34_non_self, "iceland_in_gnomad": r.in_gnomad,
            "non_iceland_cohort": pmid_name.get(s.pmid, str(s.pmid)), "non_iceland_sample": s.sample,
            "non_iceland_pos": s.pos, "non_iceland_ref": s.Ref, "non_iceland_alt": s.Alt,
            "distance_bp": abs(s.pos - r.pos), "nearby_genes": gn
        })
pd.DataFrame(coll).sort_values(["gnomad_1kb_ins34_non_self", "distance_bp"], ascending=[False, True]).to_csv(
    f"{BASE}/tables/TableS2_cross_continent_collisions.tsv", sep="\t", index=False
)

# Export Table S3: All 69 Palsson g>=10 hotspot duplications
pal_h = pal_gn[pal_gn["n_ins34_non_self"] >= 10].copy()
pal_h["nearby_genes"] = nearest_genes(pal_h)
pal_h["dist_conv_bp"] = dist_conv(pal_h)
pal_h.sort_values("n_ins34_non_self", ascending=False)[[
    "Chr", "pos", "Ref", "Alt", "dlen", "motif", "pid", "mut_orig", "mat_age", "pat_age",
    "pid_phased_frac", "n_ins34_non_self", "in_gnomad", "n_ins5", "n_del34", "n_snv", "dist_conv_bp", "nearby_genes"
]].to_csv(f"{BASE}/tables/TableS3_Palsson_gnomAD_hotspots_ge10.tsv", sep="\t", index=False)

print("\nExported Supplementary Tables S1, S2, S3 to tables/!")
print("\n=== 2. 1000G DIRECT 30x CRAM VALIDATION SUMMARY (EXCLUDING 3 IG_LCL) ===")
noig = g1k_ph[~g1k_ph["is_ig_lcl"]]
print(pd.crosstab(noig["group"], noig["dnm_valid"]))
print("\n=== 1000G DIRECT MENDELIAN PHASING (TRUE_DNM, NON-IG) ===")
ok = noig[noig["dnm_valid"] == "TRUE_DNM"]
print(pd.crosstab(ok["group"], ok["phased_origin"]))
