#!/usr/bin/env python3
"""
Step 13: Address every peer-review audit item rigorously:
  1A. Summarize ALL 29 autosomal Sasani 2019 (Utah CEPH 3-gen) dup_unrepeated 3-4 bp sites
      scored against gnomAD v4.1.1 (cached in results/sasani_dup_gnomad_scored.tsv).
  1B. Re-verify ALL 3-4 bp insertions in Porubsky 2025 (CEPH 1463 4-gen long-read, MOESM12.xlsx),
      lift dup_unrepeated calls from T2T-CHM13v2.0 (hs1) to GRCh38 via UCSC hs1ToHg38.over.chain.gz,
      verify GRCh38 reference bases, and score against gnomAD v4.1.1 + convergent 3' ends.
      Export combined TableS4_Sasani_Porubsky_pedigrees.tsv.
  2. Compute exact baseline same-proband oNCO overlap for Palsson maternal SNVs (10 kb window)
     and compare quantitatively against maternal 3-4 bp duplications.
  3. Quantify exact sample/variant overlap between SSC An 2018 (30545852) and SSC Turner 2017 (28965761),
     and report clean deduplicated cohort counts across 3 independent non-Icelandic WGS cohorts
     (SSC combined, MSSNG, 1000 Genomes).
  4. Recompute every Table 1 & Results p-value (strictly two-sided Fisher exact and two-sided
     Mann-Whitney U) with explicit comparator groups.
"""
import os, gzip, pysam, requests
import pandas as pd
import numpy as np
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PAL_RAW = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
TBI_DIR = f"{BASE}/results/tbi_cache"
CHAIN_PATH = f"{BASE}/data/ucsc/hs1ToHg38.over.chain.gz"

pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)]
conv_by_c = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}

def dist_to_conv(chrom, pos):
    arr = conv_by_c.get(chrom)
    return float(np.min(np.abs(arr - pos))) if arr is not None else 1e9

def score_gnomad_list(df_in, chr_col, pos_col, ref_col, alt_col):
    os.chdir(TBI_DIR)
    res = {}
    for chrom, sub in df_in.groupby(chr_col):
        url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
        tbi = f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
        tbx = pysam.TabixFile(url, index=tbi)
        for r in sub.itertuples(index=False):
            pos = int(getattr(r, pos_col))
            ref = str(getattr(r, ref_col))
            alt = str(getattr(r, alt_col))
            n_ns = 0; in_g = False
            for line in tbx.fetch(chrom, max(0, pos - 500), pos + 500):
                p = line.split("\t", 8)
                vp, vr, va, flt, info = int(p[1]), p[3], p[4], p[6], p[7]
                ac = 0
                idx = info.find("AC=")
                if idx == 0 or (idx > 0 and info[idx-1] == ";"):
                    end = info.find(";", idx)
                    try: ac = int(info[idx+3:end] if end != -1 else info[idx+3:])
                    except ValueError: ac = 0
                is_self = (vp == pos and vr == ref and va == alt)
                if is_self and ac > 0: in_g = True
                if flt == "PASS" and 1 <= ac <= 5 and len(vr) == 1 and len(va) in (4, 5) and not is_self:
                    n_ns += 1
            res[(chrom, pos, alt)] = (n_ns, in_g)
        tbx.close()
    return res

def liftover_chain_points(chain_gz, points):
    """Exact UCSC chain liftover for a list of (chrom, pos_1based) -> (t_chrom, t_pos_1based, strand)."""
    by_chr = {}
    for i, (c, p) in enumerate(points):
        by_chr.setdefault(c, []).append((i, p - 1))  # 0-based
    best = {}  # idx -> (score, t_chrom, t_pos_1based, strand)
    with gzip.open(chain_gz, "rt") as fh:
        active = False
        for line in fh:
            if line.startswith("chain "):
                parts = line.split()
                score = int(parts[1])
                t_name = parts[2]
                t_start = int(parts[5])
                t_end = int(parts[6])
                q_name = parts[7]
                q_size = int(parts[8])
                q_strand = parts[9]
                q_start = int(parts[10])
                q_end = int(parts[11])
                if t_name in by_chr:
                    cands = [x for x in by_chr[t_name] if t_start <= x[1] < t_end]
                    if cands:
                        active = True
                        cur_t, cur_q = t_start, q_start
                        continue
                active = False
            elif active:
                s = line.strip()
                if not s:
                    active = False
                    continue
                nums = [int(x) for x in s.split()]
                blk = nums[0]
                dt = nums[1] if len(nums) > 1 else 0
                dq = nums[2] if len(nums) > 2 else 0
                for idx, tpos0 in cands:
                    if cur_t <= tpos0 < cur_t + blk:
                        offset = tpos0 - cur_t
                        qpos0 = cur_q + offset
                        if q_strand == "+":
                            qpos1 = qpos0 + 1
                        else:
                            qpos1 = q_size - qpos0
                        if idx not in best or score > best[idx][0]:
                            best[idx] = (score, q_name, qpos1, q_strand)
                cur_t += blk + dt
                cur_q += blk + dq
    return best

# ==================== 1A. SASANI 2019 (UTAH CEPH) ====================
sas_u = pd.read_csv(f"{BASE}/results/sasani_dup_gnomad_scored.tsv", sep="\t")
print(f"=== 1A. SASANI 2019 (Utah CEPH 3-gen) autosomal dup_unrepeated n={len(sas_u)} ===")
print(f"  Hotspot >=10: {(sas_u['n_ins34_non_self']>=10).sum()}/{len(sas_u)} ({100*(sas_u['n_ins34_non_self']>=10).mean():.1f}%)")
print(f"  Moderate 5-9: {((sas_u['n_ins34_non_self']>=5)&(sas_u['n_ins34_non_self']<=9)).sum()}/{len(sas_u)}")
print(f"  Background 0-4: {(sas_u['n_ins34_non_self']<=4).sum()}/{len(sas_u)}")
sas_u["tier"] = np.where(sas_u["n_ins34_non_self"]>=10, ">=10", np.where(sas_u["n_ins34_non_self"]>=5, "5-9", "0-4"))
print("  Sasani phase x tier:\n", pd.crosstab(sas_u["tier"], sas_u["phase"]))

# ==================== 1B. PORUBSKY 2025 (4-GEN LONG-READ) ====================
if not os.path.exists(CHAIN_PATH):
    print("\nDownloading hs1ToHg38.over.chain.gz (2.88 MB)...")
    r = requests.get("https://hgdownload.soe.ucsc.edu/goldenPath/hs1/liftOver/hs1ToHg38.over.chain.gz", timeout=30)
    r.raise_for_status()
    with open(CHAIN_PATH, "wb") as f:
        f.write(r.content)

por = pd.read_excel(f"{BASE}/data/porubsky_2025/MOESM12.xlsx", sheet_name="indels (non-TR)", skiprows=1)
por34 = por[por["indel size"].isin([3, 4])].copy().reset_index(drop=True)
# Classify all 3-4 bp insertions directly on hs1 sequence
por_cats = []
for r in por34.itertuples(index=False):
    chrom, pos = r.chromosome, int(r._2)
    ref, alt = str(r.ref).upper(), str(r.alt).upper()
    ins = alt[len(ref):]
    seq = requests.get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom={chrom};start={pos-1-20};end={pos-1+len(ref)+20}", timeout=15).json().get("dna","").upper()
    anchor = seq[20:20+len(ref)]
    left = seq[:20+len(ref)]
    right = seq[20+len(ref):]
    k = len(ins)
    is_dup = left.endswith(ins) or right.startswith(ins)
    # check if already repeated (>=2 copies adjacent)
    if is_dup:
        if left.endswith(ins + ins) or right.startswith(ins + ins) or (left.endswith(ins) and right.startswith(ins)):
            cat = "dup_repeated"
        else:
            cat = "dup_unrepeated"
    else:
        cat = "non_dup"
    por_cats.append((anchor == ref, cat))
por34["hs1_ref_ok"] = [x[0] for x in por_cats]
por34["dup_cat"] = [x[1] for x in por_cats]
print(f"\n=== 1B. PORUBSKY 2025 (CEPH 1463 4-gen long-read) 3-4bp ins n={len(por34)} ===")
print(por34["dup_cat"].value_counts().to_dict(), "| hs1_ref_ok:", por34["hs1_ref_ok"].sum(), "/", len(por34))

por_u = por34[por34["dup_cat"] == "dup_unrepeated"].copy().reset_index(drop=True)
pts = [(r.chromosome, int(r._2)) for r in por_u.itertuples(index=False)]
lifted = liftover_chain_points(CHAIN_PATH, pts)
por_u["Chr38"] = [lifted[i][1] if i in lifted else None for i in range(len(por_u))]
por_u["pos38"] = [lifted[i][2] if i in lifted else None for i in range(len(por_u))]
por_u["strand38"] = [lifted[i][3] if i in lifted else None for i in range(len(por_u))]
# Verify GRCh38 ref base
ref38_ok = []
for r in por_u.itertuples(index=False):
    if pd.isna(r.Chr38):
        ref38_ok.append(False)
        continue
    b = requests.get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={r.Chr38};start={int(r.pos38)-1};end={int(r.pos38)}", timeout=15).json().get("dna","").upper()
    ref38_ok.append(b == str(r.ref).upper())
por_u["hg38_ref_ok"] = ref38_ok
por_scores = score_gnomad_list(por_u.dropna(subset=["Chr38"]), "Chr38", "pos38", "ref", "alt")
por_u["n_ins34_non_self"] = [por_scores[(r.Chr38, int(r.pos38), r.alt)][0] for r in por_u.itertuples(index=False)]
por_u["in_gnomad"] = [por_scores[(r.Chr38, int(r.pos38), r.alt)][1] for r in por_u.itertuples(index=False)]
por_u["dist_conv"] = [dist_to_conv(r.Chr38, int(r.pos38)) for r in por_u.itertuples(index=False)]
por_u.to_csv(f"{BASE}/results/porubsky_dup_gnomad_scored.tsv", sep="\t", index=False)
print(por_u[["sample", "Chr38", "pos38", "ref", "alt", "inheritance", "hg38_ref_ok", "n_ins34_non_self", "in_gnomad", "dist_conv"]].to_string(index=False))

# Export combined Supplementary Table S4
t4_sas = pd.DataFrame({
    "cohort": "Utah_CEPH_Sasani2019",
    "sample": sas_u["sample"] if "sample" in sas_u.columns else sas_u["gen"],
    "generation": sas_u["gen"],
    "Chr38": sas_u["Chr38"],
    "pos38": sas_u["pos38_1b"].astype(int),
    "ref": sas_u["ref"],
    "alt": sas_u["alt"],
    "parent_of_origin": sas_u["phase"],
    "n_ins34_non_self": sas_u["n_ins34_non_self"],
    "in_gnomad_v41": sas_u["in_gnomad"],
    "dist_conv_3prime_bp": sas_u["dist_conv"].round(0).astype(int),
})
t4_por = pd.DataFrame({
    "cohort": "CEPH1463_Porubsky2025",
    "sample": por_u["sample"],
    "generation": "4-gen",
    "Chr38": por_u["Chr38"],
    "pos38": por_u["pos38"].astype(int),
    "ref": por_u["ref"],
    "alt": por_u["alt"],
    "parent_of_origin": por_u["inheritance"],
    "n_ins34_non_self": por_u["n_ins34_non_self"],
    "in_gnomad_v41": por_u["in_gnomad"],
    "dist_conv_3prime_bp": por_u["dist_conv"].round(0).astype(int),
})
t4 = pd.concat([t4_sas, t4_por], ignore_index=True).sort_values(["cohort", "n_ins34_non_self"], ascending=[True, False])
t4.to_csv(f"{BASE}/tables/TableS4_Sasani_Porubsky_pedigrees.tsv", sep="\t", index=False)
print(f"Saved tables/TableS4_Sasani_Porubsky_pedigrees.tsv ({len(t4)} rows)")

# ==================== 2. EXACT oNCO BASELINE FOR MATERNAL SNVs IN PALSSON ====================
print("\n=== 2. PALSSON EXACT SAME-PROBAND oNCO OVERLAP BASELINE (10 kb) ===")
dnms = pd.read_csv(f"{PAL_RAW}/DNMs/dnms.tsv", sep="\t", comment="#")
oncos = pd.read_csv(f"{PAL_RAW}/oNCOs/oNCOs.tsv", sep="\t", comment="#")
onco_map = {}
for (pid, c), g in oncos.groupby(["pid", "Chr"]):
    onco_map[(pid, c)] = g[["Begin", "End"]].values

def count_onco_overlap(sub_df, win=10000):
    hits = 0
    for r in sub_df.itertuples(index=False):
        arr = onco_map.get((r.pid, r.Chr))
        if arr is not None:
            if np.any((arr[:, 0] - win <= r.pos) & (r.pos <= arr[:, 1] + win)):
                hits += 1
    return hits

snv_m = dnms[(dnms["mut_class"] != "Indel") & (dnms["mut_orig"] == "mother")]
snv_p = dnms[(dnms["mut_class"] != "Indel") & (dnms["mut_orig"] == "father")]
ov_snv_m = count_onco_overlap(snv_m, 10000)
ov_snv_p = count_onco_overlap(snv_p, 10000)
pal_gn = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")
dup_m = pal_gn[pal_gn["mut_orig"] == "mother"]
dup_m_hot = pal_gn[(pal_gn["mut_orig"] == "mother") & (pal_gn["n_ins34_non_self"] >= 10)]
ov_dup_m = count_onco_overlap(dup_m, 10000)
ov_dup_m_hot = count_onco_overlap(dup_m_hot, 10000)
print(f"  Maternal SNVs within 10kb of same-proband oNCO: {ov_snv_m}/{len(snv_m)} ({100*ov_snv_m/len(snv_m):.3f}%)")
print(f"  Paternal SNVs within 10kb of same-proband oNCO: {ov_snv_p}/{len(snv_p)} ({100*ov_snv_p/len(snv_p):.3f}%)")
print(f"  Maternal 3-4bp dups (all) within 10kb oNCO:     {ov_dup_m}/{len(dup_m)} ({100*ov_dup_m/len(dup_m):.3f}%)")
print(f"  Maternal 3-4bp dups (g>=10) within 10kb oNCO:   {ov_dup_m_hot}/{len(dup_m_hot)} ({100*ov_dup_m_hot/len(dup_m_hot):.3f}%)")
_, p_onco_all = stats.fisher_exact([[ov_dup_m, len(dup_m)-ov_dup_m], [ov_snv_m, len(snv_m)-ov_snv_m]])
_, p_onco_hot = stats.fisher_exact([[ov_dup_m_hot, len(dup_m_hot)-ov_dup_m_hot], [ov_snv_m, len(snv_m)-ov_snv_m]])
print(f"  Fisher p (mat dup all vs mat SNV): {p_onco_all:.4g} | (mat dup g>=10 vs mat SNV): {p_onco_hot:.4g}")

# Also compute maternal SNV oNCO overlap specifically for C>G vs non-C>G or total maternal probands with oNCO data!
onco_pids = set(oncos["pid"].unique())
snv_m_op = snv_m[snv_m["pid"].isin(onco_pids)]
dup_m_op = dup_m[dup_m["pid"].isin(onco_pids)]
dup_m_hot_op = dup_m_hot[dup_m_hot["pid"].isin(onco_pids)]
print(f"  Restricted to probands WITH >=1 oNCO call (n_pids={len(onco_pids)}):")
print(f"    Maternal SNVs: {ov_snv_m}/{len(snv_m_op)} ({100*ov_snv_m/len(snv_m_op):.3f}%) | Mat dups all: {ov_dup_m}/{len(dup_m_op)} ({100*ov_dup_m/len(dup_m_op):.3f}%) | Mat dups g>=10: {ov_dup_m_hot}/{len(dup_m_hot_op)} ({100*ov_dup_m_hot/len(dup_m_hot_op):.3f}%)")

# ==================== 3. CHECK SSC OVERLAP (An 2018 vs Turner 2017) ====================
print("\n=== 3. SSC SAMPLE & VARIANT OVERLAP (An 2018 vs Turner 2017) ===")
ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
u_ddb = ddb[ddb["dup_cat"] == "dup_unrepeated"].copy()
an = u_ddb[u_ddb["pmid"] == 30545852]
tu = u_ddb[u_ddb["pmid"] == 28965761]
an_s, tu_s = set(an["sample"]), set(tu["sample"])
an_v = set(zip(an["Chr"], an["pos"], an["Alt"]))
tu_v = set(zip(tu["Chr"], tu["pos"], tu["Alt"]))
print(f"  An 2018 samples={len(an_s)}, Turner 2017 samples={len(tu_s)}, shared samples={len(an_s & tu_s)} ({100*len(an_s & tu_s)/len(tu_s):.1f}% of Turner)")
print(f"  An 2018 variants={len(an_v)}, Turner 2017 variants={len(tu_v)}, shared variants={len(an_v & tu_v)} ({100*len(an_v & tu_v)/len(tu_v):.1f}% of Turner)")

SNV_BASE = 13014 / 618192.0
u_ddb["dist_conv"] = [dist_to_conv(r.Chr, int(r.pos)) for r in u_ddb.itertuples(index=False)]
for label, pmids in [
    ("SSC (An 2018 + Turner 2017 dedup)", [30545852, 28965761]),
    ("SSC (An 2018 only)", [30545852]),
    ("SSC (Turner 2017 only)", [28965761]),
    ("MSSNG (Yuen 2017)", [28263302]),
    ("1000G (Ng 2022)", [36054329]),
    ("All non-Icelandic denovo-db dedup", u_ddb["pmid"].unique().tolist()),
]:
    sub = u_ddb[u_ddb["pmid"].isin(pmids)].drop_duplicates(subset=["Chr", "pos", "Alt"])
    k = (sub["dist_conv"] <= 10000).sum()
    pv = stats.binomtest(k, len(sub), SNV_BASE, alternative="greater").pvalue
    pv2 = stats.binomtest(k, len(sub), SNV_BASE, alternative="two-sided").pvalue
    print(f"  {label:36s}: n={len(sub):4d}, conv<=10kb={k:2d} ({100*k/len(sub):4.1f}%, {(k/len(sub))/SNV_BASE:.2f}x, 1-sided p={pv:.3g}, 2-sided p={pv2:.3g})")

# ==================== 4. EXACT TWO-SIDED TABLE 1 & MATERNAL AGE P-VALUES ====================
print("\n=== 4. EXACT TWO-SIDED P-VALUES FOR TABLE 1 & MATERNAL AGE ===")
pal_gn["dist_conv"] = [dist_to_conv(r.Chr, int(r.pos)) for r in pal_gn.itertuples(index=False)]
bg = pal_gn[pal_gn["n_ins34_non_self"] <= 4]
mb, pb = (bg["mut_orig"]=="mother").sum(), (bg["mut_orig"]=="father").sum()
pinfo = pd.read_csv(f"{PAL_RAW}/cohort/proband.info.tsv", sep="\t", comment="#")
base_m_age = pinfo[pinfo["ptype"]=="M"]["paab"].dropna()

for label, mask in [
    ("Moderate (5-9) vs Bg (0-4)", (pal_gn["n_ins34_non_self"]>=5) & (pal_gn["n_ins34_non_self"]<=9)),
    ("Hotspot (>=10) vs Bg (0-4)", pal_gn["n_ins34_non_self"]>=10),
    ("Hotspot Novel (>=10) vs Bg (0-4)", (pal_gn["n_ins34_non_self"]>=10) & (~pal_gn["in_gnomad"])),
    ("Hotspot >80% phased vs Bg >80%", (pal_gn["n_ins34_non_self"]>=10) & (pal_gn["pid_phased_frac"]>=0.80)),
]:
    g = pal_gn[mask]
    m, p = (g["mut_orig"]=="mother").sum(), (g["mut_orig"]=="father").sum()
    if ">80%" in label:
        bg80 = bg[bg["pid_phased_frac"]>=0.80]
        cmp_m, cmp_p = (bg80["mut_orig"]=="mother").sum(), (bg80["mut_orig"]=="father").sum()
    else:
        cmp_m, cmp_p = mb, pb
    or_v, pv = stats.fisher_exact([[m, p], [cmp_m, cmp_p]])
    print(f"  {label:36s}: {m}M/{p}P vs {cmp_m}M/{cmp_p}P | OR={or_v:5.2f}, two-sided Fisher p={pv:.4g}")

c_in = pal_gn[pal_gn["dist_conv"] <= 10000]
c_out10 = pal_gn[pal_gn["dist_conv"] > 10000]
c_out50 = pal_gn[pal_gn["dist_conv"] > 50000]
mi, pi = (c_in["mut_orig"]=="mother").sum(), (c_in["mut_orig"]=="father").sum()
mo10, po10 = (c_out10["mut_orig"]=="mother").sum(), (c_out10["mut_orig"]=="father").sum()
mo50, po50 = (c_out50["mut_orig"]=="mother").sum(), (c_out50["mut_orig"]=="father").sum()
print(f"  Conv<=10kb ({mi}M/{pi}P) vs >10kb ({mo10}M/{po10}P): OR={stats.fisher_exact([[mi,pi],[mo10,po10]])[0]:.2f}, two-sided Fisher p={stats.fisher_exact([[mi,pi],[mo10,po10]])[1]:.4g}")
print(f"  Conv<=10kb ({mi}M/{pi}P) vs >50kb ({mo50}M/{po50}P): OR={stats.fisher_exact([[mi,pi],[mo50,po50]])[0]:.2f}, two-sided Fisher p={stats.fisher_exact([[mi,pi],[mo50,po50]])[1]:.4g}")

am_hot = pal_gn[(pal_gn["n_ins34_non_self"]>=10) & (pal_gn["mut_orig"]=="mother")]["mat_age"].dropna()
am_bg  = pal_gn[(pal_gn["n_ins34_non_self"]<=4) & (pal_gn["mut_orig"]=="mother")]["mat_age"].dropna()
am_cin = pal_gn[(pal_gn["dist_conv"]<=10000) & (pal_gn["mut_orig"]=="mother")]["mat_age"].dropna()
am_cout = pal_gn[(pal_gn["dist_conv"]>10000) & (pal_gn["mut_orig"]=="mother")]["mat_age"].dropna()
print(f"  MatAge g>=10 ({am_hot.mean():.2f}, n={len(am_hot)}) vs Bg ({am_bg.mean():.2f}, n={len(am_bg)}): TWO-SIDED MWU p={stats.mannwhitneyu(am_hot, am_bg, alternative='two-sided').pvalue:.4g} (vs cohort {base_m_age.mean():.2f}: p={stats.mannwhitneyu(am_hot, base_m_age, alternative='two-sided').pvalue:.4g})")
print(f"  MatAge Conv<=10kb ({am_cin.mean():.2f}, n={len(am_cin)}) vs >10kb ({am_cout.mean():.2f}, n={len(am_cout)}): TWO-SIDED MWU p={stats.mannwhitneyu(am_cin, am_cout, alternative='two-sided').pvalue:.4g} (vs cohort: p={stats.mannwhitneyu(am_cin, base_m_age, alternative='two-sided').pvalue:.4g})")
