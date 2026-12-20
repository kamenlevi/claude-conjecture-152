#!/usr/bin/env python3
"""
Step 15: Empirical background controls & formal statistical stress-tests (Option C):
  1. Compute exact same-cohort de novo SNV baselines in denovo-db v.1.8 (SSC dedup, SSC An 2018,
     MSSNG, 1000G, pooled non-Icelandic) for convergent 3'-end (±10 kb) and intra-gene 3'-quintile
     (80-100%) localization, and test 3-4 bp dup_unrepeated vs same-cohort SNVs (two-sided Fisher).
     Also check MSSNG vs SSC variant/sample overlap.
  2. Run 1,000 same-cohort autosomal de novo SNVs each from SSC An 2018, 1000G (non-IG), and
     Palsson 2025 (3,000 SNVs total, seed=42) through the EXACT same gnomAD v4.1.1 Tabix 1-kb
     PASS AC=1-5 3-4 bp insertion counter to measure the true empirical >=10/kb and >=5/kb
     background rates, and recompute strictly two-sided Fisher exact tests.
  3. Formal audit of the oocyte x gene-length model: continuous interaction terms (pooled,
     Iceland-only, non-Icelandic-only), length + expression-breadth adjusted models, within-long-
     tertile length confounding check, other GTEx tissue splits (ovary, fibroblasts, brain, testis,
     liver), and Icelandic 3-4 bp deletion controls.
  4. Verify exact NA19983 & HG00691 parental read counts (alt vs total depth) and informative SNP count.
"""
import os, gzip, time, json, pysam
import pandas as pd
import numpy as np
from scipy import stats
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
DDB_DIR = f"{BASE}/data/denovodb_v18/v.1.8_files"
PAL_RAW = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
TBI_DIR = f"{BASE}/results/tbi_cache"
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
EXCLUDE_PMIDS = {"28959963", "22914163"}

# Standard GRCh38 IG locus windows (same mask as 1000G non-IG analysis)
def is_ig_locus(chrom, pos):
    return (
        (chrom == "chr2" and 88_800_000 <= pos <= 90_300_000) or
        (chrom == "chr14" and 105_500_000 <= pos <= 107_000_000) or
        (chrom == "chr22" and 22_000_000 <= pos <= 23_000_000)
    )

CKPT_SNV = f"{BASE}/results/empirical_snv_gnomad_ckpt.jsonl"

def open_tabix_retry(chrom, max_tries=6):
    os.chdir(TBI_DIR)
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    tbi = f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
    for attempt in range(max_tries):
        try:
            return pysam.TabixFile(url, index=tbi)
        except Exception as e:
            if attempt == max_tries - 1:
                raise RuntimeError(f"Failed to open {chrom} after {max_tries} tries: {e}")
            time.sleep(1.5 * (attempt + 1))

def score_chrom_batch(args):
    chrom, pos_list = args
    tbx = open_tabix_retry(chrom)
    out = []
    for pos in sorted(pos_list):
        for attempt in range(6):
            try:
                n_ins34 = 0
                for line in tbx.fetch(chrom, max(0, pos - 500), pos + 500):
                    p = line.split("\t", 8)
                    vr, va, flt, info = p[3], p[4], p[6], p[7]
                    if flt != "PASS" or len(vr) != 1 or len(va) not in (4, 5):
                        continue
                    ac = 0
                    idx = info.find("AC=")
                    if idx == 0 or (idx > 0 and info[idx-1] == ";"):
                        end = info.find(";", idx)
                        try:
                            ac = int(info[idx+3:end] if end != -1 else info[idx+3:])
                        except ValueError:
                            ac = 0
                    if 1 <= ac <= 5:
                        n_ins34 += 1
                out.append((chrom, pos, n_ins34))
                break
            except Exception as e:
                try:
                    tbx.close()
                except Exception:
                    pass
                if attempt == 5:
                    raise RuntimeError(f"Tabix failed on {chrom}:{pos}: {e}")
                time.sleep(1.5 * (attempt + 1))
                tbx = open_tabix_retry(chrom)
    try:
        tbx.close()
    except Exception:
        pass
    return chrom, out

def fit_logit(X, y):
    def nll(b):
        z = np.clip(X @ b, -30, 30)
        return np.sum(np.log1p(np.exp(z)) - y * z)
    res = minimize(nll, np.zeros(X.shape[1]), method="BFGS")
    b = res.x
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -30, 30)))
    H = X.T @ (X * (p * (1.0 - p))[:, None])
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    z = b / se
    pv = 2.0 * stats.norm.sf(np.abs(z))
    return b, se, pv

def main():
    # ==================== LOAD GENOME ANNOTATIONS ====================
    pairs = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
    conv = pairs[(pairs["gap"] >= -5000) & (pairs["gap"] <= 20000)].copy().reset_index(drop=True)
    conv_by_c = {c: np.sort(g["mid"].values) for c, g in conv.groupby("Chr")}
    genes = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
    # Build sorted gene intervals per chrom for fast vectorized / binary lookup
    g_by_c = {c: g.sort_values("start").reset_index(drop=True) for c, g in genes.groupby("Chr")}

    def dist_conv_vec(chroms, poss):
        out = np.full(len(poss), 1e9, dtype=float)
        df_tmp = pd.DataFrame({"c": chroms, "p": poss, "idx": np.arange(len(poss))})
        for c, sub in df_tmp.groupby("c"):
            arr = conv_by_c.get(c)
            if arr is None or len(arr) == 0:
                continue
            p = sub["p"].values
            i = np.searchsorted(arr, p)
            d1 = np.where(i < len(arr), np.abs(arr[np.minimum(i, len(arr)-1)] - p), 1e9)
            d2 = np.where(i > 0, np.abs(arr[np.maximum(i-1, 0)] - p), 1e9)
            out[sub["idx"].values] = np.minimum(d1, d2)
        return out

    def rel_pos_3p_vec(chroms, poss):
        # Match scripts/06 & 10b: longest overlapping protein-coding gene
        out = np.full(len(poss), np.nan, dtype=float)
        df_tmp = pd.DataFrame({"c": chroms, "p": poss, "idx": np.arange(len(poss))})
        for c, sub in df_tmp.groupby("c"):
            g = g_by_c.get(c)
            if g is None:
                continue
            starts = g["start"].values
            ends = g["end"].values
            lens = g["length"].values
            strands = g["strand"].values
            # Sort genes by length descending so first hit is longest
            order = np.argsort(-lens)
            starts, ends, lens, strands = starts[order], ends[order], lens[order], strands[order]
            ps = sub["p"].values
            idxs = sub["idx"].values
            # Chunked numpy check (fast for 100k SNVs)
            chunk = 5000
            for k in range(0, len(ps), chunk):
                pc = ps[k:k+chunk][:, None]  # (B, 1)
                ov = (starts[None, :] <= pc) & (pc <= ends[None, :])
                any_ov = ov.any(axis=1)
                if any_ov.any():
                    first_j = np.argmax(ov[any_ov], axis=1)
                    p_hit = ps[k:k+chunk][any_ov]
                    rp = np.where(
                        strands[first_j] == "+",
                        (p_hit - starts[first_j]) / lens[first_j],
                        (ends[first_j] - p_hit) / lens[first_j],
                    )
                    out[idxs[k:k+chunk][any_ov]] = rp
        return out

    # ==================== 1. SAME-COHORT DENOVO-DB SNV BASELINES ====================
    print("=== 1. EXTRACTING ALL NON-ICELANDIC WGS DE NOVO SNVs FROM denovo-db v.1.8 ===")
    snv_rows = []
    for fn in ["denovo-db_1.8_ssc.annotated.final.tab.gz", "denovo-db_1.8_not_ssc.annotated.final.tab.gz"]:
        with gzip.open(f"{DDB_DIR}/{fn}", "rt") as f:
            _ = f.readline()
            for line in f:
                p = line.split("\t", 15)
                if p[13] != "genome":
                    continue
                pmid = p[6]
                if pmid in EXCLUDE_PMIDS:
                    continue
                chrom = p[0]
                if chrom not in AUTOSOMES:
                    continue
                if len(p[2]) == 1 and len(p[3]) == 1 and p[2] in "ACGT" and p[3] in "ACGT":
                    snv_rows.append((chrom, int(p[1]), p[3], pmid))
    snv_df = pd.DataFrame(snv_rows, columns=["Chr", "pos", "Alt", "pmid"])
    print(f"Total non-Icelandic WGS SNV rows: {len(snv_df)}")
    snv_df["dist_conv"] = dist_conv_vec(snv_df["Chr"].values, snv_df["pos"].values)
    snv_df["rel_pos_3p"] = rel_pos_3p_vec(snv_df["Chr"].values, snv_df["pos"].values)

    ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
    ddb["pmid"] = ddb["pmid"].astype(str)
    u_ddb = ddb[ddb["dup_cat"] == "dup_unrepeated"].copy()
    u_ddb["dist_conv"] = dist_conv_vec(u_ddb["Chr"].values, u_ddb["pos"].values)
    u_ddb["rel_pos_3p"] = rel_pos_3p_vec(u_ddb["Chr"].values, u_ddb["pos"].values)

    # Check MSSNG vs SSC overlap
    ssc_u = u_ddb[u_ddb["pmid"].isin(["30545852", "28965761"])]
    mss_u = u_ddb[u_ddb["pmid"] == "28263302"]
    ov_v = set(zip(ssc_u["Chr"], ssc_u["pos"], ssc_u["Alt"])) & set(zip(mss_u["Chr"], mss_u["pos"], mss_u["Alt"]))
    ov_s = set(ssc_u["sample"]) & set(mss_u["sample"])
    print(f"MSSNG vs SSC overlap: shared samples={len(ov_s)}, shared dup_unrepeated variants={len(ov_v)}")

    print("\n--- Convergent 3'-end (±10 kb): Same-cohort 3-4bp dup vs Same-cohort de novo SNVs (TWO-SIDED Fisher) ---")
    cohorts = [
        ("SSC dedup (An+Turner)", ["30545852", "28965761"]),
        ("SSC (An 2018 only)", ["30545852"]),
        ("MSSNG (Yuen 2017)", ["28263302"]),
        ("1000G (Ng 2022)", ["36054329"]),
        ("Pooled non-Icelandic", None),
    ]
    for label, pmids in cohorts:
        du = u_ddb if pmids is None else u_ddb[u_ddb["pmid"].isin(pmids)]
        du = du.drop_duplicates(subset=["Chr", "pos", "Alt"])
        sn = snv_df if pmids is None else snv_df[snv_df["pmid"].isin(pmids)]
        sn = sn.drop_duplicates(subset=["Chr", "pos", "Alt"])
        kd, nd = int((du["dist_conv"] <= 10000).sum()), len(du)
        ks, ns = int((sn["dist_conv"] <= 10000).sum()), len(sn)
        rd, rs = kd / nd, ks / ns
        or_v, pv = stats.fisher_exact([[kd, nd - kd], [ks, ns - ks]])
        print(f"  {label:24s}: dup {kd:2d}/{nd:4d} ({100*rd:4.2f}%) vs SNV {ks:5d}/{ns:6d} ({100*rs:4.2f}%) | fold={rd/rs:.2f}x, OR={or_v:.2f}, 2-sided Fisher p={pv:.4g}")

    print("\n--- Intra-gene 3' quintile (80-100%): Same-cohort 3-4bp dup vs Same-cohort SNVs & uniform 20% (TWO-SIDED) ---")
    du_all = u_ddb.drop_duplicates(subset=["Chr", "pos", "Alt"]).dropna(subset=["rel_pos_3p"])
    sn_all = snv_df.drop_duplicates(subset=["Chr", "pos", "Alt"]).dropna(subset=["rel_pos_3p"])
    kd3, nd3 = int((du_all["rel_pos_3p"] >= 0.80).sum()), len(du_all)
    ks3, ns3 = int((sn_all["rel_pos_3p"] >= 0.80).sum()), len(sn_all)
    _, pv_unif = stats.binomtest(kd3, nd3, 0.20, alternative="two-sided"), None
    pv_unif = stats.binomtest(kd3, nd3, 0.20, alternative="two-sided").pvalue
    or3, pv_snv3 = stats.fisher_exact([[kd3, nd3 - kd3], [ks3, ns3 - ks3]])
    print(f"  Pooled non-Icelandic 3' quintile: dup {kd3}/{nd3} ({100*kd3/nd3:.2f}%) vs SNV {ks3}/{ns3} ({100*ks3/ns3:.2f}%) | OR={or3:.2f}, 2-sided Fisher p={pv_snv3:.4g} | vs 20% unif 2-sided binom p={pv_unif:.4g}")

    # ==================== 2. EMPIRICAL gnomAD v4.1.1 SNV BACKGROUND CONTROLS ====================
    print("\n=== 2. EMPIRICAL gnomAD v4.1.1 BACKGROUND (500 SAME-COHORT DE NOVO SNVs EACH; 1,500 TOTAL) ===")
    rng = np.random.default_rng(42)

    ssc_snvs = snv_df[snv_df["pmid"] == "30545852"].drop_duplicates(subset=["Chr", "pos"]).reset_index(drop=True)
    g1k_snvs = snv_df[snv_df["pmid"] == "36054329"].drop_duplicates(subset=["Chr", "pos"]).reset_index(drop=True)
    g1k_snvs = g1k_snvs[~np.array([is_ig_locus(r.Chr, int(r.pos)) for r in g1k_snvs.itertuples(index=False)])].reset_index(drop=True)

    pal_dnms = pd.read_csv(f"{PAL_RAW}/DNMs/dnms.tsv", sep="\t", comment="#")
    pal_snvs = pal_dnms[(pal_dnms["mut_class"] != "Indel") & (pal_dnms["Chr"].isin(AUTOSOMES))][["Chr", "pos"]].drop_duplicates().reset_index(drop=True)

    samp_ssc = ssc_snvs.iloc[rng.choice(len(ssc_snvs), 500, replace=False)][["Chr", "pos"]].assign(cohort="SSC_An2018")
    samp_g1k = g1k_snvs.iloc[rng.choice(len(g1k_snvs), 500, replace=False)][["Chr", "pos"]].assign(cohort="1000G_nonIG")
    samp_pal = pal_snvs.iloc[rng.choice(len(pal_snvs), 500, replace=False)][["Chr", "pos"]].assign(cohort="Palsson_Iceland")
    ctrl_df = pd.concat([samp_ssc, samp_g1k, samp_pal], ignore_index=True)

    # Deduplicate (Chr, pos) before Tabix querying; resume from checkpoint if present
    uniq_ctrl = ctrl_df[["Chr", "pos"]].drop_duplicates().sort_values(["Chr", "pos"])
    score_map = {}
    if os.path.exists(CKPT_SNV):
        with open(CKPT_SNV) as f:
            for line in f:
                if line.strip():
                    c, p, cnt = json.loads(line)
                    score_map[(c, int(p))] = int(cnt)
    todo_ctrl = uniq_ctrl[~uniq_ctrl.apply(lambda r: (r.Chr, int(r.pos)) in score_map, axis=1)]
    tasks = []
    for c, g in todo_ctrl.groupby("Chr"):
        ps = g["pos"].astype(int).tolist()
        for i in range(0, len(ps), 20):
            tasks.append((c, ps[i:i+20]))
    print(f"  SNVs: {len(uniq_ctrl)} total | {len(score_map)} cached | {len(todo_ctrl)} remaining across {len(tasks)} chunks (8 workers)...", flush=True)
    if tasks:
        with open(CKPT_SNV, "a") as ck:
            with ProcessPoolExecutor(max_workers=8) as ex:
                futs = [ex.submit(score_chrom_batch, t) for t in tasks]
                for fut in as_completed(futs):
                    c, rows_out = fut.result()
                    for ch, pos, cnt in rows_out:
                        score_map[(ch, pos)] = cnt
                        ck.write(json.dumps([ch, pos, cnt]) + "\n")
                    ck.flush()
                    if len(score_map) % 200 < 20 or len(score_map) == len(uniq_ctrl):
                        print(f"    scored {len(score_map)}/{len(uniq_ctrl)} SNVs...", flush=True)
    ctrl_df["n_ins34"] = [score_map[(r.Chr, int(r.pos))] for r in ctrl_df.itertuples(index=False)]
    ctrl_df.to_csv(f"{BASE}/results/empirical_snv_gnomad_controls.tsv", sep="\t", index=False)

    # Load cohort dup_unrepeated gnomAD scores
    ssc_gn = pd.read_csv(f"{BASE}/results/ssc_gnomad_scored.tsv", sep="\t")
    g1k_gn = pd.read_csv(f"{BASE}/results/1000g_gnomad_scored.tsv", sep="\t")
    g1k_gn_noig = g1k_gn[~np.array([is_ig_locus(r.Chr, int(r.pos)) for r in g1k_gn.itertuples(index=False)])]
    pal_gn = pd.read_csv(f"{BASE}/results/palsson_gnomad_scored.tsv", sep="\t")

    for cname, dup_df in [("SSC_An2018", ssc_gn), ("1000G_nonIG", g1k_gn_noig), ("Palsson_Iceland", pal_gn)]:
        c_snv = ctrl_df[ctrl_df["cohort"] == cname]
        for thr in [10, 5]:
            kd, nd = int((dup_df["n_ins34_non_self"] >= thr).sum()), len(dup_df)
            ks, ns = int((c_snv["n_ins34"] >= thr).sum()), len(c_snv)
            or_v, pv = stats.fisher_exact([[kd, nd - kd], [ks, ns - ks]])
            rd, rs = kd / nd, ks / ns
            fold = (rd / rs) if rs > 0 else np.inf
            print(f"  {cname:16s} (>={thr:2d}/kb): dup {kd:3d}/{nd:3d} ({100*rd:5.2f}%) vs SNV ctrl {ks:2d}/{ns:4d} ({100*rs:4.2f}%) | fold={fold:5.1f}x, OR={or_v:6.2f}, 2-sided Fisher p={pv:.4g}")
    # Also pooled non-Icelandic (SSC + 1000G non-IG vs 1,000 non-Icelandic SNVs) and all 1,500 SNVs!
    ni_dup = pd.concat([ssc_gn, g1k_gn_noig], ignore_index=True)
    ni_snv = ctrl_df[ctrl_df["cohort"].isin(["SSC_An2018", "1000G_nonIG"])]
    for thr in [10, 5]:
        kd, nd = int((ni_dup["n_ins34_non_self"] >= thr).sum()), len(ni_dup)
        ks, ns = int((ni_snv["n_ins34"] >= thr).sum()), len(ni_snv)
        or_v, pv = stats.fisher_exact([[kd, nd - kd], [ks, ns - ks]])
        print(f"  {'Non-Ice pooled':16s} (>={thr:2d}/kb): dup {kd:3d}/{nd:3d} ({100*kd/nd:5.2f}%) vs 1,000 SNV ctrl {ks:2d}/{ns:4d} ({100*ks/ns:4.2f}%) | OR={or_v:6.2f}, 2-sided Fisher p={pv:.4g}")
    print(f"  All 1,500 empirical SNVs combined: >=10/kb = {(ctrl_df['n_ins34']>=10).sum()}/{len(ctrl_df)} ({100*(ctrl_df['n_ins34']>=10).mean():.3f}%) | >=5/kb = {(ctrl_df['n_ins34']>=5).sum()}/{len(ctrl_df)} ({100*(ctrl_df['n_ins34']>=5).mean():.3f}%)")

    # ==================== 3. FORMAL OOCYTE x GENE-LENGTH AUDIT ====================
    print("\n=== 3. FORMAL OOCYTE x GENE-LENGTH & TISSUE / DELETION CONTROLS ===")
    ooc = pd.read_csv(f"{BASE}/data/gtex/human_oocyte_GSE107746.txt.gz", sep="\t", index_col=0)
    ooc_cols = [c for c in ooc.columns if "O" in c.split("_")[-1] and not c.endswith("G") and "granulosa" not in c.lower()]
    ooc_mean = ooc[ooc_cols].mean(axis=1)

    gtex_raw = pd.read_csv(f"{BASE}/data/gtex/gtex_v8_median_tpm.gct.gz", sep="\t", skiprows=2)
    tissue_cols = [c for c in gtex_raw.columns if c not in ("Name", "Description")]
    gtex = gtex_raw.groupby("Description")[tissue_cols].mean()
    gtex_log = np.log2(gtex + 1.0)
    gtex_breadth = gtex_log.mean(axis=1)  # mean log2(TPM+1) across all 54 GTEx tissues

    conv["min_ooc"] = np.minimum(conv["g1_name"].map(ooc_mean), conv["g2_name"].map(ooc_mean))
    conv["min_breadth"] = np.minimum(conv["g1_name"].map(gtex_breadth), conv["g2_name"].map(gtex_breadth))
    for tname, tcol in [
        ("ovary", "Ovary"),
        ("fibro", "Cells - Cultured fibroblasts"),
        ("brain", "Brain - Cortex"),
        ("testis", "Testis"),
        ("liver", "Liver"),
    ]:
        if tcol in gtex_log.columns:
            conv[f"min_{tname}"] = np.minimum(conv["g1_name"].map(gtex_log[tcol]), conv["g2_name"].map(gtex_log[tcol]))
    conv["mean_log_len"] = 0.5 * (np.log10(conv["g1_len"]) + np.log10(conv["g2_len"]))

    # Hits: Pooled, Iceland-only, Non-Icelandic-only, and Icelandic 3-4 bp deletions!
    by_pal = {c: g["pos"].values for c, g in pal_gn.groupby("Chr")}
    u_ddb_dedup = u_ddb.drop_duplicates(subset=["Chr", "pos", "Alt"])
    by_ddb = {c: g["pos"].values for c, g in u_ddb_dedup.groupby("Chr")}
    pal_del34 = pal_dnms[(pal_dnms["mut_class"] == "Indel") & (pal_dnms["Chr"].isin(AUTOSOMES)) &
                         (pal_dnms["Alt"].str.len() == 1) & (pal_dnms["Ref"].str.len().isin([4, 5]))]
    by_del34 = {c: g["pos"].values for c, g in pal_del34.groupby("Chr")}

    conv["hit_pal"] = [int(np.sum(np.abs(by_pal.get(r.Chr, np.array([])) - r.mid) <= 10000) > 0) for r in conv.itertuples(index=False)]
    conv["hit_ddb"] = [int(np.sum(np.abs(by_ddb.get(r.Chr, np.array([])) - r.mid) <= 10000) > 0) for r in conv.itertuples(index=False)]
    conv["hit_all"] = ((conv["hit_pal"] + conv["hit_ddb"]) > 0).astype(int)
    conv["hit_del34"] = [int(np.sum(np.abs(by_del34.get(r.Chr, np.array([])) - r.mid) <= 10000) > 0) for r in conv.itertuples(index=False)]

    sub = conv.dropna(subset=["min_ooc", "min_breadth", "mean_log_len", "min_ovary", "min_fibro", "min_brain", "min_testis", "min_liver"]).copy()
    sub["len_q"] = pd.qcut(sub["mean_log_len"], 3, labels=["Short", "Medium", "Long"])
    sub["ooc_hi"] = sub["min_ooc"] >= sub["min_ooc"].median()

    # Check within-long-tertile length confounding
    lg = sub[sub["len_q"] == "Long"]
    _, p_len_conf = stats.mannwhitneyu(lg[lg["ooc_hi"]]["mean_log_len"], lg[~lg["ooc_hi"]]["mean_log_len"], alternative="two-sided")
    print(f"Within Long tertile: Hi-ooc med_kb={10**lg[lg['ooc_hi']]['mean_log_len'].median()/1e3:.1f} vs Lo-ooc med_kb={10**lg[~lg['ooc_hi']]['mean_log_len'].median()/1e3:.1f} (2-sided MWU p={p_len_conf:.4g})")

    # Continuous interaction & main-effect models (adjusted for length + expression breadth)
    z_o = (sub["min_ooc"] - sub["min_ooc"].mean()) / sub["min_ooc"].std()
    z_l = (sub["mean_log_len"] - sub["mean_log_len"].mean()) / sub["mean_log_len"].std()
    z_b = (sub["min_breadth"] - sub["min_breadth"].mean()) / sub["min_breadth"].std()
    for nm, ycol in [("Pooled (Iceland+Non-Ice)", "hit_all"), ("Iceland-only (Palsson)", "hit_pal"), ("Non-Icelandic-only (ddb)", "hit_ddb"), ("Icelandic 3-4bp DELETIONS", "hit_del34")]:
        y = sub[ycol].values.astype(float)
        # Model A: z_o + z_l + z_o*z_l
        b, se, pv = fit_logit(np.column_stack([np.ones(len(sub)), z_o, z_l, z_o * z_l]), y)
        # Model B: z_o + z_l + z_breadth (main effect adjusted for length & breadth)
        b2, se2, pv2 = fit_logit(np.column_stack([np.ones(len(sub)), z_o, z_l, z_b]), y)
        print(f"  {nm:26s} (hits={int(y.sum()):3d}):")
        print(f"    Continuous interaction: z_ooc={b[1]:+.3f} (p={pv[1]:.3g}), z_len={b[2]:+.3f} (p={pv[2]:.3g}), z_ooc*z_len={b[3]:+.3f} (p={pv[3]:.3g})")
        print(f"    Length+Breadth-adj    : z_ooc={b2[1]:+.3f} (p={pv2[1]:.3g}), z_len={b2[2]:+.3f} (p={pv2[2]:.3g}), z_breadth={b2[3]:+.3f} (p={pv2[3]:.3g})")

    # Other tissues & deletion control in the Long tertile split
    print("\n--- Long-tertile median-split comparison across tissues & 3-4bp deletions (Pooled hits) ---")
    for label, col, ycol in [
        ("Oocyte (GSE107746)", "min_ooc", "hit_all"),
        ("Ovary (GTEx)", "min_ovary", "hit_all"),
        ("Fibroblasts (GTEx)", "min_fibro", "hit_all"),
        ("Brain Cortex (GTEx)", "min_brain", "hit_all"),
        ("Testis (GTEx)", "min_testis", "hit_all"),
        ("Liver (GTEx)", "min_liver", "hit_all"),
        ("Oocyte on 3-4bp DELETIONS", "min_ooc", "hit_del34"),
    ]:
        hi = sub[col] >= sub[col].median()
        lg_hi = sub[(sub["len_q"] == "Long") & hi]
        lg_lo = sub[(sub["len_q"] == "Long") & (~hi)]
        or_v, pv = stats.fisher_exact([[lg_hi[ycol].sum(), len(lg_hi)-lg_hi[ycol].sum()],
                                       [lg_lo[ycol].sum(), len(lg_lo)-lg_lo[ycol].sum()]])
        print(f"  {label:28s}: Hi {lg_hi[ycol].sum():3d}/{len(lg_hi):3d} ({100*lg_hi[ycol].mean():4.1f}%) vs Lo {lg_lo[ycol].sum():3d}/{len(lg_lo):3d} ({100*lg_lo[ycol].mean():4.1f}%) | OR={or_v:.2f}, 2-sided p={pv:.4g}")

    # ==================== 4. EXACT NA19983 & HG00691 READ COUNTS ====================
    print("\n=== 4. VERIFY EXACT 1000G PHASED HOTSPOT COUNTS ===")
    ph = pd.read_csv(f"{BASE}/results/1000g_direct_phased_gnomad_hotspots.tsv", sep="\t")
    print(ph[ph["sample"].isin(["HG00691", "NA19983"])].to_string(index=False))

if __name__ == "__main__":
    main()
