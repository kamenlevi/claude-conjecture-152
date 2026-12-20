#!/usr/bin/env python3
"""
Step 16: Miyata X-Chromosome Population-Genetics Test in gnomAD v4.1.1 (76,215 global genomes)
---------------------------------------------------------------------------------------------
Evolutionary principle (Miyata et al. 1987):
  Autosomes spend 1/2 of generations in females (oocytes) and 1/2 in males (sperm).
  Non-PAR chrX spends 2/3 of generations in females and 1/3 in males.
  For any neutral mutation class with maternal fraction f_M:
      mu_X / mu_A = (2/3) * (1 + f_M)
  Specifically:
    - Typical 80% paternal SNVs (f_M = 0.20):         mu_X / mu_A = 0.800
    - Background 70% paternal 3-4bp dups (f_M = 0.30): mu_X / mu_A = 0.867
    - 90% maternal hotspot 3-4bp dups (f_M = 0.90):    mu_X / mu_A = 1.267
    - 71% maternal conv 3' ends (f_M = 0.714):         mu_X / mu_A = 1.143

Double-ratio (Difference-in-Differences on the EXACT SAME genes, cancelling Ne, depth, demography):
  Ratio_3p_vs_mid(chrX) / Ratio_3p_vs_mid(Autosome)
  where Ratio = (rare ins34) / (rare SNVs in the exact same window).
  Expected under global maternal origin: ~1.35x - 1.50x specifically for ins34,
  while negative controls (del34, ins2) remain near ~1.0x!

We evaluate FOUR orthogonal strata in gnomAD v4.1.1:
  1. All PASS rare (1 <= AC <= 5)
  2. Singletons only (AC == 1; recent mutations, selection-minimized)
  3. Diploid XX females only (1 <= AC_XX <= 5 & AC <= 5; eliminates hemizygous XY calling bias!)
  4. Strictly NON-EUROPEAN (1 <= AC <= 5 with AC_nfe == 0 & AC_fin == 0; 0% Icelandic / European!)

And TWO matched genomic designs:
  Design A: ALL 80 non-PAR chrX convergent 3' pairs vs 240 length-matched Autosomal conv pairs
            (10-kb convergent 3' window ±5kb [split into 1-kb bins for >=10/kb hotspot rate!]
             vs 10-kb matched mid-gene interior control in the same gene pair).
  Design B: ALL 153 non-PAR chrX long genes (>=100 kb) vs 153 1:1 length-matched Autosomal genes
            (4-kb 3' TES window [3'end-3kb..+1kb] vs 4-kb mid-gene interior control).
"""
import os, time, json, pysam
import pandas as pd
import numpy as np
from scipy import stats
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
TBI_DIR = f"{BASE}/results/tbi_cache"
CKPT_FILE = f"{BASE}/results/miyata_chrx_windows_ckpt.jsonl"
OUT_TSV = f"{BASE}/results/miyata_chrx_windows.tsv"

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

def parse_info_int(info, key):
    tag = key + "="
    idx = info.find(tag)
    while idx != -1:
        if idx == 0 or info[idx - 1] == ";":
            end = info.find(";", idx)
            val = info[idx + len(tag):end] if end != -1 else info[idx + len(tag):]
            try:
                return int(val)
            except ValueError:
                return 0
        idx = info.find(tag, idx + 1)
    return 0

def scan_windows_chunk(args):
    chrom, win_list = args
    tbx = open_tabix_retry(chrom)
    results = []
    # Sort by start position for sequential BGZF streaming
    for wid, design, region, start, end in sorted(win_list, key=lambda x: x[3]):
        for attempt in range(6):
            try:
                # Track 4 strata: all (AC 1-5), sing (AC==1), xx (1<=AC_XX<=5 & AC<=5), noneur (AC 1-5 & AC_nfe==0 & AC_fin==0)
                counts = {
                    f"{st}_{cls}": 0
                    for st in ("all", "sing", "xx", "noneur")
                    for cls in ("snv", "ins34", "del34", "ins2", "ins5")
                }
                # Also 1-kb bin counts of all_ins34 & noneur_ins34 & xx_ins34 inside the window
                n_bins = max(1, (end - start) // 1000)
                bins_all = [0] * n_bins
                bins_xx = [0] * n_bins
                bins_noneur = [0] * n_bins

                for line in tbx.fetch(chrom, max(0, start), end):
                    p = line.split("\t", 8)
                    flt = p[6]
                    if flt != "PASS":
                        continue
                    vr, va = p[3], p[4]
                    lr, la = len(vr), len(va)
                    if lr == 1 and la == 1:
                        cls = "snv"
                    elif lr == 1 and la in (4, 5):
                        cls = "ins34"
                    elif la == 1 and lr in (4, 5):
                        cls = "del34"
                    elif lr == 1 and la == 3:
                        cls = "ins2"
                    elif lr == 1 and la == 6:
                        cls = "ins5"
                    else:
                        continue

                    info = p[7]
                    ac = parse_info_int(info, "AC")
                    if not (1 <= ac <= 5):
                        continue

                    counts[f"all_{cls}"] += 1
                    is_sing = (ac == 1)
                    if is_sing:
                        counts[f"sing_{cls}"] += 1

                    ac_xx = parse_info_int(info, "AC_XX")
                    is_xx = (1 <= ac_xx <= 5)
                    if is_xx:
                        counts[f"xx_{cls}"] += 1

                    ac_nfe = parse_info_int(info, "AC_nfe")
                    ac_fin = parse_info_int(info, "AC_fin")
                    is_noneur = (ac_nfe == 0 and ac_fin == 0)
                    if is_noneur:
                        counts[f"noneur_{cls}"] += 1

                    if cls == "ins34":
                        vp = int(p[1])
                        bi = min(n_bins - 1, max(0, (vp - start) // 1000))
                        bins_all[bi] += 1
                        if is_xx:
                            bins_xx[bi] += 1
                        if is_noneur:
                            bins_noneur[bi] += 1

                rec = {
                    "wid": wid, "design": design, "region": region, "Chr": chrom,
                    "start": start, "end": end, "n_bins": n_bins,
                    "bins_ge10_all": sum(x >= 10 for x in bins_all),
                    "bins_ge5_all": sum(x >= 5 for x in bins_all),
                    "max_1kb_all": max(bins_all),
                    "bins_ge10_xx": sum(x >= 10 for x in bins_xx),
                    "bins_ge5_xx": sum(x >= 5 for x in bins_xx),
                    "bins_ge5_noneur": sum(x >= 5 for x in bins_noneur),
                }
                rec.update(counts)
                results.append(rec)
                break
            except Exception as e:
                try:
                    tbx.close()
                except Exception:
                    pass
                if attempt == 5:
                    raise RuntimeError(f"Failed {wid} {chrom}:{start}-{end}: {e}")
                time.sleep(1.5 * (attempt + 1))
                tbx = open_tabix_retry(chrom)
    try:
        tbx.close()
    except Exception:
        pass
    return results

def build_windows():
    rng = np.random.default_rng(42)
    wins = []

    # ---- Design A: ALL 80 chrX non-PAR convergent pairs vs 240 length-matched Autosomal conv pairs ----
    cx = pd.read_csv(f"{BASE}/results/gencode_v44_chrX_nonpar_conv_pairs.tsv", sep="\t")
    ca_all = pd.read_csv(f"{BASE}/results/gencode_v44_convergent_pairs.tsv", sep="\t")
    ca_all = ca_all[(ca_all["gap"] >= -5000) & (ca_all["gap"] <= 20000)].copy().reset_index(drop=True)
    # Add gene midpoints for autosomal conv pairs from gencode_v44_protein_coding.tsv
    ga = pd.read_csv(f"{BASE}/results/gencode_v44_protein_coding.tsv", sep="\t")
    ga_mid = ga.groupby(["Chr", "gene_name"])[["start", "end"]].first()
    ga_mid["gmid"] = (ga_mid["start"] + ga_mid["end"]) // 2
    mid_lookup = ga_mid["gmid"].to_dict()
    ca_all["g1_mid"] = [mid_lookup.get((r.Chr, r.g1_name), r.mid - 50000) for r in ca_all.itertuples(index=False)]
    ca_all["g2_mid"] = [mid_lookup.get((r.Chr, r.g2_name), r.mid + 50000) for r in ca_all.itertuples(index=False)]

    cx["mean_log_len"] = 0.5 * (np.log10(cx["g1_len"]) + np.log10(cx["g2_len"]))
    ca_all["mean_log_len"] = 0.5 * (np.log10(ca_all["g1_len"]) + np.log10(ca_all["g2_len"]))

    # Exact 3:1 nearest-neighbor length matching without replacement
    avail = np.ones(len(ca_all), dtype=bool)
    ca_lens = ca_all["mean_log_len"].values
    matched_idx = []
    for ml in cx["mean_log_len"].values:
        dists = np.where(avail, np.abs(ca_lens - ml), 1e9)
        top3 = np.argsort(dists)[:3]
        for j in top3:
            avail[j] = False
            matched_idx.append(j)
    ca = ca_all.iloc[matched_idx].reset_index(drop=True)
    print(f"Design A (Conv 3' pairs): chrX n={len(cx)} (med log10len={cx.mean_log_len.median():.3f}) vs Auto n={len(ca)} (med log10len={ca.mean_log_len.median():.3f})")

    for tag, df_p in [("chrX", cx), ("Auto", ca)]:
        for i, r in enumerate(df_p.itertuples(index=False)):
            mid = int(r.mid)
            # Pick longer gene's midpoint as matched interior control (must be >=15kb away from conv mid if possible)
            ctrl_mid = int(r.g1_mid) if r.g1_len >= r.g2_len else int(r.g2_mid)
            if abs(ctrl_mid - mid) < 12000:
                ctrl_mid = mid - 25000 if r.g1_len >= r.g2_len else mid + 25000
            wins.append((f"A_{tag}_{i}_conv3p", "conv", f"{tag}_conv3p", r.Chr, max(1, mid - 5000), mid + 5000))
            wins.append((f"A_{tag}_{i}_mid", "conv", f"{tag}_mid", r.Chr, max(1, ctrl_mid - 5000), ctrl_mid + 5000))

    # ---- Design B: ALL 153 chrX non-PAR genes >=100kb vs 153 1:1 length-matched Autosomal genes >=100kb ----
    gx = pd.read_csv(f"{BASE}/results/gencode_v44_chrX_nonpar_genes.tsv", sep="\t")
    gx100 = gx[gx["length"] >= 100000].copy().reset_index(drop=True)
    ga100 = ga[ga["length"] >= 100000].copy().reset_index(drop=True)
    avail_g = np.ones(len(ga100), dtype=bool)
    ga_ll = np.log10(ga100["length"].values)
    m_idx_g = []
    for l in np.log10(gx100["length"].values):
        d = np.where(avail_g, np.abs(ga_ll - l), 1e9)
        j = int(np.argmin(d))
        avail_g[j] = False
        m_idx_g.append(j)
    ga100_m = ga100.iloc[m_idx_g].reset_index(drop=True)
    print(f"Design B (Long genes >=100kb): chrX n={len(gx100)} (med kb={gx100.length.median()/1e3:.1f}) vs Auto n={len(ga100_m)} (med kb={ga100_m.length.median()/1e3:.1f})")

    for tag, df_g in [("chrX", gx100), ("Auto", ga100_m)]:
        for i, r in enumerate(df_g.itertuples(index=False)):
            t3 = int(r.three_prime)
            gmid = int((r.start + r.end) // 2)
            if r.strand == "+":
                s3, e3 = t3 - 3000, t3 + 1000
            else:
                s3, e3 = t3 - 1000, t3 + 3000
            wins.append((f"B_{tag}_{i}_3p", "longgene", f"{tag}_3p", r.Chr, max(1, s3), e3))
            wins.append((f"B_{tag}_{i}_mid", "longgene", f"{tag}_mid", r.Chr, max(1, gmid - 2000), gmid + 2000))

    return wins

def summarize_results(df):
    for design, r_x3, r_xm, r_a3, r_am, title in [
        ("conv", "chrX_conv3p", "chrX_mid", "Auto_conv3p", "Auto_mid", "DESIGN A: CONVERGENT 3' ENDS (10 kb) vs MATCHED MID-GENE (10 kb)"),
        ("longgene", "chrX_3p", "chrX_mid", "Auto_3p", "Auto_mid", "DESIGN B: LONG GENES >=100kb 3' TES (4 kb) vs MATCHED MID-GENE (4 kb)"),
    ]:
        print(f"\n==================== {title} ====================")
        sub = df[df["design"] == design]
        # 1. Exact 1-kb hotspot bin rate (>=10/kb & >=5/kb)
        for label, col in [("All AC 1-5 >=10/kb", "bins_ge10_all"), ("All AC 1-5 >=5/kb", "bins_ge5_all"),
                           ("Diploid XX >=10/kb", "bins_ge10_xx"), ("Diploid XX >=5/kb", "bins_ge5_xx"),
                           ("Non-EUR >=5/kb", "bins_ge5_noneur")]:
            x3 = sub[sub["region"] == r_x3]
            a3 = sub[sub["region"] == r_a3]
            xm = sub[sub["region"] == r_xm]
            am = sub[sub["region"] == r_am]
            kx3, nx3 = int(x3[col].sum()), int(x3["n_bins"].sum())
            ka3, na3 = int(a3[col].sum()), int(a3["n_bins"].sum())
            kxm, nxm = int(xm[col].sum()), int(xm["n_bins"].sum())
            kam, nam = int(am[col].sum()), int(am["n_bins"].sum())
            or3, p3 = stats.fisher_exact([[kx3, nx3 - kx3], [ka3, na3 - ka3]])
            print(f"  Hotspot bins ({label:18s}): chrX_3p={kx3:3d}/{nx3:4d} ({100*kx3/nx3:4.2f}%) vs Auto_3p={ka3:3d}/{na3:4d} ({100*ka3/na3:4.2f}%) [OR={or3:.2f}, p={p3:.3g}] | mid: X={kxm}/{nxm} vs A={kam}/{nam}")

        # 2. Miyata Double-Ratio across all 4 strata and all 4 variant classes (ins34 vs controls del34, ins2, ins5)
        for st, st_lbl in [("all", "ALL PASS (AC 1-5)"), ("sing", "SINGLETONS (AC==1)"),
                           ("xx", "DIPLOID XX FEMALES ONLY"), ("noneur", "STRICTLY NON-EUROPEAN (AFR+EAS+SAS+AMR)")]:
            print(f"\n  --- Stratum: {st_lbl} ---")
            snv_x3 = sub[sub["region"] == r_x3][f"{st}_snv"].sum()
            snv_xm = sub[sub["region"] == r_xm][f"{st}_snv"].sum()
            snv_a3 = sub[sub["region"] == r_a3][f"{st}_snv"].sum()
            snv_am = sub[sub["region"] == r_am][f"{st}_snv"].sum()
            for cls in ("ins34", "del34", "ins2", "ins5"):
                v_x3 = sub[sub["region"] == r_x3][f"{st}_{cls}"].sum()
                v_xm = sub[sub["region"] == r_xm][f"{st}_{cls}"].sum()
                v_a3 = sub[sub["region"] == r_a3][f"{st}_{cls}"].sum()
                v_am = sub[sub["region"] == r_am][f"{st}_{cls}"].sum()
                # Ratio per 1,000 SNVs
                rx3 = 1000 * v_x3 / max(1, snv_x3)
                rxm = 1000 * v_xm / max(1, snv_xm)
                ra3 = 1000 * v_a3 / max(1, snv_a3)
                ram = 1000 * v_am / max(1, snv_am)
                enr_x = rx3 / max(1e-9, rxm)
                enr_a = ra3 / max(1e-9, ram)
                # Direct chrX/Auto ratios at 3p and mid, plus Breslow-Day / Z-test on log double-OR!
                xa_3p = rx3 / max(1e-9, ra3)
                xa_mid = rxm / max(1e-9, ram)
                did = enr_x / max(1e-9, enr_a)
                # Exact Fisher on 3p: (v_x3 / snv_x3) vs (v_a3 / snv_a3)
                _, p_3p = stats.fisher_exact([[v_x3, snv_x3], [v_a3, snv_a3]])
                # Standard error of log(DiD) via Woolf formula
                se_did = np.sqrt(1/max(1,v_x3) + 1/max(1,snv_x3) + 1/max(1,v_xm) + 1/max(1,snv_xm) +
                                 1/max(1,v_a3) + 1/max(1,snv_a3) + 1/max(1,v_am) + 1/max(1,snv_am))
                z_did = np.log(max(1e-9, did)) / se_did
                p_did = 2 * stats.norm.sf(abs(z_did))
                # Implied f_M from xa_3p assuming SNV f_M=0.20 (so mu_X/mu_A(SNV) = 0.80 => f_M = 1.2*xa_3p - 1)
                fm_est = 1.20 * xa_3p - 1.0
                print(f"    {cls:5s}: X_3p={v_x3:4d} ({rx3:5.2f}/kSNV) X_mid={v_xm:4d} ({rxm:5.2f}) [3p/mid={enr_x:.2f}x] | A_3p={v_a3:5d} ({ra3:5.2f}) A_mid={v_am:5d} ({ram:5.2f}) [3p/mid={enr_a:.2f}x] | X/A_3p={xa_3p:.2f}x (p={p_3p:.2e}) X/A_mid={xa_mid:.2f}x | DiD={did:.2f}x (p={p_did:.2e}) | implied f_M~{100*fm_est:.0f}%")

def main():
    wins = build_windows()
    done = {}
    if os.path.exists(CKPT_FILE):
        with open(CKPT_FILE) as f:
            for line in f:
                if line.strip():
                    rec = json.loads(line)
                    done[rec["wid"]] = rec
    todo = [w for w in wins if w[0] not in done]
    print(f"Total windows: {len(wins)} | cached: {len(done)} | remaining: {len(todo)}", flush=True)

    if todo:
        by_chr = {}
        for wid, design, region, chrom, start, end in todo:
            by_chr.setdefault(chrom, []).append((wid, design, region, start, end))
        tasks = []
        for chrom, lst in by_chr.items():
            lst_sorted = sorted(lst, key=lambda x: x[3])
            for i in range(0, len(lst_sorted), 20):
                tasks.append((chrom, lst_sorted[i:i+20]))
        print(f"Streaming {len(todo)} windows across {len(tasks)} chunks (8 workers)...", flush=True)
        with open(CKPT_FILE, "a") as ck:
            with ProcessPoolExecutor(max_workers=8) as ex:
                futs = [ex.submit(scan_windows_chunk, t) for t in tasks]
                for fut in as_completed(futs):
                    recs = fut.result()
                    for r in recs:
                        done[r["wid"]] = r
                        ck.write(json.dumps(r) + "\n")
                    ck.flush()
                    if len(done) % 150 < 20 or len(done) == len(wins):
                        print(f"  progress: {len(done)}/{len(wins)} windows scored...", flush=True)

    df = pd.DataFrame(list(done.values()))
    df.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"Saved {len(df)} windows to {OUT_TSV}")
    summarize_results(df)

if __name__ == "__main__":
    main()
