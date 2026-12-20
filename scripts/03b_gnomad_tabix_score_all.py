#!/usr/bin/env python3
"""
Step 3b (ProcessPoolExecutor + as_completed, 100% libcurl-safe on macOS):
Exact gnomAD v4.1.1 genome site scoring via pysam.TabixFile directly from GCS.
"""
import os, time, json, urllib.request, pysam
import pandas as pd
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
TBI_DIR = f"{BASE}/results/tbi_cache"

def scan_window(tbx, chrom, start, stop, query_pos=None, query_ref=None, query_alt=None):
    in_gnomad = False
    exact_ac = 0
    n_ins34 = 0
    n_ins34_non_self = 0
    n_ins2 = 0
    n_ins5 = 0
    n_del34 = 0
    n_snv = 0
    try:
        it = tbx.fetch(chrom, max(0, start), stop)
    except Exception:
        return dict(in_gnomad=False, exact_ac=0, n_ins34=0, n_ins34_non_self=0, n_ins2=0, n_ins5=0, n_del34=0, n_snv=0)
    for line in it:
        p = line.split("\t", 8)
        vp = int(p[1])
        vr, va, flt, info = p[3], p[4], p[6], p[7]
        ac = 0
        idx = info.find("AC=")
        if idx == 0 or (idx > 0 and info[idx-1] == ";"):
            end = info.find(";", idx)
            try:
                ac = int(info[idx+3:end] if end != -1 else info[idx+3:])
            except ValueError:
                ac = 0
        is_self = (query_pos is not None and vp == query_pos and vr == query_ref and va == query_alt)
        if is_self and ac > 0:
            in_gnomad = True
            exact_ac = ac
        if flt != "PASS" or not (1 <= ac <= 5):
            continue
        lr, la = len(vr), len(va)
        if lr == 1 and la == 1:
            n_snv += 1
        elif lr == 1 and la in (4, 5):
            n_ins34 += 1
            if not is_self:
                n_ins34_non_self += 1
        elif lr == 1 and la == 3:
            n_ins2 += 1
        elif lr == 1 and la == 6:
            n_ins5 += 1
        elif la == 1 and lr in (4, 5):
            n_del34 += 1
    return dict(
        in_gnomad=in_gnomad, exact_ac=exact_ac,
        n_ins34=n_ins34, n_ins34_non_self=n_ins34_non_self,
        n_ins2=n_ins2, n_ins5=n_ins5, n_del34=n_del34, n_snv=n_snv,
    )

def run_chunk(item):
    chrom, rows = item
    os.chdir(TBI_DIR)
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    tbi = f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
    out = {}
    for attempt in range(3):
        try:
            tbx = pysam.TabixFile(url, index=tbi)
            for c, pos, ref, alt in rows:
                key = f"{c}:{pos}:{ref}:{alt}"
                w = scan_window(tbx, chrom, pos - 500, pos + 500, pos, ref, alt)
                fl = scan_window(tbx, chrom, pos + 49500, pos + 50500)
                w["flank_ins34"] = fl["n_ins34"]
                w["flank_snv"] = fl["n_snv"]
                out[key] = w
            tbx.close()
            return out
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return out

if __name__ == "__main__":
    os.makedirs(TBI_DIR, exist_ok=True)
    os.chdir(TBI_DIR)
    for c in range(1, 23):
        chrom = f"chr{c}"
        fname = f"gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
        if not os.path.exists(fname) or os.path.getsize(fname) < 1000:
            urllib.request.urlretrieve(
                f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/{fname}", fname
            )

    pal = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
    pal_u = pal[(pal["dup_cat"] == "dup_unrepeated") & (pal["dlen"].isin([2, 3, 4, 5, 6]))].copy()
    ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
    ddb_u = ddb[ddb["dup_cat"] == "dup_unrepeated"].copy()

    loci_df = pd.concat([
        pal_u[["Chr", "pos", "Ref", "Alt"]],
        ddb_u[["Chr", "pos", "Ref", "Alt"]],
    ], ignore_index=True).drop_duplicates().sort_values(["Chr", "pos"]).reset_index(drop=True)

    CACHE = f"{BASE}/results/gnomad_v41_tabix_scores.json"
    all_res = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

    chunks = []
    for chrom, sub in loci_df.groupby("Chr"):
        rows = [(r.Chr, int(r.pos), r.Ref, r.Alt) for r in sub.itertuples(index=False)
                if f"{r.Chr}:{int(r.pos)}:{r.Ref}:{r.Alt}" not in all_res]
        for i in range(0, len(rows), 15):
            chunks.append((chrom, rows[i:i+15]))

    print(f"Total loci: {len(loci_df)}, cached: {len(all_res)}, chunks (15 loci each): {len(chunks)}", flush=True)

    t0 = time.time()
    done = 0
    with ProcessPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(run_chunk, ch) for ch in chunks]
        for fut in as_completed(futs):
            res = fut.result()
            all_res.update(res)
            done += 1
            if done % 10 == 0 or done == len(chunks):
                print(f"  Chunks {done}/{len(chunks)} ({len(all_res)}/{len(loci_df)} loci) in {time.time()-t0:.1f}s", flush=True)
                with open(CACHE, "w") as f:
                    json.dump(all_res, f)

    with open(CACHE, "w") as f:
        json.dump(all_res, f)

    def attach(df_in):
        df_out = df_in.copy()
        keys = df_out["Chr"] + ":" + df_out["pos"].astype(str) + ":" + df_out["Ref"] + ":" + df_out["Alt"]
        for col in ["in_gnomad", "exact_ac", "n_ins34", "n_ins34_non_self", "n_ins2", "n_ins5", "n_del34", "n_snv", "flank_ins34", "flank_snv"]:
            df_out[col] = keys.map(lambda k: all_res.get(k, {}).get(col))
        return df_out

    pal_scored = attach(pal_u)
    ddb_scored = attach(ddb_u)
    pal_scored.to_csv(f"{BASE}/results/palsson_dup_gnomad_scored.tsv", sep="\t", index=False)
    ddb_scored.to_csv(f"{BASE}/results/denovodb_dup_gnomad_scored.tsv", sep="\t", index=False)

    print("\n================ PALSSON 2024 (ICELAND) SUMMARY ================")
    for Lset, label in [([3, 4], "3-4 bp"), ([3], "3 bp"), ([4], "4 bp"), ([5], "5 bp"), ([2], "2 bp"), ([6], "6 bp")]:
        sub = pal_scored[pal_scored["dlen"].isin(Lset)].drop_duplicates(subset=["Chr", "pos", "Alt"])
        print(f"\n--- {label} (unique={len(sub)}) by gnomAD 1kb PASS rare 3-4bp ins (EXCLUDING SELF) ---")
        for name, mask in [
            ("Background (0-4)", sub["n_ins34_non_self"] <= 4),
            ("Moderate (5-9)", (sub["n_ins34_non_self"] >= 5) & (sub["n_ins34_non_self"] <= 9)),
            ("Hotspot (>=10)", sub["n_ins34_non_self"] >= 10),
            ("Strong Hotspot (>=15)", sub["n_ins34_non_self"] >= 15),
            ("Hotspot (>=10) & NOT in gnomAD", (sub["n_ins34_non_self"] >= 10) & (~sub["in_gnomad"])),
        ]:
            g = sub[mask]
            m = (g["mut_orig"] == "mother").sum()
            p = (g["mut_orig"] == "father").sum()
            u = (g["mut_orig"] == "unknown").sum()
            ma = g[g["mut_orig"] == "mother"]["mat_age"].mean()
            pa = g[g["mut_orig"] == "father"]["pat_age"].mean()
            print(f"  {name:32s}: n={len(g):3d} | M={m:2d} P={p:3d} U={u:3d} | M%={100*m/(m+p+1e-9):5.1f}% | matAge(M)={ma:5.2f} patAge(P)={pa:5.2f}")

    print("\n================ INDEPENDENT NON-ICELANDIC REPLICATION (denovo-db v1.8) ================")
    for pmid, name in [(30545852, "SSC An 2018"), (28965761, "SSC Turner 2017"), (28263302, "MSSNG Yuen 2017"), (36054329, "1000G Ng 2022")]:
        sub = ddb_scored[ddb_scored["pmid"] == pmid].drop_duplicates(subset=["Chr", "pos", "Alt"])
        q10 = (sub["n_ins34_non_self"] >= 10).sum()
        f10 = (sub["flank_ins34"] >= 10).sum()
        q10_novel = ((sub["n_ins34_non_self"] >= 10) & (~sub["in_gnomad"])).sum()
        print(f"  {name:18s} (n={len(sub):3d}): hotspot>=10: {q10:3d} ({100*q10/len(sub):4.1f}%) vs +50kb flank: {f10:2d} ({100*f10/len(sub):4.1f}%) | ratio={(q10/(f10+1e-9)):5.1f}x | novel & >=10: {q10_novel}")
