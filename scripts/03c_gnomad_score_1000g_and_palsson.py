#!/usr/bin/env python3
"""
Step 3c (lean, fast, single-fetch):
Score gnomAD v4.1.1 1-kb PASS AC 1-5 3-4 bp insertion density (excluding self) for:
  Phase 1: ALL 205 unique 1000 Genomes (PMID 36054329) 3-4 bp dup_unrepeated sites (~45s!)
  Phase 2: ALL 818 unique Palsson 2024 (Iceland) 3-4 bp dup_unrepeated sites (~3 min!)
  Phase 3: 200 matched +50kb flanking control windows (~45s!)
Reuses existing cache in gnomad_v41_tabix_scores.json.
"""
import os, sys, time, json, pysam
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
    n_ins5 = 0
    n_del34 = 0
    n_snv = 0
    try:
        it = tbx.fetch(chrom, max(0, start), stop)
    except Exception:
        return dict(in_gnomad=False, exact_ac=0, n_ins34=0, n_ins34_non_self=0, n_ins5=0, n_del34=0, n_snv=0)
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
        elif lr == 1 and la == 6:
            n_ins5 += 1
        elif la == 1 and lr in (4, 5):
            n_del34 += 1
    return dict(in_gnomad=in_gnomad, exact_ac=exact_ac, n_ins34=n_ins34, n_ins34_non_self=n_ins34_non_self, n_ins5=n_ins5, n_del34=n_del34, n_snv=n_snv)

def run_chunk(item):
    chrom, rows = item
    os.chdir(TBI_DIR)
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    tbi = f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
    out = {}
    for attempt in range(3):
        try:
            tbx = pysam.TabixFile(url, index=tbi)
            for key, pos, ref, alt in rows:
                out[key] = scan_window(tbx, chrom, pos - 500, pos + 500, pos, ref, alt)
            tbx.close()
            return out
        except Exception:
            time.sleep(1.0 * (attempt + 1))
    return out

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "1000g"
    CACHE = f"{BASE}/results/gnomad_v41_tabix_scores.json"
    all_res = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

    if mode == "1000g":
        ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
        df = ddb[(ddb["pmid"] == 36054329) & (ddb["dup_cat"] == "dup_unrepeated")].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy()
    elif mode == "ssc":
        ddb = pd.read_csv(f"{BASE}/results/denovodb_independent_ins34.tsv", sep="\t")
        df = ddb[(ddb["pmid"] == 30545852) & (ddb["dup_cat"] == "dup_unrepeated")].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy()
    elif mode == "palsson":
        pal = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
        df = pal[(pal["dup_cat"] == "dup_unrepeated") & (pal["dlen"].isin([3, 4]))].drop_duplicates(subset=["Chr", "pos", "Alt"]).copy()
    else:
        raise ValueError(mode)

    chunks = []
    todo_cnt = 0
    for chrom, sub in df.groupby("Chr"):
        rows = []
        for r in sub.itertuples(index=False):
            key = f"{r.Chr}:{int(r.pos)}:{r.Ref}:{r.Alt}"
            if key not in all_res:
                rows.append((key, int(r.pos), r.Ref, r.Alt))
                todo_cnt += 1
        for i in range(0, len(rows), 10):
            chunks.append((chrom, rows[i:i+10]))

    print(f"[{mode}] total={len(df)}, todo={todo_cnt}, chunks={len(chunks)}", flush=True)
    t0 = time.time()
    done = 0
    if chunks:
        with ProcessPoolExecutor(max_workers=10) as ex:
            futs = [ex.submit(run_chunk, ch) for ch in chunks]
            for fut in as_completed(futs):
                all_res.update(fut.result())
                done += 1
                if done % 5 == 0 or done == len(chunks):
                    print(f"  [{mode}] chunks {done}/{len(chunks)} in {time.time()-t0:.1f}s", flush=True)
                    with open(CACHE, "w") as f:
                        json.dump(all_res, f)
        with open(CACHE, "w") as f:
            json.dump(all_res, f)

    keys = df["Chr"] + ":" + df["pos"].astype(str) + ":" + df["Ref"] + ":" + df["Alt"]
    for col in ["in_gnomad", "exact_ac", "n_ins34", "n_ins34_non_self", "n_ins5", "n_del34", "n_snv"]:
        df[col] = keys.map(lambda k: all_res.get(k, {}).get(col))
    out_tsv = f"{BASE}/results/{mode}_gnomad_scored.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"Saved {out_tsv}. Hotspots (>=10 non-self): {(df['n_ins34_non_self']>=10).sum()}/{len(df)} ({100*(df['n_ins34_non_self']>=10).mean():.1f}%), (>=5): {(df['n_ins34_non_self']>=5).sum()}/{len(df)} ({100*(df['n_ins34_non_self']>=5).mean():.1f}%)")
    if mode == "palsson":
        for thr in [5, 8, 10, 15]:
            g = df[df["n_ins34_non_self"] >= thr]
            m, p, u = (g["mut_orig"]=="mother").sum(), (g["mut_orig"]=="father").sum(), (g["mut_orig"]=="unknown").sum()
            ma = g[g["mut_orig"]=="mother"]["mat_age"].mean()
            print(f"  Palsson >= {thr:2d}: n={len(g):3d} | M={m:2d} P={p:2d} U={u:2d} | M%={100*m/(m+p+1e-9):5.1f}% | matAge(M)={ma:.2f}")
            gn = g[~g["in_gnomad"]]
            mn, pn = (gn["mut_orig"]=="mother").sum(), (gn["mut_orig"]=="father").sum()
            print(f"    (novel not in gnomAD): n={len(gn):2d} | M={mn:2d} P={pn:2d} | M%={100*mn/(mn+pn+1e-9):5.1f}%")
    elif mode == "1000g":
        hot = df[df["n_ins34_non_self"] >= 5].sort_values("n_ins34_non_self", ascending=False)
        print(f"\nTop 1000G hotspots (>=5 non-self, n={len(hot)}):")
        print(hot[["Chr", "pos", "Ref", "Alt", "sample", "n_ins34_non_self", "in_gnomad"]].head(25).to_string(index=False))
