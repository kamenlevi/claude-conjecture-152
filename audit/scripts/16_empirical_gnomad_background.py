#!/usr/bin/env python3
"""
Fix 1 (audit): EMPIRICAL gnomAD v4.1.1 hotspot background.

The original manuscript tested SSC / 1000G hotspot fractions against an ASSUMED 0.5% background
(scripts/12_verify_all_numbers.py, binomtest(..., 0.005, alternative="greater")), while the only
measured control was 0/150 +50 kb flanking windows (95% upper bound ~2%).

Here we measure the background directly: random samples of de novo SNVs from the SAME cohorts
(denovo-db v1.8 SSC An 2018, MSSNG Yuen 2017, 1000G Ng 2022; Palsson 2025 for Iceland) are scored
with the IDENTICAL 1-kb gnomAD Tabix window used for the duplications (scan_window copied verbatim
from scripts/03c_gnomad_score_1000g_and_palsson.py). The fraction of DNM SNVs that land in
>=10/kb (and >=5/kb) rare 3-4 bp insertion windows is the empirical null for "a de novo mutation
falls in a hotspot".

Usage:  python 16_empirical_gnomad_background.py [N_PER_COHORT=500] [WORKERS=8]
Output: audit/results/gnomad_background_snv_scored.tsv (+ incremental JSON cache)
"""
import os, sys, gzip, json, time
import numpy as np
import pandas as pd
import pysam
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
TBI_DIR = f"{BASE}/results/tbi_cache"
DDB = f"{BASE}/data/denovodb_v18/v.1.8_files"
PALSSON_DNMS = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv"
CACHE = f"{FIX}/results/gnomad_bg_cache.json"
OUT = f"{FIX}/results/gnomad_background_snv_scored.tsv"

N_PER = int(sys.argv[1]) if len(sys.argv) > 1 else 500
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 8
SEED = 152
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
COHORTS = {"30545852": "SSC_An2018", "28263302": "MSSNG_Yuen2017", "36054329": "1000G_Ng2022"}
EXCLUDE_PMIDS = {"28959963", "22914163"}


# ---- verbatim copy of scan_window from scripts/03c (so the null uses the identical window/filters) ----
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
        return None  # CHANGED vs 03c: signal failure instead of silently returning zeros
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
    return dict(in_gnomad=in_gnomad, exact_ac=exact_ac, n_ins34=n_ins34, n_ins34_non_self=n_ins34_non_self,
                n_ins5=n_ins5, n_del34=n_del34, n_snv=n_snv)


def run_chunk(item):
    chrom, rows = item
    os.chdir(TBI_DIR)
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    tbi = f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi"
    out = {}
    for attempt in range(4):
        try:
            tbx = pysam.TabixFile(url, index=tbi)
            for key, pos, ref, alt in rows:
                if key in out:
                    continue
                r = scan_window(tbx, chrom, pos - 500, pos + 500, pos, ref, alt)
                if r is not None:
                    out[key] = r
            tbx.close()
            if len(out) == len(rows):
                return out
        except Exception:
            pass
        time.sleep(1.5 * (attempt + 1))
    return out  # partial; missing keys are reported, never silently zero-filled


def sample_ddb_snvs():
    rows = []
    for fn in ["denovo-db_1.8_ssc.annotated.final.tab.gz", "denovo-db_1.8_not_ssc.annotated.final.tab.gz"]:
        with gzip.open(f"{DDB}/{fn}", "rt") as f:
            f.readline()
            for line in f:
                p = line.split("\t", 15)
                chrom, pos, ref, alt, sample, pmid, seq_type = p[0], p[1], p[2], p[3], p[4], p[6], p[13]
                if seq_type != "genome" or pmid in EXCLUDE_PMIDS or pmid not in COHORTS or chrom not in AUTOSOMES:
                    continue
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    rows.append((chrom, int(pos), ref, alt, sample, COHORTS[pmid]))
    df = pd.DataFrame(rows, columns=["Chr", "pos", "Ref", "Alt", "sample", "cohort"]).drop_duplicates(["Chr", "pos", "Alt"])
    print("denovo-db genome SNVs available per cohort (unique Chr,pos,Alt):")
    print(df["cohort"].value_counts().to_string())
    out = []
    for c, g in df.groupby("cohort"):
        out.append(g.sample(n=min(N_PER, len(g)), random_state=SEED))
    return pd.concat(out)


def sample_palsson_snvs():
    d = pd.read_csv(PALSSON_DNMS, sep="\t", comment="#")
    d = d[(d["Ref"].str.len() == 1) & (d["Alt"].str.len() == 1) & d["Chr"].isin(AUTOSOMES)]
    d = d.drop_duplicates(["Chr", "pos", "Alt"])
    print(f"Palsson autosomal SNVs available: {len(d)}")
    s = d.sample(n=N_PER, random_state=SEED)[["Chr", "pos", "Ref", "Alt", "pid", "mut_orig"]].rename(columns={"pid": "sample"})
    s["cohort"] = "Iceland_Palsson2025"
    return s


if __name__ == "__main__":
    df = pd.concat([sample_ddb_snvs(), sample_palsson_snvs()], ignore_index=True)
    df["key"] = df["Chr"] + ":" + df["pos"].astype(str) + ":" + df["Ref"] + ":" + df["Alt"]
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    todo = df[~df["key"].isin(cache)]
    chunks = []
    for chrom, sub in todo.groupby("Chr"):
        rows = [(r.key, int(r.pos), r.Ref, r.Alt) for r in sub.itertuples(index=False)]
        for i in range(0, len(rows), 10):
            chunks.append((chrom, rows[i:i + 10]))
    print(f"total={len(df)} todo={len(todo)} chunks={len(chunks)} workers={WORKERS}", flush=True)
    t0 = time.time()
    if chunks:
        with ProcessPoolExecutor(max_workers=WORKERS) as ex:
            futs = [ex.submit(run_chunk, ch) for ch in chunks]
            for i, fut in enumerate(as_completed(futs), 1):
                cache.update(fut.result())
                if i % 10 == 0 or i == len(chunks):
                    print(f"  chunks {i}/{len(chunks)} in {time.time()-t0:.0f}s", flush=True)
                    json.dump(cache, open(CACHE, "w"))
        json.dump(cache, open(CACHE, "w"))
    for col in ["in_gnomad", "n_ins34", "n_ins34_non_self", "n_ins5", "n_del34", "n_snv"]:
        df[col] = df["key"].map(lambda k: cache.get(k, {}).get(col))
    missing = df["n_ins34_non_self"].isna().sum()
    print(f"Missing (failed fetch) windows: {missing}")
    df.to_csv(OUT, sep="\t", index=False)
    print(f"Saved {OUT}")
    for c, g in df.dropna(subset=["n_ins34_non_self"]).groupby("cohort"):
        print(f"  {c:22s} n={len(g):4d} | >=10/kb: {(g.n_ins34_non_self>=10).sum():3d} ({100*(g.n_ins34_non_self>=10).mean():.2f}%) "
              f"| >=5/kb: {(g.n_ins34_non_self>=5).sum():3d} ({100*(g.n_ins34_non_self>=5).mean():.2f}%) | mean SNV/kb {g.n_snv.mean():.1f}")
