#!/usr/bin/env python3
"""
Step 4: Extract ALL non-Icelandic WGS 3-4 bp (and 2, 5 bp) insertions from denovo-db v1.8
(SSC + non-SSC, strictly excluding Icelandic PMID 28959963!), classify exact dup_unrepeated
using Ensembl GRCh38 ±25 bp flanking sequences, and save clean independent replication tables.
"""
import os, gzip, json, time, requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
DDB = f"{BASE}/data/denovodb_v18/v.1.8_files"
OUT = f"{BASE}/results/denovodb_independent_ins34.tsv"

# Strictly exclude Icelandic PMIDs (28959963 = Jonsson 2017; 22914163 = Kong 2012)
EXCLUDE_PMIDS = {"28959963", "22914163"}
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}

rows = []
seen = set()
for fn in ["denovo-db_1.8_ssc.annotated.final.tab.gz", "denovo-db_1.8_not_ssc.annotated.final.tab.gz"]:
    with gzip.open(f"{DDB}/{fn}", "rt") as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            p = line.split("\t")
            chrom, pos, ref, alt, sample, sex, pmid, pheno = p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7]
            seq_type = p[13]
            if seq_type != "genome":
                continue
            if pmid in EXCLUDE_PMIDS:
                continue
            if chrom not in AUTOSOMES:
                continue
            if len(ref) == 1 and len(alt) in (4, 5):
                key = (chrom, pos, ref, alt, sample, pmid)
                if key in seen:
                    continue
                seen.add(key)
                gnomad_af = p[49] if len(p) > 49 else "-"
                rows.append({
                    "Chr": chrom, "pos": int(pos), "Ref": ref, "Alt": alt,
                    "dlen": len(alt) - 1, "sample": sample, "pmid": pmid,
                    "pheno": pheno, "gnomad_af": gnomad_af, "source_file": fn
                })

df = pd.DataFrame(rows)
print(f"Extracted {len(df)} non-Icelandic autosomal WGS 3-4 bp insertions")
print("By PMID:\n", df["pmid"].value_counts().head(10))

# Fetch ±25 bp GRCh38 flanks from Ensembl (reusing Palsson cache if overlapping!)
CACHE = f"{BASE}/results/hg38_flanks_denovodb_ins34.json"
seq_map = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
pal_cache = f"{BASE}/results/hg38_flanks_palsson_ins2to6.json"
if os.path.exists(pal_cache):
    seq_map.update(json.load(open(pal_cache)))

uniq_loci = df[["Chr", "pos"]].drop_duplicates().reset_index(drop=True)
missing = []
for r in uniq_loci.itertuples(index=False):
    k = f"{r.Chr}:{r.pos}"
    if k not in seq_map:
        c = r.Chr.replace("chr", "")
        missing.append((k, f"{c}:{max(1, int(r.pos)-25)}..{int(r.pos)+25}:1"))

print(f"Unique loci: {len(uniq_loci)}, need to fetch: {len(missing)}")

def fetch_batch(batch):
    regions = [reg for _, reg in batch]
    for attempt in range(5):
        try:
            r = requests.post(
                "https://rest.ensembl.org/sequence/region/human",
                headers={"Content-Type": "application/json", "Accept": "application/json"},
                json={"regions": regions},
                timeout=30,
            )
            if r.status_code == 200:
                return {k: item.get("seq", "") for (k, _), item in zip(batch, r.json())}
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return {}

batches = [missing[i:i+50] for i in range(0, len(missing), 50)]
done = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    for res in ex.map(fetch_batch, batches):
        seq_map.update(res)
        done += 1
        if done % 25 == 0 or done == len(batches):
            print(f"  Batch {done}/{len(batches)}")

with open(CACHE, "w") as f:
    json.dump(seq_map, f)

def classify(r):
    seq = seq_map.get(f"{r.Chr}:{r.pos}", "").upper()
    if len(seq) != 51:
        return "missing", 0, "", False
    ref_ok = (seq[25] == str(r.Ref).upper())
    ins_seq = str(r.Alt)[1:].upper()
    L = len(ins_seq)
    left_flank, right_flank = seq[:26], seq[26:]
    boundary_dup = False
    best_copies = 0
    best_motif = ins_seq
    for k in range(L + 1):
        P = left_flank[26-k:] if k > 0 else ""
        S = right_flank[:L-k] if (L - k) > 0 else ""
        if ins_seq == S + P:
            boundary_dup = True
            M = P + S
            pos_r = 26 - k
            cr = 0
            while seq[pos_r + cr*L : pos_r + (cr+1)*L] == M:
                cr += 1
            cl = 0
            while pos_r - (cl+1)*L >= 0 and seq[pos_r - (cl+1)*L : pos_r - cl*L] == M:
                cl += 1
            if cr + cl > best_copies:
                best_copies = cr + cl
                best_motif = M
    is_sub = any(L % p == 0 and best_motif == best_motif[:p]*(L//p) for p in range(1, L))
    if not boundary_dup:
        cat = "non_dup"
    elif best_copies == 1 and not is_sub:
        cat = "dup_unrepeated"
    elif best_copies == 1:
        cat = "dup_unrepeated_subperiodic"
    else:
        cat = "dup_existing_repeat"
    return cat, best_copies, best_motif, ref_ok

res = [classify(r) for r in df.itertuples(index=False)]
df["dup_cat"] = [x[0] for x in res]
df["pre_copies"] = [x[1] for x in res]
df["motif"] = [x[2] for x in res]
df["ref_ok"] = [x[3] for x in res]

df.to_csv(OUT, sep="\t", index=False)
print(f"\nSaved {OUT}. ref_ok={df['ref_ok'].mean():.4f}")
print("\n=== Classification by PMID ===")
print(pd.crosstab(df["pmid"], df["dup_cat"]))
