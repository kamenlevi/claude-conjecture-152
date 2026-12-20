#!/usr/bin/env python3
"""
Step 3: Query gnomAD v4.1.1 GraphQL API in a 1 kb window (±500 bp) around every
unique autosomal 3-bp, 4-bp, 5-bp, and 6-bp dup_unrepeated site in Palsson 2024.
Also records whether the exact variant is already present in gnomAD v4 genomes,
and counts PASS rare (AC 1-5) 3-4 bp insertions, 3-4 bp deletions, and SNVs in the window.
"""
import os, time, json, requests
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
ins = pd.read_csv(f"{BASE}/results/palsson_ins_2to6_classified.tsv", sep="\t")
u = ins[(ins["dup_cat"] == "dup_unrepeated") & (ins["dlen"].isin([2, 3, 4, 5, 6]))].copy()

uniq = u[["Chr", "pos", "Ref", "Alt", "dlen"]].drop_duplicates().reset_index(drop=True)
print(f"Total unique 2-6 bp dup_unrepeated sites to query in gnomAD v4: {len(uniq)}")
print(uniq["dlen"].value_counts().sort_index().to_dict())

CACHE = f"{BASE}/results/gnomad_v4_1kb_palsson_dup.json"
if os.path.exists(CACHE):
    gmap = json.load(open(CACHE))
else:
    gmap = {}

QUERY = """
query RegionVars($chrom: String!, $start: Int!, $stop: Int!) {
  region(chrom: $chrom, start: $start, stop: $stop, reference_genome: GRCh38) {
    variants(dataset: gnomad_r4) {
      pos
      ref
      alt
      genome { ac filters }
    }
  }
}
"""

# Also fetch 1kb sequence? No, first get exact gnomAD counts (all PASS AC 1-5 3-4bp ins, 2bp ins, 5bp ins, 3-4bp del, SNVs, and exact match)
# Note: in a real 3-4 bp dup hotspot (like chr3:41240500 which had 80 rare 3-4bp insertions in 2kb!),
# PASS AC 1-5 3-4bp insertions cleanly separates hotspots from background (where expected count in 1kb is ~0.2!).
# Even better: store the list of PASS AC 1-5 3-4bp insertions (pos, ref, alt, ac) so we can ALSO verify exact dup_unrepeated on every candidate hotspot!

todo = []
for r in uniq.itertuples(index=False):
    key = f"{r.Chr}:{r.pos}:{r.Ref}:{r.Alt}"
    if key not in gmap:
        todo.append((key, r.Chr.replace("chr", ""), int(r.pos), r.Ref, r.Alt))

print(f"Remaining to query: {len(todo)}")

session = requests.Session()
session.headers.update({"Content-Type": "application/json", "User-Agent": "Conjecture152Audit/1.0"})

def query_one(item):
    key, chrom, pos, ref, alt = item
    start = max(1, pos - 500)
    stop = pos + 500
    for attempt in range(5):
        try:
            r = session.post(
                "https://gnomad.broadinstitute.org/api",
                json={"query": QUERY, "variables": {"chrom": chrom, "start": start, "stop": stop}},
                timeout=25,
            )
            if r.status_code == 200:
                d = r.json()
                if "errors" in d or not d.get("data") or not d["data"].get("region"):
                    time.sleep(1.0 * (attempt + 1))
                    continue
                vs = d["data"]["region"]["variants"]
                in_gnomad = False
                exact_ac = 0
                rare_ins34_pass = []
                rare_ins34_all = 0
                rare_ins2_pass = 0
                rare_ins5_pass = 0
                rare_del34_pass = 0
                rare_snv_pass = 0
                for v in vs:
                    g = v.get("genome")
                    if not g or g.get("ac") is None:
                        continue
                    ac = g["ac"]
                    is_pass = (len(g.get("filters") or []) == 0)
                    vr, va, vp = v["ref"], v["alt"], v["pos"]
                    if vp == pos and vr == ref and va == alt and ac > 0:
                        in_gnomad = True
                        exact_ac = ac
                    if 1 <= ac <= 5:
                        lr, la = len(vr), len(va)
                        if lr == 1 and la == 1 and is_pass:
                            rare_snv_pass += 1
                        elif lr == 1 and la in (4, 5):
                            rare_ins34_all += 1
                            if is_pass:
                                rare_ins34_pass.append((vp, vr, va, ac))
                        elif lr == 1 and la == 3 and is_pass:
                            rare_ins2_pass += 1
                        elif lr == 1 and la == 6 and is_pass:
                            rare_ins5_pass += 1
                        elif la == 1 and lr in (4, 5) and is_pass:
                            rare_del34_pass += 1
                return key, {
                    "in_gnomad": in_gnomad,
                    "exact_ac": exact_ac,
                    "n_ins34_pass": len(rare_ins34_pass),
                    "n_ins34_all": rare_ins34_all,
                    "n_ins2_pass": rare_ins2_pass,
                    "n_ins5_pass": rare_ins5_pass,
                    "n_del34_pass": rare_del34_pass,
                    "n_snv_pass": rare_snv_pass,
                    "ins34_pass": rare_ins34_pass[:100],
                }
            elif r.status_code == 429:
                time.sleep(3.0 * (attempt + 1))
            else:
                time.sleep(1.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return key, None

done = 0
failed = 0
with ThreadPoolExecutor(max_workers=4) as ex:
    for k, val in ex.map(query_one, todo):
        if val is not None:
            gmap[k] = val
        else:
            failed += 1
        done += 1
        if done % 100 == 0 or done == len(todo):
            print(f"  Queried {done}/{len(todo)} (ok={len(gmap)}, failed={failed})")
            with open(CACHE, "w") as f:
                json.dump(gmap, f)

with open(CACHE, "w") as f:
    json.dump(gmap, f)

# Merge and print summary immediately!
u["key"] = u["Chr"] + ":" + u["pos"].astype(str) + ":" + u["Ref"] + ":" + u["Alt"]
u["in_gnomad"] = u["key"].map(lambda k: gmap.get(k, {}).get("in_gnomad"))
u["n_ins34_pass"] = u["key"].map(lambda k: gmap.get(k, {}).get("n_ins34_pass"))
u["n_ins34_all"] = u["key"].map(lambda k: gmap.get(k, {}).get("n_ins34_all"))
u["n_ins5_pass"] = u["key"].map(lambda k: gmap.get(k, {}).get("n_ins5_pass"))
u["n_del34_pass"] = u["key"].map(lambda k: gmap.get(k, {}).get("n_del34_pass"))
u["n_snv_pass"] = u["key"].map(lambda k: gmap.get(k, {}).get("n_snv_pass"))

OUT = f"{BASE}/results/palsson_dup_with_gnomad.tsv"
u.to_csv(OUT, sep="\t", index=False)
print(f"\nSaved {OUT}")

for Lset, label in [([3, 4], "3-4 bp"), ([3], "3 bp"), ([4], "4 bp"), ([5], "5 bp"), ([2], "2 bp"), ([6], "6 bp")]:
    sub = u[u["dlen"].isin(Lset)].drop_duplicates(subset=["Chr", "pos", "Alt"])
    print(f"\n=== {label} dup_unrepeated (unique sites={len(sub)}) by gnomAD 1kb rare 3-4bp ins count ===")
    for lo, hi in [(0, 2), (3, 4), (5, 9), (10, 19), (20, 9999)]:
        g = sub[(sub["n_ins34_pass"] >= lo) & (sub["n_ins34_pass"] <= hi)]
        vc = g["mut_orig"].value_counts().to_dict()
        m, f = vc.get("mother", 0), vc.get("father", 0)
        print(f"  gnomAD_1kb_ins34 in [{lo:2d},{hi:4d}]: n={len(g):3d} | M={m:2d}, P={f:3d}, U={vc.get('unknown',0):3d} | M%={100*m/(m+f+1e-9):5.1f}% | matAge(M)={g[g['mut_orig']=='mother']['mat_age'].mean():.2f}")
