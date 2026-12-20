#!/usr/bin/env python3
"""
Step 1: Fetch hg38 flanking sequences (±25 bp) for all autosomal 2-6 bp insertions
in Palsson et al. 2024/2025 (Zenodo 14025565) and classify exact tandem duplications
(previously unrepeated vs pre-existing tandem repeats).
"""
import os, time, json, requests
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
PALSSON = f"{BASE}/data/palsson_2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
OUT = f"{BASE}/results/palsson_ins_2to6_classified.tsv"

df = pd.read_csv(f"{PALSSON}/DNMs/dnms.tsv", sep="\t", comment="#")
pinfo = pd.read_csv(f"{PALSSON}/cohort/proband.info.tsv", sep="\t", comment="#")
mat_age = pinfo[pinfo["ptype"] == "M"].set_index("pid")["paab"]
pat_age = pinfo[pinfo["ptype"] == "P"].set_index("pid")["paab"]
mat_onco = pinfo[pinfo["ptype"] == "M"].set_index("pid")["oNCOs"]
pat_onco = pinfo[pinfo["ptype"] == "P"].set_index("pid")["oNCOs"]

# Proband phasing completeness (fraction of DNMs traced to mother or father)
phased_rate = df.groupby("pid")["mut_orig"].apply(lambda s: (s != "unknown").mean())

autosomes = {f"chr{i}" for i in range(1, 23)}
df["ref_len"] = df["Ref"].astype(str).str.len()
df["alt_len"] = df["Alt"].astype(str).str.len()
df["dlen"] = df["alt_len"] - df["ref_len"]

ins = df[df["Chr"].isin(autosomes) & (df["ref_len"] == 1) & (df["dlen"].between(2, 6))].copy().reset_index(drop=True)
ins["mat_age"] = ins["pid"].map(mat_age)
ins["pat_age"] = ins["pid"].map(pat_age)
ins["mat_onco"] = ins["pid"].map(mat_onco)
ins["pat_onco"] = ins["pid"].map(pat_onco)
ins["pid_phased_frac"] = ins["pid"].map(phased_rate)

print(f"Total autosomal 2-6 bp insertions: {len(ins)}")
print(ins["dlen"].value_counts().sort_index().to_dict())

# Unique (Chr, pos) to fetch ±25 bp around pos
uniq_loci = ins[["Chr", "pos"]].drop_duplicates().reset_index(drop=True)
print(f"Unique loci to fetch from Ensembl GRCh38: {len(uniq_loci)}")

CACHE = f"{BASE}/results/hg38_flanks_palsson_ins2to6.json"
if os.path.exists(CACHE):
    seq_map = json.load(open(CACHE))
else:
    seq_map = {}

missing = []
for row in uniq_loci.itertuples(index=False):
    key = f"{row.Chr}:{row.pos}"
    if key not in seq_map:
        chrom_num = row.Chr.replace("chr", "")
        s = max(1, int(row.pos) - 25)
        e = int(row.pos) + 25
        missing.append((key, f"{chrom_num}:{s}..{e}:1"))

print(f"Fetching {len(missing)} loci in batches of 50...")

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
                res = r.json()
                out = {}
                for (key, _), item in zip(batch, res):
                    out[key] = item.get("seq", "")
                return out
            elif r.status_code == 429:
                wait = float(r.headers.get("Retry-After", "2"))
                time.sleep(wait)
            else:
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
            print(f"  Batch {done}/{len(batches)}, cached={len(seq_map)}")

with open(CACHE, "w") as f:
    json.dump(seq_map, f)

# Classify each insertion
def classify_row(row):
    key = f"{row.Chr}:{row.pos}"
    seq = seq_map.get(key, "").upper()
    if len(seq) != 51:
        return "missing", 0, "", "", False
    # Center index 25 is pos (anchor base = Ref)
    anchor = seq[25]
    ref_ok = (anchor == str(row.Ref).upper())
    ins_seq = str(row.Alt)[1:].upper()
    L = len(ins_seq)
    left_flank = seq[:26]   # ends at pos (inclusive)
    right_flank = seq[26:]  # starts at pos+1

    # Check if inserting ins_seq after pos duplicates an adjacent L-mer
    # Note: in VCF, insertion of ins_seq after pos yields left_flank + ins_seq + right_flank.
    # It is an exact tandem duplication of length L if:
    # (a) right_flank starts with ins_seq, OR
    # (b) left_flank ends with ins_seq, OR
    # (c) any cyclic rotation matches across the boundary (i.e. ins_seq is duplicated in mut_seq = left + ins + right)
    # Check exact right-match and left-match and count pre-existing tandem copies of ins_seq
    r_copies = 0
    while right_flank[r_copies*L:(r_copies+1)*L] == ins_seq:
        r_copies += 1
    l_copies = 0
    while l_copies*L < len(left_flank) and left_flank[len(left_flank)-(l_copies+1)*L:len(left_flank)-l_copies*L] == ins_seq:
        l_copies += 1
    total_copies = l_copies + r_copies

    # Also check cyclic-shift boundary match: does mut = left + ins + right create an exact tandem repeat of length L spanning the junction?
    # Specifically, for each offset k in 0..L: motif = (left_flank[26-k:] + right_flank[:L-k])
    # Wait: if we insert ins_seq at boundary 26, a tandem duplication of an L-mer M at boundary means
    # there is some k in 0..L-1 such that ins_seq == right[:L-k] + left[26-k:] ... wait:
    # Inserting X after left_flank[-k:] gives ... + M + M + ... iff
    # left_flank ends with prefix P of length k, right_flank starts with suffix S of length L-k, and X == S + P!
    boundary_dup = False
    best_copies = total_copies
    best_motif = ins_seq
    for k in range(L + 1):
        P = left_flank[26-k:] if k > 0 else ""
        S = right_flank[:L-k] if (L - k) > 0 else ""
        if ins_seq == S + P:
            boundary_dup = True
            M = P + S
            # count pre-existing contiguous copies of M in reference starting at 26-k
            c_right = 0
            pos_r = 26 - k
            while seq[pos_r + c_right*L : pos_r + (c_right+1)*L] == M:
                c_right += 1
            c_left = 0
            while pos_r - (c_left+1)*L >= 0 and seq[pos_r - (c_left+1)*L : pos_r - c_left*L] == M:
                c_left += 1
            copies = c_right + c_left
            if copies > best_copies:
                best_copies = copies
                best_motif = M

    # Check if motif itself is a homopolymer or sub-period repeat (e.g. AAAA or ATAT)
    is_subperiodic = False
    for p in range(1, L):
        if L % p == 0 and best_motif == best_motif[:p] * (L // p):
            is_subperiodic = True
            break

    if not boundary_dup:
        cat = "non_dup"
    elif best_copies == 1 and not is_subperiodic:
        cat = "dup_unrepeated"
    elif best_copies == 1 and is_subperiodic:
        cat = "dup_unrepeated_subperiodic"
    else:
        cat = "dup_existing_repeat"
    return cat, best_copies, best_motif, seq[15:36], ref_ok

res = [classify_row(r) for r in ins.itertuples(index=False)]
ins["dup_cat"] = [x[0] for x in res]
ins["pre_copies"] = [x[1] for x in res]
ins["motif"] = [x[2] for x in res]
ins["context21"] = [x[3] for x in res]
ins["ref_ok"] = [x[4] for x in res]

ins.to_csv(OUT, sep="\t", index=False)
print(f"\nSaved {OUT}. ref_ok fraction: {ins['ref_ok'].mean():.4f}")

print("\n=== Classification by insertion length ===")
print(pd.crosstab(ins["dlen"], ins["dup_cat"]))

print("\n=== Unrepeated tandem duplications (dup_unrepeated) by length & parent ===")
u = ins[ins["dup_cat"] == "dup_unrepeated"]
tab = pd.crosstab(u["dlen"], u["mut_orig"])
tab["M_frac"] = (tab["mother"] / (tab["mother"] + tab["father"])).round(4)
tab["total"] = tab["father"] + tab["mother"] + tab["unknown"]
tab["unique_sites"] = u.groupby("dlen").apply(lambda g: g[["Chr", "pos", "Alt"]].drop_duplicates().shape[0])
print(tab)

print("\n=== Same including subperiodic (e.g. ATAT/AAAA) ===")
u2 = ins[ins["dup_cat"].isin(["dup_unrepeated", "dup_unrepeated_subperiodic"])]
tab2 = pd.crosstab(u2["dlen"], u2["mut_orig"])
tab2["M_frac"] = (tab2["mother"] / (tab2["mother"] + tab2["father"])).round(4)
tab2["unique_sites"] = u2.groupby("dlen").apply(lambda g: g[["Chr", "pos", "Alt"]].drop_duplicates().shape[0])
print(tab2)
