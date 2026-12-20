#!/usr/bin/env python3
"""
Step 14: Multi-hop read-backed phasing (±2,500 bp) on the 9 unphased 1000 Genomes
TRUE_DNM autosomal hotspots (g >= 10) using AWS S3 30x CRAMs.
Builds a fragment-linkage graph across all high-confidence child heterozygous SNPs
within ±2,500 bp to see if any unphased DNM connects via 1, 2, or 3 read-pair hops
to a Mendelian-informative parental SNP!
"""
import os, pysam
from collections import Counter, defaultdict, deque
import pandas as pd
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[1])  # repository root
CACHE_DIR = f"{BASE}/results/cram_cache"
REF_URL = "https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"

ped = pd.read_csv(f"{BASE}/data/1000g/ped_3202.txt", sep=" ").set_index("SampleID")
cram_map = {}
for fn, s3prefix in [
    ("2504.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"),
    ("698.index", "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/additional_698_related/data"),
]:
    with open(f"{BASE}/data/1000g/{fn}") as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.strip().split("\t")
            if len(p) > 9:
                cram_map[p[9]] = f"{s3prefix}/{p[2]}/{p[9]}.final.cram"

def read_has_ins(read, pos_1based, ins_len):
    if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.mapping_quality < 20:
        return None
    pos0 = pos_1based - 1
    if read.reference_start > pos0 - 5 or read.reference_end is None or read.reference_end < pos0 + 5:
        return None
    rp = read.reference_start
    for op, length in (read.cigartuples or []):
        if op == 1 and length == ins_len and abs(rp - pos_1based) <= 15:
            return True
        if op in (0, 2, 3, 7, 8):
            rp += length
    return False

def scan_child_window(cram_url, chrom, pos, ins_len, win=2500):
    sam = pysam.AlignmentFile(cram_url, "rc", reference_filename=REF_URL)
    start0, end0 = max(0, pos - win), pos + win
    counts = defaultdict(Counter)
    dnm_frags = {}
    frag_bases = defaultdict(dict)  # qname -> {p0: base}
    for r in sam.fetch(chrom, start0, end0):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        res = read_has_ins(r, pos, ins_len)
        if res is not None:
            prev = dnm_frags.get(r.query_name)
            dnm_frags[r.query_name] = True if (res or prev) else False
        seq = r.query_sequence
        quals = r.query_qualities
        if seq is None: continue
        rp = r.reference_start; qp = 0
        fb = frag_bases[r.query_name]
        for op, length in (r.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(length):
                    p0 = rp + k
                    if start0 <= p0 < end0:
                        if quals is None or quals[qp + k] >= 20:
                            b = seq[qp + k].upper()
                            if b in ("A", "C", "G", "T"):
                                counts[p0][b] += 1
                                fb[p0] = b
                rp += length; qp += length
            elif op in (1, 4): qp += length
            elif op in (2, 3): rp += length
    sam.close()
    return dnm_frags, counts, frag_bases

def parent_counts_at(cram_url, chrom, start0, end0, pos_set):
    sam = pysam.AlignmentFile(cram_url, "rc", reference_filename=REF_URL)
    counts = defaultdict(Counter)
    for r in sam.fetch(chrom, max(0, start0), end0):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        seq = r.query_sequence; quals = r.query_qualities
        if seq is None: continue
        rp = r.reference_start; qp = 0
        for op, length in (r.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(length):
                    p0 = rp + k
                    if p0 in pos_set and (quals is None or quals[qp + k] >= 20):
                        b = seq[qp + k].upper()
                        if b in ("A", "C", "G", "T"):
                            counts[p0][b] += 1
                rp += length; qp += length
            elif op in (1, 4): qp += length
            elif op in (2, 3): rp += length
    sam.close()
    return counts

def phase_multihop(row):
    os.chdir(CACHE_DIR)
    chrom, pos = row["Chr"], int(row["pos"])
    ins_len = len(str(row["Alt"])) - len(str(row["Ref"]))
    child, father, mother = row["sample"], row["father"], row["mother"]
    win = 2500
    dnm_frags, c_counts, frag_bases = scan_child_window(cram_map[child], chrom, pos, ins_len, win=win)

    # All clean het SNPs in ±2500 bp (excluding pos ± 15)
    hets = {}
    for p0, cc in c_counts.items():
        if abs((p0 + 1) - pos) <= 15: continue
        tot = sum(cc.values())
        if tot < 14: continue
        top2 = cc.most_common(2)
        if len(top2) < 2: continue
        (b1, n1), (b2, n2) = top2
        if n2 >= 4 and (n1 + n2) / tot >= 0.92 and 0.22 <= n2 / (n1 + n2) <= 0.78:
            hets[p0] = (b1, b2)

    if not hets:
        return {**row, "hets_5kb": 0, "inf_5kb": 0, "mh_origin": "no_hets_in_5kb"}

    # Build fragment linkage graph between nodes: node "DNM" (states True/False) and het nodes p0 (states b1/b2)
    # Edge weight between (u, v): counts of each allele pair (a_u, a_v) across fragments
    edges = defaultdict(Counter)
    het_keys = set(hets.keys())
    for qn, fb in frag_bases.items():
        present = [(p0, fb[p0]) for p0 in fb if p0 in het_keys and fb[p0] in hets[p0]]
        if qn in dnm_frags:
            st = dnm_frags[qn]
            for p0, b in present:
                edges[("DNM", p0)][(st, b)] += 1
                edges[(p0, "DNM")][(b, st)] += 1
        for i in range(len(present)):
            for j in range(i + 1, len(present)):
                u, bu = present[i]; v, bv = present[j]
                edges[(u, v)][(bu, bv)] += 1
                edges[(v, u)][(bv, bu)] += 1

    # BFS from "DNM" along unambiguous edges (dominant coupling >= 2 frags and >= 85% cis consistency!)
    # state_map[node] = (allele_on_ALT_hap, allele_on_REF_hap, hops, support_str)
    state_map = {"DNM": (True, False, 0, "root")}
    q = deque(["DNM"])
    while q:
        u = q.popleft()
        u_alt, u_ref, hops, _ = state_map[u]
        if hops >= 4: continue
        for (a, v), cnts in edges.items():
            if a != u or v in state_map: continue
            b1, b2 = hets[v]
            # Coupling 1: u_alt with b1 & u_ref with b2
            c1 = cnts[(u_alt, b1)] + cnts[(u_ref, b2)]
            # Coupling 2: u_alt with b2 & u_ref with b1
            c2 = cnts[(u_alt, b2)] + cnts[(u_ref, b1)]
            tot = c1 + c2
            if tot < 2: continue
            if c1 >= 2 and c1 / tot >= 0.85:
                state_map[v] = (b1, b2, hops + 1, f"{c1}/{tot}")
                q.append(v)
            elif c2 >= 2 and c2 / tot >= 0.85:
                state_map[v] = (b2, b1, hops + 1, f"{c2}/{tot}")
                q.append(v)

    linked_hets = [k for k in state_map if k != "DNM"]
    if not linked_hets:
        return {**row, "hets_5kb": len(hets), "linked_hets": 0, "inf_5kb": 0, "mh_origin": "unlinked"}

    # Check parental CRAMs at linked_hets!
    fc = parent_counts_at(cram_map[father], chrom, pos - win, pos + win, set(linked_hets))
    mc = parent_counts_at(cram_map[mother], chrom, pos - win, pos + win, set(linked_hets))

    votes = []
    for p0 in linked_hets:
        b_alt, b_ref, hops, sup = state_map[p0]
        f1, f2 = fc[p0][b_alt], fc[p0][b_ref]
        m1, m2 = mc[p0][b_alt], mc[p0][b_ref]
        if (f1 + f2) < 10 or (m1 + m2) < 10: continue
        # If b_alt is MATERNAL: father has 0 of b_alt (>=10 of b_ref) & mother has >=4 of b_alt
        # OR mother has 0 of b_ref (>=10 of b_alt) & father has >=4 of b_ref
        if (f1 == 0 and f2 >= 10 and m1 >= 4) or (m2 == 0 and m1 >= 10 and f2 >= 4):
            votes.append(("mother", hops, p0 - (pos - 1), sup))
        elif (m1 == 0 and m2 >= 10 and f1 >= 4) or (f2 == 0 and f1 >= 10 and m2 >= 4):
            votes.append(("father", hops, p0 - (pos - 1), sup))

    origins = set(v[0] for v in votes)
    mh = list(origins)[0] if len(origins) == 1 else ("ambiguous" if len(origins) > 1 else "unphased")
    return {**row, "hets_5kb": len(hets), "linked_hets": len(linked_hets), "inf_linked": len(votes), "mh_origin": mh, "votes": str(votes[:4])}

if __name__ == "__main__":
    t1 = pd.read_csv(f"{BASE}/tables/TableS1_1000G_CRAM_validation_phasing.tsv", sep="\t")
    unph = t1[(t1["group"] == "hotspot_ge10") & (~t1["is_ig_lcl"]) & (t1["dnm_valid"] == "TRUE_DNM") & (t1["phased_origin"] == "unphased")].copy()
    print(f"Running multi-hop (±2.5 kb) phasing on {len(unph)} unphased 1000G autosomal g>=10 hotspots...", flush=True)
    with ProcessPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(phase_multihop, r) for r in unph.to_dict("records")]
        for fut in as_completed(futs):
            r = fut.result()
            print(f"  {r['Chr']}:{r['pos']} {r['sample']} ({r['pop']}) g={r['n_ins34_non_self']} | hets5k={r.get('hets_5kb')} linked={r.get('linked_hets')} inf={r.get('inf_linked')} => {r.get('mh_origin')} {r.get('votes','')}", flush=True)
