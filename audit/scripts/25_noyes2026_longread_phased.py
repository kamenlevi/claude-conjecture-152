#!/usr/bin/env python3
"""
Noyes et al. 2026 (Nat Commun, doi:10.1038/s41467-026-70342-1): long-read (PacBio HiFi + ONT + Illumina)
de novo mutations in 73 SSC children, every call phased to a parent. Supplementary Data 1 (T2T-CHM13v2.0).

Question: do any of its de novo 3-4-bp tandem duplications fall in gnomAD hotspots, adding phased
non-Icelandic hotspot events to the test in 19c? (Same definitions as the rest of the paper.)
  1. autosomal 1-bp-REF -> 4/5-bp-ALT insertions; +/-25 bp CHM13 context from the UCSC API; classified with the
     classifier of scripts/01 (copied below) -> dup_unrepeated
  2. lifted to GRCh38 with the UCSC hs1ToHg38 chain (exact chain walk copied from scripts/13); the lift is
     verified by comparing +/-25 bp GRCh38 sequence with the CHM13 context (either strand)
  3. gnomAD v4.1.1 rare (PASS, AC 1-5) 3-4-bp insertions in +/-500 bp; "self" = an insertion of the same length
     within 5 bp (the exact allele may be represented differently after a minus-strand lift)
Postzygotic calls are reported but excluded from parent-of-origin counts (they are not parental germline events).
Input: Supplementary Data 1 xlsx (path as argv[1]); output: audit/results/25_noyes2026_ins34.tsv
"""
import gzip
import json
import os
import sys
import time
import urllib.request

import pandas as pd
import pysam

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
TBI_DIR = f"{BASE}/results/tbi_cache"
CHAIN = f"{BASE}/data/ucsc/hs1ToHg38.over.chain.gz"
XLSX = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/data/noyes2026/41467_2026_70342_MOESM3_ESM.xlsx"
OUT = f"{FIX}/results/25_noyes2026_ins34.tsv"
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]


def ucsc_seq(genome, chrom, start0, end):
    u = f"https://api.genome.ucsc.edu/getData/sequence?genome={genome};chrom={chrom};start={start0};end={end}"
    for a in range(4):
        try:
            return json.loads(urllib.request.urlopen(u, timeout=60).read().decode())["dna"].upper()
        except Exception:
            time.sleep(2 * (a + 1))
    return ""


def classify(seq, ref, alt):
    """scripts/01 classify_row, on a 51-bp context whose index 25 is the anchor base."""
    if len(seq) != 51:
        return "missing", 0, ""
    ins = alt[1:].upper(); L = len(ins)
    left, right = seq[:26], seq[26:]
    r = 0
    while right[r * L:(r + 1) * L] == ins:
        r += 1
    l = 0
    while l * L < len(left) and left[len(left) - (l + 1) * L:len(left) - l * L] == ins:
        l += 1
    boundary, best, motif = False, l + r, ins
    for k in range(L + 1):
        P = left[26 - k:] if k > 0 else ""
        S = right[:L - k] if L - k > 0 else ""
        if ins == S + P:
            boundary = True
            M = P + S
            pr = 26 - k
            cr = 0
            while seq[pr + cr * L: pr + (cr + 1) * L] == M:
                cr += 1
            cl = 0
            while pr - (cl + 1) * L >= 0 and seq[pr - (cl + 1) * L: pr - cl * L] == M:
                cl += 1
            if cr + cl > best:
                best, motif = cr + cl, M
    sub = any(L % p == 0 and motif == motif[:p] * (L // p) for p in range(1, L))
    if not boundary:
        return "non_dup", best, motif
    if best == 1 and not sub:
        return "dup_unrepeated", best, motif
    return ("dup_unrepeated_subperiodic" if best == 1 else "dup_existing_repeat"), best, motif


def liftover(points):
    """scripts/13 liftover_chain_points: (chrom, pos1) -> {idx: (score, chrom38, pos1_38, strand)}."""
    by_chr = {}
    for i, (c, p) in enumerate(points):
        by_chr.setdefault(c, []).append((i, p - 1))
    best = {}
    with gzip.open(CHAIN, "rt") as fh:
        active = False
        for line in fh:
            if line.startswith("chain "):
                pa = line.split()
                score, t_name, t_start, t_end = int(pa[1]), pa[2], int(pa[5]), int(pa[6])
                q_name, q_size, q_strand, q_start = pa[7], int(pa[8]), pa[9], int(pa[10])
                cands = [x for x in by_chr.get(t_name, []) if t_start <= x[1] < t_end]
                active = bool(cands)
                cur_t, cur_q = t_start, q_start
                continue
            if active:
                s = line.strip()
                if not s:
                    active = False; continue
                nums = [int(x) for x in s.split()]
                blk, dt, dq = nums[0], (nums[1] if len(nums) > 1 else 0), (nums[2] if len(nums) > 2 else 0)
                for idx, t0 in cands:
                    if cur_t <= t0 < cur_t + blk:
                        q0 = cur_q + (t0 - cur_t)
                        q1 = q0 + 1 if q_strand == "+" else q_size - q0
                        if idx not in best or score > best[idx][0]:
                            best[idx] = (score, q_name, q1, q_strand)
                cur_t += blk + dt; cur_q += blk + dq
    return best


def gnomad_counts(chrom, pos, L):
    os.chdir(TBI_DIR)
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    for a in range(4):
        try:
            tbx = pysam.TabixFile(url, index=f"{TBI_DIR}/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz.tbi")
            n = n_self = n_snv = 0
            for line in tbx.fetch(chrom, max(0, pos - 500), pos + 500):
                p = line.split("\t", 8)
                vp, vr, va, flt, info = int(p[1]), p[3], p[4], p[6], p[7]
                i = info.find("AC=")
                ac = 0
                if i == 0 or (i > 0 and info[i - 1] == ";"):
                    e = info.find(";", i)
                    try:
                        ac = int(info[i + 3:e] if e != -1 else info[i + 3:])
                    except ValueError:
                        ac = 0
                if flt != "PASS" or not (1 <= ac <= 5):
                    continue
                if len(vr) == 1 and len(va) == 1:
                    n_snv += 1
                elif len(vr) == 1 and len(va) in (4, 5):
                    n += 1
                    if abs(vp - pos) <= 5 and len(va) - 1 == L:
                        n_self += 1
            tbx.close()
            return n, n - n_self, n_snv
        except Exception:
            time.sleep(2 * (a + 1))
    return None, None, None


d = pd.read_excel(XLSX, "Supplementary Data 1", header=1)
d.columns = ["sample", "chrom", "pos_chm13", "ref", "alt", "vclass", "origin", "inheritance", "mnm"]
auto = {f"chr{i}" for i in range(1, 23)}
ins = d[(d.ref.str.len() == 1) & (d.alt.str.len().isin([4, 5])) & d.chrom.isin(auto)].copy().reset_index(drop=True)
print(f"Noyes 2026: {len(d)} DNMs; autosomal 3-4-bp insertions: {len(ins)}")

rows = []
for r in ins.itertuples(index=False):
    ctx = ucsc_seq("hs1", r.chrom, int(r.pos_chm13) - 26, int(r.pos_chm13) + 25)
    cat, copies, motif = classify(ctx, r.ref, r.alt)
    rows.append(dict(ctx_chm13=ctx, ref_ok=(len(ctx) == 51 and ctx[25] == r.ref.upper()), dup_cat=cat, pre_copies=copies, motif=motif))
    time.sleep(0.2)
ins = pd.concat([ins, pd.DataFrame(rows)], axis=1)

lift = liftover(list(zip(ins.chrom, ins.pos_chm13.astype(int))))
ins["chrom38"] = [lift.get(i, (None, None, None, None))[1] for i in range(len(ins))]
ins["pos38"] = [lift.get(i, (None, None, None, None))[2] for i in range(len(ins))]
ins["strand38"] = [lift.get(i, (None, None, None, None))[3] for i in range(len(ins))]
match, g_all, g_ns, g_snv = [], [], [], []
for r in ins.itertuples(index=False):
    if r.pos38 is None or pd.isna(r.pos38):
        match.append(False); g_all.append(None); g_ns.append(None); g_snv.append(None); continue
    p38 = int(r.pos38)
    s38 = ucsc_seq("hg38", r.chrom38, p38 - 26, p38 + 25)
    c = r.ctx_chm13
    # allow small offsets (indel-adjacent liftover) when comparing 21-bp cores
    ok = any(c[15:36] in (s38[max(0, 15 + o):36 + o] if r.strand38 == "+" else rc(s38)[max(0, 15 + o):36 + o]) or
             c[15:36] == (s38 if r.strand38 == "+" else rc(s38))[15 + o:36 + o] for o in range(-3, 4))
    match.append(ok)
    a, ns, sn = gnomad_counts(r.chrom38, p38, len(r.alt) - 1)
    g_all.append(a); g_ns.append(ns); g_snv.append(sn)
    time.sleep(0.2)
ins["lift_context_match"] = match
ins["n_ins34"] = g_all
ins["n_ins34_non_self"] = g_ns
ins["n_snv"] = g_snv
ins["density_class"] = pd.cut(ins.n_ins34_non_self, [-1, 4, 9, 1e9], labels=["background_0to4", "moderate_5to9", "hotspot_ge10"])
ins.drop(columns=["ctx_chm13"]).to_csv(OUT, sep="\t", index=False)

du = ins[ins.dup_cat == "dup_unrepeated"]
print(f"dup_unrepeated: {len(du)} (germline {int((du.origin == 'germline').sum())}); CHM13 ref check {int(ins.ref_ok.sum())}/{len(ins)}; "
      f"GRCh38 lift context match {int(ins.lift_context_match.sum())}/{len(ins)}")
pd.set_option("display.width", 220)
print(du[["sample", "chrom", "pos_chm13", "ref", "alt", "origin", "inheritance", "chrom38", "pos38", "strand38",
          "lift_context_match", "n_ins34_non_self", "density_class"]].to_string(index=False))
print("\nGermline dup_unrepeated by density class and parent:")
print(pd.crosstab(du[du.origin == "germline"].density_class, du[du.origin == "germline"].inheritance))
