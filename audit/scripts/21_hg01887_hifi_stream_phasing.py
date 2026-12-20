#!/usr/bin/env python3
"""
Fix 4d (low-resource): parent-of-origin of the 1000G hotspot de novo duplication in HG01887
(chr7:109654358 A>ATAAT, gnomAD 12/kb) from HPRC raw PacBio HiFi reads, which are only available
UNALIGNED (4 x ~100 GB BAMs, no index, no assembly).

Least-resources design:
  * streams the BAMs over HTTPS with pysam (nothing written to disk except a few captured reads);
  * one single-threaded worker per BAM (4 in parallel; the network, not the CPU, is the limit), run at nice 19;
  * cheap prefilter: each read is searched for a handful of 32-mer anchors from +/-6 kb of the
    locus (both strands); only reads that hit are analysed;
  * EARLY STOP as soon as the phase is unambiguous (>=3 insertion-carrying reads all on one parent's
    haplotype and >=2 reference reads on the other; see decide()), so usually only part of one or two BAMs is read;
  * checkpoint (file index + BGZF virtual offset + captured evidence) so a dropped connection or a
    restart resumes where it stopped instead of re-downloading.

Phasing logic: a HiFi read (~15-20 kb) spanning the DNM also spans Mendelian-informative SNPs from the
1kGP 30x panel (child het; maternal/paternal allele known from parental genotypes; list built in
`prepare`). Per read: DNM allele = exact match of the alt haplotype string (20 bp + insertion + 20 bp)
vs the reference string; parental haplotype = majority of informative-SNP allele strings (12 bp flanks)
found in the read. Origin = parent whose haplotype carries the insertion.

Usage:
  python 21_hg01887_hifi_stream_phasing.py prepare        # small downloads: reference region + SNP list
  python 21_hg01887_hifi_stream_phasing.py selftest       # synthetic reads through the matcher
  python 21_hg01887_hifi_stream_phasing.py worker FILE_IDX [MAX_READS]  # stream one BAM (0-3), resumable;
                                                  # run 4 workers in parallel, the first to decide writes the result
Outputs (audit/results/): 21_hg01887_targets.json, 21_hg01887_checkpoint.json,
  21_hg01887_captured_reads.fa, 21_hg01887_result.tsv, 21_hg01887.log
"""
import json
import os
import sys
import time
import urllib.request

import pysam

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
RES = f"{FIX}/results"
TARGETS = f"{RES}/21_hg01887_targets.json"
CKPT = f"{RES}/21_hg01887_checkpoint.json"
CAPT = f"{RES}/21_hg01887_captured_reads.fa"
RESULT = f"{RES}/21_hg01887_result.tsv"
RATE_FILE = f"{RES}/21_hg01887_rate_MBps.txt"   # total MB/s for all 4 workers; edit any time (0 = pause)
DEFAULT_RATE = 3.0


def total_rate():
    try:
        return max(0.0, float(open(RATE_FILE).read().split()[0]))
    except Exception:
        return DEFAULT_RATE

CHILD, FATHER, MOTHER = "HG01887", "HG02014", "HG01886"
CHROM, POS, REF, ALT = "chr7", 109654358, "A", "ATAAT"
FLANK = 10_000          # reference region fetched around the DNM
SNP_WIN = 7_000         # informative SNPs used (HiFi reads are ~15-20 kb)
S3 = "https://human-pangenomics.s3.amazonaws.com/working/HPRC/HG01887/raw_data/PacBio_HiFi/primrose"
BAMS = ["m54306Ue_210830_185043.5mc.hifi_reads.bam", "m54306Ue_210901_041827.5mc.hifi_reads.bam",
        "m64055e_210828_161538.5mc.hifi_reads.bam", "m64055e_210831_160520.5mc.hifi_reads.bam"]
PANEL = ("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
         "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(f"{RES}/21_hg01887.log", "a") as f:
        f.write(line + "\n")


# ----------------------------------------------------------------------------------------- prepare
def prepare():
    start0 = POS - FLANK - 1  # 0-based start of fetched region; ref[i] = genome position start0+1+i
    u = (f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={CHROM};"
         f"start={start0};end={POS + FLANK}")
    seq = json.loads(urllib.request.urlopen(u, timeout=120).read().decode())["dna"].upper()
    off = POS - (start0 + 1)  # index of the VCF anchor base
    assert seq[off] == REF, (seq[off], REF)
    v = pysam.VariantFile(PANEL.format(c=CHROM))
    v.subset_samples([CHILD, FATHER, MOTHER])
    child_var, snps = set(), []
    for r in v.fetch(CHROM, POS - FLANK, POS + FLANK):
        al = (r.ref,) + (r.alts or ())
        k = r.samples[CHILD]["GT"]
        if None in k:
            continue
        if any(i != 0 for i in k):
            child_var.update(range(r.pos - 1, r.pos - 1 + max(len(r.ref), 1)))
        if len(r.ref) != 1 or not r.alts or any(len(a) != 1 for a in r.alts) or k[0] == k[1] or abs(r.pos - POS) > SNP_WIN:
            continue
        f, m = r.samples[FATHER]["GT"], r.samples[MOTHER]["GT"]
        if None in f + m:
            continue
        fs, ms, ks = {al[i] for i in f}, {al[i] for i in m}, {al[i] for i in k}
        if len(fs) == 1 and len(ms) == 2:
            pat = next(iter(fs)); mat = next(iter(ks - {pat}), None)
        elif len(ms) == 1 and len(fs) == 2:
            mat = next(iter(ms)); pat = next(iter(ks - {mat}), None)
        elif len(fs) == 1 and len(ms) == 1 and fs != ms:
            pat, mat = next(iter(fs)), next(iter(ms))
        else:
            continue
        if mat and pat and {mat, pat} == ks:
            snps.append(dict(pos=r.pos, ref=r.ref, mat=mat, pat=pat))
    gpos = lambda i: start0 + i  # genome 0-based coordinate of seq index i
    # informative SNP probes with 12-bp flanks free of other child variants
    probes = []
    for s in snps:
        i = s["pos"] - (start0 + 1)
        if any(gpos(j) in child_var for j in list(range(i - 12, i)) + list(range(i + 1, i + 13))):
            continue
        probes.append(dict(pos=s["pos"], mat=seq[i - 12:i] + s["mat"] + seq[i + 1:i + 13],
                           pat=seq[i - 12:i] + s["pat"] + seq[i + 1:i + 13]))
    ins = ALT[1:]
    dnm_alt = seq[off - 19:off + 1] + ins + seq[off + 1:off + 21]
    dnm_ref = seq[off - 19:off + 21]
    # prefilter anchors: 32-mers every ~1 kb within +/-6 kb, free of child variants
    anchors = []
    for d in range(-6000, 6001, 1000):
        i = off + d
        if all(gpos(j) not in child_var for j in range(i, i + 32)) and "N" not in seq[i:i + 32]:
            anchors.append(seq[i:i + 32])
    t = dict(chrom=CHROM, pos=POS, ref=REF, alt=ALT, child=CHILD, father=FATHER, mother=MOTHER,
             region_start0=start0, seq=seq, dnm_alt=dnm_alt, dnm_ref=dnm_ref, probes=probes, anchors=anchors,
             n_informative_snps=len(snps))
    json.dump(t, open(TARGETS, "w"))
    log(f"prepared: {len(snps)} informative SNPs within +/-{SNP_WIN} bp -> {len(probes)} clean probes; "
        f"{len(anchors)} anchors; dnm_alt={dnm_alt} dnm_ref={dnm_ref}")


# ----------------------------------------------------------------------------------------- matcher
class Matcher:
    """v2: a read is kept only if it contains the exact 30 bp immediately LEFT (L) or RIGHT (R) of the
    DNM (v1 used anchors spread over +/-6 kb, which also hit genome-wide repeat copies). SNP probes are
    accepted only within +/-300 bp of their expected distance from the DNM in the same read, so a probe
    sequence occurring elsewhere (repeat) cannot vote."""
    VERSION = 2

    def __init__(self, t):
        self.t = t
        seq, self.off = t["seq"], t["pos"] - (t["region_start0"] + 1)
        self.ins = t["alt"][1:]
        self.L = seq[self.off - 29:self.off + 1]      # 30 bp ending with the VCF anchor base
        self.R = seq[self.off + 1:self.off + 31]      # 30 bp right of the anchor base
        self.Lr, self.Rr = rc(self.L), rc(self.R)

    def hit(self, s):
        if self.L in s or self.R in s:
            return s
        if self.Lr in s or self.Rr in s:
            return rc(s)
        return None

    def call(self, s):
        t = self.t
        a, r = t["dnm_alt"] in s, t["dnm_ref"] in s
        dnm = "alt" if a and not r else ("ref" if r and not a else ("both?" if a and r else "nocov"))
        iL = s.find(self.L)
        if iL >= 0:
            i0 = iL + 30                               # read index right after the anchor base
        else:
            iR = s.find(self.R)
            i0 = iR - (len(self.ins) if dnm == "alt" else 0)
        mat = pat = 0
        for p in t["probes"]:
            d = p["pos"] - t["pos"]                    # genome distance from anchor base
            exp_c = i0 + d - 1 + (len(self.ins) if (dnm == "alt" and d > 0) else 0)  # expected probe centre
            lo, hi = max(0, exp_c - 12 - 300), exp_c + 13 + 300
            if lo >= len(s) or hi <= 0:
                continue
            mat += s.find(p["mat"], lo, hi) >= 0
            pat += s.find(p["pat"], lo, hi) >= 0
        hap = None
        if mat + pat >= 2 and max(mat, pat) >= 0.8 * (mat + pat):
            hap = "mother" if mat > pat else "father"
        return dnm, mat, pat, hap


def selftest():
    t = json.load(open(TARGETS))
    m = Matcher(t)
    seq, off = t["seq"], t["pos"] - (t["region_start0"] + 1)
    ins = t["alt"][1:]

    def hap_seq(parent, with_ins):
        s = list(seq)
        for p in t["probes"]:
            i = p["pos"] - (t["region_start0"] + 1)
            s[i] = p["mat" if parent == "mother" else "pat"][12]
        s = "".join(s)
        return s[:off + 1] + ins + s[off + 1:] if with_ins else s

    for parent in ("mother", "father"):
        for wi in (True, False):
            read = hap_seq(parent, wi)[off - 7000:off + 7000]
            for strand in ("+", "-"):
                rr = read if strand == "+" else rc(read)
                h = m.hit(rr)
                res = m.call(h) if h else None
                exp = ("alt" if wi else "ref", parent)
                ok = res is not None and res[0] == exp[0] and res[3] == exp[1]
                print(f"  synthetic {parent:6s} ins={wi!s:5s} strand={strand}: call={res} -> {'OK' if ok else 'FAIL'}")
                assert ok
    print("selftest passed")


# ----------------------------------------------------------------------------------------- run
def decide(ev):
    """Stop rule (fixed before any DNM-spanning read was seen): >=3 insertion-carrying reads, each phased by
    >=3 informative SNPs with >=80% agreement, ALL on the same parent's haplotype, plus >=2 reference reads
    of which >=80% are on the other parent. Any discordant insertion read blocks the early stop, so the run
    then continues through all files and the full counts are reported."""
    alt = [e["hap"] for e in ev if e["dnm"] == "alt" and e["hap"] and e["mat_snps"] + e["pat_snps"] >= 3]
    ref = [e["hap"] for e in ev if e["dnm"] == "ref" and e["hap"]]
    if len(alt) >= 3 and len(set(alt)) == 1 and len(ref) >= 2:
        par = alt[0]
        other = "father" if par == "mother" else "mother"
        if sum(r == other for r in ref) >= 0.8 * len(ref):
            return par
    return None


def ckpt_path(fi):
    return f"{RES}/21_hg01887_checkpoint_f{fi}.json"


def load_ck(fi):
    p = ckpt_path(fi)
    if os.path.exists(p):
        return json.load(open(p))
    ck = dict(file_idx=fi, voffset=None, reads=0, evidence=[], flank_only=0, file_done=False, matcher=Matcher.VERSION)
    if fi == 0 and os.path.exists(CKPT):  # resume the single-stream run (5,000 reads, no evidence yet)
        old = json.load(open(CKPT))
        if old.get("file_idx") == 0:
            ck.update(voffset=old["voffset"], reads=old["reads"], flank_only=old.get("flank_only", 0))
    return ck


def all_evidence(fi, mine):
    ev = list(mine)
    for k in range(len(BAMS)):
        if k != fi and os.path.exists(ckpt_path(k)):
            try:
                ev += json.load(open(ckpt_path(k)))["evidence"]
            except Exception:
                pass
    return ev


def save(ck):
    tmp = ckpt_path(ck["file_idx"]) + ".tmp"
    json.dump(ck, open(tmp, "w")); os.replace(tmp, ckpt_path(ck["file_idx"]))


def worker(fi, max_reads=None):
    """Streams ONE of the four BAMs (run four workers in parallel: the link, not the CPU, is the limit)."""
    t = json.load(open(TARGETS))
    m = Matcher(t)
    ck = load_ck(fi)
    t0, n_this = time.time(), 0
    while not ck["file_done"]:
        if os.path.exists(RESULT):
            log(f"[f{fi}] result already written by another worker; exiting"); return
        try:
            bam = pysam.AlignmentFile(f"{S3}/{BAMS[fi]}", "rb", check_sq=False)
            if ck["voffset"]:
                bam.seek(ck["voffset"])
            log(f"[f{fi}] streaming {BAMS[fi]} from voffset {ck['voffset']} (cap {total_rate():g} MB/s total)")
            off0, tt0 = bam.tell() >> 16, time.time()
            for read in bam:
                ck["reads"] += 1; n_this += 1
                if ck["reads"] % 50 == 0:  # bandwidth cap: sleep until this worker is within its share
                    while True:
                        r = total_rate() / len(BAMS)
                        if r <= 0:  # paused: save position, wait
                            ck["voffset"] = bam.tell(); save(ck); time.sleep(15)
                            off0, tt0 = bam.tell() >> 16, time.time()
                            continue
                        ahead = ((bam.tell() >> 16) - off0) / (r * 1e6) - (time.time() - tt0)
                        if ahead <= 0:
                            break
                        time.sleep(min(ahead, 5))
                    if time.time() - tt0 > 60:  # re-anchor so rate changes take effect quickly
                        off0, tt0 = bam.tell() >> 16, time.time()
                s = read.query_sequence
                h = m.hit(s) if s else None
                if h:
                    dnm, nm, npat, hap = m.call(h)
                    if dnm == "nocov":
                        ck["flank_only"] += 1
                    else:
                        ck["evidence"].append(dict(file=fi, read=read.query_name, len=len(s), dnm=dnm,
                                                   mat_snps=nm, pat_snps=npat, hap=hap))
                        with open(f"{RES}/21_hg01887_captured_reads_f{fi}.fa", "a") as f:
                            f.write(f">{read.query_name} dnm={dnm} mat={nm} pat={npat} hap={hap}\n{h}\n")
                        ck["voffset"] = bam.tell(); save(ck)
                        ev = all_evidence(fi, ck["evidence"])
                        log(f"[f{fi}] DNM-spanning read: dnm={dnm} mat_snps={nm} pat_snps={npat} -> {hap} "
                            f"(all workers: {len(ev)} spanning reads)")
                        origin = decide(ev)
                        if origin and not os.path.exists(RESULT):
                            finish(ev, origin); return
                if ck["reads"] % 20_000 == 0:
                    ck["voffset"] = bam.tell(); save(ck)
                    log(f"[f{fi}] progress: {ck['reads']:,} reads, ~{(ck['voffset'] >> 16) / 1e9:.1f} GB into file, "
                        f"{n_this / (time.time() - t0):.0f} reads/s, spanning {len(ck['evidence'])}, flank-only {ck['flank_only']}")
                    if os.path.exists(RESULT):
                        log(f"[f{fi}] result written by another worker; exiting"); return
                if max_reads and n_this >= max_reads:
                    ck["voffset"] = bam.tell(); save(ck)
                    log(f"[f{fi}] stopping after {n_this} reads (test mode)"); return
            bam.close()
            ck["file_done"] = True; ck["voffset"] = None; save(ck)
            log(f"[f{fi}] file fully read: {ck['reads']:,} reads, spanning {len(ck['evidence'])}")
        except Exception as e:  # network hiccup: resume from the last checkpoint after a pause
            log(f"[f{fi}] stream error ({str(e)[:120]}); resuming from checkpoint in 60 s")
            time.sleep(60)
            ck = load_ck(fi)
    # this file is exhausted; if every file is, report whatever the full evidence says
    cks = [load_ck(k) for k in range(len(BAMS))]
    if all(c["file_done"] for c in cks) and not os.path.exists(RESULT):
        ev = [e for c in cks for e in c["evidence"]]
        finish(ev, decide(ev) or "undetermined (all files read)")


def finish(ev, origin):
    alt = [e for e in ev if e["dnm"] == "alt"]
    ref = [e for e in ev if e["dnm"] == "ref"]
    reads = sum(load_ck(k)["reads"] for k in range(len(BAMS)))
    row = dict(sample=CHILD, chrom=CHROM, pos=POS, ref=REF, alt=ALT, group="hotspot_ge10 (g=12)",
               parent_of_origin=origin, method="HPRC raw HiFi reads streamed; read-level phasing with 1kGP parental SNPs",
               reads_scanned=reads, spanning_reads=len(ev),
               alt_reads_mother=sum(e["hap"] == "mother" for e in alt), alt_reads_father=sum(e["hap"] == "father" for e in alt),
               alt_reads_unphased=sum(e["hap"] is None for e in alt),
               ref_reads_mother=sum(e["hap"] == "mother" for e in ref), ref_reads_father=sum(e["hap"] == "father" for e in ref),
               ref_reads_unphased=sum(e["hap"] is None for e in ref), other_reads=sum(e["dnm"] not in ("alt", "ref") for e in ev))
    tmp = RESULT + ".tmp"
    with open(tmp, "w") as f:
        f.write("\t".join(row) + "\n" + "\t".join(str(v) for v in row.values()) + "\n")
    os.replace(tmp, RESULT)
    log(f"FINISHED: {CHILD} {CHROM}:{POS} {REF}>{ALT} => {origin} | {row}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if mode == "prepare":
        prepare()
    elif mode == "selftest":
        selftest()
    elif mode == "worker":
        worker(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else None)
