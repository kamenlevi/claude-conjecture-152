#!/usr/bin/env python3
"""
Fix 4b (follow-up): parent-of-origin for 1000G hotspot de novo duplications in children with
HGSVC3 haplotype-resolved assemblies (HG01114 = new; NA19983 = check of the short-read call).

HGSVC3 dipcall VCFs (assembly hap1|hap2 vs GRCh38, one record per base) show which assembly
haplotype carries the insertion. HGSVC3 haplotypes are not labelled by parent, so we label them
with Mendelian-informative SNPs within +/-100 kb: child heterozygous in dipcall (hap1 base != hap2
base, both SNVs), one parent homozygous and the other carrying the other allele in the 1kGP
high-coverage 3,202-sample panel (NYGC 30x, GRCh38). Every informative SNP casts a vote for which
parent hap2 came from; we report all votes so phase-switch errors would be visible.

Output: audit/results/19b_hgsvc3_dipcall_phasing.tsv
"""
import pysam
import pandas as pd

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"
DIP = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/20231030_Batch1_dipcall"
PANEL = ("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
         "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
FLANK = 100_000

TARGETS = [  # sample, father, mother, chrom, pos, ref, alt, group, short-read result (Table S1)
    ("HG01114", "HG01112", "HG01113", "chr19", 55494262, "A", "AAAC", "hotspot_ge10 (g=14)", "unphased"),
    ("NA19983", "NA19982", "NA19713", "chr2", 227002830, "G", "GTCTT", "hotspot_ge10 (g=12)", "mother (3M:0P)"),
]


def dip_haps(rec):
    gt = rec.samples[0]["GT"]
    if gt is None or None in gt:
        return None
    alle = (rec.ref,) + tuple(rec.alts or ())
    return alle[gt[0]], alle[gt[1]]


rows = []
for child, fa, mo, chrom, pos, ref, alt, group, sr in TARGETS:
    dip = pysam.VariantFile(f"{DIP}/20231030_Batch1_dipcall_{child}_dipcall.dip.vcf.gz")
    carrier = None
    for rec in dip.fetch(chrom, pos - 1, pos):
        h = dip_haps(rec)
        if rec.pos == pos and h:
            carrier = "hap1" if h[0] == alt else ("hap2" if h[1] == alt else None)
            dnm_haps = h
    het = {}
    for rec in dip.fetch(chrom, max(0, pos - FLANK), pos + FLANK):
        h = dip_haps(rec)
        if h and len(h[0]) == 1 and len(h[1]) == 1 and h[0] != h[1] and "N" not in h and abs(rec.pos - pos) > 20:
            het[rec.pos] = h
    panel = pysam.VariantFile(PANEL.format(chrom=chrom))
    panel.subset_samples([fa, mo])
    votes = []
    for rec in panel.fetch(chrom, max(0, pos - FLANK), pos + FLANK):
        if rec.pos not in het or len(rec.ref) != 1 or not rec.alts or any(len(a) != 1 for a in rec.alts):
            continue
        alle = (rec.ref,) + rec.alts
        gf, gm = rec.samples[fa]["GT"], rec.samples[mo]["GT"]
        if None in gf or None in gm:
            continue
        fset, mset = {alle[i] for i in gf}, {alle[i] for i in gm}
        h1, h2 = het[rec.pos]
        if not {h1, h2} <= (fset | mset):
            continue
        # the hap2 base must come from exactly one parent's possible alleles in an informative way
        if len(fset) == 1 and len(mset) == 2:      # father homozygous
            fb = next(iter(fset))
            vote = "mother" if h2 != fb else "father"
        elif len(mset) == 1 and len(fset) == 2:    # mother homozygous
            mb = next(iter(mset))
            vote = "father" if h2 != mb else "mother"
        elif len(fset) == 1 and len(mset) == 1 and fset != mset:
            vote = "father" if h2 in fset else "mother"
        else:
            continue
        votes.append((rec.pos, vote))
    vm = sum(v == "mother" for _, v in votes)
    vf = sum(v == "father" for _, v in votes)
    hap2_parent = "mother" if vm > vf else ("father" if vf > vm else "undetermined")
    other = {"mother": "father", "father": "mother"}.get(hap2_parent, "undetermined")
    origin = (hap2_parent if carrier == "hap2" else other if carrier == "hap1" else "insertion not in assembly")
    near = sorted(votes, key=lambda x: abs(x[0] - pos))[:6]
    rows.append(dict(sample=child, chrom=chrom, pos=pos, ref=ref, alt=alt, group=group, carrier_hap=carrier,
                     dnm_haps="|".join(dnm_haps) if carrier else "", child_het_snps_200kb=len(het),
                     informative_votes_hap2_mother=vm, informative_votes_hap2_father=vf,
                     nearest_votes=";".join(f"{p}:{v}" for p, v in near), assembly_origin=origin, short_read_result=sr))
    print(f"{child} {chrom}:{pos} {ref}>{alt} [{group}] carrier={carrier} haps={dnm_haps if carrier else None}\n"
          f"   child het SNPs +/-100kb: {len(het)} | informative votes for hap2 parent: mother={vm}, father={vf}\n"
          f"   nearest votes: {near}\n   => ORIGIN: {origin}  (short-read result: {sr})")

pd.DataFrame(rows).to_csv(f"{FIX}/results/19b_hgsvc3_dipcall_phasing.tsv", sep="\t", index=False)
print(f"Saved {FIX}/results/19b_hgsvc3_dipcall_phasing.tsv")
