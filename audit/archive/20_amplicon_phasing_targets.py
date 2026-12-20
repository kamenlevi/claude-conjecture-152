#!/usr/bin/env python3
"""
Fix 5 (plan): targets for wet-lab long-amplicon phasing of the 1000 Genomes hotspot de novo
duplications that have no public long-read data (NA10860, HG04151, NA19154, HG01616) or only raw
HiFi reads (HG01887).

For each child, list Mendelian-informative SNPs near the DNM (child heterozygous; one parent
homozygous and the other carrying the other allele, or parents homozygous for different alleles)
from the 1kGP high-coverage 3,202-sample panel, with which allele is maternal. A long-range PCR
amplicon spanning the DNM and the nearest informative SNP, read with nanopore amplicon sequencing,
phases the DNM directly; only the CHILD's DNA is needed (parental genotypes are already known).

Output: fixes_claude/results/20_amplicon_phasing_targets.tsv
"""
import pysam
import pandas as pd

FIX = "audit"
PANEL = ("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
         "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
TARGETS = [  # child, father, mother, chrom, pos, ref, alt, gnomAD density
    ("NA10860", "NA11992", "NA11993", "chr12", 911872, None, None, None),
    ("HG04151", "HG04149", "HG04150", "chr12", 98743474, None, None, None),
    ("NA19154", "NA19153", "NA19152", "chr17", 59696643, None, None, None),
    ("HG01616", "HG01617", "HG01618", "chr22", 31438691, None, None, None),
    ("HG01887", "HG02014", "HG01886", "chr7", 109654358, None, None, None),
]
s1 = pd.read_csv(f"{FIX}/../tables/TableS1_1000G_CRAM_validation_phasing.tsv", sep="\t")
rows = []
for kid, fa, mo, c, pos, *_ in TARGETS:
    r0 = s1[(s1["sample"] == kid) & (s1["pos"] == pos)].iloc[0]
    v = pysam.VariantFile(PANEL.format(c=c))
    v.subset_samples([kid, fa, mo])
    found = []
    for win in (20_000, 100_000, 300_000):
        found = []
        for r in v.fetch(c, max(0, pos - win), pos + win):
            if len(r.ref) != 1 or not r.alts or any(len(a) != 1 for a in r.alts):
                continue
            al = (r.ref,) + r.alts
            k, f, m = r.samples[kid]["GT"], r.samples[fa]["GT"], r.samples[mo]["GT"]
            if None in k + f + m or k[0] == k[1]:
                continue
            fset, mset, kset = {al[i] for i in f}, {al[i] for i in m}, {al[i] for i in k}
            if len(fset) == 1 and len(mset) == 2:
                pat = next(iter(fset)); mat = next(iter(kset - {pat}), None)
            elif len(mset) == 1 and len(fset) == 2:
                mat = next(iter(mset)); pat = next(iter(kset - {mat}), None)
            elif len(fset) == 1 and len(mset) == 1 and fset != mset:
                pat, mat = next(iter(fset)), next(iter(mset))
            else:
                continue
            if mat is None or pat is None or {mat, pat} != kset:
                continue
            found.append((r.pos - pos, r.pos, r.ref, ",".join(r.alts), mat, pat))
        if found:
            break
    found.sort(key=lambda x: abs(x[0]))
    near = found[:3]
    amp = (max(abs(near[0][0]), 0) + 1000) if near else None
    rows.append(dict(child=kid, father=fa, mother=mo, chrom=c, dnm_pos=pos, ref=r0.Ref, alt=r0.Alt,
                     gnomad_density=int(r0.n_ins34_non_self), search_window_bp=win, n_informative=len(found),
                     nearest_informative=";".join(f"{p}({d:+d}bp) {rf}>{alt} mat={ma} pat={pa}" for d, p, rf, alt, ma, pa in near),
                     approx_amplicon_bp=amp))
    print(f"{kid} {c}:{pos} {r0.Ref}>{r0.Alt} (g={int(r0.n_ins34_non_self)}): {len(found)} informative SNPs within "
          f"+/-{win//1000} kb; nearest: {rows[-1]['nearest_informative'] or 'none'}; amplicon ~{amp} bp")
pd.DataFrame(rows).to_csv(f"{FIX}/results/20_amplicon_phasing_targets.tsv", sep="\t", index=False)
print(f"Saved {FIX}/results/20_amplicon_phasing_targets.tsv")
