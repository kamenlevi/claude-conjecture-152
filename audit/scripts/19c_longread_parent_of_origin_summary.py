#!/usr/bin/env python3
"""
Fix 4c: combine long-read assembly phasing (19: HPRC trio assemblies, 19b: HGSVC3 dipcall + parental
SNPs), the one short-read-only phased hotspot (HG00691, Table S1), HG01887 (21, when finished), the
Noyes 2026 long-read SSC callset (25) and the phased Utah CEPH / CEPH 1463 pedigree calls (Table S4) into one non-Icelandic parent-of-origin table, and test hotspot vs
background maternal share (primary: all phased calls; sensitivity: 1000 Genomes only).

Background rate is measured in the SAME cohort (1000 Genomes) with the SAME method (HPRC trio
assemblies), so hotspot vs background is a like-for-like comparison.
Output: audit/results/19c_TableS5_longread_parent_of_origin.tsv, 19c_summary_tests.tsv
"""
import pandas as pd
from scipy import stats

BASE = str(__import__("pathlib").Path(__file__).resolve().parents[2])  # repository root
FIX = f"{BASE}/audit"

a = pd.read_csv(f"{FIX}/results/19_longread_assembly_phasing.tsv", sep="\t")
a["method"] = "HPRC r2 trio-phased assembly (mat/pat contigs)"
b = pd.read_csv(f"{FIX}/results/19b_hgsvc3_dipcall_phasing.tsv", sep="\t")
b["method"] = "HGSVC3 assembly (dipcall) + parental SNPs"
s1 = pd.read_csv(f"{BASE}/tables/TableS1_1000G_CRAM_validation_phasing.tsv", sep="\t")
h691 = s1[(s1["sample"] == "HG00691") & (s1["pos"] == 79210877)].iloc[0]
c = pd.DataFrame([dict(sample="HG00691", chrom=h691.Chr, pos=int(h691.pos), ref=h691.Ref, alt=h691.Alt,
                       group=f"hotspot_ge10 (g={int(h691.n_ins34_non_self)})", assembly_origin=h691.phased_origin,
                       method="short-read 30x CRAM read-pair phasing (1 informative SNP; no long-read data)")])
# HG01887 (script 21: raw HiFi streamed overnight) is used only if that run finished with a parent call
import os
r21 = f"{FIX}/results/21_hg01887_result.tsv"
if os.path.exists(r21):
    d21 = pd.read_csv(r21, sep="\t")
    d21 = d21[d21["parent_of_origin"].isin(["mother", "father"])]
    if len(d21):
        c = pd.concat([c, d21.rename(columns={"parent_of_origin": "assembly_origin"})[
            ["sample", "chrom", "pos", "ref", "alt", "group", "assembly_origin", "method"]]], ignore_index=True)
# Noyes et al. 2026 long-read SSC callset (script 25): every germline dup_unrepeated, phased by the authors
n25 = pd.read_csv(f"{FIX}/results/25_noyes2026_ins34.tsv", sep="\t")
n25 = n25[(n25.dup_cat == "dup_unrepeated") & (n25.origin == "germline")]
d = pd.DataFrame(dict(sample=n25["sample"], chrom=n25.chrom38, pos=n25.pos38.astype(int), ref=n25.ref, alt=n25.alt,
                      group=[f"{c} (g={int(g)})" for c, g in zip(n25.density_class, n25.n_ins34_non_self)],
                      assembly_origin=n25.inheritance.map({"maternal": "mother", "paternal": "father"}),
                      method="Noyes 2026 long-read callset (HiFi + ONT; phased by the authors)"))
# Utah CEPH (Sasani 2019) and CEPH 1463 (Porubsky 2025) pedigree duplications phased by the authors (Table S4).
# CEPH 1463 is one of the Utah families, so calls shared by both datasets are counted once (phased call kept).
s4 = pd.read_csv(f"{BASE}/tables/TableS4_Sasani_Porubsky_pedigrees.tsv", sep="\t")
s4 = s4[s4.parent_of_origin.isin(["maternal", "paternal"])].drop_duplicates(["Chr38", "pos38", "alt"])
cls = lambda g: "hotspot_ge10" if g >= 10 else ("moderate_5to9" if g >= 5 else "background_0to4")
e = pd.DataFrame(dict(sample=s4["sample"], chrom=s4.Chr38, pos=s4.pos38.astype(int), ref=s4.ref, alt=s4.alt,
                      group=[f"{cls(g)} (g={int(g)})" for g in s4.n_ins34_non_self],
                      assembly_origin=s4.parent_of_origin.map({"maternal": "mother", "paternal": "father"}),
                      method="Pedigree transmission (Sasani 2019 / Porubsky 2025; phased by the authors)"))
cols = ["sample", "chrom", "pos", "ref", "alt", "group", "assembly_origin", "method"]
t = pd.concat([a[cols], b[cols], c[cols], d[cols], e[cols]], ignore_index=True)
t["cohort"] = ["SSC (Noyes 2026, long-read)" if m.startswith("Noyes") else
               ("Utah CEPH pedigrees" if m.startswith("Pedigree") else "1000 Genomes") for m in t["method"]]
t = t.rename(columns={"assembly_origin": "parent_of_origin"})
t["density_class"] = t["group"].str.split(" ").str[0]
t = t.drop_duplicates(["chrom", "pos", "alt"], keep="last")  # NA19983 appears once (HGSVC3 supersedes nothing)
t.to_csv(f"{FIX}/results/19c_TableS5_longread_parent_of_origin.tsv", sep="\t", index=False)
t.to_csv(f"{BASE}/tables/TableS5_longread_parent_of_origin.tsv", sep="\t", index=False)

ph = t[t["parent_of_origin"].isin(["mother", "father"])]
tab = ph.groupby("density_class")["parent_of_origin"].value_counts().unstack(fill_value=0)
print("Phased non-Icelandic de novo 3-4 bp duplications (1000 Genomes + Noyes 2026 + Utah pedigrees):\n", tab, "\n")
print(ph.groupby(["cohort", "density_class"])["parent_of_origin"].value_counts().unstack(fill_value=0), "\n")
print("Not resolvable (insertion absent from assembly):",
      int((t["parent_of_origin"] == "insertion absent from assembly").sum()))

def mf(cls, cohort=None):
    g = ph[ph["density_class"].isin(cls) & ((ph.cohort == cohort) if cohort else True)]
    return int((g.parent_of_origin == "mother").sum()), int((g.parent_of_origin == "father").sum())

rows = []
hm, hf = mf(["hotspot_ge10"])
bm, bf = mf(["background_0to4"])
mm, mfa = mf(["moderate_5to9"])
g1k = "1000 Genomes"
for label, (m, f), (m0, f0) in [
    ("hotspot >=10/kb vs background 0-4/kb (all non-Icelandic phased)", (hm, hf), (bm, bf)),
    ("hotspot+moderate >=5/kb vs background 0-4/kb", (hm + mm, hf + mfa), (bm, bf)),
    ("1000 Genomes only: hotspot vs background (same cohort, same methods)", mf(["hotspot_ge10"], g1k), mf(["background_0to4"], g1k)),
    ("all hotspots vs 1000 Genomes background only", (hm, hf), mf(["background_0to4"], g1k)),
]:
    o, p = stats.fisher_exact([[m, f], [m0, f0]])
    rows.append(dict(test=label, mat=m, pat=f, mat_pct=100 * m / (m + f), bg_mat=m0, bg_pat=f0,
                     bg_mat_pct=100 * m0 / (m0 + f0), OR=o, p_fisher_2s=p))
for label, (m, f) in [("hotspot >=10/kb", (hm, hf)), ("hotspot >=10/kb, long-read only (excl. short-read HG00691)", (hm - 1, hf))]:
    for null in (0.30, 0.25):
        rows.append(dict(test=f"{label} vs {int(null*100)}% maternal null (binomial)", mat=m, pat=f,
                         mat_pct=100 * m / (m + f), p_binom_2s=stats.binomtest(m, m + f, null).pvalue,
                         p_binom_1s=stats.binomtest(m, m + f, null, alternative="greater").pvalue))
res = pd.DataFrame(rows)
res.to_csv(f"{FIX}/results/19c_summary_tests.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(res.round(5).to_string(index=False))
