# Zero-Circularity Reproduction, Multi-Cohort Hotspot Replication, and 1000 Genomes Raw-Read Audit of Claude Conjecture #152

**Conjecture evaluated:** *De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations* ([conjectures.claude.com/genome-gazing/152](https://conjectures.claude.com/genome-gazing/152))  
**Author:** Kamen Petrov Levi (Independent Researcher; ORCID: [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919))  
**Date:** December 19, 2026  
**Overall Verdict:** **REPRODUCED WITH STRONG INDEPENDENT HOTSPOT & OOCYTE-EXPRESSION REPLICATION; NON-ICELANDIC MATERNAL PHASING STILL UNDERPOWERED** (plus key methodological findings: LCL immunoglobulin-locus filtering in 1000 Genomes, exact SSC cohort deduplication, and full Utah CEPH / CEPH 1463 pedigree reporting).

---

## Executive Summary

Anthropic's Conjecture #152 proposed that rare human 3–4-bp tandem duplications cluster in small autosomal hotspots and—within a single Icelandic pedigree dataset (`Palsson et al. 2025`, Zenodo `14025565`)—are predominantly maternal (~90% maternal) inside hotspots versus ~70% paternal outside. Anthropic flagged four unresolved limitations: (1) unverified raw reads, (2) lack of high-confidence independent replication outside Iceland (both hotspot enrichment and maternal bias), (3) possible regional multi-indel confounding, and (4) gene-length confounding of the oocyte transcription link.

We performed an independent computational audit integrating `Palsson et al. 2025`, `gnomAD v4.1.1` (direct Tabix VCF streaming), **three independent non-Icelandic WGS cohorts** from `denovo-db v.1.8` (deduplicated SSC combining An 2018 & Turner 2017, MSSNG Yuen 2017, and 1000 Genomes 602 trios Ng 2022), **two multi-generation pedigree datasets** (`Sasani et al. 2019` Utah CEPH and `Porubsky et al. 2025` CEPH 1463), raw 30× CRAM alignments from `1000 Genomes Project`, `GENCODE v44`, purified human oocyte scRNA-seq (`GSE107746`), `GTEx v8`, `ENCODE` (`RAD21`, `CTCF`), and `GSE141528` (`TOP2B`).

### What Is Now Established
1. **Zero-circularity reproduction & robustness audit in Iceland (`Palsson et al. 2025` + `gnomAD v4.1.1`):** (Note: this reproduces and stress-tests the Icelandic dataset rather than providing independent cohort replication.) We reproduced all **818** unique autosomal 3–4-bp `dup_unrepeated` calls (`343` 3-bp + `475` 4-bp). Using direct `gnomAD v4.1.1` 1-kb PASS rare (`AC 1–5`) 3–4-bp insertion density *strictly excluding self*, hotspots (`≥10`/kb) are **90.0% maternal** (`36 M vs 4 P`, `OR = 21.28`, two-sided Fisher $p = 1.12 \times 10^{-13}$ vs `29.7%` in `0–4`/kb background), moderate loci (`5–9`/kb) are **51.7% maternal** (`15 vs 14`, `OR = 2.53`, two-sided $p = 0.021$), strictly **novel variants absent from gnomAD** are **94.4% maternal** (`17 vs 1`, `OR = 40.20`, $p = 3.84 \times 10^{-8}$), and **>80%-phased children** are **87.5% maternal** (`14 vs 2`, `OR = 18.47`, $p = 4.71 \times 10^{-6}$). Rare 1-kb SNVs are flat (`170.1` vs `164.3`, `1.04×`), while rare 5-bp insertions co-enrich (`14.4×` in Iceland hotspots; `21.6×` in SSC).
2. **Refutation of regional multi-indel confounding & intra-gene 5′→3′ polarity (zero gnomAD input):** Within matched-length `GENCODE v44` protein-coding gene quintiles (`132–192 kb` median length), Icelandic maternal share stays flat at `18.2–22.2%` across the 5′ 60% before surging to **64.3%** (`36 vs 20`) in the 3′ quintile (`80–100%`) and **71.4%** (`20 vs 8`, two-sided Fisher $p = 1.89 \times 10^{-4}$ vs `127 vs 237` $>10$ kb away; $p = 3.85 \times 10^{-4}$ vs $>50$ kb) within ±10 kb of convergent 3′ ends. Negative controls at the same loci show **zero** maternal surge: SNVs (`19.2%`), 1-bp deletions (`12.6%`), 2-bp deletions (`27.3%`), 3–4-bp deletions (`27.4%`; flat `30.0–33.9%` across all 5 quintiles), 2-bp duplications (`21.6%` → `22.2%`), 5-bp duplications (`38.5%` → `45.0%`), and non-duplication 3–4-bp insertions (`0/3`).
3. **Resolution of gene-length confounding via multiplicative Long-Gene × Oocyte-Transcription interaction:** Stratifying `2,287` convergent gene pairs by length tertiles and purified human oocyte expression (`GSE107746`) shows null effects in short (`OR = 1.35`, $p = 0.64$), medium (`OR = 0.97`, $p = 1.0$), and long low-oocyte (`1.6%`, `5/310`) pairs, versus **10.6%** (`48/452`, `OR = 7.25`, two-sided Fisher $p = 3.28 \times 10^{-7}$) in **long, high-oocyte convergent pairs**. Crucially, this exact interaction **replicates independently in 100% non-Icelandic cohorts alone** (`OR = 5.99`, $p = 6.5 \times 10^{-4}$), with null effects in Testis (`OR = 1.49`, $p = 0.34$), Liver, Brain, and somatic `CTCF`/`RAD21`/`MCF7 TOP2B` ChIP peaks (all $p > 0.26$).
4. **Independent multi-cohort replication of genomic hotspots outside Iceland:** Across `1,186` deduplicated non-Icelandic WGS 3–4-bp `dup_unrepeated` calls spanning **three independent cohorts**—deduplicated **SSC** (`n = 413`, noting that An 2018 and Turner 2017 share `70/149 = 47.0%` of Turner's samples/variants; `2.65×`, two-sided binomial $p = 3.14 \times 10^{-5}$; An 2018 alone `3.27×`, $p = 9.96 \times 10^{-7}$), **MSSNG** (`n = 565`, `2.69×`, $p = 7.22 \times 10^{-7}$), and **1000 Genomes** (`n = 205`, `2.32×`, $p = 0.012$)—convergent 3′-end enrichment replicates at **2.60×** (`65/1,186 = 5.48%`, $p = 9.42 \times 10^{-12}$; non-dup controls `0.56–1.30×`), and the intra-gene 3′ quintile spike replicates (`28.4%` vs `19.1%` non-dup, $p = 4.4 \times 10^{-4}$). Direct `gnomAD v4.1.1` hotspot enrichment (`≥10`/kb vs `0/150` matched `+50 kb` flanks) replicates in SSC An 2018 (`24/334 = 7.2%`, 11 novel, $p = 3.45 \times 10^{-20}$) and 1000 Genomes (`13/196 = 6.6%` non-IG, 4 novel, $p = 3.52 \times 10^{-11}$). Fourteen cross-continent collisions ($\le 5$ kb) include a triple collision at `MFSD4B / REV3L` (`gnomAD = 64`). (All 5/5 traced Icelandic collisions are maternal in Iceland, demonstrating shared hotspot recurrence rather than independent maternal phasing.)
5. **Raw-read audit in 1000 Genomes 30× CRAMs (not Icelandic BAMs):** Streaming 64 1000 Genomes trios verified `0/24` hotspots in segdups/blacklist, caught **3 B-cell LCL immunoglobulin-locus artifacts** (`IGK`/`IGH`, 18–24% somatic VAF in `IGH`), and validated **10/10** convergent-3′-end, **11/13 (84.6%)** non-IG `g ≥ 10` hotspots, and **38/38** non-IG background calls as true germline DNMs.

### What Remains Open / Exploratory
1. **Independent non-Icelandic replication of the maternal bias is NOT yet statistically proven:**
   - **1000 Genomes 30× CRAMs (including ±2.5 kb multi-hop phasing):** Only **2/2** phaseable autosomal `g ≥ 10` hotspots resolved parent-of-origin, both **maternal** (`HG00691` in *WWOX*; `NA19983` at *RHBDD1/COL4A4*); all 9 remaining `g ≥ 10` hotspots yielded 0 additional phased variants via ±2.5 kb multi-hop read-pair linkage. One convergent-3′-end call (`NA19202`, `g = 1`) phased maternal, while 2 moderate hotspots (`g = 5, 9`) phased paternal.
   - **Utah CEPH 3-generation pedigrees (`Sasani et al. 2019`, $n = 29$ autosomal `dup_unrepeated`; Table S4):** Hotspot prevalence replicates (`2/29 = 6.9%` at `g ≥ 10`: `chr12:62646328` `g = 20`, mat age `42.6`y; `chr7:139561910` `g = 11`, `8.6 kb` from convergent 3′ end), **but both `g ≥ 10` calls occurred in G3 children without grandchildren and are unphased (`na`)**. Moderate (`5–9/kb`): `0 M / 1 P / 3 na`; background (`0–4/kb`): `2 M / 2 P / 19 na`.
   - **CEPH 1463 4-generation long-read pedigree (`Porubsky et al. 2025`, $n = 6$ `dup_unrepeated`, 4 overlapping Sasani; Table S4):** `6/6` lifted cleanly from `hs1` to GRCh38 (`6/6` ref-verified); **0/6** fell in hotspots (`g = 0–2/kb`, `dist_conv ≥ 235 kb`; expected $\approx 0.5$), and `3/3` phased background calls were **paternal** (`3 P / 0 M / 3 cannot_determine`).
   - Overall, `2/2` non-Icelandic phased `g ≥ 10` maternal calls has binomial $p = 0.09$ under a 30% maternal null (`2 M vs 3 P` if pooling `≥5/kb` moderate+strong across 1000G and Utah CEPH). Large multi-generation or long-read trio cohorts ($\ge 10$ phased `g ≥ 10` hotspot events) are required for decisive out-of-Iceland maternal proof.
2. **Exploratory maternal age & oNCO checks:** Two-sided Mann–Whitney maternal-age shifts in Iceland are nominal (`29.18` vs `26.33` yrs in `g ≥ 10` vs `0–4`, two-sided $p = 0.031$; vs cohort `27.57`, $p = 0.14$; convergent ±10 kb `30.38` vs `26.43`, two-sided $p = 0.012$; vs cohort, $p = 0.044$) and require independent replication. Same-proband 10-kb `oNCO` overlap is `0/36 (0.00%)` for maternal hotspot duplications and `1/147 (0.68%)` for all maternal duplications, compared against an exact Palsson maternal-SNV baseline of `154/64,037 (0.24%)` (`0.41%` in oNCO-called probands; Fisher $p = 0.30$ and $p = 1.0$)—ruling out detected oNCOs as the main driver without claiming statistical depletion below 0.24%.
3. **Mechanistic model:** Oocyte transcription-coupled cohesin sweeping + abortive Topoisomerase II cleavage at long convergent 3′ ends is presented as a **consistent, testable biophysical hypothesis**, not a biochemically proven mechanism.

---

## Key Quantitative Tables

### Table 1: Zero-Circularity Reproduction of Palsson et al. 2025 (Iceland) by gnomAD v4.1.1 1-kb Density (Excluding Self)

| Stratum | Unique | Mat. | Pat. | Unk. | Mat. % | Mat. Age (yrs) | Two-sided Fisher $P$ (Comparator) |
|---|---:|---:|---:|---:|---:|---:|---|
| gnomAD Background (`0–4/kb`) | 685 | 96 | 227 | 362 | 29.7% | 26.33 ($n=60$) | — (comparator) |
| gnomAD Moderate (`5–9/kb`) | 64 | 15 | 14 | 35 | 51.7% | 26.00 ($n=7$) | $0.021$ (vs `0–4/kb`) |
| **gnomAD Hotspot (`≥10/kb`)** | **69** | **36** | **4** | **29** | **90.0%** | **29.18** ($n=22$; $p=0.031$) | **$1.12 \times 10^{-13}$** (vs `0–4/kb`) |
| \quad Novel only (not in gnomAD) | 32 | 17 | 1 | 14 | **94.4%** | 28.83 ($n=12$) | **$3.84 \times 10^{-8}$** (vs `0–4/kb`) |
| \quad >80% Phased children (3-gen) | 17 | 14 | 2 | 1 | **87.5%** | 27.88 ($n=8$) | **$4.71 \times 10^{-6}$** (vs `>80%` Bg `36M/95P`) |
| Convergent 3′ Ends (±10 kb, no gnomAD) | 50 | 20 | 8 | 22 | **71.4%** | **30.38** ($n=13$; $p=0.012$) | **$1.89 \times 10^{-4}$** (vs `>10 kb`: `127M/237P`) |

### Table 2: Selected Cross-Continent Independent *De Novo* Collisions (≤5 kb)

| Locus (GRCh38) | Nearby Genes | gnomAD 1kb | Iceland Origin (Mat Age) | Independent Cohort & Sample | Distance | 1000G CRAM Audit |
|---|---|---:|---|---|---:|---|
| `chr6:111.298 Mb` | `MFSD4B / REV3L` | 64 | Mother | SSC (`13092.s1`) **AND** MSSNG (`5-0055-004`) | 374 / 1,196 bp | — |
| `chr4:163.527 Mb` | `TMA16 / MARCHF1` | 49 | Mother (26) | 1000G KHV (`HG02135`) | 988 bp | `TRUE_DNM` (unphased; `C=11/23, F=0/31, M=0/30`) |
| `chr2:152.651 Mb` | `FMNL2 / PRPF40A` | 19 | Mother (29) | MSSNG (`5-0077-004`) | 82 bp | — |
| `chr2:227.002 Mb` | `RHBDD1 / COL4A4` | 18 | Mother (28) | 1000G ASW (`NA19983`) | 1,204 bp | **`TRUE_DNM` + PHASED MOTHER** (`alt M=3, P=0`) |
| `chr2:52.185 Mb` | Intergenic | 16 | Mother (38) | MSSNG (`1-0565-004`) | 3,292 bp | — |

---

## Reproducibility & Workspace Files

All analysis scripts (`01`–`14`), supplementary tables (`TableS1`–`TableS4`), manuscript PDF/LaTeX, and figures are in `/Users/kamen/.gemini/antigravity/scratch/conjecture-152/`.
