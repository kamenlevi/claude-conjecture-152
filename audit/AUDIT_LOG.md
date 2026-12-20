# fixes_claude — audit fixes for Conjecture #152 (Claude, 2026-12-20)

This folder holds Claude's fixes for the code/data audit of this project. **No original file was modified.**
Everything here is new: scripts `15`–`18`, their outputs, a revised figure, and a revised manuscript/report/feedback.
Branch: `fix/claude-audit`.

Re-run (from the project root, with the project `.venv`; no new dependencies):

```bash
python3 audit/scripts/15_oocyte_length_proper.py
python3 audit/scripts/16_empirical_gnomad_background.py 500 8   # network: streams gnomAD v4.1 from GCS, ~30 min
python3 audit/scripts/16b_background_tests.py
python3 audit/scripts/17_same_cohort_baselines.py
python3 audit/scripts/18_make_figures_revised.py
python3 audit/scripts/19_longread_assembly_phasing.py   # network: streams HPRC r2 alignments by region, ~20 min
python3 audit/scripts/19b_hgsvc3_dipcall_phasing.py     # network: HGSVC3 dipcall + 1kGP panel
python3 audit/scripts/19c_longread_parent_of_origin_summary.py
cd audit/manuscript && pdflatex manuscript_revised.tex && pdflatex manuscript_revised.tex
```

## Findings and what was done about each

| # | Problem found in the audit | Where | Fix | Result after fix |
|---|---|---|---|---|
| 1 | Long-gene × oocyte "multiplicative interaction" was never tested; the one significant stratum out of three was reported | `scripts/10`, `10b` | `15`: formal likelihood-ratio tests, continuous models, discovery (Iceland) vs replication (non-Iceland) fitted separately | Interaction LRT, original tertile design: Iceland p=0.037, non-Iceland p=0.021 (not 6.5e-4). Continuous oocyte×length interaction: p=0.25 / 0.54 / 0.82 (Iceland / non-Iceland / pooled) |
| 2 | "Replicates in non-Icelandic data alone" was a subset of the pooled data used to choose the design | `scripts/10` (`any_dnm` = Palsson + denovo-db) | `15`: Iceland-only and non-Iceland-only outcomes | Non-Icelandic, length-controlled: oocyte OR/SD 1.24 (p=0.10); length-matched MH OR 1.50 (p=0.21). **Not replicated** |
| 3 | Residual length confounding inside the long tertile (median split over all pairs) | `scripts/10`, `10b` | `15`: oocyte split within gene-length deciles (Mantel–Haenszel) | Iceland MH OR 3.10 (p=0.0014) survives; non-Iceland 1.50 (p=0.21) does not |
| 4 | "Null in testis, liver, brain" was claimed without running those tissues through the same design | `scripts/10b` (testis only) | `15`: all 54 GTEx tissues through the identical design | Oocyte has the largest long-tertile OR of 55 profiles, but 4 / 19 / 23 GTEx tissues are also p<0.05 (Iceland / non-Iceland / pooled). In Iceland continuous models, fibroblast (p=0.004) and testis (p=0.027) predict at least as well as oocyte (p=0.014) |
| 5 | No negative-control outcome run through the oocyte design | — | `15`: Icelandic 3–4-bp del, 1-bp del, 1-bp ins; non-Icelandic non-dup ins | 3–4-bp deletions also associated (MH OR 1.42, p=0.012); others null |
| 6 | Hotspot p-values (3.45e-20, 3.52e-11) tested against an **assumed** 0.5% background; measured control was 0/150 flanks (95% upper bound ≈2%) | `scripts/12` | `16` + `16b`: 500 random same-cohort de novo SNVs per cohort scored with the identical gnomAD window | **Survives, but far weaker than claimed.** Measured SNV background in ≥10/kb windows: SSC 0.40%, MSSNG 0.20%, 1000G 1.40%, Iceland 0.60%. SSC 24/334 (7.2%) vs 2/500: OR 19.3, p=2.3e-8 (was 3.45e-20). 1000G non-IG 13/196 (6.6%) vs 7/500: OR 5.0, p=5.5e-4 (was 3.52e-11); at ≥5/kb 1000G is marginal (10.7% vs 6.0%, p=0.036). Iceland 69/818 vs 3/500: OR 15.3, p=8.2e-12 |
| 7 | Convergent 3′-end enrichment used the **Icelandic** SNV fraction (2.105%) as the baseline for non-Icelandic cohorts; `07` one-sided | `scripts/07`, `13` | `17`: same-cohort de novo SNVs (and 3–4-bp deletions) from denovo-db, two-sided Fisher | **Survives and strengthens**: pooled 3.28× (p=4.1e-16); SSC 2.58× (4.8e-5), MSSNG 2.67× (9.3e-7), 1000G 4.10× (2.0e-4; 1000G SNV fraction is only 1.19%). Dups > same-cohort 3–4-bp deletions (p=6.5e-5); deletions themselves 1.84× |
| 8 | 3′-quintile test one-sided although manuscript says all two-sided | `scripts/10b` | `17` two-sided | 28.4% vs 20%: p=9.2e-7 (was 5.6e-7); vs same-cohort SNVs 20.2%: p=2.6e-6 |
| 9 | Pooled n=1,186 silently includes 17 sites from three unnamed denovo-db studies (PMIDs 29700473, 27525107, 30504930) | `scripts/04` output | `17` restricts to the four named studies (n=1,181); manuscript discloses | — |
| 10 | "Novel" (absent from gnomAD) is uninterpretable for 1000G calls: 1000G samples are in gnomAD v4.1 genomes | manuscript | disclosed in manuscript | — |
| 11 | The two maternal 1000G hotspot phasings each rest on one informative SNP; RHBDD1 mother has 1/20 alt reads | `TableS1` | disclosed in manuscript | — |
| 12 | "Zero-circularity" overclaims: Iceland analysis re-uses the discovery cohort and its thresholds | title, abstract | wording revised | — |
| 13 | Maternal bias outside Iceland rested on 2 short-read phasings (p=0.09); 9 confirmed hotspot DNMs unphased | `scripts/09b`, `14` | `19`/`19b`/`19c`: public long-read haplotype-resolved assemblies (HPRC r2 trio assemblies; HGSVC3 + parental SNPs) | **5/6 hotspots maternal (83%)** vs 10/31 background (32%, same cohort + method): Fisher p=0.031; binomial vs 30% p=0.011. HG01114 paternal; NA19983 maternal confirmed. 4/39 HPRC calls absent from assembly (no hotspots) |

Checks that **passed** (no fix needed): Iceland numbers reproduce exactly from `results/palsson_gnomad_scored.tsv`
(36M/4P, OR 21.28, p=1.12e-13); no failed / empty gnomAD windows in any scored file (0 NaN, 0 windows with <50 SNVs);
the 36 maternal hotspot sites are at 35 distinct loci (>5 kb apart); 1000G phasing logic (Mendelian-informative SNP
rules, fragment linkage) is correct as coded.

Not audited line-by-line: `01`, `04`, `14`, Tables S2/S4.

## Files

- `scripts/15_oocyte_length_proper.py` → `results/15_oocyte_length_proper.tsv`, `results/15_tissue_specificity_all_gtex.tsv`, `results/15_oocyte_length_proper.log`
- `scripts/16_empirical_gnomad_background.py` → `results/gnomad_background_snv_scored.tsv`, `results/gnomad_bg_cache.json`, `results/16_gnomad_background.log`
- `scripts/16b_background_tests.py` → `results/16b_hotspot_vs_empirical_background.tsv`, `results/16b_background_tests.log`
- `scripts/17_same_cohort_baselines.py` → `results/17_convergent_same_cohort_baselines.tsv`, `results/17_three_prime_quintile_two_sided.tsv`, `results/17_same_cohort_baselines.log`
- `scripts/18_make_figures_revised.py` → `figures/fig1_conjecture152_summary_revised.{png,pdf}` (panels A/B unchanged; C and D replaced)
- `scripts/19_longread_assembly_phasing.py`, `19b_hgsvc3_dipcall_phasing.py`, `19c_longread_parent_of_origin_summary.py` → `results/19_*.tsv`, `results/19b_*.tsv`, `results/19c_TableS5_longread_parent_of_origin.tsv` (new Table S5), `results/19c_summary_tests.tsv`
- `manuscript/manuscript_revised.{tex,pdf}` (+ `manuscript_changes.worddiff`, word-level diff against the original `manuscript/manuscript.tex`), `REPORT_revised.md`, `ANTHROPIC_FEEDBACK_revised.txt`

## Bottom line after fixes

Holds: Icelandic maternal hotspot signal (as a re-analysis); non-Icelandic convergent 3′-end enrichment (now against
same-cohort baselines); gnomAD hotspot enrichment in SSC and (more weakly) 1000G against a measured same-cohort background; 1000G raw-read validation.
Does not hold as claimed: the multiplicative long-gene × oocyte interaction and its "independent non-Icelandic
replication"; oocyte specificity versus other tissues.
New: first independent support for the maternal bias outside Iceland from public long-read assemblies — 5/6 hotspots maternal vs 32% background (p=0.031; binomial p=0.011), pre-specified threshold, samples chosen only by data availability.
Still not decisive: n=6, one LCL cohort, one hotspot paternal; ~10+ phased hotspots needed for p<0.001. Remaining 1000G hotspot children lack long reads (NA10860, HG04151, NA19154, HG01616) or have only unaligned HiFi (HG01887).

## Path to ≥10 phased non-Icelandic hotspots without outside data (`scripts/20`)

Public data is exhausted at 6 phased hotspots (+1 if HG01887's raw HiFi were downloaded and aligned). Checked and
ruled out: Goldmann 2016 supplement (SNVs only), denovo-db (no parent-of-origin field), Sasani 2019 G3 calls
(de-identified IDs), 1KG-ONT-Vienna and `s3://1000g-ont` (unrelated individuals only), IGSR Han Chinese / GGVP collections.

The 5 still-unphased 1000G hotspot children are Coriell cell lines whose DNA can be bought. Only the **child's** DNA
is needed: parental genotypes are already known from the 30x data. `results/20_amplicon_phasing_targets.tsv` lists the
nearest parent-informative SNP for each child (with the maternal allele):

| Child | DNM | g/kb | Nearest informative SNP | Amplicon |
|---|---|---|---|---|
| HG04151 | chr12:98743474 T>TATC | 28 | −1,163 bp | ~2.2 kb |
| NA19154 | chr17:59696643 T>TATC | 22 | +1,459 bp | ~2.5 kb |
| HG01616 | chr22:31438691 G>GTTGA | 17 | −918 bp | ~1.9 kb |
| HG01887 | chr7:109654358 A>ATAAT | 12 | +782 bp | ~1.8 kb |
| NA10860 | chr12:911872 A>AATT | 33 | +33,712 bp | not PCR-able; needs targeted ultra-long nanopore |

Long-range PCR plus nanopore amplicon sequencing of the first four gives 10 phased events. 4/4 maternal → 9/10,
binomial p≈1.4e-4 vs a 30% null; 3/4 → 8/10, p≈1.6e-3. Pre-register the plan (threshold ≥10/kb, 30% null,
these 4 samples) before sequencing.

## Overnight job: HG01887 (`scripts/21`)

**Status (2026-12-20 ~02:10): STOPPED, not finished.** The Mac was on an iPhone Personal Hotspot (gateway 172.20.10.1), so the job would have pulled roughly 40–100 GB over mobile data. (Another session first thought it was slowing its upload; that turned out to be the phone's cellular upload limit.) It was stopped after ~10 minutes; the checkpoint (file 1, read 5,000) is intact. Restart it with the command below once on a normal (unmetered) connection.

Streams HG01887's raw HPRC HiFi BAMs (4 × ~100 GB, unaligned) without saving them, keeps only reads that contain the
exact 30 bp on either side of chr7:109654358, phases each read with 21 parent-informative SNPs, and stops as soon as
≥2 insertion reads agree on one parent and ≥1 reference read sits on the other. It runs at nice 19 with ~3% CPU and
~40 MB RAM; the limit is download speed (~2.6 MB/s here, ~9 GB/h), so the expected run time is ~4–5 h, longer if unlucky.
It is checkpointed: if interrupted, rerun the same command and it resumes.

```bash
tail -f audit/results/21_hg01887.log            # progress
cat audit/results/21_hg01887_result.tsv         # result, once finished
python3 audit/scripts/19c_longread_parent_of_origin_summary.py   # folds HG01887 into Table S5 + tests
```
Restart if needed (from the project root):
```bash
nohup caffeinate -is nice -n 19 taskpolicy -c utility .venv/bin/python3 -u audit/scripts/21_hg01887_hifi_stream_phasing.py run >> audit/results/21_hg01887.stdout 2>&1 &
```
