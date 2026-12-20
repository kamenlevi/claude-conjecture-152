# Testing Claude Conjecture #152: de novo 3–4-bp tandem duplications at human indel hotspots

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25447358.svg)](https://doi.org/10.5281/zenodo.25447358)

**Preprint:** Levi KP (2026). Zenodo. [doi:10.5281/zenodo.25453271](https://doi.org/10.5281/zenodo.25453271)

**Author:** Kamen Petrov Levi (independent researcher) · kamenlevi@gmail.com · ORCID [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919)
**Conjecture:** [Claude Conjectures #152](https://conjectures.claude.com/genome-gazing/152), *"De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"*
**Paper:** [`manuscript/manuscript.pdf`](manuscript/manuscript.pdf) (source: `manuscript/manuscript.tex`)

## Results in brief

| Claim | Evidence | Status |
|---|---|---|
| Icelandic hotspot duplications are ~90% maternal | 36/40 maternal in ≥10/kb gnomAD windows vs 30% background, p = 1.1e-13; self-counting excluded | **Reproduced** (discovery cohort, so not independent) |
| The maternal shift is specific to 3–4-bp duplications | No shift for SNVs, 1–4-bp deletions, 2-bp duplications or other insertions at the same loci | **Supported** |
| Duplications concentrate in gnomAD hotspots outside Iceland | vs ~1,000 measured same-cohort de novo SNVs per cohort: SSC OR 12.8 (p = 2.5e-10), 1000 Genomes OR 23.3 (p = 1.8e-8) | **Replicated** |
| Duplications concentrate at convergent gene 3′ ends | 3.3× vs same-cohort SNVs (p = 4e-16), in each of SSC, MSSNG and 1000 Genomes; exceeds deletions; also seen in gnomAD | **Replicated** |
| Hotspot duplications are maternal outside Iceland | 6/7 maternal vs 13/42 background (OR 13.4, p = 0.010), from HPRC/HGSVC3 assemblies of 1000 Genomes trios + the Noyes 2026 long-read SSC callset, with phased CEPH pedigree calls added to the background; 1000 Genomes alone (pre-specified) 5/6 vs 10/31, p = 0.031; HG01887 in progress | **Supported, small n** |
| Oocyte transcription explains the convergent-end pattern | Length-matched effect in Iceland (MH OR 3.1, p = 0.0014) but not outside (1.5, p = 0.21); somatic tissues also predictive | **Not established** |
| X-chromosome (Miyata) test | X:A ratio of rare insertions 0.99 (0.74–1.31), same as deletions | **Uninformative** |

About ten phased non-Icelandic hotspot events in total (seven so far) would confirm or refute the maternal bias at p < 0.001.

## Related work

Andrew Robinson posted an independent multi-agent verification of eight conjectures, including #152, on Zenodo on 18 December 2026 ([doi:10.5281/zenodo.25365670](https://doi.org/10.5281/zenodo.25365670)). It overlaps our convergent-3′-end replication and specificity controls (concordant results) and adds a Korean cohort, a PRDM9/DMC1 control and a maternal-age power analysis. It did not test hotspot enrichment or parent of origin at hotspots outside Iceland, which it said awaited controlled-access data. Our long-read parent-of-origin test fills that gap with public data. Reading its sources led us to the Noyes 2026 callset, whose one hotspot duplication (chr13:101721223, 39/kb) is maternal; the paper discloses that it was scored after its parent of origin was known.

## Repository layout

```
manuscript/          unified paper (manuscript.tex / .pdf)
figures/             fig1_main (main figure), figS1_supplementary
tables/              Tables S1–S7 (TSV)
scripts/01–14        original pipeline (Antigravity; 07/08/10b/12 now two-sided)
scripts/15, 16       Antigravity: empirical background draw 2 (seed 42); chrX window scan
audit/scripts/15–25  Claude audit and merge analyses (see map below)
audit/results/       their outputs and logs
audit/archive/       superseded audit drafts (kept for the record)
results/             outputs of scripts/01–16 (caches excluded)
data/                downloaded public inputs (not in git; see Methods for sources)
```

## Where each number comes from

| Paper item | Script | Output |
|---|---|---|
| Table 1, Fig. 1A (Iceland by gnomAD density) | `scripts/03c`, `scripts/12` | `results/palsson_gnomad_scored.tsv` |
| Intra-gene quintiles, indel-class controls (Fig. S1A) | `scripts/06`, `scripts/08` | console output (Table 1, Fig. S1A redrawn by `audit/scripts/24`) |
| Hotspot vs empirical background (Fig. 1B, Table S6) | `audit/scripts/16` (draw 1), `scripts/15` (draw 2), `audit/scripts/22` (pooling, IG mask, Mantel–Haenszel) | `audit/results/22_pooled_background_tests.tsv` |
| Convergent 3′-end, same-cohort baselines (Fig. 1C) | `audit/scripts/17` | `audit/results/17_convergent_same_cohort_baselines.tsv`, `17_three_prime_quintile_two_sided.tsv` |
| gnomAD population-level 3′-end ratios, chrX test (Table S7) | `scripts/16` (window scan), `audit/scripts/23` (locus bootstrap) | `results/miyata_chrx_windows.tsv`, `audit/results/23_chrx_autosome_summary.tsv` |
| Raw-read audit, short-read phasing (Table S1) | `scripts/09b`, `scripts/14` | `tables/TableS1_*` |
| Non-Icelandic parent of origin (Table 2, Fig. 1D, Table S5) | `audit/scripts/19` (HPRC), `19b` (HGSVC3), `25` (Noyes 2026 callset), `21` (HG01887 raw HiFi), `19c` (combine + tests) | `audit/results/19c_*`, `25_noyes2026_ins34.tsv` |
| Oocyte / gene length / GTEx (Fig. S1B) | `audit/scripts/15` | `audit/results/15_*.tsv` |
| Figures 1 and S1 | `audit/scripts/24` | `figures/` |

## Reproducing

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```
Inputs are public (Palsson et al. 2025 Zenodo, denovo-db v1.8, gnomAD v4.1.1, GENCODE v44, GSE107746, GTEx v8, 1000 Genomes CRAMs, HPRC/HGSVC3, Noyes et al. 2026 Supplementary Data 1 placed at `data/noyes2026/`). gnomAD, CRAM and long-read data are streamed by region, not downloaded. Run the original pipeline (`scripts/01`–`16`) and then the audit scripts in numeric order; `audit/scripts/24` redraws the figures. The HG01887 job (`audit/scripts/21`) streams ~400 GB at most and stops early once its pre-registered rule is met; start it with `audit/scripts/21_launch_hg01887.sh` (resumable).

## What the audit changed

The first version of this project (commits up to `720b838`) was written with Google Antigravity (Gemini). An independent audit with Anthropic Claude found and corrected:

1. **Wrong baseline for convergent 3′ ends**: the Icelandic SNV fraction (2.11%) was used for every cohort; 1000 Genomes' own is 1.19%. Same-cohort baselines now give 3.28× pooled (was 2.60×).
2. **Assumed hotspot background**: p-values were computed against an assumed 0.5%. Two independent empirical draws (Claude seed 152, Antigravity seed 42) now measure it at 0.3–0.7% per cohort. Pooling them also showed that one draw had not masked immunoglobulin loci in 1000 Genomes: all 7 of its hotspot-window SNVs were IG artefacts.
3. **One-sided tests** reported as two-sided (`scripts/07`, `08`, `10b`, `12`; fixed by Antigravity, and in the audit scripts).
4. **Oocyte × gene-length "multiplicative interaction"**: it disappears with continuous predictors, shows residual length confounding, and doesn't replicate outside Iceland after length matching. It is now reported as suggestive only.
5. **Overstated claims** ("zero circularity", "first", "novel" for 1000 Genomes calls, which are in gnomAD): removed.
6. **New evidence**: long-read parent-of-origin phasing (HPRC, HGSVC3, Noyes 2026), an independent test of the maternal claim outside Iceland.

## Licence, citation and AI disclosure

Code: MIT. Text, figures and tables: CC BY 4.0. Cite the preprint, Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25453271](https://doi.org/10.5281/zenodo.25453271), or this repository: Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25447358](https://doi.org/10.5281/zenodo.25447358) (see `CITATION.cff`).
Two AI systems were used under the author's direction; the author checked the work and takes responsibility for it. Google Antigravity (Gemini) wrote the original pipeline, the second background draw and the chrX scan. Anthropic Claude (Claude Code) audited and corrected the pipeline, wrote the long-read phasing, pooled-background, chrX-summary and figure scripts, and drafted the unified paper.
