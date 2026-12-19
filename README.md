# Zero-Circularity Reproduction, Multi-Cohort Hotspot Replication, and 1000 Genomes Raw-Read Audit of Human Germline 3–4-bp Tandem Duplication Hotspots (Claude Conjecture #152)

**Author:** Kamen Petrov Levi (Independent Researcher)  
**Email:** kamenlevi@gmail.com  
**ORCID:** [https://orcid.org/0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919)  
**Target Conjecture:** [Claude Conjectures #152](https://conjectures.claude.com/genome-gazing/152)

---

## Summary of Findings

We conducted an independent, end-to-end computational audit of Anthropic's **Claude Conjecture #152** (*"De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"*), integrating `Palsson et al. 2025`, `gnomAD v4.1.1`, **three independent non-Icelandic WGS cohorts** from `denovo-db v.1.8` (deduplicated SSC, MSSNG, and 1000 Genomes), **two multi-generation pedigree datasets** (Utah CEPH `Sasani et al. 2019` and CEPH 1463 `Porubsky et al. 2025`), raw 30× CRAM alignments from `1000 Genomes Project`, purified human oocyte scRNA-seq (`GSE107746`), and `GTEx v8`.

1. **Zero-circularity reproduction in Iceland (`Palsson et al. 2025` + `gnomAD v4.1.1` Tabix):** Inside 1-kb gnomAD hotspots ($\ge 10$ PASS rare 3–4-bp insertions/kb, strictly excluding self), Icelandic 3–4-bp duplications are **90.0% maternal** (36M vs 4P, $\text{OR}=21.28$, two-sided Fisher $p=1.12\times 10^{-13}$ vs 29.7% in 0–4/kb; moderate 5–9/kb: 51.7%, $p=0.021$), rising to **94.4% maternal** (17M vs 1P, $p=3.84\times 10^{-8}$) for novel variants absent from gnomAD and **87.5% maternal** (14M vs 2P, $p=4.71\times 10^{-6}$) in $>80\%$-phased children.
2. **Intra-gene 5′→3′ surge & exact 3–4-bp specificity (zero gnomAD input):** Across matched-length `GENCODE v44` gene quintiles, Icelandic maternal share stays flat at 18–22% across the 5′ 60% before surging to **64.3%** in the 3′ quintile and **71.4%** at convergent 3′ ends (two-sided $p=1.89\times 10^{-4}$ vs $>10$ kb), with **zero** shift for SNVs, 1–4-bp deletions, 2-bp duplications, or non-duplication insertions.
3. **Multiplicative Long-Gene × Oocyte-Transcription interaction:** Hotspots occur selectively in **long convergent genes with high purified human oocyte expression** (`GSE107746`; $\text{OR}=7.25$, $p=3.28\times 10^{-7}$; **replicating independently in non-Icelandic cohorts alone at $\text{OR}=5.99$, $p=6.5\times 10^{-4}$**), with null effects in Testis, Liver, Brain, and somatic CTCF/RAD21/MCF7 TOP2B peaks.
4. **Multi-cohort non-Icelandic hotspot replication & 1000 Genomes 30× CRAM audit:** Convergent 3′-end enrichment replicates across all three independent non-Icelandic WGS cohorts ($n=1,186$ deduplicated; $2.60\times$, $p=9.42\times 10^{-12}$; deduplicated SSC $2.65\times$, MSSNG $2.69\times$, 1000G $2.32\times$); gnomAD hotspot enrichment replicates in SSC An 2018 (`7.2%`, $p=3.45\times 10^{-20}$) and 1000 Genomes (`6.6%` non-IG, $p=3.52\times 10^{-11}$, vs `0/150` flanks); 14 cross-continent collisions ($\le 5$ kb) include a triple collision at *MFSD4B/REV3L*; and direct AWS S3 30× CRAM auditing of 64 1000 Genomes trios validates **10/10** convergent-3′-end and **11/13** non-IG hotspot calls as true DNMs while flagging 3 B-cell LCL `IGK`/`IGH` artifacts.
5. **What remains unproven:** Independent non-Icelandic replication of the **maternal bias itself** remains statistically underpowered across all public phased datasets audited (`2/2` phased `g>=10` maternal in 1000G CRAMs with 0 additional via ±2.5 kb multi-hop phasing, $p=0.09$ vs 30% null; Utah CEPH $n=29$ has `2/29` hotspots, both unphased G3; CEPH 1463 $n=6$ has `0/6` hotspots and `3/3` phased paternal background calls). Exploratory maternal-age shifts (two-sided $p=0.031$ in hotspots, $p=0.012$ at convergent 3′ ends) and the TOP2/cohesin mechanistic hypothesis likewise warrant larger phased long-read cohorts and direct biochemical tests.

---

## Repository Structure

- `manuscript/manuscript.pdf` & `manuscript/manuscript.tex` — Preprint manuscript.
- `figures/fig1_conjecture152_summary.pdf` & `.png` — 4-panel summary figure (300 DPI + vector PDF).
- `tables/TableS1_1000G_CRAM_validation_phasing.tsv` — Raw 30× CRAM validation & Mendelian phasing for 64 1000 Genomes trios.
- `tables/TableS2_cross_continent_collisions.tsv` — All 14 cross-continent ($\le 5$ kb) Icelandic–non-Icelandic *de novo* duplication collisions.
- `tables/TableS3_Palsson_gnomAD_hotspots_ge10.tsv` — All 69 Icelandic gnomAD $\ge 10$/kb hotspot 3–4-bp duplications.
- `tables/TableS4_Sasani_Porubsky_pedigrees.tsv` — Full gnomAD v4.1.1 scores & parent-of-origin calls for all 29 autosomal Utah CEPH (Sasani 2019) and 6 CEPH 1463 (Porubsky 2025) 3–4-bp `dup_unrepeated` calls.
- `scripts/` — Complete numbered Python 3 analysis scripts (`01` through `14`).

## Reproducing the Analysis

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 scripts/12_verify_all_numbers.py
python3 scripts/13_reviewer_audit_fixes.py
python3 scripts/11_make_figures.py
```

## License & AI Assistance Disclosure

Code is licensed under **MIT**; manuscript text, figures, and derived tables are licensed under **CC BY 4.0**.  
An AI coding/research assistant (Google DeepMind Antigravity / Gemini) was used for writing analysis scripts, querying public APIs, and drafting text/figures, and an independent AI model (Anthropic Claude) provided critical peer-review feedback on an earlier draft, all under the direction, verification, and sole responsibility of the human author (Kamen Petrov Levi).
