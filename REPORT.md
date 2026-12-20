# Report: testing Claude Conjecture #152

*Kamen Petrov Levi, December 2026. Plain-language companion to `manuscript/manuscript.pdf`.*

## The question

Almost all new mutations in human children come from the father, because sperm-producing cells keep dividing throughout a man's life. Claude Conjecture #152, found by AI agents in public data, claimed an exception: tiny insertions that copy 3–4 letters of DNA next to themselves ("3–4-bp tandem duplications") mostly come from the mother when they occur in certain mutation-prone spots ("hotspots"). The evidence came from one Icelandic study. The conjecture listed four reasons for doubt: raw sequencing reads weren't checked; nothing had been replicated outside Iceland; the effect might be a general regional effect rather than one specific to duplications; and gene length muddled a proposed link to egg-cell (oocyte) gene activity.

## What we did

We re-analysed the Icelandic data, then tested the same patterns in three independent groups of families (the Simons Simplex Collection, MSSNG and the 1000 Genomes Project), using only public data. Throughout, we kept three kinds of evidence apart: re-checking Iceland (robustness only), repeating the pattern elsewhere (replication), and directly determining which parent each mutation came from outside Iceland (the real test of the maternal claim).

## What we found

1. **Iceland reproduces.** In hotspots, 36 of 40 traceable duplications came from the mother, against 30% elsewhere. Because the conjecture was found in this dataset, this shows the result is robust, not that it is true elsewhere.
2. **The effect is specific.** Other mutation types at the same places (single-letter changes, deletions, other insertions) show no maternal shift, so it isn't a general regional effect.
3. **The hotspot pattern replicates.** In the other cohorts, duplications land in hotspots 13–23 times more often than ordinary new mutations from the same families, measured rather than assumed. They also cluster at the ends of gene pairs that run toward each other ("convergent 3′ ends"), about 3 times more than ordinary mutations, in every cohort, and more than deletions.
4. **Raw reads check out**, with one catch: in 1000 Genomes, whose DNA comes from immortalised blood cell lines, some apparent mutations in antibody genes are cell-line artefacts and must be excluded.
5. **The maternal claim: independent support, still small.** Outside Iceland, using public long-read data that separate the mother's and father's copies (genome assemblies of 1000 Genomes families, plus a published long-read study of autism families by Noyes et al. 2026), 6 of 7 hotspot duplications came from the mother, against 13 of 42 ordinary duplications, including some from two large Utah families (p = 0.010). The part that was fixed fully in advance (1000 Genomes alone) gives 5 of 6 (p = 0.031). One more case (HG01887) is being phased from raw reads; it will be reported whatever it shows, and the overall result stays significant either way.
6. **Egg-cell gene activity: not established.** The link holds in Iceland after accounting for gene length, but not elsewhere, and activity in other tissues predicts almost as well.
7. **An indirect test using the X chromosome** (which spends more time in mothers) can't separate the possibilities and is reported as uninformative.

## Related work

While we worked, Andrew Robinson posted an independent AI-assisted verification of #152 on Zenodo (18 December 2026). It reached the same conclusions as we did on where the duplications occur and on their specificity, and added other checks (a Korean cohort, meiotic hotspots, mothers' ages). It did not test whether hotspot duplications are maternal outside Iceland, which it said required restricted data; that is our main contribution. Reading its sources led us to the Noyes et al. data, which supplied one more maternal hotspot case.

## What it means

The conjecture's description of where these mutations happen is now well replicated. That they come mostly from mothers now has independent support, but from only seven cases. About ten in total would settle it, and upcoming long-read releases of family genomes (HPRC, HGSVC) should provide them. A possible mechanism (DNA tangling during gene activity in long-lived egg cells) is a hypothesis to test, not a finding.

## How this was made

Two AI systems helped. Google Antigravity (Gemini) wrote the first analysis and draft. Anthropic Claude audited it, fixed the errors it found (wrong comparison baselines, assumed backgrounds, one-sided tests, an over-interpreted interaction, unmasked artefacts), added the long-read phasing and drafted the final paper. Antigravity added a second background measurement and the X-chromosome test. Everything was checked and directed by the author, who is responsible for the content. All code and tables are in this repository.
