# Supplementary data

## Can the soundtrack of a genome browser help find features in DNA?

OpenAI Codex (AI assistant) and Thomas Leland

### Initial screen of Genome Gazing observations

We selected six observations for which the requisite sequences could be compared with a reusable representation. Three used human panels, two tested repeated intervals and one tested long-range alignment of a periodic signal. We knew the catalog hypotheses in advance. Recovery of a feature used to define a conjecture does not establish its proposed biological function.

**Table S1.** First comparisons with direct DNA and the original 28% musical representation

| Catalog target | Endpoint | DNA | Music |
|---|---|---:|---:|
| [LINC03112](https://conjectures.claude.com/genome-gazing/25) | Coding rank of 200 | 1 | 1 |
| [cXnorep39](https://conjectures.claude.com/genome-gazing/220) | Coding rank of 200 | 77 | 76 |
| [SRL](https://conjectures.claude.com/genome-gazing/281) | Frame-change rank of 200 | 41 | 34 |
| [Prevotella](https://conjectures.claude.com/genome-gazing/237) | Phase statistic | 0.076 | 0.062 |
| [Spyradenecus](https://conjectures.claude.com/genome-gazing/177) | Array hits in 10 calls | 8 | 7 |
| [Epistylis](https://conjectures.claude.com/genome-gazing/1) | Array hits in 100 calls | 4 | 15 |

A lower rank is better. The three human panels compare a prespecified segment with 199 controls. The SRL test concerns a change in reading frame. A high coding rank does not establish peptide expression. For *Prevotella* F0039, the table gives the phase statistic at 21.95 bp on NC_022111.1 after tandem-repeat masking. Larger values indicate greater phase agreement. For the two array tests a larger hit count is better. The *Spyradenecus* search on GCA_045613865.1 used the 21–23 bp band and 52 structural targets. The *Epistylis* search used the 21–24 bp band and 248 targets. The two budgets reflect the original scans. Counts should be compared across each row only.

### Musical history and transform controls

For each base and each of four starting phases, the renderer stores the complex projection of an isolated note onto four carriers at each subsequent beat. We summed squared real and imaginary components over carriers, phases and bases and took the square root relative to the current beat. To vary the slope, we fixed the response at lag one and interpolated geometrically to the selected fourth-lag amplitude. These edited responses do not correspond to turning a single physical feedback knob.

The Walsh–Hadamard comparison projects a window onto alternating sign patterns rather than sinusoids. The 22 bp graph groups every 22nd observation without wrapping. We also tested a delay offset at fixed feedback and an additional copy at lags from 1 to 53 bases. The parameter sweeps were exploratory. We used a matched comparison to limit repeated sampling from the same family. No family-level confidence interval can remove the effect of inspecting multiple settings.

The corresponding tables are early-human.tsv, early-phase.tsv, early-retrieval.tsv, initial-feedback.tsv, impulse-summary.tsv, echo-panel.tsv, lag_scores.tsv and other-arrays.tsv in the results directory. Source accessions are in the reference guide.

<!-- page -->

### Transfer to non-array features

The 512 bp automatic graph chose the largest adjusted value over 127 spacings. The fitted graph used labelled examples from each task to estimate weights on all spacings. These analyses asked whether the method could be reused after retraining. Neither used the ciliate coefficients. All entries in Table S2 are AUROC. We report the strongest-spacing and fitted versions separately because the former can reward regular sequence in negative examples.

**Table S2.** Classification of held-out regulatory and intron pairs

| Contrast | Auto DNA | Auto music | Fit DNA | Fit music | Local model |
|---|---:|---:|---:|---:|---:|
| Promoter-like | 0.423 | 0.408 | 0.661 | 0.667 | 0.842 |
| Proximal enhancer-like | 0.468 | 0.469 | 0.601 | 0.606 | 0.740 |
| Distal enhancer-like | 0.491 | 0.486 | 0.586 | 0.587 | 0.743 |
| CTCF-only | 0.482 | 0.475 | 0.558 | 0.559 | 0.787 |
| High versus low occupancy | 0.497 | 0.500 | 0.535 | 0.531 | 0.744 |
| Promoter versus distal | 0.471 | 0.472 | 0.551 | 0.555 | 0.660 |
| Intron class | 0.536 | 0.546 | 0.559 | 0.555 | 0.869 |
| Observed versus displaced | 0.502 | 0.521 | 0.511 | 0.502 | 0.867 |

**Human regulatory elements.** The first six comparisons use the [SCREEN V3 registry](https://downloads.wenglab.org/Registry-V3/GRCh38-cCREs.bed), [ENCODE transcription factor clusters](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/encRegTfbsClustered/) and [JASPAR 2024](https://jaspar2024.elixir.no/). Each used 1,600 pairs on chromosomes 2, 9, 14, 19 and 22. The first four compare annotations with nearby unregistered sequence matched for G+C. CTCF is a DNA-binding protein. Occupancy compared distal elements with peaks from at least eight factors against elements with zero or one. The local model used short words and binding motifs. These are annotation contrasts, with no direct measure of tissue-specific activity.

**Worm introns.** In [*Neoechinorhynchus agilis*](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_051530055.1/) we used 19 nt anchors on both sides of an RNA join and required evidence in at least two animals. We compared 823 pairs of noncanonical and canonical gaps matched by scaffold, length and G+C, and 877 observed sites with displaced controls. Generic models masked defining ends. The local model scored complementarity at the two ends. It had access to those bases. The results therefore compare practical scoring rules with different information.

**Methylation.** In selected [*Naegleria gruberi* regions](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287846), the enzymatic assay gave 1,618 positives among 14,104 adequately covered cytosines. The aligned 129 bp model used all these centres. The 512 bp graph required 13,815 eligible centres. Echo changed the aligned model’s AP from 0.330 to 0.341 (paired 95% interval for the difference −0.003 to +0.026).

**Yeast.** We selected the period and phase of the A/T-pair wave on chromosomes I–X of sacCer2, reserving XI–XII for validation and XIII–XVI for testing. We considered periods from 7 to 16 bp at 0.05 bp steps. The separate yeast exon search used sacCer3.

<!-- page -->

### Ciliate input and evidence inventory

**Table S3.** Structural candidates, intervals supplying eligible 30 nt probes and intervals with qualifying RNA evidence. Each row corresponds to an assembly or assembled run. Eligibility concerns the sequence and does not guarantee that a comparable RNA library was available.

| Organism | DNA source | Candidates | Eligible | RNA |
|---|---|---:|---:|---:|
| *Epistylis hentscheli* | Figshare 64130725 | 248 | 91 | 73 |
| *Campanella sinica* | Figshare 64130572 | 222 | 92 | 75 |
| *Campanella umbellaria* | SRR23937117 | 515 | 94 | 0 |
| *Zoothamnium niveum* | GCA_978021595.1 | 0 | 0 | 0 |
| *Opercularia sp. 2* | SRR23937118 | 0 | 0 | 0 |
| *Thuricola sp. 2* | SRR23937119 | 0 | 0 | 0 |
| *Epistylis sp. 3* | SRR23937120 | 6 | 0 | 0 |
| *Epistylis anastatica* | SRR36166457 | 39 | 3 | 0 |
| *Zoothamnium parahinketes* | SRR36166451 | 2 | 0 | 0 |
| *Thuricola sp.* | SRR36166453 | 140 | 28 | 0 |
| *Trichodina acuta* | SRR36166455 | 0 | 0 | 0 |
| *Zoothamnium sp. 2* | SRR12599218 | 46 | 9 | 0 |
| *Cothurnia ceramicola* | SRR12599220 | 0 | 0 | 0 |
| *Vaginicola sp.* | SRR12599219 | 4 | 1 | 0 |
| *Platycola decumbens* | SRR36166456 | 7 | 2 | 0 |
| *Telotrochidium sp.* | SRR36166454 | 0 | 0 | 0 |
| *Vorticella sp.* | SRR23937121 | 171 | 45 | 0 |
| *Vorticella sp.* | SRR36166452 | 53 | 8 | 0 |

The two primary assemblies are from [Li and colleagues, Figshare version 1](https://doi.org/10.6084/m9.figshare.32132794.v1), released under CC BY 4.0. SRR identifiers point to public sequencing runs and their [Logan assemblies](https://github.com/IndexThePlanet/Logan). The full per-run comparison is in ciliate-summary.csv and concordance.tsv. RNA-inputs.tsv records file sizes, digests and read counts. The wider search includes genus-level comparisons and partial read samples. Missing matches cannot establish absence of expression.

For the conditional stop calculation, let *n* be the number of complete one-base plus two-base pairs in an array. The expected number of TGA stops in the proposed frame is the count of single T exons multiplied by the count of GA doublets, divided by *n*. The other reading frames use only complete triplets. In the third frame the two contributing doublets must occupy different positions. The exact expectations are implemented in analysis/check.py and use the family counts deposited in frame-counts.tsv.

The E-045 check uses a fingerprint of the published 66 nt sequence and verifies both strands, the 55 exon coordinates and the 36 eligible probes. The family-level comparison and the full-join count use different units. A read can contribute many probes but is counted once at each supported position. A transcript assembly and the reads from which it was assembled do not constitute independent replications.
