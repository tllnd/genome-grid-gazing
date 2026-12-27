# Reading the evidence

These are derived data. Fitted models are in [model](../model/). The [source guide](../references/README.md) identifies the public inputs. The [main report](../manuscript/Genome-Grid.md) explains how the endpoints differ.

| Manuscript item | Tables and interpretation |
|---|---|
| Table 1, Fig. 1 and dispersed repeats | [human-peaks.tsv](human-peaks.tsv), [human-traces.tsv](human-traces.tsv), [alga-coding.tsv](alga-coding.tsv), [human-pilot.tsv](human-pilot.tsv), [human-edges.tsv](human-edges.tsv), [alga-pilot.tsv](alga-pilot.tsv), [clone-scores.tsv](clone-scores.tsv) and [introns-924.tsv](introns-924.tsv). Rank numbers 843 and 924 refer to the original peak list. |
| Table 2 and echo comparisons | [echo-panel.tsv](echo-panel.tsv), [impulse-summary.tsv](impulse-summary.tsv), [initial-feedback.tsv](initial-feedback.tsv) and [other-arrays.tsv](other-arrays.tsv) cover the transform, note-response, feedback and transfer comparisons. |
| Fig. 2, original 22 bp grid | [fixed-E.tsv](fixed-E.tsv) and [fixed-C.tsv](fixed-C.tsv) give raw ranked windows for three methods before evidence matching. [fixed-graphs.tsv](fixed-graphs.tsv) adds dry and alternate feedback runs. [ciliate-loci.tsv](ciliate-loci.tsv) gives evidence and top-100 matches. Blank ranks mean outside the top 100 or unmatched under this rule. |
| Table 3, stop depletion | [frame-counts.tsv](frame-counts.tsv) contains sufficient counts for all three conditional expectations without exporting sequence. [frame.tsv](frame.tsv) includes the original conditional calculation for the proposed frame. Counts of complete triplets change across shifted frames. |
| Table 4, cross-organism transfer | [validation.tsv](validation.tsv), [development.tsv](development.tsv), [ranks.tsv](ranks.tsv), [fungal-loci.tsv](fungal-loci.tsv), [contigs.tsv](contigs.tsv) and [secondary.tsv](secondary.tsv). Fungal loci use zero-based, half-open coordinates. An RNA contig is assembled evidence. |
| Table 5, algal repeat search | [tandem.tsv](tandem.tsv) describes centers and unmerged annotations. Use [merged.tsv](merged.tsv) for distinct merged regions and [mixture.tsv](mixture.tsv) for alternating ranked lists. [contrasts.tsv](contrasts.tsv) gives paired scaffold intervals, with replicate APs in [resampling.tsv](resampling.tsv). |
| Fig. 3, E-045 | [e045.tsv](e045.tsv) contains exact-probe depth in transcript order, one vector per run. [Epistylis-annotation.tsv](Epistylis-annotation.tsv) compares each call with AUGUSTUS on one-based, closed coordinates. |
| Fig. 4 and the spacing tests | [spacing68-features.tsv](spacing68-features.tsv) gives the coefficient and contribution for the selected peak. [spacing68-refits.tsv](spacing68-refits.tsv) records the omission experiments. [interior.tsv](interior.tsv) uses a distinct single-width grid. [lag_scores.tsv](lag_scores.tsv) tests additional delays with the conventional Fourier score. |
| Table S1, earlier catalog pilots | [early-human.tsv](early-human.tsv) compares selected human windows to controls. [early-phase.tsv](early-phase.tsv) evaluates phase coherence and [early-retrieval.tsv](early-retrieval.tsv) measures retrieval at multiple budgets. [Designs and catalog links](../studies/conjectures/targets.tsv). |
| Table S2 and controls | [Model-comparison.tsv](Model-comparison.tsv), [panel.tsv](panel.tsv), [PLS-motifs.tsv](PLS-motifs.tsv), [dELS-motifs.tsv](dELS-motifs.tsv), [methyl.tsv](methyl.tsv), [wormCounts.tsv](wormCounts.tsv) and [yeast.tsv](yeast.tsv). PLS denotes promoter-like sequence and dELS denotes a distal enhancer-like sequence. |
| Table S3, evidence across datasets | [ciliate-summary.csv](ciliate-summary.csv), [RNA-inputs.tsv](RNA-inputs.tsv), [concordance.tsv](concordance.tsv). The run-level and ALL rows overlap. Avoid summing them. |

The [pilot trace script](../manuscript/pilot_traces.py) takes the original pilot output directory as its argument and writes numerical scores for Figure 1 to standard output. The accompanying trace table is sufficient to redraw the figure.

## Reading the interval ledger

A key such as E-045 is a project-local identifier. E = *E. hentscheli*, C = *C. sinica*, U = *C. umbellaria*. The remaining keys are resolved in the summary. One interval can yield many overlapping 30 nt words. Several intervals can belong to one aligned sequence family.

- **start0, end0** give a zero-based, end-exclusive interval on the stored genomic strand. **units** counts predicted introns. **ambiguous** marks an alternative parser path.
- **eligible_join_words** counts unique eligible probes. A zero leaves the RNA test unresolved. **RNA_words** is the union of qualifying raw and assembled words. **raw_words** and **assembled_words** overlap.
- **full_join_read_IDs** counts individual reads covering the entire predicted internal join. **full_join_distinct_sequences** collapses identical read strings. Neither is a unique molecular identifier count.
- **raw_DNA_90nt_reads** refers to genomic support. NA indicates unavailable or untested evidence. A zero in an eligible RNA assay is specific to the chosen libraries and coverage.
- The structural ranking in Figure 2 is a post hoc control computed by [check.py](../analysis/check.py). The candidate definition favors this comparator. Figures report yield within a shortlist, without extrapolating to all true microexons.
