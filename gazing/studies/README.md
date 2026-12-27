# Study code by experiment

This is an archive of the research implementation. For the tested public commands start with the [main README](../README.md). The current entry points in [analysis](../analysis/) read the released tables, verified public inputs and model. The older drivers here preserve the original experiment boundaries, settings and comparison methods. They are useful for inspecting how a result was obtained.

| Module | Primary question | Start reading |
|---|---|---|
| Root modules | Can the sound representation predict coding centers and edges? | [audio.mjs](audio.mjs), [features.mjs](features.mjs), [scan.mjs](scan.mjs), [fit.R](fit.R) |
| [c169](c169/) | Can human coding scores transfer to the alga? What are peaks 843 and 924? | [Spectrum and predictors](c169/spectrum.mjs), [family and clone comparisons](c169/identity/) |
| [conjectures](conjectures/) | How did the first six catalog tests work? | [Target table](conjectures/targets.tsv), [structural labels](conjectures/labels.py), [ranking](conjectures/rank.mjs) |
| [echo](echo/) | What changes with the note map, feedback, delay, graph and transform? | [Impulse bank](echo/kernels.mjs), [graph score](echo/graph.mjs), [extra-delay tests](echo/turns/) |
| [holdout](holdout/) | What transfers at fixed spacing? | [Window ranks](holdout/score.mjs), [matching](holdout/evaluate.py) |
| [arrays](arrays/) and [transfer](transfer/) | Which other organisms and selected targets show the same pattern? | [Array scanner](arrays/scan.cpp), [target panels](transfer/panels.mjs) |
| [peritrich](peritrich/) | Which DNA candidates have assembled or raw RNA matches? | [Queries](peritrich/queries.py), [ledger](peritrich/ledger.py), [frame test](peritrich/frame.py), [boundary checks](peritrich/boundary.py) |
| [unprompted](unprompted/) | Can repeated peaks suggest a spacing? | [Discovery](unprompted/discover.cpp), [cross-contig tests](unprompted/cross.py) |
| [generalization/transfer](generalization/transfer/) | How were the 127-feature models fitted and tested? | [Projection](generalization/transfer/scan.cpp), [fits](generalization/transfer/windows.py), [fungal targets](generalization/transfer/fungi.py), [methylation](generalization/transfer/methyl.py) |
| [diagnostics](diagnostics/) | Did training examples with 68 bp spans matter? | [Omission and matched refits](diagnostics/spacing68.py) |
| [generalization/expansion](generalization/expansion/) | How do the methods compare with task-specific controls? | [Intron matching](generalization/expansion/worm.py), [motifs](generalization/expansion/motifs.py), [yeast](generalization/expansion/yeast.py) |
| [retrospective](retrospective/) | What changed with common grids and linear DNA controls? | [Interior ciliate grid](retrospective/ciliates.py), [region counts](retrospective/regions.py), [algal search](retrospective/rediscovery.py) |

## Limits of the archive

The older run and replay scripts assume the study's directory layout, including cached **local-data/** inputs, annotation tracks, archived intermediate tables, checksums and, in some cases, prepared Genome Grid reference tiles. Original assemblies, sequence-bearing fixtures, fitted Python objects, large feature matrices, lock files and intermediate archives are intentionally absent. Cache-relative paths in manifests are identifiers for those runs. Full historical replays require rebuilding the corresponding inputs. Some scripts invoke R, compilers, command-line alignment or compression tools and external download clients. Optional Xihl comparisons are separate from the public scorer.

The pilot drivers and original analysis scripts assume a repository-root working directory unless their header says otherwise. Run historical drivers in a disposable working copy. Some create genome-derived outputs in their working directories. Do not commit those outputs. The supported commands in the main README have a separate ignored work area.
