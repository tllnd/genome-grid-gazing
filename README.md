# Genome Grid Gazing

**Can the soundtrack of a genome browser help find features in DNA?**

[Genome Grid](https://github.com/tllnd/genome-grid) plays one note per base. Its echo lets the previous notes overlap the current one. We measured that sound at machine speed and compared it with a direct representation of the same DNA.

[Read the manuscript](gazing/manuscript/Genome-Grid.pdf) · [Supplement](gazing/manuscript/Supplementary-Data.pdf) · [Figures](gazing/figures/Genome-Grid-figures.pdf) · [Reproduction guide](gazing/README.md)

![Direct DNA and overlapping notes gave similar results for human coding sequence. At a spacing of 22 bp the musical graph retrieved 45 RNA-supported Epistylis loci among 100 calls, compared with 11 for the DNA graph.](gazing/manuscript/graphical_abstract.png)

## What changed when we added an echo?

In the human pilot the two representations distinguished coding sequence about equally well. A larger difference emerged when we looked for arrays of tiny exons in ciliates. For each method we counted how many of its first 100 calls matched a candidate array with evidence in RNA reads or assembled transcripts.

| Species | Direct DNA graph, 22 bp | Musical graph, 22 bp and 75% feedback | Structural search, longest arrays first |
| --- | ---: | ---: | ---: |
| *Epistylis hentscheli* | 11 | 45 | 65 |
| *Campanella sinica* | 3 | 14 | 63 |

The musical graph retained every RNA-supported hit from the direct graph in both species. The structural search still recovered more. Its rules also defined the candidate list used for evaluation. These counts measure yield at a fixed review budget. They do not estimate sensitivity across the genome or establish that the candidates are new.

## Try the model

Run this example from the repository root with Node.js. It creates an artificial repeat in memory. The portable scorer evaluates 127 spacings from 2 to 128 bp. The [reproduction guide](gazing/README.md) covers the separate fixed-spacing comparison above.

```sh
node -e "console.log('>demo'); console.log(('T'.repeat(16)+'G').repeat(40))" | node gazing/model/scorer.mjs -
```

To check the published tables and run the offline tests, use Python 3 and Node.js.

```sh
python3 gazing/analysis/check.py
node --test gazing/tests/*.test.mjs gazing/studies/echo/echo.test.mjs
```

## Explore the project

- [Model and coefficients](gazing/model/) and [analysis scripts](gazing/analysis/)
- [Results and evidence ledger](gazing/results/README.md) and [public data sources](gazing/references/README.md)
- [Study archive](gazing/studies/README.md) including the human pilot, algal repeats, transfer tests and controls
- [Manuscript source](gazing/manuscript/Genome-Grid.md) and [figure descriptions](gazing/figures/Genome-Grid-alt-text.txt)
- [Echo and spacing demo](echo-and-spacing.html) to open locally in a browser
- [Film source](tools/resonance/README.md) for Resonance, [Fields](tools/resonance/fields/README.md) and [Signal](tools/resonance/signal/README.md)

The study is exploratory and has not been independently peer reviewed. Raw assemblies, reads, local caches, recordings and rendered films are excluded. The historical film scripts require the original local inputs and macOS with Metal. The musical mapping and accompaniment adapt Gene Arukah under its [MIT licence](gazing/model/Gene-Arukah-LICENSE.txt).
