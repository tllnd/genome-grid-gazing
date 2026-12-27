# Genome Grid | Ranking genomic repeats

Can a musical echo help find a pattern in DNA? This project compares DNA indicators, a sonification with a delayed signal, and simpler sequence controls. Every model takes DNA as input. No listening, audio files, API keys or language models are needed to run the scorer.

[Scientific manuscript](manuscript/Genome-Grid.pdf) · [Editable text](manuscript/Genome-Grid.md) · [Supplement](manuscript/Supplementary-Data.pdf) · [Graphical abstract](manuscript/graphical_abstract.png) · [Five standalone figures](figures/Genome-Grid-figures.pdf) · [Source data guide](references/README.md) · [Result tables](results/README.md)

At a fixed spacing of 22 bp, the musical representation increased the yield of RNA-supported ciliate arrays in 100 calls. The structural search did better. In a fungal transfer test, **all four** fitted graphs ranked the same known array first. The experiments support looking at several spacings and comparing methods at a fixed review budget. A high score alone says nothing about splicing or translation.

![E-045 genomic interval, 66-base detail, internal exons and exact RNA read support](figures/05-Epistylis.png)

## Try the scorer offline

Run these commands from the repository root. The three files in [model](model/) run with Node.js alone. Use plain FASTA for short sequences. The example below makes an artificial repeat in memory.

```sh
node -e "console.log('>demo'); console.log(('T'.repeat(16)+'G').repeat(40))" | node gazing/model/scorer.mjs -
node gazing/model/scorer.mjs my-sequence.fa > scores.tsv
```

A row represents a 512 bp window stepped by 128 bp. Coordinates are zero-based with the right edge excluded. Ambiguous windows and incomplete ends are skipped. An ambiguous base resets the echo. The four fitted scores are uncalibrated logistic decision values. Higher values rank first within a model. The peak lag is the spacing in bp with the highest adjusted periodicity before applying model weights. It can differ from the most influential fitted term.

| Column prefix | Sequence representation |
|---|---|
| echo28 | Musical carriers with 28% feedback, selected by validation AP |
| DNA | One indicator channel per base |
| dry | Musical carriers without delayed copies |
| echo75 | Same carriers with 75% feedback |

These four fitted models use all 127 spacings from 2 to 128 bp. The earlier **fixed 22 bp** screen is a separate ranking method, reproduced below. Feedback is the multiplier per 375 ms delay cycle. A base advances every 500 ms.

## Check the released results without downloads

```sh
python3 gazing/analysis/check.py
node --test gazing/tests/*.test.mjs gazing/studies/echo/echo.test.mjs
```

The Python check reconstructs top-100 counts from interval ranks and evidence flags, counts full joins and annotation overlaps, calculates frame expectations, and checks the fungal summary. The Node tests include numerical comparisons to waveform processing and a synthetic repeat. These checks require neither the studies' raw inputs nor third-party Python libraries.

## Reproduce the main experiments

The scripts were tested with Python 3.13.5 and Node 25.6. Use a recent Node release and leave Python assertions enabled. The downloader is opt-in. It verifies reference sizes and SHA-256 hashes, rejects full-file responses to range requests and leaves mismatched local files untouched. Inputs and new outputs stay in the ignored **gazing/work/** directory. Download each group once or use `python3 gazing/analysis/fetch.py all` for the six files and prefixes together (about 233 MiB).

### 1. Check the published Epistylis example

```sh
python3 gazing/analysis/fetch.py epistylis
python3 gazing/analysis/epistylis.py
cmp gazing/work/e045.tsv gazing/results/e045.tsv
```

This checks the published fragment's fingerprint and uniqueness on both strands, validates the saved exon path against the genome and GFF3 and recounts 36 qualifying 30 nt probes in two first-mate prefixes. Expect 68 and 5 supporting IDs, including 15 and 1 that span the entire join. These are separate tests from whole-genome alignment and transcript reconstruction.

### 2. Regenerate the fixed rankings in Figure 2

```sh
python3 gazing/analysis/fetch.py campanella
python3 gazing/analysis/fixed.py
```

This also needs the *Epistylis* assembly from step 1. The script independently scores the DNA, checks all 300 ordered calls per species, then joins the stored candidate and RNA evidence table. It verifies the matched loci and ranks for both graphs. Pass `--species E` or `--species C` for one assembly. The parser baseline ranks existing intervals by decreasing numbers of introns. The original study code for generating intervals and matching the wider RNA panel is under [studies](studies/README.md).

### 3. Refit the selected model and scan Alternaria

Use a virtual environment with NumPy, scikit-learn and a C++17-capable Clang compiler on the system path. The scan compiles a temporary shared library. These commands use Unix shell syntax.

```sh
python3 -m venv gazing/.venv
. gazing/.venv/bin/activate
python -m pip install -r gazing/requirements.txt
python gazing/analysis/fetch.py alternaria
python gazing/analysis/transfer.py --refit --all
```

The refit uses the step 1 assembly, deposited intervals and fixed contig splits. It compares the scaler, 127 coefficients and intercept to the frozen echo28 model with numerical tolerances. For a smaller transfer-only run omit `--refit` and download just the fungal assembly. Omitting `--all` runs direct DNA and echo28. Each model should rank CP061886.1 at start0 17792 first among 267,774 windows. The locus coordinates are used for evaluation after scoring. Only the selected model is retrained.

### 4. Build the manuscript and figures

```sh
python gazing/manuscript/render.py
python gazing/figures/epistylis.py
python gazing/figures/cards.py
```

The manuscript, supplement and graphical abstract use the archived numerical tables and fitted model files. They can be rebuilt without downloading sequences. The standalone figures use the assemblies from steps 1 and 3, plus those tables. Rebuilding updates the corresponding files in **manuscript/** and **figures/**. The figure scripts use Avenir Next on macOS or DejaVu Sans on Linux. Set `GG_FONTS` to the directory containing the DejaVu font files if needed. Typography can vary by platform.

## Package boundaries

| Directory | Role |
|---|---|
| [model](model/) | Portable scorer, coefficients, complex impulse responses and attribution |
| [analysis](analysis/) | Supported replays, evidence checks and downloader |
| [renderer](renderer/) | Local copy of the note mapping and viewer support used by the study code |
| [studies](studies/README.md) | Original research modules grouped by experiment, including pilot and negative results |
| [references](references/README.md) | Public source locators, byte ranges, checksums and fold assignments |
| [results](results/README.md) | Derived counts, coordinates and rankings without raw sequence or reads |
| [figures](figures/) | Five illustrated results, plotting code and [alt text](figures/Genome-Grid-alt-text.txt) |
| [manuscript](manuscript/) | Markdown, PDF and rendering code |
| [tests](tests/) | Node regression tests |

The musical mapping and pad harmonics adapt Gene Arukah. See the [original MIT notice](model/Gene-Arukah-LICENSE.txt). Data retain their source terms. Study outputs are exploratory and have not been independently reviewed.
