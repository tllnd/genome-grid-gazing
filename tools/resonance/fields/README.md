# Genome Grid • Fields

The [Velocity edition](VELOCITY.md) covers longer stretches of DNA at 60 fps with new scores. Its output lives in a separate directory.

The 72-second film and three individual 4K films are under `local-data/videos/fields/`. All use 44 fps. Each film comes with a CSV of frame numbers, local times, one-based center coordinates and scores. The scan and the graphic treatment are separate. These are three selected examples from the saved experiments.

The original human scan also reads the Genome Grid browser’s [chromosome 22 annotation file](https://github.com/tllnd/genome-grid/blob/main/docs/data/hg38/annotations/chr22.json) at the same relative path in the working directory.

## 00:00 · Triplet

In the human MYH9 locus, the short horizontal marks under the trace show coding intervals from GENCODE 49 on GRCh38 chromosome 22. The scan advances one base per frame. Each 256-base window uses the original four carrier magnitudes with 28% echo. The number on screen is the fraction of total Hann-windowed Fourier power in bins 85 and 86, bracketing the three-base frequency. The CSV also includes the pilot's logarithmic transformation.

The 42-column grid rises with this fraction. Three groups of strands show base composition by position modulo three. The short rays around the foot show all nonzero frequency bins. The dome reaches its highest point at 12.68 seconds, centered at 36,288,863. The score measures periodicity and can rise outside a coding segment.

## 00:24 · Phase

The central marker is the mapped nucleosome center at position 121,254 on yeast chromosome XVI in sacCer2. The screen advances one base every eight frames. The 41-column grid fits four cycles of the 10.25-base template learned on chromosomes I–X.

Each half of the dial contains 42 dinucleotide positions from a flank. The longer ticks highlight adjacent pairs of A or T. The arm represents the complex coefficient relative to the training template. Angle gives the phase difference and length tracks magnitude. The signed number on the right is the real component. At 12 seconds the measured center scores +0.00556. Five bases farther along it scores −0.00520. At ten bases it returns to +0.00506. The needle and graph interpolate between adjacent measurements, while the position and number refer to the last whole base.

The source is [Brogaard et al.](https://doi.org/10.1038/nature11142), supplement 5, with the coordinate convention and test split from the [yeast experiment](../../../gazing/studies/generalization/expansion/yeast.py).

## 00:48 · Bloom

Coccomyxa subellipsoidea C-169, [GCF_000258705.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000258705.1/), scaffold NW_005178032.1. The marker under the trace spans the annotated six-base tandem repeat at 302,248–302,594. The scan advances one base per frame on a 42-column grid.

Each petal represents one of six positions in the repeat. Its color mixes the bases in that position across the 512-base window, and its height reflects agreement between copies. The overall opening follows the largest normalized Fourier bin from bin four upward in the 28% echo analysis. At 11.02 seconds the strongest bin is 171, close to a three-base period. This is a harmonic of the six-base pattern. The fine rays show the other frequencies as well.

## Evidence and creative treatment

The calculation agrees with all 33 overlapping archived human spectra, 51 archived yeast displacements and nine archived algal peak scores to within 10⁻⁷. `scan.py` checks these comparisons. Reference bases set cell colors. Coordinates and scores are independent of the camera. The ellipsoid, trails, curvature, illumination, depth scaling and color blending are visual choices. The annotation bars do not trigger animation.

Sound supplied three original instrumental recordings. The edit changes playback speed, equalization and stereo width. Relative carrier contributions drive the four equalizer bands in Triplet and Bloom. In Phase the controls use TT, TA, AT and AA counts, and the signed score controls stereo width and spectral balance. The audio edits are saved as `work/<title>/mix.csv`. The pitch and timing of each underlying composition come from the recording. The original analysis uses the [Gene Arukah mapping](../../../gazing/model/Gene-Arukah-LICENSE.txt).

## Replaying locally

From the repository root on a Mac with Metal, AVFoundation, NumPy and SciPy, use the existing project data and the saved Sound recordings. Use fresh movie paths for rerenders. The renderer uses the same host as Resonance, with the FIELDS compile flag selecting the new scenes.

```sh
python3 -B tools/resonance/fields/scan.py
python3 -B tools/resonance/fields/sound.py
sh tools/resonance/fields/build.sh
local-data/videos/fields/work/film movie 3840 all
local-data/videos/fields/work/film album 1920 full
(cd local-data/videos/fields && work/finish all)
python3 -B tools/resonance/fields/check.py
```

To verify existing exports, run `work/finish all check` from the fields output directory and then run `check.py` from the project root. The verifier checks presentation times, decodes every frame and audio sample, and compares the decoded audio clock with the original mixes.
