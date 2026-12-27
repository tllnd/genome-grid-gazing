# Genome Grid • Signal

Each one-minute flight plays two synth layers. There is no backing recording, drum loop, independently scored melody or random note generator. A listener can follow the first 120 bases at 10 bases per second, then hear the same mapping at flight speed. The main scan in each film matches the preceding Velocity film frame for frame in position and measured score.

## Listen in stereo

**0–6 seconds · Low synth.** In Resonance, Triplet and Bloom, the four low oscillators use the same pitch classes as the DNA notes, two octaves down. Each oscillator follows a complex projection of the DNA signal. Its magnitude shapes the level, and its phase moves the sound across the stereo field and modulates the oscillator. The projection sums the contributions from the current base and eleven earlier positions using the archived Gene Arukah response. The analysis uses 75% feedback for Resonance and 28% for Triplet and Bloom. These are model settings. In Phase the angle and length of the yeast dial control the single low voice instead. The yeast measurement uses no echo model.

**6–12 seconds · High synth.** Every passing base now opens its own note envelope. The underline in the key follows the current base. The little scope shows 40 ms of the isolated layer being introduced, folded to mono and compressed for display. The mapping follows the project's Gene Arukah assignments.

| DNA | Pitch | Frequency |
| --- | --- | --- |
| A | C4 | 261.63 Hz |
| T | E4 | 329.63 Hz |
| G | G4 | 392 Hz |
| C | A4 | 440 Hz |

**12–60 seconds · Full speed.** All intervening bases sound, even when the scan crosses four bases between pictures. The longer attacks make a pulse audible inside the dense stream of notes. Each accented attack briefly attenuates the bass, and short stereo reflections give the higher voice depth. The measured signal strength opens extra harmonics. The pitch assignments, accents, filtering, spatialization, camera movements and lighting are artistic choices. The reference letters, annotations and measurement traces come from the local experiments. Sonification translates these computed values into sound. The pitches and pulse carry no claim about physical vibrations of DNA.

| Film start | Chapter | Main speed | Longer notes | Measurement |
| --- | --- | --- | --- | --- |
| 00:00 | Resonance · E-135 | 120 bp/s | Every 22 bases | Variation in four carrier magnitudes explained by grouping positions 22 bases apart |
| 01:00 | Triplet | 240 bp/s | Every 24 bases | Fraction of power around the three-base period in human MYH9 |
| 02:00 | Phase | 20 bp/s | Every two bases | Complex phase relative to the 10.25-base yeast template |
| 03:00 | Bloom | 240 bp/s | Every 24 bases | Largest normalized Fourier bin from bin four upwards in four separate algal regions |

The spacing of longer notes is a listening aid. In particular, the 22-base accent is fixed and cannot constitute evidence for a 22-base periodicity. The independent E-135 score reaches 0.3229028586 at 00:36. The 256-base window then covers positions 34,801–35,056 on tig00002046. The 33 predicted microexons are one or two bases long, and the gold strip highlights which of the 50 retained bases fall in the window. The annotation never triggers the graph or synth.

## Reading the tables

Times are local to each chapter. Frames start at zero and run at 60 fps. Samples start at zero and run at 48 kHz. Reference coordinates start at one. The window tables contain one row per frame. In the E-135 table the first and last positions are inclusive. The note position is the first position plus 128. The other films report the center directly. The Phase dial interpolates between consecutive measurements while the readout gives the last measured position. Bloom switches scaffolds at 24, 36 and 48 seconds and clears the audio state at each cut.

Each notes table contains one event per base including the initial bass-only passage. Empty note and frequency fields mark that passage. The accent column flags longer high notes. The real and imaginary columns record the complex controls, with the yeast coefficient divided by 0.006 for display. The graph intensity column uses the same display scaling as the bubble. The mixer interpolates between controls and uses short fades, level matching and soft peak limiting.

## Sources

* Epistylis hentscheli, tig00002046, Li et al. [Figshare v1](https://doi.org/10.6084/m9.figshare.32132794.v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). E-135 is our reanalysis related to Genome Gazing 3.1. The film illustrates an example and cannot establish biological function.
* Human GRCh38 chromosome 22, MYH9 coding intervals from GENCODE 49.
* Saccharomyces cerevisiae, sacCer2 chromosome XVI, [Brogaard et al.](https://doi.org/10.1038/nature11142), supplement 5.
* Coccomyxa subellipsoidea C-169, assembly GCF_000258705.1. The four sequence identifiers are in the Bloom tables.
* Gene Arukah pitch mapping and analytical instrument, copyright 2026 Md. Ismiel Hossen Abir / Kore Amitz. See the included MIT license.

## Local replay

From the project root use the existing reference inputs, NumPy, SciPy and the Mac renderer. The output folder is local-data/videos/signal. Use fresh movie paths when rendering.

```sh
python3 -B tools/resonance/measure.py --signal
python3 -B tools/resonance/fields/scan.py --signal
python3 -B tools/resonance/signal/score.py
python3 -B tools/resonance/signal/check.py --signal
sh tools/resonance/build.sh --signal
sh tools/resonance/fields/build.sh --signal
local-data/videos/signal/E-135/work/film movie 3840 picture.mp4
local-data/videos/signal/E-135/work/film movie 1920 picture-hd.mp4
local-data/videos/signal/work/film movie 3840 all
local-data/videos/signal/work/film album 1920 full
(cd local-data/videos/signal/E-135 && work/finish hd && work/finish 4K)
(cd local-data/videos/signal && work/finish all)
python3 -B tools/resonance/signal/check.py --audio
```
