# Genome Grid • Velocity

The 144-second film is `local-data/videos/velocity/Velocity-1080p.mp4`. The same folder contains three 48-second 4K chapters, their poster frames and their measurement tables. Both editions of each chapter use the same 60 fps clock. Times in each CSV start at the beginning of that chapter. Positions are one-based and refer to the center of the analysis window.

| Start | Chapter | Motion | What to look for |
| --- | --- | --- | --- |
| 00:00 | Triplet | 240 bp/s | The three-base power in human MYH9 rises several times. Its maximum is 13.09% at 36,292,073 on chr22, 37.5 seconds into the film. |
| 00:48 | Phase | 20 bp/s | The gold needle follows the phase relative to the yeast template. The strongest positive score occurs at position 121,254 on chrXVI, 24 seconds into the chapter. |
| 01:36 | Bloom | 240 bp/s within each shot | Four 12-second shots cross separate six-base tandem repeats in Coccomyxa C-169. Vertical lines separate the scaffolds on the trace. |

## Reading the motion

The [Fields notes](README.md) describe the source assemblies, annotations and measurement methods. Triplet and Bloom sample a new window every four bases. The position and signed score in Phase advance one base every three frames. Between bases the dial interpolates the phase along the short arc, and the trace interpolates the signed score linearly. The bars below the trace mark coding intervals or six-base repeats. The vertical marks in Phase show mapped nucleosome centers. These annotations do not drive the animation.

Triplet maps the measured fraction of Fourier power to a display intensity by dividing by 0.132. Phase divides the complex magnitude by 0.006. Bloom subtracts 0.010 from the maximum power and divides by 0.25. All three stay within the display range for this cut. Line colors, camera paths, traveling lights outside the grid and illumination are artistic choices.

| Bloom shot | Scaffold | Local peak time | Center | Peak power | Fourier bin |
| --- | --- | --- | --- | --- | --- |
| 1 | NW_005178037.1 | 5.75 s | 382,288 | 19.67% | 85 |
| 2 | NW_005178026.1 | 17.80 s | 994,780 | 20.21% | 171 |
| 3 | NW_005178031.1 | 29.92 s | 494,584 | 18.91% | 171 |
| 4 | NW_005178032.1 | 41.82 s | 302,432 | 25.91% | 171 |

The first peak has a period close to six bases. The following three peak near the three-base harmonic. These are selected examples. The scan checks 360 human spectra, 51 yeast displacements and 92 algal peak scores against the earlier experiments. The largest absolute discrepancy is less than 7 × 10⁻⁹.

## Sound

Sound supplied original instrumental recordings at approximately 160, 174 and 156 BPM. The edit repeats two bars in Phase to place the closing hit near the cut. The recordings supply the notes and pulse. Each frame supplies four equalizer gains and a stereo width, stored under `work/<chapter>/mix.csv`. The mix follows the carrier contributions in Triplet and Bloom and the TT, TA, AT and AA proportions in Phase. Peak strength opens the high frequencies in Triplet and Bloom. Signed phase shifts the color and width of the middle track. Controls are smoothed over about 19 milliseconds and interpolated to the 48 kHz sample clock.

## Reproduction

Use the same local project inputs and Mac build environment as Fields, with the three saved Sound recordings in `local-data/videos/velocity/work`. Use fresh output paths for a rerender.

```sh
python3 -B tools/resonance/fields/scan.py --velocity
python3 -B tools/resonance/fields/sound.py --velocity
sh tools/resonance/fields/build.sh --velocity
local-data/videos/velocity/work/film movie 3840 all
local-data/videos/velocity/work/film album 1920 full
(cd local-data/videos/velocity && work/finish all)
python3 -B tools/resonance/fields/check.py --velocity
```

To verify the existing exports, run `work/finish all check` from the velocity output directory and then the last command from the repository root.
