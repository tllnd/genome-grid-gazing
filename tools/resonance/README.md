# Genome Grid — Resonance

This archive contains the film source. Paths under **local-data/** refer to the original study workspace. The media, source genomes and intermediate files are excluded. See the [reference guide](../../gazing/references/README.md) and the related [Fields](fields/README.md) and [Signal](signal/README.md) notes.

The camera follows a 256-base window through *Epistylis hentscheli*, contig `tig00002046`. The two films, a still and `E-135.csv` are in `local-data/videos/resonance/`. Each of the 1,760 frames moves the window forward by one base. The film runs 40 seconds at 44 fps.

## Velocity • The microexon array

The separate 48-second version is in `local-data/videos/velocity/E-135/`. It relates to [Genome Gazing 3.1](https://conjectures.claude.com/genome-gazing/1) through [our own E-135 analysis](../../gazing/results/ciliate-loci.tsv). E-135 is our label. The 22 bp spacing describes the graph. Each of the 33 predicted microexons is one or two bases long. Two RNA reads from separate libraries each cover all 50 joined bases. This supports the internal join. The biological function remains open.

The camera advances two bases per frame at 60 fps. The strongest response comes at 24 seconds, over bases 34,801–35,056. The 22 bp grouping explains 32.29% of the carrier variation in that window. The graph agrees with all 45 overlapping archived scores to within 1.45 × 10⁻⁸ and with all 880 window scores shared by the original film at the printed precision.

The lower gold ticks locate the predicted microexons along the reference. The moving cyan bar covers the window, and the plotted score is aligned to its center. The upper strip enlarges the 50 retained bases and compresses the introns into uniform gaps. Gold indicates bases inside the window. The display follows increasing reference coordinates, opposite to transcript order on this minus-strand array. The overlay reads the earlier annotation. Only the independent sequence measurements drive the graph and the equalization and stereo width of the new Sound recording.

To reproduce this cut from the project inputs and saved recording, use fresh movie paths and run these commands from the project root.

```sh
python3 -B tools/resonance/measure.py --velocity
python3 -B tools/resonance/mix.py local-data/videos/velocity/E-135/work/music-48s-*.wav --velocity
sh tools/resonance/build.sh --velocity
local-data/videos/velocity/E-135/work/film movie 3840 picture.mp4
local-data/videos/velocity/E-135/work/film movie 1920 picture-hd.mp4
(cd local-data/videos/velocity/E-135 && work/finish 4K && work/finish hd)
```

## Reading the film

The highlighted cells are the analysis window. Each row holds 44 consecutive reference bases. The road uses the Afterglow colors. T is blue, C coral, A mint and G gold. Perspective stretches the distant rows and blends cells smaller than a pixel. The glass, lighting, stars, reflections and camera motion are artistic choices.

The [E-135 array](../../gazing/results/ciliate-loci.tsv) spans bases 34,476–35,222 on the minus strand. The scan follows increasing reference coordinates, as in the original experiment. Its first window spans 33,937–34,192. At 19.636 seconds the score reaches 0.3229028586 for 34,801–35,056. The historical 128-base grid sampled a nearby window at 20 seconds and recorded 0.31986606. The new scan matches all 13 historical windows along the route within 1.45 × 10⁻⁸.

The number at lower right is the fraction of variation in the four measured carrier magnitudes explained by grouping bases 22 positions apart. The trace follows that fraction over time. This is a measure of recurrence in a computational representation of the sequence. It gives neither the probability of a biological event nor the fraction of DNA letters that match.

* **Filaments.** Each window contains 256 observations on each of four channels. The angle represents the position modulo 22, with a small depth-dependent twist. The four bright contours follow the standardized chain means. The fine threads extend toward the individual observations. Short whiskers use the complex coefficient phase and the residual magnitude.
* **Flares.** Each of 22 outer bundles shows a chain's contribution to the total explained variation. Its color mixes the four channels according to their contributions. Brightness also increases with the cube of the scaled overall score. The display compresses radial excursions with a hyperbolic tangent and interpolates between samples. No annotation or scripted event triggers the flares.
* **Sound.** Sound generated the original electronic instrumental. The archived 75% feedback Gene Arukah analysis drives the mix. Eight central observations per carrier control the gain of four frequency bands. Graph strength changes the brightness and stereo width. The recording supplies the musical notes, rhythm and broad dynamic arc. The applied gain and width controls are saved in `work/automation.csv`. The CSV alongside the films reports the graph score and the four magnitudes at the first base of each window.

## Local replay

Use macOS with Metal, Apple command line tools and Python 3. The source sequence, archived taps, retrospective scores and original Sound recording are local project inputs. Use a fresh output location in a project copy for a full rerender. AVAssetWriter expects new movie paths. The check commands also work on the existing films.

```sh
python3 -B tools/resonance/measure.py
python3 -B tools/resonance/mix.py local-data/videos/resonance/work/music-40s-*.wav
sh tools/resonance/build.sh
local-data/videos/resonance/work/film movie 3840 picture.mp4
local-data/videos/resonance/work/film movie 1920 picture-hd.mp4
cd local-data/videos/resonance
work/finish 4K
work/finish hd
work/finish 4K check
work/finish hd check
```

The measurement pass uses the full eleven bases of preceding context and the original absolute beat phase. It checks the projection and residual sum of squares and compares the results with the archived `echo7522bp` values. The finish step decodes every video frame, checks its presentation time, and verifies the 1,920,000 decoded stereo samples at 48 kHz.

## Credits

The folded sequence and window measurements derive from [Li and colleagues' assembly, Figshare v1](https://doi.org/10.6084/m9.figshare.32132794.v1), file 64130725, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Genome Grid's analysis incorporates the nucleotide mapping and pad harmonics from Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz under the [MIT license](../../gazing/model/Gene-Arukah-LICENSE.txt).
