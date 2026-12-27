# Can the soundtrack of a genome browser help find features in DNA?

OpenAI Codex (AI assistant) and Thomas Leland

Genome Grid project  ·  Research manuscript  ·  26 December 2026  ·  Not peer reviewed

## Abstract

Genome Grid is a browser that plays DNA as a sequence of musical notes. We asked whether a model given only measurements of that soundtrack could locate features in a genome, and whether it would find anything that the same analysis of DNA missed. In human and algal coding sequence, the two representations performed almost identically. A search for unexplained spectral peaks in the alga recovered a known dispersed repeat and led to a second, unclassified family. The first large difference in repeat retrieval emerged in a ciliate. At periods of 21–24 base pairs, music recovered 15 candidate microexon arrays among 100 calls, compared with four for DNA. Disabling the echo reduced the yield to four. We then combined feedback with a graph projection at 22 base pairs. Among 100 calls, the musical projection recovered 45 RNA-supported arrays versus 11 for direct DNA in one ciliate and 14 versus three in another. A structural search recovered more. Simpler filters reproduced much of the gain. The echo provided a way to represent local sequence history when searching for imperfect repeats.

## Graphical abstract

![One DNA sequence yields direct indicators and overlapping musical notes. The coding scores were nearly tied. At fixed spacing, more RNA-supported ciliate arrays were recovered with feedback.](graphical_abstract.png)

## Introduction

In [Genome Grid](https://github.com/tllnd/genome-grid), a reader can zoom from a chromosome to a grid of coloured bases. Navigating to a different stretch of DNA changes what the reader hears. DNA Keys, the browser’s default instrument, plays one note per base. A low chord enters every fourth beat, and an echo carries part of each note into the next. A second, optional voice turns peaks in a running Fourier spectrum of the underlying DNA into sustained tones.

Turning DNA into sound is known as sonification (1). We wondered whether the listener could be a computer. Given the first voice alone, could a model scan the genome at machine speed and tell us where to look? We began with an annotated feature for which a correct answer was available. Could the soundtrack distinguish protein-coding DNA from its surroundings and locate the edges of genes?

<!-- page -->

The browser’s spectrum display suggested how to make that comparison. A Fourier transform measures how strongly different rates of repetition contribute to a signal. Codons are read in groups of three, and the three positions can differ in base composition. This produces a measurable three-base rhythm in many coding regions (2). Genomic spectrograms show how the strength of such rhythms changes along a sequence (3). Related approaches can locate tandem repeats, in which similar units occur consecutively (4,5).

Assigning a different pitch to each base preserves the four letters. The echo does something more interesting. Consider two Gs, one following a G and one following a T. Both trigger the same note. The measured strength of that note can differ because the preceding sound is still present. This effect was introduced for the listener. Whether it helps a sequence search is an empirical question.

We designed two tests. For gene finding we measured how well a model trained on the music could distinguish coding from noncoding sequence, then repeated the analysis on the bases directly. For feature discovery we let each representation nominate regions for inspection. The useful question was whether a researcher with time to examine a fixed number of candidates would see different biology on the two lists.

## Materials and methods

### Genome Grid and the two representations of DNA

All analyses used existing sequence files and annotations. No sound was recorded. We evaluated the same synthesis equations used for playback, with the optional spectrum-driven voice off. Its inclusion would have supplied a direct measurement of the feature we wanted to infer from the music.

At 120 beats per minute each base occupies 500 ms. A, T, G and C trigger C4, E4, G4 and A4 (261.63, 329.63, 392 and 440 Hz). The synthesizer adds harmonics, stereo panning and a four-beat accompaniment. We calculated the complex response at each of the four note frequencies for an isolated base at each beat phase, using a 48 kHz sampling rate. We summed the responses from overlapping notes before taking their magnitudes. The resulting four numbers per beat were the only inputs to the music analysis. The direct DNA comparison used four binary tracks, one per base. A G produces a one on the G track and zeros on the others.

The synthesis includes up to ten delayed copies at 375 ms intervals. Feedback *f* multiplies the amplitude at each trip through the delay. At the default 28% setting, the first two copies have gains 0.28 and 0.0784. Because the delay is shorter than a beat, these values differ from the contributions of the previous two bases. We retained responses from the current and up to 11 preceding bases. Dry music sets feedback to zero. In a later linear control, each DNA track was summed with its own preceding 11 values, multiplying the weight by *f* per base.

### Human coding labels and the first transfer

We used [GRCh38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/) with [GENCODE release 49](https://www.gencodegenes.org/human/release_49.html). On each of chromosomes 11–22 we selected 1,048,576 contiguous base pairs (bp), starting at the 262,144 bp block containing the 70% position. A window of 256 bp advanced by 32 bp. We labelled its centre separately for overlap with any annotated coding sequence and with any complete gene span, including introns.

<!-- page -->

We subtracted the mean of each track, tapered the edges with a Hann window, computed a discrete Fourier transform and summed squared magnitudes over tracks. Normalising by total power gave the fraction attributable to each frequency. Each logistic regression used three relative channel means, power near periods of three, four and two bases, peak power, spectral entropy and seven frequency bands. We also fitted restricted models and a control that shuffled the four measurements together within consecutive 32-base blocks. Shuffling preserves the set of measurements in each window while disrupting their order.

We fitted on chromosomes 11–16, selected the threshold maximising the harmonic mean of precision and recall on 17–18 and evaluated on 19–22. Boundary calls were matched to annotated edges within 64 bp. We applied the unchanged human classifiers to the Antarctic green alga *Coccomyxa subellipsoidea* C-169, assembly [GCF_000258705.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000258705.1/) (6).

### Searching for features without a coding label

We scanned windows of 256, 1,024 and 4,096 bp at steps of 32, 256 and 1,024 bp, respectively. The initial algal search used the largest sum over three adjacent frequency bins with the middle bin at four cycles per window or higher. We ranked peaks before intersecting them with annotations. We followed two peaks by local alignment to historical clones and to other genomic regions. For the second family, we required aligned spans of at least 80 bp on both sequences and at least 75% identity. We used the first non-overlapping hits for one further round of searching.

The [Genome Gazing catalog](https://www.anthropic.com/conjectures) supplied examples with stated biological predictions. For the first ciliate test, we restricted the middle frequency bin to periods of 21–24 bp. We ranked scores by the fraction of windows of the same width scoring at least as highly, retained calls separated by at least 1,000 bp and inspected the first 100. A call could match one unused candidate interval if its centre was inside or within 128 bp of it. When several were eligible, the closest interval took precedence, followed by the closest midpoint. Simple identity at spacing *p* was the fraction of bases equal to the base *p* positions away.

### Defining candidate arrays and testing their RNA products

An exon is a segment retained in a processed transcript. Splicing removes intervening introns. For [conjecture 3.1](https://conjectures.claude.com/genome-gazing/1) we used the assemblies and gene predictions of Li and colleagues (7), available on [Figshare](https://doi.org/10.6084/m9.figshare.32132794.v1). A separate structural search examined both strands for at least ten consecutive introns of 18–28 nucleotides (nt) beginning GT and ending AG, separated by alternating one- and two-nucleotide exons. We favoured longer overlapping paths and grouped related loci into families using at least 80% sequence identity over at least 80% of the shorter interval.

We joined 20 consecutive internal exons at a time to obtain 30 nt probes. We excluded probes found in contiguous genomic DNA or assigned to multiple candidate or control sequences. A qualifying probe matched an assembled RNA sequence or at least two distinct raw read sequences in one library. When testing the entire internal join, we required a single read to span it. These criteria address different lengths of the predicted transcript. We counted a locus once regardless of the number of qualifying probes. For an exploratory structural comparator we ordered candidates by intron count, taking the longest arrays first under the same separation rule.

<!-- page -->

### Comparing transforms and choosing a repeat spacing

For controlled comparisons in *Epistylis hentscheli*, we used 60 families for development. We compared one 256 bp window from each of 49 further families on separate contigs with 32 short-intron controls matched on G+C content. A second panel used eight controls per family also matched for direct DNA power in the target band. Suitable controls existed for 48 families. We varied the musical mapping, delay and decay, and compared the Fourier representation with projections onto sign patterns, cosine waves and periodic groups.

For the graph Fourier projection (8), we connected positions separated by *p* bp without wrapping at the ends. This gives *p* disjoint chains. At a spacing of 22 bp, for example, the first chain contains positions 1, 23, 45 and so on. The zero-frequency part of a chain is its mean. This operation is equivalent to folding a sequence into rows of width *p* and comparing the resulting columns (9).

For each column we multiplied the squared distance between its four-channel mean and the window mean by the number of entries. We summed these values and divided by the total squared distance of individual observations from the window mean. This fraction, Q(*p*), is one for a perfect nonconstant repeat at that spacing. We assigned zero to constant windows. A multiple of the underlying period can score as highly as the period itself. The graph uses positions on both sides of a base. The echo carries information only from preceding positions.

### Fitting a model across 127 spacings

In a later experiment, we scored 512 bp windows every 128 bp at each spacing from 2 to 128 bp. To compensate for the increasing number of column means, we used [511 Q(*p*) − (*p* − 1)] / √(*p* − 1). The automatic score takes the largest adjusted value. The fitted score uses all 127 values, standardised on the training set, in a class-balanced logistic regression with a squared-weight penalty. For identity we subtracted the expected match fraction from base composition and multiplied by the square root of the number of pairs.

Three of five *Epistylis* contig partitions supplied 208,153 training windows. Of these, 1,051 had centres in a candidate array. We chose the representation and inverse penalty strength (0.001 or 0.1) on a fourth partition by average precision and tested on the fifth. We froze each fit before scanning *Alternaria alternata* Z7 ([GCA_014751505.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_014751505.1/)). Independently, we sought eight or more triplets flanked by AG and GT, spaced 45–130 bp apart, with at least five different triplets and at least 35 of 50 flanking bases shared between adjacent units.

### Computation and evaluation

The local implementation used JavaScript for synthesis, R for the initial regressions and Python, scikit-learn and C++ for the wider spacing tests. For reproducibility, the analysis includes fixed chromosome partitions, trained coefficients and numerical checks of the sound reconstruction.

The area under the receiver operating characteristic curve (AUROC) is the probability that a positive outranks a negative, with half credit for ties. Average precision (AP) weights precision by increments in recall and depends on prevalence. For searches, we count distinct loci in a fixed shortlist. For one known interval we report the best rank of a window centred inside it. Rank 1 is best. Displayed genome coordinates are one-based and inclusive.

<!-- page -->

## Results

### The soundtrack retained a coding signal and missed gene boundaries

We began by asking the model to locate coding DNA from the soundtrack alone. Playing the 12,582,912 human bases in the pilot at the browser’s default tempo would take 72.8 days. Computing the four note strengths directly allowed us to test the complete sequence without waiting for playback.

Of 131,044 held-out window centres, 4,162 overlapped coding sequence. The strength of the three-base rhythm alone outperformed both base composition and shuffled music. The full musical spectrum improved the ranking further. Direct DNA achieved virtually the same result, and combining both representations added little (Table 1).

**Table 1.** Classification of coding centres in held-out human chromosome tracts

| Input to the classifier | AUROC | AP |
|---|---:|---:|
| DNA base composition | 0.764 | 0.129 |
| Music with beat order shuffled | 0.766 | 0.125 |
| Music, three-base rhythm only | 0.803 | 0.278 |
| Full DNA spectrum | 0.858 | 0.408 |
| Full musical spectrum | 0.859 | 0.406 |
| Both spectra | 0.859 | 0.403 |

![Two pilot windows show similar DNA and musical scores at an annotated coding peak and at a stronger peak lacking a coding label.](human.png)

**Figure 1. Where did the human classifier put its strongest peaks?** We selected the highest musical score on each of two test tracts after scoring. Both panels show the same 2,048 bp span around the peak and the same score scale. The strip marks window centres annotated as coding in GENCODE 49. Positions are relative to chromosome 21 position 33,027,521 in *OLIG2* (A) and chromosome 20 position 45,487,457 (B). Scores are logistic model outputs.

At the selected threshold, the music model flagged at least one centre in 404 of 827 merged coding segments. It matched 650 of 1,653 coding edges within 64 bp. Predicting whether a centre lay anywhere in a gene gave an AUROC of 0.510, and the model located none of 246 outer gene edges. Figure 1 illustrates why this matters. The highest musical score in the chromosome 20 tract exceeded the peak over *OLIG2*, yet its window contained no annotated coding sequence.

This left two explanations for an apparent false positive. The model could simply be wrong, or a different sequence feature could generate a strong rhythm. We needed a way to investigate the second possibility without treating every peak as a prediction of a gene.

<!-- page -->

### A search without gene labels recovered a known algal repeat

We moved to *C. subellipsoidea* C-169 because its compact genome and existing annotations made an assembly-wide search practical. We first checked whether the signal survived the change of organism. Across 1,525,614 algal centres, the frozen human models gave AUROCs of 0.836 for DNA and 0.832 for music. AP increased to 0.649 and 0.641, respectively. Coding prevalence also rose from 3.18% to 25.66%, so the higher precision alone cannot establish better transfer.

We then set aside the coding classifiers. We asked where power concentrated at any repeated spacing, ranking 1,000 separated peaks per representation. Among the musical peaks, 197 cleared our initial repeat and organelle filters and 48 of those avoided annotated exons. A peak outside those annotations could still belong to a well-studied sequence family.

Peak 843 supplied a concrete example. Its core matched 116 of 129 aligned positions in [clone DH52](https://www.ncbi.nlm.nih.gov/nuccore/AB013884.1), a short interspersed nuclear element (SINE)-like sequence described in 1998 when the strain was called *Chlorella vulgaris* C-169 (10). The historical name helped explain why we had missed it in our first search.

At peak 924, a 117 bp intronic segment yielded eight sites on the first pass and 12 after one round of expansion. Ten lay entirely inside introns of ten different genes. An alternative gene prediction overlaps the original segment. We classify this as a short dispersed repeat of unresolved function. The peak was selected from the music list, so following it up could not establish that the music was better at finding repeats.

### A specified search band separated the musical and DNA rankings

We next turned to the observations assembled by Yoon and colleagues in [Genome Gazing](https://assets.claude.com/2f8597c2309bb90e3d0ff585508583bc4a045f3b.pdf). They offered a way to choose the targets before comparing the lists (Supplementary Table S1). In the first six tests, the two representations often agreed. A proposed coding segment in human [LINC03112](https://conjectures.claude.com/genome-gazing/25) ranked first of 200 with either coding model. On [*Spyradenecus* arrays](https://conjectures.claude.com/genome-gazing/177), a directed spectral search recovered eight targets with DNA and seven with music in ten calls.

The exception was *E. hentscheli*. The ciliate prediction was unusual because each internal exon contains just one or two bases. A 20 nt intron plus one such exon gives a step of 21 or 22 bp. Two steps can together occupy 43 bp and retain a complete three-base codon. Most of the repeating DNA is therefore predicted to disappear from the mature RNA.

An unrestricted Fourier search recovered none of the 248 structural candidates in either top 100. Restricting the search to periods of 21–24 bp recovered **four with DNA and 15 with music**. Simply counting identical bases 22 positions apart recovered 34. Those 34 belonged to six families, while the 15 musical hits belonged to seven. The identity score was already a strong practical alternative. What it could not explain was why, starting from the same DNA and using the same Fourier calculation, the soundtrack retrieved almost four times as many arrays.

<!-- page -->

### Removing the echo eliminated the difference

We turned the delay off while keeping the pitches and accompaniment. The musical search fell from 15 arrays to four. In a second species from the same sequencing project (7), *Vorticella campanula*, the original musical search recovered seven candidates compared with four for DNA. Only two families distinguished those lists. We returned to *Epistylis* to isolate the effect.

How much of the preceding sequence did the instrument actually preserve? Relative to the isolated note’s current response, the root mean square amplitudes one to four bases later were 22.22%, 5.68%, 0.78% and 0.14%. We held the first trailing response fixed and slowed the decay so that the fourth reached 5% or 20%. We also changed the transform applied to the same four tracks.

We used matched windows here because repeated copies of one successful family could dominate a genome-wide list. Each family contributed one target. The endpoint became the mean fraction of its controls that it outranked. The more demanding panel also matched the strength of the direct DNA Fourier peak, deliberately removing that advantage from the comparison (Table 2).

**Table 2.** Mean fraction of matched controls outranked by an *Epistylis* target

| Representation and score | Intron controls | Peak-matched controls |
|---|---:|---:|
| DNA, directed Fourier | 0.797 | 0.510 |
| Dry music, directed Fourier | 0.795 | 0.536 |
| Original music, directed Fourier | 0.881 | 0.888 |
| Slower decay to 5% at base four | 0.897 | 0.883 |
| Slower decay to 20% at base four | 0.913 | 0.885 |
| Original music, Walsh–Hadamard | 0.712 | 0.560 |
| DNA identity at 22 bp | 0.967 | 0.956 |
| DNA graph at 22 bp | 0.897 | 0.859 |
| Original music graph at 22 bp | 0.976 | 0.966 |

The two slower decays improved the ordinary comparison. Neither improved the peak-matched comparison. The more consequential change was to fold the four tracks at 22 bp. The musical graph beat every ordinary control in 36 of 49 families. Base identity, which uses neither sound nor a transform, came close on both panels.

The response also depended on a choice made for listening. In 375 ms the tones assigned to cytosine and guanine complete 165 and 147 cycles, respectively. In the isolated pair test, a preceding identical C or G increased the measured response to about 1.25 times its isolated value. The corresponding factors for T and A were 0.90 and 0.89. Moving the delay to 374 or 376 ms reduced the ordinary Fourier win rate from 0.881 to 0.772 or 0.737. This sensitivity to timing suggested that phase relationships in the instrument were influencing which DNA patterns scored highly.

<!-- page -->

### A stronger echo improved one array search and weakened another

We returned to the original three window widths and the first 100 separated calls. On the 22 bp graph, raising feedback from zero to 28%, 55% and 75% recovered 29, 42, 72 and 80 *Epistylis* loci, respectively. The number of families rose from 21 to 31 and 40, then fell to 39. One family supplied 29 of the 38 extra loci between 28% and 75%.

A separate test added a single copy at 10% amplitude with delays from 1 to 53 bases. We kept the ordinary Fourier score fixed to ask whether delays near full turns of DNA consistently beat intervening half-turns. They won two of five comparisons at five-base steps. We found no consistent helical effect. Nor did high feedback help every array. On the *Spyradenecus* graph, raising feedback from 28% to 75% reduced matches from eight to three in ten calls.

In a search for the ciliate architecture in human DNA, all 25 structural candidates overlapped annotated tandem repeats. None had the proposed exon chain in the annotation. Budding yeast supplied no strict candidate. Short annotated exons also occurred in the fungus *Coprinopsis cinerea* and the plant *Arabidopsis thaliana* without the alternating arrangement. The specificity of the spacing was becoming a practical limit.

### Did the echo recover more arrays with RNA support?

We applied the 75% setting to *Campanella sinica*, held out from development but already known to contain these arrays. The graph recovered 27 of 222 candidate loci, compared with four for direct DNA. We then asked whether the predicted exon joins occurred in RNA. This narrowed the question from structural resemblance to evidence for splicing.

![Arrays with qualifying RNA evidence in the first 100 calls from each method and species, with raw-read support shown separately.](retrieval.png)

**Figure 2. RNA-supported arrays in the first 100 calls per method.** Solid portions require the same 30 nt probe in two distinct read sequences in one run. Pale portions add loci supported only by assembled RNA. Labels give total supported loci. Both graphs used 22 bp. In a later comparison, we ranked structural candidates by decreasing intron count under the same separation and review budget. The candidate set is defined by that structural rule.

The overlap between lists answered our original question. Every RNA-supported locus on the direct graph list also appeared on the musical list. The echo brought **34 additional loci** into the *Epistylis* shortlist and **11** into the *C. sinica* shortlist. In *C. sinica*, 11 of the 14 musical hits relied on assembly evidence alone.

The structural ranking recovered more supported loci in both species. Of the 45 supported musical hits in *Epistylis*, 43 also appeared in the first 100 structural calls. The other two were further down the structural list. The echo changed which candidates a researcher would see first. All these candidates were identifiable by the full structural search.

<!-- page -->

### Genomic matches outside the two references had limited RNA evidence

Across the full structural lists, 91 of 248 *E. hentscheli* candidates and 92 of 222 *C. sinica* candidates supplied eligible probes. In those two species, 54 and 26 loci had qualifying raw reads. Assembled RNA added another 19 and 49, giving 73 and 75 supported loci. None of 2,948 and 2,201 shuffled probes matched. These controls test sequence specificity. Related loci and overlapping words still limit independence.

We screened 16 additional ciliate datasets (Supplementary Table S3). The structural rule identified 983 candidates in ten datasets. None had qualifying RNA support. Only 94 candidates had both an eligible probe and comparable RNA data. Another 93 had only a genus-level comparison, 11 lacked a matched library and 785 lacked an eligible probe. In particular, a short array may be unable to yield even one 30 nt word.

The largest set consisted of 515 *Campanella umbellaria* candidates assembled from [SRR23937117](https://www.ebi.ac.uk/ena/browser/view/SRR23937117). Genomic reads matched at least 90 contiguous bases in 132 of them. These are DNA matches. The RNA comparison with [SRR1768423](https://www.ebi.ac.uk/ena/browser/view/SRR1768423) yielded no qualifying joins.

The proposed arrangement nevertheless makes a testable prediction in DNA. If a single-base exon and the following two-base exon encode one codon, a premature stop in that frame would interrupt translation. Following conjecture 3.1, we treated TGA as a stop. We chose the longest array from each of 469 families and retained 3,439 complete pairs. For each array we calculated the expected stop count under independent permutations of the single-base exons and of the doublets. This preserves both sets of exon sequences.

**Table 3.** TGA counts in predicted joins from *C. umbellaria*

| Reading frame | Observed | Expected |
|---|---:|---:|
| One-base exon followed by two-base exon | 5 | 56.44 |
| Shifted by one nucleotide | 55 | 47.04 |
| Shifted by two nucleotides | 109 | 95.29 |

The proposed frame had 91% fewer stops than expected. Neither alternative frame showed depletion. The pattern is consistent with coding constraint, although splice-site preferences or repeat formation could also constrain exon combinations. The calculation cannot establish that these transcripts or proteins exist.

### Could the sequence itself suggest where to look?

A structural search already knew what to find. The graph would be more useful if it could find a repeat without being told its spacing. Our first attempt took the strongest response across spacings of 2–64 bp and four audio settings in 820,106 windows. It recovered 11 *Epistylis* targets and no *C. sinica* targets in the first 100 calls per species. Many of the strongest *C. sinica* signals were at contig ends. We therefore tested whether a model could learn which spacings to trust across windows.

<!-- page -->

### A model trained on ciliates ranked a fungal array first

We replaced the single best spacing with a weighted combination of all 127 spacings from 2 to 128 bp. On the *Epistylis* validation partition, the 28% musical graph had the highest AP (0.786). Its AP was 0.629 on the held-out partition, compared with 0.555 for the direct graph, 0.707 for the 75% graph and 0.860 for combined base identity. Only 40 of 69,414 test windows were positive, representing 14 loci in 11 families.

[Conjecture 3.19](https://conjectures.claude.com/genome-gazing/92) supplied a test with different biology. In *A. alternata* Z7, 21 predicted exons each retain a complete codon. Their starts lie 68 bp apart on [CP061886.1](https://www.ncbi.nlm.nih.gov/nuccore/CP061886.1), positions 17,724–19,086. One assembled RNA sequence from [SRR11922315](https://www.ebi.ac.uk/ena/browser/view/SRR11922315) matched all 63 joined nucleotides. Limited raw-read subsets yielded no exact match. We tested recovery of the array, leaving its proposed protein function open.

**Table 4.** Best rank of the 11 windows centred within the fungal array among 267,774 windows

| Ranking method | Best rank |
|---|---:|
| Fixed 22 bp graph, music at 75% | 9,777 |
| Strongest adjusted spacing, DNA graph | 41 |
| Strongest adjusted spacing, music at 28% | 19 |
| Strongest adjusted spacing, music at 75% | 8 |
| Strongest adjusted base identity | 6 |
| Fitted graph, direct DNA | 1 |
| Fitted graph, dry music | 1 |
| Fitted graph, music at 28% or 75% | 1 each |

All four fitted graphs chose exactly the same 512 bp window, positions 17,793–18,304. The fixed comparison used the central 256 bp on the same grid. The transfer succeeded with direct DNA as well as with music. The shorter reported *Neurospora crassa* example fell below the eight-unit criterion. The best window within its gene, NCU06583, ranked 31,557 of 318,663. The long fungal repeat was a single recovery.

### Unrelated features favoured other representations

We next compared the same methods on tasks with no expected array of microexons. These experiments reused scoring strategies and fitted new models where needed (Supplementary Table S2). Only the fungal comparison above transferred the ciliate weights unchanged.

For cytosine methylation in *Naegleria gruberi*, the strongest graph spacing gave AUROCs of 0.506 for DNA and 0.498 for music. A model using bases aligned around the cytosine reached 0.838. In *Neoechinorhynchus agilis*, pairing between intron ends was more informative than periodicity. For human promoters and enhancers, short sequences and binding motifs performed best. Each task rewarded information that could be lost by averaging over the position of a signal.

<!-- page -->

### A return to the original signal clarified what the echo contributed

A nucleosome experiment made the cost of discarding position especially clear. Using a chemical map of yeast nucleosome centres (11), we identified a 10.25 bp rhythm in adjacent A/T pairs on the training chromosomes. We compared 21,068 held-out centres with positions displaced by 5 bp. A wave’s phase describes where its peaks fall. Keeping the phase relative to the centre increased the paired win rate from 0.514 for magnitude alone to 0.752. A model retaining individual base positions reached 0.796.

That comparison raised a question about our original ciliate result. Had music helped because of the instrument, or because the instrument let one position carry information about nearby bases? We added a linear history to each DNA channel and repeated the comparisons on identical interior windows. We used one width of 256 bp, stepped by 128 bp, and kept 50 separated calls from each of two contig partitions. This changed the sampling grid, so the relevant comparisons are within this experiment.

At 22 bp, direct DNA, linear history and music recovered 33, 74 and 81 structural candidates in *Epistylis*. In *C. sinica* they recovered 3, 16 and 26. Both history settings used 75%. We also chose spacings that recurred among strong interior peaks in the opposite partition. At 43 bp in *Epistylis* and 46 bp in *C. sinica*, DNA recovered 36 and 20 raw-read-supported loci. Music recovered 37 and 19. Both totalled 56. Only 48 and 57 of 100 subsequent splits reproduced the respective period in both halves. These were exploratory choices.

### Two rankings reached more algal repeats at a fixed budget

We returned to C-169 with a way to test the question that peaks 843 and 924 had left unanswered. We could now compare the lists against an existing tandem-repeat track rather than selecting families from one list. Of 381,356 eligible 512 bp windows, stepped by 128 bp, 3,174 centres were annotated as tandem repeats. The score used the largest single Fourier power from bin four upwards. We also ranked windows by their strongest composition-adjusted base identity. No classifier was fitted to algal repeats.

**Table 5.** Algal tandem-repeat retrieval at 1,000 calls separated by at least 1,024 bp

| Ranking | Window AP | Merged regions reached |
|---|---:|---:|
| Maximum base identity | 0.346 | 318 |
| Fourier peak, direct DNA | 0.196 | 300 |
| Fourier peak, dry music | 0.199 | 303 |
| Fourier peak, 28% musical feedback | 0.270 | 343 |
| Fourier peak, 28% linear history | 0.278 | 338 |
| Alternate identity and music | — | 384 |
| Alternate identity and linear history | — | 383 |

The track contained 4,517 merged regions. Alternating the two ranked lists yielded a review order, so we report only the number of regions reached for those rows. With 1,000 paired resamples of the 29 scaffolds, the AP difference for musical versus direct DNA Fourier power was +0.074 (descriptive 95% interval +0.039 to +0.111). Linear history exceeded music by 0.009 (+0.004 to +0.014).

<!-- page -->

### Which reported microexons had we actually recovered?

The ranking experiments measured agreement with our own structural search. To check a specific published example, we returned to the 66 nt of genomic sequence illustrated by Yoon and colleagues in [Supplementary Figure 9g](https://assets.claude.com/2f8597c2309bb90e3d0ff585508583bc4a045f3b.pdf#page=51). Searching both strands of 1,485 *E. hentscheli* reference sequences gave a single match. It lay inside an interval already recorded as E-045. The 75% musical graph placed it 69th. The DNA graph missed the first 100, while simple identity at 22 bp placed it 33rd.

![E-045 genomic interval, predicted internal exons and exact RNA probe coverage in two libraries.](e045.png)

**Figure 3. Recovery of the illustrated *Epistylis* array.** (A) E-045 runs from 5,262 to 4,052 on the minus strand of tig00000571. Ticks mark the predicted internal exons and shading marks the unique 66 nt match at 5,147–5,212. (B) Joining the 55 exons in transcription order gives 83 nt. Blue and green indicate one and two nucleotides, respectively. (C) Each curve counts distinct read identifiers supporting a position through qualifying exact 30 nt probes. This differs from conventional genome-aligned depth.

We recounted complete records from the first 32 and 64 MiB of compressed first mates in [SRR38064071](https://www.ebi.ac.uk/ena/browser/view/SRR38064071) and [SRR6486645](https://www.ebi.ac.uk/ena/browser/view/SRR6486645). Of 455,936 and 811,223 records, 68 and five supported part or all of the join. Fifteen and one spanned all 83 nt, giving 16 identifiers and 15 different read sequences. The second library is identified only as *Epistylis* sp. All 55 exons matched consecutive entries in the AUGUSTUS prediction tig00000571g0043951, which labels them untranslated. After the first two bases, the predicted translation agrees with the 27 illustrated amino acids. Protein production remains untested.

Across *Epistylis*, 34 candidates had at least two distinct read sequences spanning their entire internal join. This count happens to equal the number added to the musical shortlist in Figure 2. Only 15 loci belonged to both sets. Of the 34 with full joins, five shared no exact internal exon with the supplied gene models. These are candidates for annotation review. The catalog reports 822 predicted 30 nt words from sampled DNA reads. We found 1,039 qualifying words in SRR38064071. A single array can produce many overlapping words, as E-045 illustrates. The difference of 217 cannot be converted into a count of additional arrays without matching the underlying loci.

<!-- page -->

### Why did a ciliate model respond to 68 bp?

We examined the contribution of each spacing to the top fungal prediction. In the selected model, 22 and 43 bp received the largest positive coefficients. The 68 bp coefficient ranked only 15th. Yet folding the fungal window at 68 bp explained 89.6% of the signal variation. Its adjusted value lay 57.4 training standard deviations above the mean, so even a modest coefficient produced a large contribution (Figure 4).

![Model weights and contributions to the top fungal window plotted against the same 127 spacings.](spacing.png)

**Figure 4. Weight learned in the ciliate and contribution in the fungus.** (A) Coefficients of the 28% musical model after standardisation on the training partition. (B) The coefficient at each spacing multiplied by the standardised value at the top Z7 window. Both panels share the spacing axis. Vertical scales differ because the lower panel measures contributions to a particular logistic score.

Removing the 22 and 43 bp terms from the frozen score left the fungal rank at 1. Removing the 68 bp term dropped it to 34,458. Refitting the model without that term recovered rank 57 because the remaining coefficients could change.

The training set provided a clue. In 58 of 200 training arrays, at least one span of three successive intron-start intervals measured 68 bp. Removing their 276 positive windows and refitting reduced the fungal rank to 36,197. Twenty control refits omitting other sets matched on positive-window counts gave a median rank of 2.5 (range 1–127). The deletion was chosen after inspecting the prediction. It implicates those training examples but cannot separate spacing from other properties they shared.

## Discussion

Genome Grid was built so that a person moving along a chromosome could hear the sequence change. Our starting question was whether a model could use that sound to decide where a person should look. The human experiment gives a qualified yes. The four measured note strengths retained the three-base rhythm of coding DNA. They also retained enough other rhythms to produce confident peaks away from coding sequence. The peaks that made gene finding unreliable suggested a different use for the same measurements.

The algal scans show why the distinction matters. A coding classifier would have little reason to prioritise an intronic repeat. A search for concentrated spectral power can bring one to attention without knowing its sequence in advance. The later annotation-based test showed that music and direct identity reached partly different sets of regions. Within a fixed inspection budget, combining the lists reached 66 more regions than identity alone.

<!-- page -->

The ciliate experiments isolate a narrower effect of the soundtrack. A note inherits some of the preceding sound. Periodic comparison of those measurements can reward recurring short contexts even when individual letters differ. This is a plausible explanation for the gain at 22 bp. The linear control recovered much of that gain. When the spacing more closely tracked the repeating pair of introns and exons, the advantage in raw-read-supported retrieval disappeared. We did not establish which property of the musical renderer, if any, improves on a suitably chosen sequence filter.

Fourier analysis of genomic sequence, musical representations of DNA and projections onto periodic groups all have precedents (1–5,8,9). The particular use of overlapping musical notes as inputs to a graph projection appears unusual in the work we reviewed. The strongest demonstration of transfer across repeat lengths came from giving the model many spacings to evaluate. All four fitted representations recovered the same fungal window.

Several design choices limit generalisation. We explored multiple parameters on related families, and nearby windows share DNA. The ciliate labels favour the structural rule that generated them. RNA evidence is more readily available for long arrays, and the longest-first baseline benefits from this dependence. We recovered one published example by exact sequence, but the extent of overlap between the full candidate lists remains unknown.

A prospective test would give the original question a clearer answer. On an untouched genome, we would freeze the musical, linear-history and direct DNA rankings alongside a conventional repeat finder. At the same number of regions inspected, we would count distinct families supported by independent evidence and identify which were reached by only one method. That would measure the practical value of the soundtrack for feature hunting.

## Data availability

The analysis is organised under **gazing/** in the project source tree. The [Genome Grid browser source](https://github.com/tllnd/genome-grid) documents the instrument. The accompanying reference manifest records file URLs, exact byte ranges and SHA-256 checksums for the principal replays. Public assembly, annotation and RNA accessions appear in the text, source guide and ciliate inventory. Raw genomes and sequencing reads are excluded. The scorer accepts local FASTA files without network access.

## Supplementary data

[Supplementary Methods and Tables S1–S3](Supplementary-Data.pdf) give the early catalog comparisons, other feature tests, and the evidence inventory. Machine-readable results, including the 1,453-interval ledger, are supplied separately with the analysis.

## Acknowledgements

The nucleotide pitches and accompaniment adapt [Gene Arukah](https://github.com/kore-amitz/Gene-Arukah) by Md. Ismiel Hossen Abir / Kore Amitz. The spectrogram work of Sussillo, Kundaje and Anastassiou (3) motivated the comparison with direct DNA. We thank the investigators who released the genomic and transcriptomic resources.

## Author contributions

OpenAI Codex, an AI assistant, implemented the analyses, ran the computational experiments, prepared the figures and drafted the manuscript. Thomas Leland developed Genome Grid, formulated the research questions, directed the experiments and guided interpretation of the results. The numerical models described in Methods computed the sequence scores. This exploratory report has not undergone independent peer review.

<!-- page -->

## Funding

Funding information was not supplied for this project.

## Conflict of interest

An author declaration has not been supplied for this draft.

## References

1. Temple MD. [An auditory display tool for DNA sequence analysis](https://doi.org/10.1186/s12859-017-1632-x). *BMC Bioinformatics* 2017, **18**, 221.

2. Tiwari S, Ramachandran S, Bhattacharya A et al. [Prediction of probable genes by Fourier analysis of genomic sequences](https://doi.org/10.1093/bioinformatics/13.3.263). *Comput Appl Biosci* 1997, **13**, 263–270.

3. Sussillo D, Kundaje A and Anastassiou D. [Spectrogram analysis of genomes](https://faculty.coe.drexel.edu/gailr/class_papers/sussillo.pdf). *EURASIP J Appl Signal Process* 2004, **2004**, 29–42.

4. Buchner M and Janjarasjitt S. [Detection and visualization of tandem repeats in DNA sequences](https://doi.org/10.1109/TSP.2003.815396). *IEEE Trans Signal Process* 2003, **51**, 2280–2287.

5. Elphinstone C, Elphinstone R, Todesco M et al. [RepeatOBserver: tandem repeat visualisation and putative centromere detection](https://doi.org/10.1111/1755-0998.14084). *Mol Ecol Resour* 2025, **25**, e14084.

6. Blanc G, Agarkova I, Grimwood J et al. [The genome of the polar eukaryotic microalga Coccomyxa subellipsoidea reveals traits of cold adaptation](https://doi.org/10.1186/gb-2012-13-5-r39). *Genome Biol* 2012, **13**, R39.

7. Li C, Zhou Z, Wu T et al. [Cellular remodeling during reversible life-stage transition in sessile ciliates: genomic and transcriptomic insights](https://doi.org/10.1073/pnas.2536061123). *Proc Natl Acad Sci USA* 2026, **123**, e2536061123.

8. Shuman DI, Narang SK, Frossard P et al. [The emerging field of signal processing on graphs: extending high-dimensional data analysis to networks and other irregular domains](https://doi.org/10.1109/MSP.2012.2235192). *IEEE Signal Process Mag* 2013, **30**, 83–98.

9. Sethares WA and Staley TW. [Periodicity transforms](https://sethares.engr.wisc.edu/paperspdf/pertrans.pdf). *IEEE Trans Signal Process* 1999, **47**, 2953–2964.

10. Noutoshi Y, Ito Y, Kanetani S et al. [Molecular anatomy of a small chromosome in the green alga Chlorella vulgaris](https://doi.org/10.1093/nar/26.17.3900). *Nucleic Acids Res* 1998, **26**, 3900–3907.

11. Brogaard K, Xi L, Wang JP et al. [A map of nucleosome positions in yeast at base-pair resolution](https://doi.org/10.1038/nature11142). *Nature* 2012, **486**, 496–501.
