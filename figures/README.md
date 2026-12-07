# Multi-codebook fading figures

These are MATLAB figures from `fade_multi_codebooks.m` and `fade_one_codebook.m`. Unless a figure says otherwise, the settings are n = 512, ω_w = 10 Hz, ω_a = 512 Hz, 50 AWGN runs, a 20 ms gap between fades and 500 fading runs per point.


The fading uses Dr. Edwards' two-state Markov chain from `daefadeplot.mlx`. Received words are decoded to the codeword with the nearest Walsh score. These are the normal-decoder results; for the bias-corrected decoder, see the `bias-decoder` branch. Any values quoted below were read by eye from the plots.

## Codebooks picked from the faithful set (−3 dB, Max-Gap Forward)

![Codebooks](codebooks_maxgap_m3dB.png)

This shows 7 disjoint 16-word codebooks taken from the roughly 120-row faithful set. CB1 and CB2 use the sparse high rows (about 128 to 160) and are the most widely spaced, with d = 9. The later codebooks are built from leftover rows: CB6 and CB7 crowd into rows 85 to 112, where d = 3.

## Fraction correct vs. fade length

| −3 dB | 0 dB | 3 dB |
|---|---|---|
| ![−3 dB](fade_length_maxgap_m3dB.png) | ![0 dB](fade_length_maxgap_0dB.png) | ![3 dB](fade_length_maxgap_3dB.png) |

These use Max-Gap Forward, with one line per codebook.
* **Fades shorter than about 2 ms give a flat floor** of 10–45% correct. Each word takes about 5 bursts, and each burst shifts its Walsh score by about 2.
* **The curves rise between about 10 ms and 0.1 s.**
* **Fades longer than one word (0.1 s) are nearly harmless,** because a fade that covers a whole word leaves its Walsh score unchanged.
* **A higher SNR gives more codebooks and wider spacing,** with 9 codebooks and d up to 11 at 0 and 3 dB. The short-fade floor only rises from about 0.40 to about 0.44, though.
* **Min distance doesn't predict the ranking.** At 3 dB, for example, CB6 (d = 5) is at about 0.14 while CB7 (d = 5) is at about 0.33.
* **At 0 dB, the d = 1 codebook levels off at about 0.93 even for long fades.** A fade edge inside a word shifts its score by 1, which is enough to break a codebook whose words are only 1 apart.

* ## Heat map: codebook × fade length (−3 dB, Max-Gap Forward)

![Codebook heat map](heatmap_codebooks_maxgap_m3dB.png)

This shows the same data as the −3 dB line plot, as a heat map. The codebooks fall into three groups under short fades:
* CB1, CB2 and CB5 at about 0.4;
* CB3, CB4 and CB7 at about 0.15–0.2;
* CB6 at about 0.1.

The groups also recover at different fade lengths: about 20 ms, about 60 ms and about 0.3 s.

## Heat maps for CB1: per word, and where each word ends up

![CB1 heat maps](heatmap_CB1_maxgap_m3dB.png)

* **Top: each codeword's fraction correct against fade length.** The top word, 151, is always right because nothing sits above it. Words 108, 127 and 141 do better than the rest because the gaps above them are 19, 14 and 10. The evenly spaced words from 0 to 99 (a gap of 9 above each) fail together.
* **Bottom: sent word against decoded word at 2 ms fades.** Almost every error is the next codeword *up*, never down. Fading pushes the Walsh score upward, so a word is protected by the gap above it, not by the codebook's min distance. This is what the bias-corrected decoder on the `bias-decoder` branch tries to solve.

