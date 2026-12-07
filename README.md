# Multi-codebook fading figures

These are MATLAB figures from `fade_multi_codebooks.m` and `fade_one_codebook.m`. Unless a figure says otherwise, the settings are n = 512, ω_w = 10 Hz, ω_a = 512 Hz, 50 AWGN runs, a 20 ms gap between fades and 500 fading runs per point.


The fading uses Dr. Edwards' two-state Markov chain from `daefadeplot.mlx`. Received words are decoded to the codeword with the nearest Walsh score. These are the normal-decoder results; for the bias-corrected decoder, see the `bias-decoder` branch. Any values quoted below were read by eye from the plots.

## Codebooks picked from the faithful set (−3 dB, Max-Gap Forward)

![Codebooks](figures/codebooks_maxgap_m3dB.png)

This shows 7 disjoint 16-word codebooks taken from the roughly 120-row faithful set. CB1 and CB2 use the sparse high rows (about 128 to 160) and are the most widely spaced, with d = 9. The later codebooks are built from leftover rows: CB6 and CB7 crowd into rows 85 to 112, where d = 3.

## Fraction correct vs. fade length

**Fading.** Same two-state Markov burst model as Dr. Edwards'
`daefadeplot.mlx`. It is written in time rather than probability:

- `T_chip = 1/(n*omegaw)` is about 0.2 ms; one word lasts 0.1 s.
- `T_fade = T_chip/(1 - P_e)` is the average length of one fade.
- `T_gap = T_chip/(1 - P_c)` is the average time between fades.
- `P_c = P_e = 0.99` is 20 ms.

| −3 dB | 0 dB | 3 dB |
|---|---|---|
| ![−3 dB](figures/fade_length_maxgap_m3dB.png) | ![0 dB](figures/fade_length_maxgap_0dB.png) | ![3 dB](figures/fade_length_maxgap_3dB.png) |

These use Max-Gap Forward, with one line per codebook.
* **Fades shorter than about 2 ms give a flat floor** of 10–45% correct. Each word takes about 5 bursts, and each burst shifts its Walsh score by about 2.
* **The curves rise between about 10 ms and 0.1 s.**
* **Fades longer than one word (0.1 s) are nearly harmless,** because a fade that covers a whole word leaves its Walsh score unchanged.
* **A higher SNR gives more codebooks and wider spacing,** with 9 codebooks and d up to 11 at 0 and 3 dB. The short-fade floor only rises from about 0.40 to about 0.44, though.
* **Min distance doesn't predict the ranking.** At 3 dB, for example, CB6 (d = 5) is at about 0.14 while CB7 (d = 5) is at about 0.33.
* **At 0 dB, the d = 1 codebook levels off at about 0.93 even for long fades.** A fade edge inside a word shifts its score by 1, which is enough to break a codebook whose words are only 1 apart.

* ## Heat map: codebook × fade length (−3 dB, Max-Gap Forward)

![Codebook heat map](figures/heatmap_codebooks_maxgap_m3dB.png)

This shows the same data as the −3 dB line plot, as a heat map. The codebooks fall into three groups under short fades:
* CB1, CB2 and CB5 at about 0.4;
* CB3, CB4 and CB7 at about 0.15–0.2;
* CB6 at about 0.1.

The groups also recover at different fade lengths: about 20 ms, about 60 ms and about 0.3 s.

## Heat maps for CB1: per word, and where each word ends up

![CB1 heat maps](figures/heatmap_CB1_maxgap_m3dB.png)


# Bias-corrected decoding under fading

Results from `fade_bias_decoder.m`, run on 2026-11-20. It uses the 7 disjoint Max-Gap Forward codebooks saved by `fade_multi_codebooks.m` at r = −3 dB, with n = 512, ω_w = 10 Hz, ω_a = 512 Hz and 50 AWGN runs.

**Fading model.** This is Dr. Edwards' two-state Markov chain from `daefadeplot.mlx`. The 16 words of a codebook are sent back to back, and chips are flipped in bursts.
* **T_fade** is the average length of a fade. It's swept from one chip (0.2 ms) to 10 s.
* **T_gap** is the average time between fades, held at 20 ms.
* Each point uses 200 calibration runs and 500 test runs.

**The two decoders.**
* **Normal:** picks the codeword whose Walsh score is closest to the received score.
* **Bias-corrected:** picks the codeword whose *calibrated centre* is closest. The centre is the average received score of that codeword after fading, measured beforehand from separate calibration runs.

In both, a tie counts as an error.

**Why a correction is needed.** A short burst inside a word adds sign changes far more often than it removes them. Fading therefore pushes every word's Walsh score upward, and the normal decoder mistakes it for the next codeword above. The drift is predictable, so it can be measured and subtracted.

## Graph 1: average fraction correct and drift vs. fade length

![Average fraction correct and drift](figures/bias_average.png)

This graph plots, against fade length (log scale):
* the fraction of words decoded correctly, averaged over the 7 codebooks, for the normal decoder (dashed) and the bias-corrected decoder (solid), on the left axis;
* the mean upward drift of the received Walsh score (dotted orange), on the right axis.

The dotted vertical line marks one word (0.1 s).

**What it shows:**
* **Short fades (below about 2 ms):** the drift is at its largest, about 7.5 Walsh steps. That's close to a full gap between codewords. The normal decoder gets only about 25% right, and the bias-corrected decoder gets about 65%.
* **Between 2 ms and 0.1 s:** the drift falls as fades get longer, because fewer burst edges land inside each word. Both decoders improve, and the bias-corrected one stays well ahead, for example 0.80 against 0.34 at 10 ms, and 0.90 against 0.64 at 36 ms.
* **Longer than about one word:** a fade that covers a whole word flips every chip without changing its Walsh score. The drift goes to 0 and both decoders reach about 98–100%.
* **The bias-corrected decoder is never worse than the normal one** at any fade length.


* **Top: each codeword's fraction correct against fade length.** The top word, 151, is always right because nothing sits above it. Words 108, 127 and 141 do better than the rest because the gaps above them are 19, 14 and 10. The evenly spaced words from 0 to 99 (a gap of 9 above each) fail together.
* **Bottom: sent word against decoded word at 2 ms fades.** Almost every error is the next codeword *up*, never down. Fading pushes the Walsh score upward, so a word is protected by the gap above it, not by the codebook's min distance. This is what the bias-corrected decoder on the `bias-decoder` branch tries to solve.

* ## Graph 2: per-codebook heat maps, normal vs. bias-corrected

![Heat maps, normal vs bias-corrected](figures/bias_heatmaps.png)

Each row is one codebook, labelled with its minimum distance d, and each column is a fade length. The colour is the fraction of words decoded correctly, from blue (0) to yellow (1). The left panel is the normal decoder and the right panel is the bias-corrected decoder. The dashed white line marks one word.

**What it shows:**
* **With the normal decoder,** short fades leave every codebook in blue, at 0.1–0.4. The codebooks fall into three groups that min distance alone doesn't predict:
  * CB1, CB2 and CB5 at about 0.4;
  * CB3, CB4 and CB7 at about 0.15–0.2;
  * CB6 at about 0.1.
* **With the bias-corrected decoder,** the short-fade region turns green to orange, and every codebook improves. The weakest gain the most: CB3 and CB4 go up about 4× and CB6 about 4.5×.
* **The ranking stays the same.** CB1, CB2 and CB5 are still best, and CB6 is still worst. The correction lifts every codebook without fixing the spacing differences between them.
* **To the right of the 1-word line,** both panels are yellow, because long fades don't need correcting.

## Reproducing

1. Run `fade_multi_codebooks.m` from the `multi-codebook-fading` branch. It saves `fade_multi_codebooks.mat`.
2. Run `fade_bias_decoder.m` in the same folder. It prints the table above and writes `figures/bias_heatmaps.pdf` and `figures/bias_average.pdf`.

