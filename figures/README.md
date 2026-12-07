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

| Fade length | Normal | Bias-corrected |
|---|---|---|
| 0.2 ms | 0.25 | 0.65 |
| 1.7 ms | 0.26 | 0.68 |
| 10 ms | 0.34 | 0.80 |
| 36 ms | 0.64 | 0.90 |
| 0.13 s | 0.91 | 0.97 |
| 0.5 s or longer | 0.98–1.00 | 0.98–1.00 |

## Graph 2: per-codebook heat maps, normal vs. bias-corrected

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

At 1.7 ms fades:

| Codebook | d | Normal | Bias-corrected | Drift |
|---|---|---|---|---|
| CB1 | 9 | 0.40 | 0.82 | 6.6 |
| CB2 | 9 | 0.41 | 0.82 | 6.6 |
| CB3 | 6 | 0.15 | 0.60 | 7.4 |
| CB4 | 6 | 0.15 | 0.62 | 7.3 |
| CB5 | 5 | 0.37 | 0.78 | 6.6 |
| CB6 | 3 | 0.11 | 0.49 | 7.6 |
| CB7 | 3 | 0.22 | 0.63 | 6.7 |
| **Average** | | **0.26** | **0.68** | |

## Caveats

* **These results are a best case.** The centres were calibrated at the same fade setting they were tested at. A real receiver would have to learn the drift as it goes, for example from known training words sent now and then.
* **The drift depends on the codeword.** Low-sequency words drift more than high-sequency ones, so each codeword gets its own centre rather than one shift for the whole codebook.
* **Only one SNR and one algorithm were tested:** −3 dB and Max-Gap Forward. Other algorithms and SNRs may rank differently once the correction is applied.

## Reproducing

1. Run `fade_multi_codebooks.m` from the `multi-codebook-fading` branch. It saves `fade_multi_codebooks.mat`.
2. Run `fade_bias_decoder.m` in the same folder. It prints the table above and writes `figures/bias_heatmaps.pdf` and `figures/bias_average.pdf`.
