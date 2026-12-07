# Bias-corrected decoding under fading

Results from `fade_bias_decoder.m`, run on 2026-11-20. It uses the 7 disjoint Max-Gap Forward codebooks saved by `fade_multi_codebooks.m` at r = −3 dB, with n = 512, ω_w = 10 Hz, ω_a = 512 Hz and 50 AWGN runs.

**Fading model.** This is Dr. Edwards' two-state Markov chain from `daefadeplot.mlx`. The 16 words of a codebook are sent back to back, and chips are flipped in bursts.
* **T_fade** is the average length of a fade. It's swept from one chip (0.2 ms) to 10 s.
* **T_gap** is the average time between fades, held at 20 ms.
* Each point uses 200 calibration runs and 500 test runs.

* **The two decoders.**
* **Normal:** picks the codeword whose Walsh score is closest to the received score.
* **Bias-corrected:** picks the codeword whose *calibrated centre* is closest. The centre is the average received score of that codeword after fading, measured beforehand from separate calibration runs.

In both, a tie counts as an error.

**Why a correction is needed.** A short burst inside a word adds sign changes far more often than it removes them. Fading therefore pushes every word's Walsh score upward, and the normal decoder mistakes it for the next codeword above. The drift is predictable, so it can be measured and subtracted.

## Graph 1: average fraction correct and drift vs. fade length

![Average fraction correct and drift] (figures/bias_average.png)

This graph plots, against fade length (log scale):
* the fraction of words decoded correctly, averaged over the 7 codebooks, for the normal decoder (dashed) and the bias-corrected decoder (solid), on the left axis;
* the mean upward drift of the received Walsh score (dotted orange), on the right axis.

The dotted vertical line marks one word (0.1 s).

**What it shows:**
* **Short fades (below about 2 ms):** the drift is at its largest, about 7.5 Walsh steps. That's close to a full gap between codewords. The normal decoder gets only about 25% right, and the bias-corrected decoder gets about 65%.
* **Between 2 ms and 0.1 s:** the drift falls as fades get longer, because fewer burst edges land inside each word. Both decoders improve, and the bias-corrected one stays well ahead, for example 0.80 against 0.34 at 10 ms, and 0.90 against 0.64 at 36 ms.
* **Longer than about one word:** a fade that covers a whole word flips every chip without changing its Walsh score. The drift goes to 0 and both decoders reach about 98–100%.
* **The bias-corrected decoder is never worse than the normal one** at any fade length.
