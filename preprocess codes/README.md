Results from `fade_bias_decoder.m`, run on 2026-11-20. It uses the 7 disjoint Max-Gap Forward codebooks saved by `fade_multi_codebooks.m` at r = −3 dB, with n = 512, ω_w = 10 Hz, ω_a = 512 Hz and 50 AWGN runs.

**Fading model.** This is Dr. Edwards' two-state Markov chain from `daefadeplot.mlx`. The 16 words of a codebook are sent back to back, and chips are flipped in bursts.
* **T_fade** is the average length of a fade. It's swept from one chip (0.2 ms) to 10 s.
* **T_gap** is the average time between fades, held at 20 ms.
* Each point uses 200 calibration runs and 500 test runs.
