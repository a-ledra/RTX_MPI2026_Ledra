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
