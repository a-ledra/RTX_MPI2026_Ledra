# Preprocessing: picking codebooks for the channel
In real world applications, how much fading is seen changes over time. Some row selection
algorithms give codebooks that withstand fading better than others, depending on the SNR and fading values.
Preprocessing does this **offline** once, then stores it in a lookup table. The device only needs to 
estimate the channel conditions then lookup what codebooks to use. It does not re-run selections 
or the simulation, which allows for efficiency. 

```
offline (once)                                       on the device
--------------                                       -------------
for each SNR:                                        estimate SNR, T_fade, T_gap
  faithful set                                         (e.g. from known training words)
  for each fading condition (T_fade, T_gap):                       |
    run all 6 algorithms, score every codebook                     v
mixed pick: best codebook at every step              pick_codebooks(snr, Tfade, Tgap, k)
  -> preprocess_lookup.mat   ------------------------------> best k codebooks
```


## Files

| File | What it does |
|---|---|
| `preprocess_codebooks.m` | Builds the lookup table and reports the best algorithm per SNR range. **Run this.** |
| `pick_codebooks.m` | Run-time lookup: estimated SNR, T_fade, T_gap -> best codebooks. |
| `select_multiple_codebooks.m` | Picks as many disjoint codebooks as an algorithm can from the faithful set. |
| `select_codebook.m` | Calls one of the six algorithms by name. |
| `select_greedy_first.m`, `select_greedy_last.m` | Dr. Edwards' greedy first and greedy last. |
| `select_maxgap_backward.m`, `select_maxgap_forward.m` | Lawan's backward and forward max-gap. |
| `select_greedy_rows.m`, `select_quantile_rows.m` | Adrianna's greedy farthest-point and quantile spacing. |

All files need to be in the same folder (or on the MATLAB path).


## How to run

1. Open `preprocess_codebooks.m` and set the inputs at the top:

   | Input | Default | Meaning |
   |---|---|---|
   | `snrList` | `[-9 -6 -3 0 1.5 3 4 5 8 10 12 15 20 Inf]` | SNRs to test (dB); `Inf` = no noise |
   | `rangeLo`, `rangeHi` | `[-Inf 0 3 5 15]`, `[-3 3 5 15 Inf]` | SNR ranges to report |
   | `TfadeGrid` | `[0.002 0.02 0.2]` | Fade lengths to tabulate (s) |
   | `TgapGrid` | `[0.02 0.2 2]` | Times between fades to tabulate (s) |
   | `decoder` | `'normal'` | `'normal'` (nearest Walsh score) or `'bias'` (nearest calibrated centre) |
   | `pMin` | `0.5` | A codebook is "usable" if its score is at least `pMin` (use `0.9`; at 0.5 almost everything counts) |
   | `stopBelow` | `false` | `true`: the mixed pick stops at the first codebook below `pMin` |

   Channel parameters are consistent with the rest of the project: `n = 512`,
   `omegaw = 10`, `fmax = 512` Hz, 50 AWGN runs for the faithful set,
   300 fading runs per condition.****

 2. Run it. The first run is slow because it builds the faithful set at
   every SNR (50 AWGN runs each). Those sets are cached in
   `faithful_cache/`, later runs (new `pMin`, new decoder, new fading
   grid) skip this.

3. Test run/example code:

   ```matlab
   cb = pick_codebooks(2, 0.005, 0.05, 4);   % SNR 2 dB, 5 ms fades every 50 ms: best 4 codebooks
   [cb, info] = pick_codebooks(2, 0.005, 0.05);
   info.methods, info.scores, info.rangeBestAlgorithm
   ```

## Outputs

- Printed for every SNR and condition: the number of codebooks in the
  mixed pick, how many are usable, and the best single algorithm.
- Printed tables: usable codebooks and best algorithm for every SNR x
  condition, and the best algorithm for every SNR range.
- Figures: usable codebooks over the fading grid for each SNR, and usable
  codebooks per algorithm per SNR range.
- `preprocess_lookup.mat`: `LUT(snr, condition)` with `.codebooks` (best
  first), `.methods`, `.scores`, `.mindist`, `.perAlg`; plus `bestAlg`,
  `usable`, `rangeBest`, `rangeUsable`.


## Method

**Fading.** Same two-state Markov burst model as Dr. Edwards'
`daefadeplot.mlx`. It is written in time rather than probability:

- `T_chip = 1/(n*omegaw)` is about 0.2 ms; one word lasts 0.1 s.
- `T_fade = T_chip/(1 - P_e)` is the average length of one fade.
- `T_gap = T_chip/(1 - P_c)` is the average time between fades.
- `P_c = P_e = 0.99` is 20 ms.

**Score of a codebook.** The 16 words are sent back to back through the
fading, received words are decoded to the nearest codeword (by Walsh score,
i.e. number of sign changes), and the score is the fraction decoded
correctly. Ties count as errors. 


**Per algorithm.** Each of the six algorithms picks as many disjoint
codebooks as it can from the faithful set, and every one is scored.
  **Mixed pick.** At every step, all six algorithms propose a codebook from
  the faithful rows still unused, the best-scoring one is kept and its rows
  removed, and this repeats. The result is ordered best first, and can mix
  algorithms.

**Best algorithm per SNR range.** For each range, every algorithm's usable
codebooks are added up over the SNRs tested in that range, with ties broken
by mean score. This is reported per fading condition and over all
conditions together.

## Results (`pMin = 0.9`, SNR -9 dB to Inf)

Both runs use the default fading grid, `T_fade` = 2, 20, 200 ms by
`T_gap` = 20, 200, 2000 ms. Heat maps show the number of usable codebooks
in the mixed pick for every SNR; bar charts show the mean number of usable
codebooks each single algorithm gives in each SNR range.

## Normal decoder (`decoder = 'normal'`)

![Usable codebooks, normal decoder](figures/heatmaps_normal_pmin09.png)

<img src="figures/bars_normal_pmin09.png" width="480" alt="Usable codebooks per algorithm, normal decoder">

### Bias decoder (`decoder = 'bias'`)

![Usable codebooks, bias decoder](figures/heatmaps_bias_pmin09.png)

<img src="figures/bars_bias_pmin09.png" width="480" alt="Usable codebooks per algorithm, bias decoder">


### What they show

- **Frequent fades are the hard case.** With the normal decoder there are
  **0 usable codebooks** at `T_gap` = 20 ms with `T_fade` = 2 or 20 ms, at
  every SNR. Everywhere else nearly every codebook is usable.
- **The bias decoder fixes `T_fade` = 20 ms, `T_gap` = 20 ms** (about 8 to 10
  usable codebooks from 0 dB up), but gives only about 0 to 3 at
  `T_fade` = 2 ms, `T_gap` = 20 ms.
- **Below about 0 dB the limit is the faithful set, not fading:** there are
  only 4, 6 and 7 codebooks at -9, -6 and -3 dB. Above about 1.5 dB the maps
  barely change with SNR.
- **Algorithms:** `greedy_first` is clearly worst in every range. The other
  five are within about half a codebook of each other above 0 dB.
  `greedy_rows` is best at low SNR. The bias decoder raises every
  algorithm's mean (ceiling about 7.8 normal vs about 9 bias).




