# Realism material for the synthetic click-train scenarios

These files are built once from a real recording of the D3 device (3 hydrophones, 0.18 m equilateral, 192 kHz,
24-bit, channels 3, 4, 5, reference 5) and from its click feature table. `make_scenarios.jl` reads them. They hold
no path and no recording name.

| file | content |
|---|---|
| `templates.csv` | 100 real clicks, one column each (`t001` .. `t100`). Each is 101 samples at 192 kHz from the reference channel, band-passed as `read_filtered_block` does (5 kHz high-pass, Butterworth 4, `filter_simple`), with the peak at index 41 and \|peak\| = 1. |
| `noise_spectrum.csv` | One-sided power spectral density per channel (`psd_ch3`, `psd_ch4`, `psd_ch5`) in full scale²/Hz, against `freq_hz`. It is the Hann-window average (nfft 1024, 50 % overlap) over 200 quiet stretches of 8192 samples: no detection within 20 ms, and between the first and last detection. The WAV's integers are converted to full scale with its bit depth, so `sum(psd) * fs / nfft` is the variance. |
| `d3_stats.json` | Statistics of the real feature table, which gate the realism of the scenarios (see below). `material` records how the files were built. |

## How the files were built

```
julia --project=. -t auto improvements/clicktrain_light_skill_20261210/regression/build_material.jl \
    <recording.WAV> <combined_impulse__audacity__features.csv> \
    improvements/clicktrain_light_skill_20261210/regression/material \
    <reviewed run>/impulses_relabeled__audacity.txt
```

- **Commit:** built at git commit 6ac5612 with the default options (`--channels 3,4,5 --ref 5 --offset-s 0 --n-templates 100`).
- **Rows of the recording:** the feature table has no `file` column. It covers three concatenated files, and this
  recording is the first, so its rows are those with a peak time in [0, duration). 56447 of the 135200 rows belong
  to it.
- **Template selection:** detections at least 5 ms from any other, with xcorr ≥ 0.8 on both TDOA channels,
  snr_db ≥ 20, dur_10db_us ≤ 150, and labelled as a train in the reviewed run (the `light` labels). That gives 210
  candidates; 100 are drawn at random with seed 11.

## d3_stats.json

The statistics are computed by `feature_stats` in `regression_common.jl`, the same function `make_scenarios.jl`
applies to the synthetic tables:

| statistic | real value |
|---|---|
| detections per second | 75.8 (56447 in 745.1 s) |
| `pp_db` quartiles | -78.3 / -75.4 / -70.6 dB |
| `xcorr_ch3` quartiles | 0.41 / 0.56 / 0.74 |
| `xcorr_ch4` quartiles | 0.38 / 0.48 / 0.62 |
| xcorr ≥ 0.6 on both channels (reliable share) | 0.229 |
| follower share | 0.224 |
| `false noise` share in the reviewed labels | 0.121 |
| train-labelled share | 0.463 |
| `snr_db` quartiles | 17.1 / 21.8 / 27.0 dB |
| median in-block noise (`noise_rms_db`) | -100.8 dB |
| quiet-stretch noise above 5 kHz | about 4.0e-6 full scale (-108 dB) |
| median template peak (`template_peak_level_median`) | 6.4e-4 full scale |

- **Follower:** an earlier detection within 2 ms is at least 3 dB louder in `pp_db`. These are the skill's
  `follower_louder_*` defaults.
- **Interval histogram:** `ici_hist_fraction` counts the intervals between consecutive detections in log bins from
  0.1 ms to 1 s (`ici_hist_edges_s`, 5 bins per decade). 79 % of the real intervals are 0.4-2.5 ms.
- **Template peak:** the median sets the click level A0 of the simulation.
