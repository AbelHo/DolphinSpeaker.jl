# Recorder–camera clock drift study

## Plain-language findings

**For frame mapping:** at the observed accepted windows, a separate linear fit per recording stayed below one quarter frame in 23/23 usable recordings; fitting the first half and predicting the second stayed below one quarter frame in 23/23. Successful video durations were 4.2–36.5 minutes. The measured videos do not establish a guarantee between windows, on failed recordings, or for longer sessions.

**For 1 ms timing:** the model was not uniformly adequate in these recordings: 2/23 had an observed linear-fit residual above 1 ms, and 3/23 had first-half prediction error above 1 ms. Across successful recordings, maximum residuals were 19.780–2357.155; median 250.691 µs and maximum first-half prediction errors were 0.021–2.489; median 0.367 ms.

**For an exactly constant drift:** the block-wild quadratic test rejected the fitted linear mean in 18/23 recordings after false-discovery adjustment, subject to its dependence and symmetry assumptions. These waveform-based rejections do not by themselves identify whether oscillator drift, changing acoustic propagation, or timing/extraction artifacts caused the curvature.

- Inventory: 53 recordings, 6.881 video hours; 27 have no matching recorder take in the same folder; 0 are still unprocessed; 3 attempted but not statistically analyzable.
- Per-recording drift (ppm): 60.212–66.716; median 64.000. Linear residual RMS (µs): 10.506–387.396; median 78.520. Maximum residual (frames): 0.001–0.141; median 0.015.
- Sparse production-fit prediction max error (ms): 0.021–2.417; median 0.229; first-half fit prediction max (ms): 0.021–2.489; median 0.367. First-half maxima above 1 ms: 3; above a quarter frame: 0.
- Quadratic nominal F-test p < 0.05 in 20/23; Benjamini–Hochberg q < 0.05 in 20/23. Block-wild bootstrap BH q < 0.05 in 18/23. Treat these as exploratory: ordinary F-test p-values assume independent homoskedastic errors, which the autocorrelation tests can contradict.
- No-drift accumulated error (ms): 15.487–136.071; median 40.922; camera-median drift prediction max error (ms): 0.078–4.978; median 0.706. The no-drift figure extrapolates the fitted slope across the full video duration; the camera-median error uses the first observed anchor for alignment. Camera groups may mix recorders.
- Recordings with |drift| above 100 ppm: 0/23. This observed proportion is not a guaranteed bound, particularly for unmeasured recorders or longer runs.


## Observed errors and clock models

![Observed timing errors compared with 1 ms and quarter-frame tolerances](<../calibration_runs/sync_drift_study/timing_tolerances.png>)

*Each row is one recording. Blue is the maximum residual from a fit using all accepted anchors; orange predicts later anchors from a first-half fit. The quarter-frame panel normalizes each recording by its actual frame rate.*


![Errors for per-recording affine, camera-median, and no-drift models](<../calibration_runs/sync_drift_study/drift_model_comparison.png>)

*The affine fit uses all anchors and is in-sample. The other two models align to the first observed anchor; camera-median drift excludes the target recording and may pool recorder devices. The horizontal scale is logarithmic.*

## Source population and timeline

GoPro GH/GX chapter names ending uppercase `.MP4` below the source folder were inventoried by header inspection; the source `results/` directory and directories named derived, combined or results were excluded. Chapters sharing folder, prefix and four-digit recording number were grouped in chapter order. Candidate Zoom takes use only WAV files in the same folder and are assembled by sample count, not BEXT time. Candidate takes are tested separately when there are multiple takes. Recordings whose first available chapter is not 01 have an unreconstructed earlier camera timeline; see `chapter_missing_01` in the inventory. A separate sibling `GoPro`/`Recorder` layout is outside the requested same-folder pairing rule. Duplicate copies in different folders remain distinct inventory rows. Camera audio chapter starts are the existing synchronizer’s cumulative declared audio durations rounded to the 2 kHz grid; independently measuring physical gaps at boundaries requires waveform evidence on both sides.

## Methods

Each candidate first uses `pg_synchronize`, which calls the existing coarse 2 kHz waveform matching and 48 kHz fine matching with the configured recorder channel and window, and a clock-warped template. Dense windows use the configured spacing across the overlap and use the production affine solution to locate a ±0.3 s fine search; all attempted anchors, score, ambiguity and acceptance are retained. The configured score, ambiguity and affine residual limits are used. Selection may exclude genuinely discontinuous anchors, so conclusions apply to selected anchors and must be checked against rejected counts. Fixed window warp and sound propagation or changing correlation peaks may cause apparent curvature.

Linear, quadratic and cubic least-squares models use scaled recorder time. Residual maxima and RMS measure interpolation over observed inliers, not unobserved intervals. Nested F tests and AIC/BIC compare models, and the quadratic coefficient has a Bartlett/Newey–West heteroskedasticity/autocorrelation-aware approximate 95% interval. The coefficient represents the change in quadratic contribution between the centre and either end of the normalized anchor span; it is not an independent measurement of oscillator temperature. A 999-replicate, fixed-seed, block-wild residual bootstrap tests the linear null, using consecutive blocks of length ceil(n^(1/3)) and shared random signs. This assumes approximate sign symmetry and weak dependence across blocks; its p-values are also adjusted across recordings by Benjamini–Hochberg. Durbin–Watson and Ljung–Box are diagnostic and their nominal reference distributions may be inaccurate after selection. The first-half test fits the earliest half of the anchor span and predicts the later half; sparse tests fit evenly distributed subsets and evaluate the other anchors. Sparse anchors in the production fit are also compared against dense anchors. These results do not imply a universal sufficient density without diverse held-out recordings and failure accounting.

At known recorder-file and video-chapter boundaries a common-slope step is fitted when ≥3 anchors lie on each side; this test can confound slow curvature and steps, and does not prove absence of a short gap or duplicated samples. BEXT sample-reference differences are retained as separate diagnostics. Across-recording camera-median drift predictions leave the target recording out and align the intercept at its first observed anchor; recorder serials missing from iXML/BEXT prevent treating this as a verified device-pair model. No-drift error is the absolute measured slope departure times video duration, assuming one exact mark at an endpoint. One frame at 60 fps is 16.67 ms; 1/4 frame is 4.17 ms. A 100 ppm single-mark bound grows by 0.1 ms per second, i.e. 60 ms over 10 minutes.


## Detected anchors and fitted clock lines

![Detected anchors and fitted clock lines for each usable recording](<../calibration_runs/sync_drift_study/anchors_and_fits_small_multiples.png>)

*Each panel shows the video-minus-recorder time difference after subtracting that recording’s fitted offset. Blue dots are dense fit inliers, orange crosses are production fit inliers, red crosses are rejected or non-inlier matches if present, and the black line is the affine fit to the dense inliers. The line is drawn over the dense-inlier span. Recordings without a usable fit are listed in the failure catalogue.*


![Overlaid detected anchors and fitted clock lines](<../calibration_runs/sync_drift_study/anchors_and_fits_overlay.png>)

*Each recording is aligned to the fitted line at its first dense inlier; points show dense fit inliers and lines show their corresponding affine fits. This removes starting offset so the drift rates can be compared; the next residual figures magnify departures from the lines.*


## Residual curves and curvature tests

![Overlay of all recording residuals](<../calibration_runs/sync_drift_study/residuals_overlay.png>)

*Residuals against time since each recording’s first inlier. The next figure shows the recordings separately.*


![Residual time series for every usable recording](<../calibration_runs/sync_drift_study/residuals_small_multiples.png>)

*One panel per recording. Vertical scales differ; only accepted fit-inlier windows are shown.*


![Quadratic effect estimates and approximate HAC confidence intervals](<../calibration_runs/sync_drift_study/quadratic_ci.png>)

*Coefficient measures the quadratic contribution at either end versus the middle of the normalized anchor span. Intervals are approximate and rely on the stated dependence assumptions.*


![False-discovery-adjusted block-wild bootstrap curvature tests](<../calibration_runs/sync_drift_study/curvature_bootstrap_q.png>)

*The dashed line is q = 0.05. The bootstrap assumes approximate sign symmetry and weak dependence across blocks; a rejection does not identify the physical source of curvature.*


![First-half prediction error versus extrapolation distance](<../calibration_runs/sync_drift_study/extrapolation.png>)

*Each point is a later accepted anchor. Distance is measured from the last training anchor; the dashed threshold is 1 ms.*

## Per-recording measurements

| Recording | Span min | Anchors inliers / accepted / rejected | Drift ppm | Max residual µs | Half-fit max ms | Quadratic F-test BH q | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| GH1982 | 35.83 | 86 / 86 / 0 | 61.809 | 759.6 | 2.333 | 1.02e-56 | valid |
| GH9888 | 17.08 | 42 / 42 / 0 | 66.716 | 1736.7 | 0.897 | 0.0435 | valid |
| GH0135 | 8.33 | 21 / 21 / 0 | 64.348 | 71.2 | 0.171 | 2.79e-09 | valid |
| GH0136 | 6.67 | 17 / 17 / 0 | 64.232 | 21.0 | 0.021 | 0.0242 | valid |
| GH0137 | 7.08 | 18 / 18 / 0 | 64.278 | 19.8 | 0.068 | 3.8e-05 | valid |
| GH0141 | 6.25 | 16 / 16 / 0 | 64.632 | 112.1 | 0.230 | 0.00123 | valid |
| GH2051 | 6.25 | 16 / 16 / 0 | 61.079 | 98.7 | 0.305 | 8.7e-09 | valid |
| GH0133 | 6.25 | 16 / 16 / 0 | 65.268 | 81.0 | 0.293 | 4.33e-09 | valid |
| GH1569 | 25.83 | 63 / 63 / 0 | 62.660 | 510.2 | 1.518 | 2.13e-37 | valid |
| GH0059 | 25.83 | 63 / 63 / 0 | 65.743 | 415.4 | 0.876 | 7.68e-24 | valid |
| GH1330 | 32.92 | 80 / 80 / 0 | 61.361 | 278.7 | 0.684 | 2.93e-22 | valid |
| GH1287 | 34.58 | 84 / 84 / 0 | 64.000 | 2357.2 | 2.489 | 2.93e-22 | valid |
| GH1285 | 32.08 | 77 / 77 / 0 | 61.011 | 271.5 | 0.188 | 0.788 | valid |
| GH1401 | 3.33 | 9 / 9 / 0 | 61.895 | 20.6 | 0.023 | 0.254 | valid |
| GH1400 | 5.00 | 13 / 13 / 0 | 61.525 | 30.7 | 0.083 | 0.00191 | valid |
| GH2078 | 8.33 | 21 / 21 / 0 | 61.509 | 201.1 | 0.353 | 0.000199 | valid |
| GH2079 | 14.17 | 35 / 35 / 0 | 62.778 | 204.7 | 0.584 | 6.32e-11 | valid |
| GH2080 | 11.25 | 28 / 28 / 0 | 63.609 | 126.9 | 0.367 | 2.18e-09 | valid |
| GH0153 | 8.33 | 21 / 21 / 0 | 64.955 | 405.8 | 0.380 | 0.00844 | valid |
| GH0154 | 14.17 | 35 / 35 / 0 | 66.241 | 289.7 | 0.679 | 6.68e-08 | valid |
| GH0155 | 11.25 | 28 / 28 / 0 | 66.677 | 448.1 | 0.592 | 2.02e-07 | valid |
| GH2068 | 9.58 | 24 / 24 / 0 | 60.212 | 250.7 | 0.191 | 0.796 | valid |
| GH0143 | 9.58 | 24 / 24 / 0 | 65.326 | 371.8 | 0.472 | 0.0136 | valid |

The 100 ppm bound contains all 23 observed fitted slopes, so it remains a plausible provisional bound for these devices and conditions. It is not a validated universal bound: even under an ideal independent, representative binomial model, zero exceedances in this sample gives a one-sided 95% upper limit of 12.2% on the exceedance rate. The recordings here are clustered by camera and day, so that ideal model is not justified as a general guarantee. A tighter bound should not be substituted without broader evidence.


## Camera, duration, and temperature visualizations

![Drift distribution by camera and over calendar time](<../calibration_runs/sync_drift_study/drift_distribution.png>)

*Each point on the right is a recording. Camera serial is known; recorder serial may be unknown.*


![Drift versus recording duration by camera](<../calibration_runs/sync_drift_study/drift_vs_duration.png>)

*Each point is a recording, colored by camera. These observations are clustered by camera and day.*


![Drift versus initial GPMF temperature proxy](<../calibration_runs/sync_drift_study/drift_temperature.png>)

*The proxy summarizes distinct TMPC values in the first five seconds. The sensor identity is unverified, and the scatter does not establish a causal temperature effect.*

## Breakdown by duration and camera

| Group | Recordings | Drift ppm range | Largest linear residual ms | Largest first-half prediction error ms |
|---|---:|---:|---:|---:|
| <10 min | 10 | 61.08–65.27 | 0.406 | 0.380 |
| 10–20 min | 7 | 60.21–66.72 | 1.737 | 0.897 |
| ≥20 min | 6 | 61.01–65.74 | 2.357 | 2.489 |
| Camera C3441324628045 | 1 | 66.72–66.72 | 1.737 | 0.897 |
| Camera C3441325988007 | 12 | 60.21–64.00 | 2.357 | 2.489 |
| Camera C3441327549773 | 10 | 64.23–66.68 | 0.448 | 0.876 |

### Camera drift within recorded days

| Camera | Camera date | Recordings | Drift range ppm |
|---|---|---:|---:|
| C3441325988007 | 2025-09-19 | 2 | 61.01–64.00 |
| C3441325988007 | 2025-11-05 | 2 | 61.53–61.89 |
| C3441325988007 | 2026-11-25 | 3 | 61.51–63.61 |
| C3441327549773 | 2026-11-16 | 3 | 64.23–64.35 |
| C3441327549773 | 2026-11-25 | 3 | 64.95–66.68 |

### Exploratory drift associations

| Variable | Recordings | Spearman rho | Nominal p |
|---|---:|---:|---:|
| duration_minutes | 23 | 0.009 | 0.9661 |
| camera_hour_utc | 23 | 0.037 | 0.8683 |
| gpmf_initial_tempc_proxy | 23 | 0.318 | 0.1390 |
| gpmf_tempc_C3441325988007 | 12 | 0.762 | 0.0040 |
| gpmf_tempc_C3441327549773 | 10 | 0.248 | 0.4888 |

The first three associations pool cameras; all include repeated days and their nominal p-values assume independent observations and are exploratory rather than evidence of a causal temperature or duration effect. Camera hour uses the file creation timestamp in its encoded timezone. The temperature proxy is the median of up to 20 distinct GPMF `TMPC` values found in the first five seconds; its physical sensor identity is unverified, it is not water or ambient temperature, and the deduplicated values are not a time-weighted mean.

### Evenly spaced anchor checks

![Held-out errors for different numbers of sparse anchors](<../calibration_runs/sync_drift_study/sparse_anchor_errors.png>)

*Each point is a recording’s maximum error at other observed anchors; orange strokes show medians. The quarter-frame reference is drawn only when the frame rates match. These are interpolation checks, not future extrapolation.*


| Fit anchors | Recordings evaluated | Maximum held-out error ms | Recordings below 1 ms | Recordings below 1/4 frame |
|---:|---:|---:|---:|---:|
| 2 | 23 | 1.698 | 20/23 | 23/23 |
| 4 | 23 | 2.093 | 21/23 | 23/23 |
| 7 | 23 | 2.259 | 21/23 | 23/23 |
| 13 | 21 | 2.337 | 19/21 | 21/21 |

Each count uses regularly spaced anchors including the observed endpoints and tests other accepted inliers; it does not evaluate extrapolation beyond those endpoints or prove that every intended time is within tolerance.

Camera groups do not establish a physical camera–recorder pair because recorder serials can be absent. These are observed results, not predictions for longer or unseen recordings.

Fit settings: `{"dense_band_high_hz": 10000.0, "min_ambiguity": 1.15, "min_score": 0.08, "recorder_channel": 1, "residual_limit_s": 0.015, "spacing_s": 25.0, "window_s": 6.0}`. Source: `/media/spin/anas2/data/calf/upload`.

Residual dependence diagnostics: Durbin–Watson < 1 in 16/23 and nominal Ljung–Box p < 0.05 in 14/23 recordings. Across 38 fitted chapter/file boundary steps, the largest absolute estimated step was 755.7 µs; these estimates can absorb curvature and are not proof of a discontinuity.
BEXT sample-reference minus concatenated sample-count differences: -1 to 0 samples across 15 recorder splits. BEXT rounding alone can account for sample-scale differences; these measurements cannot prove sample continuity.

The complete row, candidate selection, metadata, boundary diagnostics and anchor density results are in `recordings.csv` in the output directory; individual attempted candidate runs and production diagnostics are in `recordings/*.json`. `anchors.csv` includes rejected anchors and fit flags.


## Boundary diagnostics

![Estimated changes at camera-chapter and recorder-file boundaries](<../calibration_runs/sync_drift_study/boundary_step_estimates.png>)

*Each point is a fitted common-slope step. Curvature and sparse coverage can create apparent steps; the estimates do not prove missing or duplicated samples.*

## Failure catalogue and limits

- `/media/spin/anas2/data/calf/upload/FOP/17_11_2026_1` / GH0139: analysis_failed; accepted 0, inliers 0; unreadable chapter, MP4 moov atom not found; take 261117_001: 0/0 coarse anchors accepted (analysis_failed).
- `/media/spin/anas2/data/calf/upload/gopro_setting/Hypersmooth_Off` / GH2056: coarse_sync_failed; accepted 0, inliers 0; take 261117_003: 0/4 coarse anchors accepted (coarse_sync_failed), take 261117_002: 0/4 coarse anchors accepted (coarse_sync_failed).
- `/media/spin/anas2/data/calf/upload/gopro_setting/Hypersmooth_On` / GH2057: coarse_sync_failed; accepted 0, inliers 0; take 261117_001: 4/8 coarse anchors accepted (coarse_sync_failed).

## Window and frequency sensitivity

![Sensitivity to waveform window and frequency band](<../calibration_runs/sync_drift_study/waveform_setting_sensitivity.png>)

*Each point is the absolute change from the baseline match at a selected anchor; black strokes are medians. Rejected and boundary-crossing windows are excluded from this plot but retained in the sensitivity CSV.*


| Window s | Band Hz | Accepted / attempted | Median absolute change µs | Maximum absolute change µs |
|---:|---:|---:|---:|---:|
| 3.0 | 200–10000.0 | 32/32 | 0.0 | 20.8 |
| 3.0 | 200–2000.0 | 32/32 | 322.9 | 354.2 |
| 9.0 | 200–10000.0 | 31/32 | 0.0 | 20.8 |
| 9.0 | 200–2000.0 | 31/32 | 312.5 | 354.2 |

These are paired changes at selected baseline-inlier times, relative to the configured baseline matches; baseline settings are retained in the JSON and `sensitivity.csv`. They measure sensitivity of the synchronization procedure on this limited subset, not an independent clock truth; rejected windows and chapter-crossing windows are retained in `sensitivity.csv`.

27 recordings lacked a same-folder candidate; these include short camera-only settings/checkerboard videos. Full path-level statuses are in `recordings.csv` and `failures.csv`. Absence of a match is not evidence of a hardware clock problem. Recorder serial numbers are reported only when present in metadata. No independent ground-truth clock, water or ambient temperature measurements, session-level shared-click verification, or formal equivalence test has been established by these outputs; they limit generalization. Chapter/audio stream timestamp conventions, physical propagation, quality-based selection, and paired observations within the same day can introduce dependence and common error. Statistics with a small number of recordings cannot validate a universal 100 ppm bound.

## Plots and reproducibility

Figures are embedded above when plotting is enabled. The folder-level `run_sync_drift_study(folder)` entry point and CLI are documented in `docs/sync_drift_study.md`. `manifest.json`, `input_snapshot.json`, `runtime_versions.json`, and `code_snapshot.zip` preserve settings, paths, file sizes and timestamps, software provenance and code. Outputs are study-local; source media were read-only.


The current workspace differs from the recorded measurement source for: `src/clicker_calibration/prepare_generic.jl`. The study archive retains the recorded versions; extract it to a separate directory for a historical replay. The pipeline refuses to mix these measurement versions in an existing output.
Media SHA-256 is recorded for 0/130 source files; files without hashes are not cryptographically verified.
The original pilot and the generalized runner each reproduced all 16 original pilot anchors exactly; see `run_provenance.json`.
