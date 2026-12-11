# Conditional full-band OpenL3 comparison

The pretrained OpenL3 frame head matched **32 calls in 417 reviews** on the chronological local query. Zero-feedback DRASDIC matched 14, five real decisions matched 20, and the paired sham matched 21. Archived extent matched 141 and the prior research geometry ranker matched 175. OpenL3 improved on the released DRASDIC configuration and still fell well short of the earlier research detector. [DRASDIC local results](LOCAL_FEEDBACK.md) · [Full April qualification](APRIL_HELD.md)

## Method and verification

The frozen OpenL3 front end used the first two convolutional blocks from the public linear environmental-audio model. The frontend worked on the native 48 kHz waveform. Before the second time pooling, features were pooled over frequency, augmented with neighboring embeddings at ±40.3 ms, and scored by two L2-regularized logistic heads. The spectral control used the same native-rate patches, frame classes, temporal context, fitting dates, scoring grid, and cut-selection rule, with linear-band averages in place of pretrained activations. The 6,144-dimensional OpenL3 features and 96-dimensional spectral features differ in richness and dimensionality. This comparison measures the tested representations and heads together. [Prespecified protocol](ENCODER_PROTOCOL.md) · [Official OpenL3 architecture](https://github.com/marl/openl3/blob/b0bf9b627ed943414324af2ba350917d764207c3/openl3/models.py)

Both heads used 65 chirps and 76 trills from the original April 8–10 source annotations, represented by 763 and 1,698 event frames and 15,872 weak background frames. The data requirement is larger than DRASDIC’s ten source prompts. The April 11 calibration covered all 11 recordings and selected an event F2 cut of 0.99 for OpenL3 and 0.40 for the spectral control. Query used the identical 51 entries, 41.66667 h, 443 chirps, and 59 trills from the feedback replay. No query or feedback decision went into model fitting or calibration. The dated held comparison is retrospective and has no independent confirmation cohort.

An independent calculation reproduced the pretrained prefix to maximum absolute error `2.8e-6` on the checked excerpt. The waveform frontend agreed with the published spectral transform within 0.00047 dB. BF16 embedding p99 absolute drift was 0.0431. The full 3,000-second encoder pilot took 2.90 seconds, and the calibration and query score scans took 31.5 and 142.6 seconds. The initial CUDA pilot hit an NVRTC loader error on complex magnitude. Computing magnitude from real and imaginary components recovered the full pass and parity. Readback verified 62 source feature entries, 11 calibration scores, 51 query scores, and 510 output tables. [Pilot receipt](ENCODER_PILOT.json) · [Full verification](ENCODER_VERIFICATION.json)

## Frozen threshold and equal review load

| Method at its own F2 cut | Chirps / trills matched at .30 | Matched at .50 | Unmatched/h .30 | Precision .30 | F2 .30 / .50 |
| --- | ---: | ---: | ---: | ---: | ---: |
| OpenL3 | 70 / 26 | 59 | 82.15 | 2.73% | .0869 / .0534 |
| Linear spectrum | 162 / 32 | 86 | 7,079.42 | 0.066% | .0033 / .0014 |
| DRASDIC zero | 73 / 19 | 78 | 355.20 | 0.62% | .0272 / .0231 |
| DRASDIC five, real nuisance | 81 / 23 | 77 | 160.18 | 1.53% | .0592 / .0438 |
| DRASDIC five, phase sham | 94 / 23 | 92 | 192.10 | 1.44% | .0578 / .0454 |
| Archived extent | 263 / 44 | 267 | 28.82 | 20.36% | .4366 / .3797 |
| Prior research geometry | 229 / 38 | 235 | 19.27 | 24.95% | .4337 / .3817 |

Requiring the correct subtype at IoU .30 changes OpenL3 matches from 70 chirps and 26 trills to 68 and 26. OpenL3’s fixed F2 point recovered one of 45 faint and one of 25 high-band calls, four of 24 isolated calls, and none of the 14 calls at or below 60 ms. Thresholds chosen to at least match zero-feedback DRASDIC’s calibration recall on both types transferred for OpenL3 at IoU .30. Its 0.95 cut matched 112 chirps and 32 trills with 163.22 unmatched/h, versus zero-feedback DRASDIC’s 73 and 19 with 355.20 unmatched/h.

| Method | Matches .30 / .50 at 83 reviews | Matches .30 / .50 at 417 reviews | Matches .30 / .50 at 2,083 reviews |
| --- | ---: | ---: | ---: |
| OpenL3 | 14 / 10 | 32 / 27 | 83 / 68 |
| Linear spectrum | 0 / 0 | 1 / 1 | 2 / 2 |
| DRASDIC zero | 10 / 5 | 14 / 7 | 19 / 9 |
| DRASDIC five, real nuisance | 12 / 6 | 20 / 8 | 35 / 13 |
| DRASDIC five, phase sham | 11 / 6 | 21 / 9 | 36 / 15 |
| Archived extent | 27 / 20 | 141 / 113 | 316 / 277 |
| Prior research geometry | 53 / 43 | 175 / 149 | 289 / 256 |

At 417 reviews, OpenL3 precision was 7.67% and the 32 matches comprised 18 chirps and 14 trills. The same-budget counts by date were 19, 5 and 8 on April 13–15 respectively. The shortlist missed all faint, high-band and ≤60 ms calls. The OpenL3 decoded union permitted up to 378 chirps and 53 trills at IoU .30. The final 630,364-candidate review pool retained an oracle ceiling of 364 chirps and 52 trills. At IoU .50 its review-pool ceiling was 272 and 42. The measured gap between those oracle counts and the review-budget yield leaves substantial ranking error.

No tested fixed or retrospective grid cut met the >90%-each recall and >80% precision gate. A retrospective OpenL3 cut of 0.15 reached 270 chirps and 47 trills at IoU .30, exceeding both extent F2 counts. It required 136,209 alerts and 3,261.41 Raven-unmatched alerts/h, compared with extent's 28.82/h. At IoU .50 the equal-or-better recall cut incurred 6,620.50 unmatched/h. No such point existed on the spectral control grid. Unmatched alerts remain Raven-relative, and neither encoder arm merits promotion under the measured operating costs. [Compact encoder metrics](encoder_metrics.json) · [Full encoder outcomes](artifacts/encoder/RESULTS.json) · [Waveform tables](artifacts/encoder/raven/)
