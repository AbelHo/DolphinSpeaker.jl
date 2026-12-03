# Independent June benchmark

The April freeze was committed before June input access. The frozen detector scanned all 99 files for 82.16995 hours. That includes 50 files with no Raven rows. Only the 123 chirps and 63 trills are scored as targets. Every unmatched detection counts against Raven-relative precision. The two ridge settings use their original predictions.

The CNN used confidence **0.10669060** across the full benchmark. At temporal IoU 0.30, chirp recall was **89.43%**, trill recall was **92.06%**, and pooled Raven-relative precision was **0.1024%**. Only trill recall met its gate. This closes the opt-in Julia backend gate under the approved protocol.

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| frozen, IoU 0.30 | 110/123 | 58/63 | 168 / 163854 / 18 | 0.10% | 1994.09 |
| frozen, IoU 0.50 | 106/123 | 51/63 | 157 / 163865 / 29 | 0.10% | 1994.22 |
| ridge primary, IoU 0.30 | 106/123 | 51/63 | 157 / 235936 / 29 | 0.07% | 2871.32 |
| ridge primary, IoU 0.50 | 79/123 | 33/63 | 112 / 235981 / 74 | 0.05% | 2871.86 |
| ridge review, IoU 0.30 | 35/123 | 43/63 | 78 / 521 / 108 | 13.02% | 6.34 |
| ridge review, IoU 0.50 | 26/123 | 28/63 | 54 / 545 / 132 | 9.02% | 6.63 |

## Frozen CNN ROC and FROC

![Frozen CNN candidate ROC and event FROC on the independent June benchmark](figures/frozen_cnn_roc.png)

The ROC uses the archived post-suppression June candidates down to CNN confidence 0.05. A fixed one-to-one Raven matching at temporal IoU 0.30 labels each candidate before sweeping confidence. The FROC rematches at each cutoff and divides unmatched detections by all 82.17 analyzed hours. Its recall denominator contains all 123 annotated chirps and 63 trills, including targets with no candidate. The markers show the published cutoff. These curves use archived scores and the benchmark cutoff remains the one reported above. [Curve counts and operating-point receipts](precision_followup/figures/roc_metrics.json)

## Matched timing errors (milliseconds)

| Model and IoU | Median signed onset | Median signed offset | Median absolute onset | Median absolute offset | Median temporal IoU |
|---|---:|---:|---:|---:|---:|
| frozen, 0.30 | 8.39 | -15.59 | 30.15 | 28.37 | 0.719 |
| frozen, 0.50 | 4.89 | -8.94 | 24.81 | 25.11 | 0.724 |
| ridge primary, 0.30 | 19.66 | -6.96 | 42.60 | 30.88 | 0.605 |
| ridge primary, 0.50 | 11.38 | -4.21 | 34.12 | 24.52 | 0.684 |
| ridge review, 0.30 | 35.42 | -14.13 | 52.53 | 34.25 | 0.641 |
| ridge review, 0.50 | 27.01 | -12.64 | 39.41 | 28.26 | 0.731 |

## Frozen evidence

- [April freeze and model digest](frozen_april.json).
- [Corpus coverage and Raven dispositions](artifacts/june/coverage.json).
- [Metrics and per-selection audit](artifacts/june/metrics.json).
- [Input, output and ridge digests](artifacts/june/manifest.json).
- Local per-file Raven exports are in `artifacts/june/raven/D1_180626/`, with permissive peak arrays in `artifacts/june/scan/`.
- Execute `python run_job.py runs/june.log python -u experiment.py june`.

## Verification and recovery

A CUDA launch failure interrupted the first run after it saved 71 recordings. The restart reused those files and completed the remaining 28 in a fresh GPU process with the committed freeze. Verification checked all 99 scan archives and Raven exports, reproduced the scores at both IoU thresholds, and checked the source, weights, annotations, exports, and archived ridge predictions against their digests.

The frozen model SHA-256 is `d18ca1c1a774b3e97ca6b8cc41ebab0e3ed70aed2514c3eeb6e936d94ef25e52`. The June evidence manifest SHA-256 is `03d62183a81b45e73990bf41b676ae15741a2db794c0d9dd42898d8375cd50a0`.
