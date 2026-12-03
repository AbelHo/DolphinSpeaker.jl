# April precision follow-up

The April assessment covers 150 files and 123.31889 analyzed hours. The methods use the same 834 chirps and 240 trills, with temporal IoU 0.30, and include files without target annotations. See [experiment design and commands](README.md).

## Findings

Nearly all published April unmatched detections were far from an annotated target or in a file without one (310,387 of 313,801, 98.91%). Timing-compatible extras and detections within 250 ms accounted for 0.88%. The scale of the review load therefore comes mostly from ranking audio outside the immediate labeled calls. Raven coverage leaves the source identity of those detections open. The largest bins were 2–4 kHz midpoint (171,411 unmatched), 80–160 ms duration (202,372), and the short head (245,830). Even among scores of 0.80 or above, 67 of 77 detections were unmatched.

The same base CNN's median score among timing-matched proposals fell from 0.404–0.430 on its training dates to 0.207–0.291 on held dates. The 90th-percentile unmatched scores changed much less. This explains why thresholds calibrated on the generator's training dates were too selective for held chirps. The high-volume unmatched score tail also overlaps true detections.

### Comparison at exactly 1,228 reviews

| Method | Chirps | Trills | TP | Unmatched | Unmatched/h | Precision | TP per held fold |
|---|---:|---:|---:|---:|---:|---:|---|
| CNN confidence | 11/834 | 34/240 | 45 | 1,183 | 9.59 | 3.66% | 4, 12, 11, 18 |
| Metadata ranker | 151/834 | 14/240 | 165 | 1,063 | 8.62 | 13.44% | 34, 47, 35, 49 |
| Metadata + acoustic | 252/834 | 78/240 | 330 | 898 | 7.28 | 26.87% | 60, 48, 99, 123 |

The acoustic arm also recovered 338 matches at 9.12 reviews/h using training-calibrated 10/h cutoffs, versus 60 at 8.52/h for CNN confidence. At the retrospective above-90% point, the acoustic arm retained 751 chirps and 226 trills with 320,902 unmatched detections. The same-pool CNN retained 751 and 224 with 657,623 unmatched. This is a 51.2% reduction in unmatched detections with similar recall at that retrospective operating point. Precision there was still 0.304%.

The training-selected joint-recall cut transferred to 81.65% chirp recall and 90.83% trill recall. High-band recovery remains limited at small review budgets. At the retrospective above-90% point, the acoustic arm recovered 38/47 high-band targets versus 40/47 for the baseline, while both recovered 84/88 isolated targets. The score did not apply a frequency band or recurrence gate.

The diagnosis remains Raven-relative. A blinded review is needed to separate background confusers, other signals, real unannotated calls, and timing-only chance matches. A next calibration experiment can generate out-of-generator-sample proposals within the outer training dates, retain independently reviewed negative windows, and compare training-selected review and recall thresholds on unseen dates. The independent-neighbor experiment has a separate [protocol](CONTEXT_PROTOCOL.md) and [results](CONTEXT_RESULTS.md).

## Where the published April unmatched detections occur

The selected April CNN had 974 matches and 313,801 unmatched detections. The groups below are mutually exclusive. All unmatched detections count against Raven-relative precision. Unreviewed calls can be present in any group.

| Unmatched category | Detections | Share |
|---|---:|---:|
| Timing-compatible extra, frequency-compatible | 722 | 0.23% |
| Timing-compatible extra, timing only | 139 | 0.04% |
| Within 250 ms, temporal IoU below 0.30 | 1,893 | 0.60% |
| Overlaps another annotated interval | 660 | 0.21% |
| Distant in a file with target annotations | 94,580 | 30.14% |
| File without chirp/trill annotations | 215,807 | 68.77% |

Overlaps with other annotations by kind were ambiguous 397, boat 1, harmonic 236, mixed 9, pulse 131, whistle 125. A detection can overlap multiple kinds.

The stratified counts below use predicted box midpoint, duration, head, and CNN confidence.

| Dimension | Bin | Matched | Unmatched | Precision within bin |
|---|---|---:|---:|---:|
| duration | 0.04 to 0.08 | 38 | 22,928 | 0.165% |
| duration | 0.08 to 0.16 | 656 | 202,372 | 0.323% |
| duration | 0.16 to 0.32 | 99 | 33,761 | 0.292% |
| duration | 0.32 to 0.64 | 75 | 36,193 | 0.207% |
| duration | 0.64 to 1.28 | 76 | 16,136 | 0.469% |
| duration | 1.28 to 2.56 | 27 | 2,332 | 1.145% |
| duration | 2.56 to 4 | 3 | 78 | 3.704% |
| duration | 4 to 25 | 0 | 1 | 0.000% |
| head | short | 743 | 245,830 | 0.301% |
| head | long | 231 | 67,971 | 0.339% |
| mid_hz | 0 to 1000 | 0 | 876 | 0.000% |
| mid_hz | 1000 to 2000 | 3 | 1,743 | 0.172% |
| mid_hz | 2000 to 4000 | 661 | 171,411 | 0.384% |
| mid_hz | 4000 to 6000 | 197 | 68,637 | 0.286% |
| mid_hz | 6000 to 8000 | 57 | 22,096 | 0.257% |
| mid_hz | 8000 to 10000 | 43 | 25,431 | 0.169% |
| mid_hz | 10000 to 13000 | 13 | 21,297 | 0.061% |
| mid_hz | 13000 to 16001 | 0 | 2,310 | 0.000% |
| score | 0 to 0.11 | 15 | 31,175 | 0.048% |
| score | 0.11 to 0.15 | 95 | 153,557 | 0.062% |
| score | 0.15 to 0.2 | 107 | 73,611 | 0.145% |
| score | 0.2 to 0.3 | 215 | 40,418 | 0.529% |
| score | 0.3 to 0.4 | 209 | 10,451 | 1.961% |
| score | 0.4 to 0.5 | 166 | 2,902 | 5.411% |
| score | 0.5 to 0.65 | 124 | 1,317 | 8.605% |
| score | 0.65 to 0.8 | 33 | 303 | 9.821% |
| score | 0.8 to 1.01 | 10 | 67 | 12.987% |

## Comparison on the same proposal pools

Each base CNN generated the training and held proposals for its own outer split. All arms see identical post-suppression candidates at confidence 0.075 or greater. The training-date thresholds below come from that fold's own generator. Ranker scores on those dates come from cross-fitting within the outer training partitions.

| Method or target | Chirps | Trills | TP | Unmatched | Unmatched/h | Reviewed/h | Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Metadata + acoustic | 681/834 | 218/240 | 899 | 70,324 | 570.26 | 577.55 | 1.262% |
| CNN confidence | 613/834 | 194/240 | 807 | 98,388 | 797.83 | 804.38 | 0.814% |
| Metadata ranker | 668/834 | 184/240 | 852 | 105,431 | 854.95 | 861.85 | 0.802% |

Training cutoffs in outer fold order

| Method | Fold 1 | Fold 2 | Fold 3 | Fold 4 |
|---|---:|---:|---:|---:|
| Metadata + acoustic | 0.015046 | 0.024650 | 0.033930 | 0.033117 |
| CNN confidence | 0.180107 | 0.158174 | 0.212069 | 0.184768 |
| Metadata ranker | 0.027580 | 0.033081 | 0.032603 | 0.029227 |

### Same held review budgets

A pooled, label-free score cutoff spends up to the listed number of detections per hour. Tied scores stay together. Actual review rates are shown.

| Method or target | Chirps | Trills | TP | Unmatched | Unmatched/h | Reviewed/h | Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Metadata + acoustic ≤2/h | 96/834 | 26/240 | 122 | 124 | 1.01 | 1.99 | 49.593% |
| CNN confidence ≤2/h | 3/834 | 10/240 | 13 | 228 | 1.85 | 1.95 | 5.394% |
| Metadata ranker ≤2/h | 52/834 | 7/240 | 59 | 187 | 1.52 | 1.99 | 23.984% |
| Metadata + acoustic ≤10/h | 252/834 | 78/240 | 330 | 903 | 7.32 | 10.00 | 26.764% |
| CNN confidence ≤10/h | 11/834 | 34/240 | 45 | 1,183 | 9.59 | 9.96 | 3.664% |
| Metadata ranker ≤10/h | 151/834 | 14/240 | 165 | 1,068 | 8.66 | 10.00 | 13.382% |
| Metadata + acoustic ≤50/h | 466/834 | 156/240 | 622 | 5,543 | 44.95 | 49.99 | 10.089% |
| CNN confidence ≤50/h | 110/834 | 81/240 | 191 | 5,655 | 45.86 | 47.41 | 3.267% |
| Metadata ranker ≤50/h | 360/834 | 54/240 | 414 | 5,751 | 46.64 | 49.99 | 6.715% |
| Metadata + acoustic ≤200/h | 601/834 | 199/240 | 800 | 23,863 | 193.51 | 199.99 | 3.244% |
| CNN confidence ≤200/h | 366/834 | 152/240 | 518 | 23,571 | 191.14 | 195.34 | 2.150% |
| Metadata ranker ≤200/h | 514/834 | 116/240 | 630 | 24,033 | 194.88 | 199.99 | 2.554% |
| Metadata + acoustic ≤1000/h | 716/834 | 219/240 | 935 | 122,383 | 992.41 | 999.99 | 0.758% |
| CNN confidence ≤1000/h | 637/834 | 196/240 | 833 | 120,769 | 979.32 | 986.08 | 0.685% |
| Metadata ranker ≤1000/h | 676/834 | 187/240 | 863 | 122,455 | 992.99 | 999.99 | 0.700% |

### Pooled held-label threshold search

These retrospective operating points use held labels. They describe ranking potential at a common recall requirement. The training-calibrated results above measure transfer.

| Method or target | Chirps | Trills | TP | Unmatched | Unmatched/h | Reviewed/h | Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Metadata + acoustic, both >50% | 418/834 | 134/240 | 552 | 3,331 | 27.01 | 31.49 | 14.216% |
| CNN confidence, both >50% | 420/834 | 159/240 | 579 | 30,420 | 246.68 | 251.37 | 1.868% |
| Metadata ranker, both >50% | 520/834 | 121/240 | 641 | 26,624 | 215.90 | 221.09 | 2.351% |
| Metadata + acoustic, both >80% | 668/834 | 216/240 | 884 | 53,877 | 436.89 | 444.06 | 1.614% |
| CNN confidence, both >80% | 669/834 | 209/240 | 878 | 178,120 | 1,444.39 | 1,451.51 | 0.491% |
| Metadata ranker, both >80% | 679/834 | 193/240 | 872 | 129,826 | 1,052.77 | 1,059.84 | 0.667% |
| Metadata + acoustic, both >90% | 751/834 | 226/240 | 977 | 320,902 | 2,602.21 | 2,610.14 | 0.304% |
| CNN confidence, both >90% | 751/834 | 224/240 | 975 | 657,623 | 5,332.70 | 5,340.61 | 0.148% |
| Metadata ranker, both >90% | 751/834 | 222/240 | 973 | 523,657 | 4,246.36 | 4,254.26 | 0.185% |

The equal proposal pool's recall ceiling at floor 0.075

| Method or target | Chirps | Trills | TP | Unmatched | Unmatched/h | Reviewed/h | Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| All proposals | 772/834 | 227/240 | 999 | 948,674 | 7,692.85 | 7,700.95 | 0.105% |

### Isolated, high-band and faint targets

A target is isolated if it has no other annotated chirp/trill center within ±10 s in its file. The high-band group uses a Raven midpoint of at least 8 kHz.

| Method and point | Isolated | High band | Faint |
|---|---:|---:|---:|
| Metadata + acoustic, training cutoff | 82/88 | 31/47 | 68/106 |
| Metadata + acoustic, 50/h review | 58/88 | 12/47 | 35/106 |
| Metadata + acoustic, pooled >90% | 84/88 | 38/47 | 78/106 |
| CNN confidence, training cutoff | 74/88 | 31/47 | 55/106 |
| CNN confidence, 50/h review | 33/88 | 1/47 | 6/106 |
| CNN confidence, pooled >90% | 84/88 | 40/47 | 77/106 |
| Metadata ranker, training cutoff | 72/88 | 21/47 | 63/106 |
| Metadata ranker, 50/h review | 29/88 | 3/47 | 22/106 |
| Metadata ranker, pooled >90% | 83/88 | 29/47 | 79/106 |

## Generator score distributions

Each matched candidate comes from the one-to-one temporal match within its own proposal pool. Columns list P10, median, P90 and P99 for each distribution. Training proposals are in-sample to the base CNN. The difference in distributions is part of the calibration problem.

| Fold | Role | Matched scores | Unmatched scores |
|---|---|---:|---:|
| 1 | held | 0.106, 0.291, 0.477, 0.593 | 0.079, 0.101, 0.182, 0.363 |
| 1 | train | 0.180, 0.430, 0.844, 0.950 | 0.079, 0.099, 0.176, 0.338 |
| 2 | held | 0.097, 0.260, 0.508, 0.719 | 0.079, 0.102, 0.197, 0.423 |
| 2 | train | 0.163, 0.430, 0.835, 0.964 | 0.079, 0.102, 0.202, 0.446 |
| 3 | held | 0.113, 0.263, 0.481, 0.818 | 0.079, 0.101, 0.190, 0.385 |
| 3 | train | 0.158, 0.423, 0.848, 0.962 | 0.079, 0.101, 0.187, 0.378 |
| 4 | held | 0.092, 0.207, 0.422, 0.749 | 0.078, 0.099, 0.176, 0.349 |
| 4 | train | 0.144, 0.404, 0.860, 0.964 | 0.078, 0.098, 0.173, 0.328 |

## Acoustic reranker ROC and FROC

![Acoustic reranker candidate ROC and event FROC on held April dates](figures/acoustic_roc.png)

The candidate ROC uses all 949,673 archived proposals from the four held April date folds at the CNN floor of 0.075. One-to-one temporal matching at IoU 0.30 assigns a fixed candidate label before the score sweep. The event FROC rematches at each threshold and uses all 834 chirps, 240 trills, and 123.32 analyzed hours, including recordings without target annotations. The markers show the ten-reviews-per-hour inspection budget. Unmatched candidates are defined relative to Raven. [Curve counts and operating-point receipts](figures/roc_metrics.json)

## Evidence and Raven inspection

- [Audit counts by file and stratum](artifacts/audit.json).
- [Fold thresholds, metrics, provenance and complete ranking curves](artifacts/ranker_metrics.json).
- [Ranking plot](artifacts/ranking_curves.png). The crosses show training-calibrated points.
- [Raven selection tables for the April ranking experiment](artifacts/raven/).
- [Published CNN Raven tables across all three recording folders](artifacts/published_raven/).

Equal-budget and per-fold verification is in [the 1,228-review audit](artifacts/exact_review_budget.json).

The saved ranking metrics SHA-256 is `aa0249d34b6f0c5460d630973f6b6f69706ec6a3191d42eaedf487aa51839f04`.
