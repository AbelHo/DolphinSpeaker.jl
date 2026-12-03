# April independent-neighbor score test

The fixed [protocol](CONTEXT_PROTOCOL.md) was committed before the comparison. The three acoustic-score rows use the same held proposals. The released mined CNN reference uses its separate archived pool. Every result covers 123.31889 hours and is scored at temporal IoU 0.30 against Raven's annotations.

## Interpretation

Real context added 8, 15 and 3 matches at the same 2, 10 and 50 reviews/h budgets. The shifted control lost 21, 22 and 18 matches at those budgets. The 10/h result rose from 330 to 345 matches (26.76% to 27.98%), while isolated matches fell from 26 to 19 and high-band matches fell from four to two. A box can keep its own score and still move down the ranked list when other boxes receive boosts.

At the retrospective both-recalls-above-90% point, real context recovered 751 chirps and 223 trills with 245,062 unmatched detections. That is 23.6% fewer unmatched detections than the unchanged acoustic point, which retained 751 chirps and 226 trills. The shifted control increased the unmatched count to 371,636. Compared with the released mined CNN at the same 751 chirps and 223 trills, the contextual score removed 68,739 unmatched detections. Precision remained 0.396% at this retrospective cutoff.

The comparison supports independent same-band context as a secondary ranking feature on these dates. It provides a smaller gain than the local acoustic features at realistic review budgets, and can deprioritize rare or isolated targets. A single circular shift checks whether displaced context gives the same gain. It leaves the acoustic sources of the unmatched detections unresolved.

For the next test, reserve a fixed fraction of a 10 or 50 reviews/h budget for unchanged acoustic scores and use contextual scores for the remaining slots. Prespecify the allocation and evaluate this one comparison on independently reviewed continuous audio with sufficient isolated and high-band targets. Review the two score lists' disagreements to distinguish unannotated calls and repeated acoustic confusers.

## Contextual reranker ROC and FROC

![Contextual reranker candidate ROC and event FROC on held April dates](figures/contextual_roc.png)

The ROC uses the same 949,673 held April candidates and fixed one-to-one Raven matches as the acoustic reranker. The FROC recomputes event matches for each cutoff at temporal IoU 0.30 and shows the full-duration burden for chirp and trill recall. The markers identify the ten-reviews-per-hour inspection budget. The diagnosis is retrospective and all scores came from the saved April experiment. [Curve counts and operating-point receipts](figures/roc_metrics.json)

## Measurements

| Method | Review budget or recall condition | Score cut | Review/h | Chirps | Trills | TP | Unmatched | Unmatched/h | Precision | Isolated | Faint | High band |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Acoustic score | ≤2/h | 0.9320843971 | 1.99 | 96/834 | 26/240 | 122 | 124 | 1.01 | 49.593% | 9/88 | 2/106 | 1/47 |
| Acoustic + neighboring events | ≤2/h | 0.9753740211 | 1.99 | 108/834 | 22/240 | 130 | 116 | 0.94 | 52.846% | 5/88 | 3/106 | 1/47 |
| Acoustic + shifted context | ≤2/h | 0.9441008806 | 1.99 | 75/834 | 26/240 | 101 | 145 | 1.18 | 41.057% | 9/88 | 2/106 | 1/47 |
| Released mined CNN, separate pool | ≤2/h | 0.7057850361 | 1.91 | 10/834 | 27/240 | 37 | 198 | 1.61 | 15.745% | 9/88 | 4/106 | 0/47 |
| Acoustic score | ≤10/h | 0.8106984977 | 10.00 | 252/834 | 78/240 | 330 | 903 | 7.32 | 26.764% | 26/88 | 11/106 | 4/47 |
| Acoustic + neighboring events | ≤10/h | 0.9097535847 | 10.00 | 267/834 | 78/240 | 345 | 888 | 7.20 | 27.981% | 19/88 | 8/106 | 2/47 |
| Acoustic + shifted context | ≤10/h | 0.8416435749 | 10.00 | 236/834 | 72/240 | 308 | 925 | 7.50 | 24.980% | 25/88 | 10/106 | 3/47 |
| Released mined CNN, separate pool | ≤10/h | 0.5467381477 | 9.58 | 82/834 | 70/240 | 152 | 1,030 | 8.35 | 12.860% | 29/88 | 7/106 | 2/47 |
| Acoustic score | ≤50/h | 0.4031370853 | 49.99 | 466/834 | 156/240 | 622 | 5,543 | 44.95 | 10.089% | 58/88 | 35/106 | 12/47 |
| Acoustic + neighboring events | ≤50/h | 0.5617252032 | 49.99 | 472/834 | 153/240 | 625 | 5,540 | 44.92 | 10.138% | 52/88 | 36/106 | 9/47 |
| Acoustic + shifted context | ≤50/h | 0.4619251869 | 49.99 | 451/834 | 153/240 | 604 | 5,561 | 45.09 | 9.797% | 55/88 | 34/106 | 11/47 |
| Released mined CNN, separate pool | ≤50/h | 0.3923367858 | 46.37 | 330/834 | 116/240 | 446 | 5,272 | 42.75 | 7.800% | 52/88 | 21/106 | 10/47 |
| Acoustic score | Pooled both >90% | 0.004933201337 | 2610.14 | 751/834 | 226/240 | 977 | 320,902 | 2,602.21 | 0.304% | 84/88 | 78/106 | 38/47 |
| Acoustic + neighboring events | Pooled both >90% | 0.008661242227 | 1995.12 | 751/834 | 223/240 | 974 | 245,062 | 1,987.22 | 0.396% | 84/88 | 79/106 | 36/47 |
| Acoustic + shifted context | Pooled both >90% | 0.004933201337 | 3021.54 | 751/834 | 226/240 | 977 | 371,636 | 3,013.62 | 0.262% | 84/88 | 78/106 | 38/47 |
| Released mined CNN, separate pool | Pooled both >90% | 0.1066906005 | 2552.53 | 751/834 | 223/240 | 974 | 313,801 | 2,544.63 | 0.309% | 86/88 | 77/106 | 41/47 |

The pooled recall points use held labels to identify a threshold. The review cutoffs use score distributions and review counts. Isolated targets have no other annotated chirp/trill center in ±10 s. High-band targets have annotated midpoints of at least 8 kHz.

- [Full-precision scores and counts](artifacts/context/metrics.json).
- Evidence manifest SHA-256 `9747284c9e1a71fe7b27d583db163b27ba6bff13bb0a31fbc7e094764df05388`.
- [Raven inspection tables](artifacts/context/raven/).
