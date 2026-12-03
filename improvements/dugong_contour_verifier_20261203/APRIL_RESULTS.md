# April contour verifier results

## Primary comparison at admission floor 0.075

Using full recordings and cutoffs fixed on separate calibration dates, the
calibration-selected verifier increased held April event F2 from **0.2389**
for the split-matched acoustic ranker to **0.3729**. It matched 245 additional
annotated calls and produced 264 additional unmatched selections. The
single-recipe mined verifier also improved F2 to **0.3607**, with 196 more
matches and 88 fewer unmatched selections than the acoustic ranker.

Each rotation used its two fitting groups for both model stages, a different
group for calibration and a fourth group for evaluation. The selected arm was
the regular trace verifier in rotations A and D and the mined trace verifier
in B and C. The comparison covers 150 recordings and 123.31889 hours across
eight held dates. The zero-frame FLAC contributes no exposure. All arms used
the same 839,159 admitted boxes in the primary comparison. The official event
matcher uses one-to-one temporal IoU ≥0.30 and the Raven subtype.

| Frozen F2 profile | Chirps / 834 | Trills / 240 | TP | Unmatched | FN | Precision | F2 | Unmatched/h |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CNN confidence | 242 | 107 | 349 | 11,327 | 725 | 2.99% | 0.1093 | 91.85 |
| Metadata | 147 | 69 | 216 | 12,908 | 858 | 1.65% | 0.0620 | 104.67 |
| Acoustic | 237 | 132 | 369 | 3,058 | 705 | 10.77% | 0.2389 | 24.80 |
| Two-view event only | 436 | 137 | 573 | 4,366 | 501 | 11.60% | 0.3102 | 35.40 |
| Two-view with weak trace | 452 | 144 | 596 | 4,194 | 478 | 12.44% | 0.3280 | 34.01 |
| Weak trace with one mining round | 438 | 127 | 565 | 2,970 | 509 | 15.98% | 0.3607 | 24.08 |
| Calibration-selected | **474** | **140** | **614** | **3,322** | **460** | **15.60%** | **0.3729** | **26.94** |

At the frozen F1 cuts, the selected verifier matched 361 chirps and 103
trills across 2,324 selections, with 19.97% precision. The matched acoustic
ranker recovered 115 and 95 across 1,018 selections, with 20.63% precision.
The full pooled recall-first profile was unavailable because two calibration
groups could not exceed 90% recall for both types at this admission floor.
The original simultaneous >90% each type and >80% precision gate failed on April.

At a common hindsight cut using all held labels, the selected scores can
reach 751 chirps and 217 trills with 234,423 unmatched selections (0.411%
precision). At its comparable hindsight cut, the matched acoustic ranker
reached 751 chirps and 225 trills with 456,616 unmatched selections (0.213%).
These pooled cuts measure headroom. The fixed-cutoff comparison above
measures what transferred from calibration to held recordings.

## Equal review budgets

| Held scorer | 247 reviews at 2/h | 1,233 reviews at 10/h | 6,166 reviews at 50/h |
|---|---:|---:|---:|
| CNN confidence | 17 | 71 | 265 |
| Metadata | 3 | 29 | 188 |
| Acoustic | 73 | 240 | 466 |
| Two-view event only | 69 | 241 | 515 |
| Two-view with weak trace | 45 | 200 | 572 |
| Weak trace with one mining round | 74 | 280 | 646 |
| Calibration-selected | **76** | **285** | **677** |

The calibration-selected scores gained 3, 45 and 211 matches over the
split-matched acoustic ranker at these three loads. The archived acoustic
and neighbor scores matched 330 and 345 calls at the 1,233-review load using
their earlier generators and larger training partitions. This experiment
establishes an improvement on the matched new splits. The historical scores
use different proposal and fitting conditions.
[Historical equal-pool results](../dugong_chirp_trill_20261201/precision_followup/CONTEXT_RESULTS.md)

## Localization, stage losses and sensitivity

The calibration-selected F2 profile matched 37 of 106 faint, 49 of 88
isolated, and 14 of 47 high-band events. The acoustic comparator matched
15, 45, and 4. Increasing temporal IoU to 0.50 leaves 546 matches, 3,390
unmatched selections, and 528 missed targets for the selected verifier.
At IoU 0.30 its median absolute start and end errors are 21.68 and
20.90 ms. The predicted band contains the annotated midpoint for 552 of
614 matches. Its subtype estimates agree for 449 of 474 matched chirps
and 123 of 140 matched trills. The within-file 37% time shift produces one
match at the same 3,936 selections.

The .05 raw peaks cover 816 chirps and 233 trills by time alone. Suppression
leaves 815 and 232. At admission .075, there are 780 chirps and 227 trills in the
timing ceiling, and 757 chirps and 223 trills in the jointly matched
time-and-band ceiling at band IoU ≥0.10. The joint ledger attributes 44 chirps
and seven trills to admission and two chirps and one trill to suppression.
After admission, the cut or competition accounts for 290 chirps and 84
trills. This ledger uses joint rematching. Its counts differ from the
official timing-only headline. [Per-target ledger](artifacts/evaluation/box-only/floor-0.075/stage_audit.json)

Of 3,322 unmatched detections under the selected F2 profile, 791 came from
82.49 hours of recordings without marked targets. The acoustic comparator
had 1,802 unmatched selections in those files. On the 40.83 hours with
marked targets, the selected verifier had 2,531 unmatched selections,
compared with 1,256 for the acoustic comparator. April 12 was the only
date with lower F2. Across the eight date blocks the paired F2 change
ranged from −0.0393 to +0.3169. These results measure agreement with the
available annotations.

On the B evaluation dates, the primary trace seed achieved F2 0.1980,
the fixed second seed 0.2554, and the synthetic-contour variant 0.2591.
The event-only verifier scored 0.1886 with tabular inputs and 0.1967
without them. These results show sensitivity to training on one pair of
held dates. The secondary variants followed their prespecified role in
recipe selection. On 96 fitting-side mixtures, mining increased the
median call-plus-confuser score from 0.1205 to 0.9995 and the noise-only
median from 0.0033 to 0.1863. Clean-call medians remained above 0.999.
That control measures the training intervention on its fitting examples.

## Scanner and evidence

![April held event PR, FROC and candidate ROC for the calibration-selected verifier](artifacts/evaluation/box-only/floor-0.075/calibration_selected/f2/metrics_curves.png)

A full, independent invocation of the Python scanner on the held 3,000 s
pilot file exactly reproduced all raw peaks, suppressed boxes, 5,117
admitted boxes, verifier scores and estimated types in the batch archive.
Raven readback reproduced 185 matches, 276 unmatched selections and 136
missed targets. The standalone CPU fixture also exercised duplicate
basenames in different input directories, the zero-frame FLAC and header-only
Raven files. [Held scanner receipt](artifacts/scanner_qa/held-pilot/scanner_held_parity.json)

- [Exact cuts, per-date results and archival comparison fields](artifacts/evaluation/box-only/floor-0.075/summary.json)
- [Independent held-count verification](artifacts/verified_floor_0.075_held.json)
- [Candidate ROC, event PR and FROC for the selected verifier](artifacts/evaluation/box-only/floor-0.075/calibration_selected/f2/metrics_curves.png)
- [Candidate ROC, event PR and FROC for the mined verifier](artifacts/evaluation/box-only/floor-0.075/trace_mined/f2/metrics_curves.png)
- [Candidate ROC, event PR and FROC for the acoustic comparator](artifacts/evaluation/box-only/floor-0.075/acoustic/f2/metrics_curves.png)
- [All arms' curves and Raven selections](artifacts/evaluation/box-only/floor-0.075/)

The blind April packet is available for owner review. The runs above use box
supervision and label-free weak trace targets. Human contour coverage and
frequency error remain unmeasured. Fresh confirmation requires continuous
annotations from separate dates. The historical June benchmark remains
separate from this experiment. [Blind review protocol](REVIEW.md)

## Final 0.075 research scanner

The packaged model is `trace_mined`. Its recipe was selected on the
A+D fit's calibration group C. The exact new pair was then fitted on A+C+D
and calibrated on the full 40 hours of B. The fixed F2 profile uses
`0.9921841025352478`. On its calibration dates it matched 75 of 149 chirps and
32 of 74 trills, with 915 unmatched selections and F2 0.2795. The F1 profile
uses `0.9976769089698792` and matched 46 chirps and 26 trills with 494 unmatched
selections. Both functions use the same weights.

The final recall-first profile is infeasible at 0.075. At the calibration
proposal ceiling, the strongest joint coverage by type was 136 chirps and
65 trills. The trills reach 87.84% against the strict >90% requirement.

A standalone scan using the committed manifest reproduced all 4,471
admitted proposals and exact scores on the complete 3,000-second
`20260414_030000.flac` calibration file. Raven readback reproduced 80 matches,
186 unmatched selections and 57 missed annotations.

- [Frozen scanner manifest](FROZEN_APRIL.json)
- [Exact freeze and repeated count verification](artifacts/verified_floor_0.075.json)
- [Final-pair scanner verification](artifacts/scanner_qa/final-calibration/scanner_final_parity.json)
- [Scanner commands and weight locations](REPRODUCE.md#scan-new-recordings)

## Prespecified lower-floor trial

The 0.05 trial broadened the joint proposal ceiling by 51 targets. Using
separately fitted and calibrated verifiers, its selected held F2 was
0.2771 versus 0.3729 at 0.075. The 0.05 recall-first cuts reached 88.61%
chirp recall and 90.83% trill recall with 0.201% precision on held
recordings. The recommended human-review build remains the frozen 0.075
mined-trace scanner. [Lower-floor comparison and exact research freeze](LOWER_FLOOR_RESULTS.md)
