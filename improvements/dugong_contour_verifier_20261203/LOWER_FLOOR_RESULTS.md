# April lower-floor contour verifier results

The **0.075 mined-trace scanner is the preferred April research
profile**. The 0.05 trial admitted 2.62× as many held proposals and recovered
more targets before verification. At calibration-selected F2 cuts, it
matched 93 fewer targets and produced 1,262 more unmatched selections.
The lower floor made a strict recall-first cut feasible on each calibration
group. Transferred to the held recordings, those cuts missed the chirp
recall requirement and produced 474,346 unmatched selections.

## Design and fixed-cutoff results

Both trials used the same April inventory of 150 files and 123.31889 hours,
the same four held-date rotations, and the same permissive generator peaks
and suppression. Verifiers for the 0.05 trial were fitted and calibrated
separately at 0.05. The 0.05 lineup included the five common arms. The
0.075 calibration-selected recipe can also draw from the mined verifier.
The same-arm rows make the admission-floor comparison visible separately
from the recipe comparison.

| Score | 0.075 held F2 | 0.05 held F2 | 0.05 TP | 0.05 unmatched | 0.05 precision |
|---|---:|---:|---:|---:|---:|
| CNN confidence | 0.1093 | 0.1093 | 349 | 11,327 | 2.99% |
| Metadata | 0.0620 | 0.0746 | 211 | 9,641 | 2.14% |
| Acoustic | 0.2389 | 0.2528 | 389 | 3,009 | 11.45% |
| Two-view event only | 0.3102 | 0.2746 | 526 | 4,755 | 9.96% |
| Two-view with weak trace | 0.3280 | 0.2442 | 516 | 5,752 | 8.23% |
| Primary mined trace | 0.3607 | — | — | — | — |
| Calibration-selected | **0.3729** | **0.2771** | **521** | **4,584** | **10.21%** |

At the 0.05 F2 cuts the selected arm recovered 403/834 chirps and 118/240
trills, with 553 misses and 37.17 unmatched selections per hour. At the
separately calibrated F1 cuts it recovered 295/834 and 81/240 with 2,995
unmatched selections, 11.15% precision, and F1 0.1692. Rotation A and D
selected the weak-trace verifier. Rotations B and C selected the event-only
verifier.

| Held date | Selected F2 at 0.075 | Selected F2 at 0.05 | F2 change | Change in TP | Change in unmatched |
|---|---:|---:|---:|---:|---:|
| 8 Apr | 0.0781 | 0.0625 | −0.0156 | 0 | +16 |
| 9 Apr | 0.1370 | 0.1230 | −0.0140 | −3 | −69 |
| 10 Apr | 0.3372 | 0.2975 | −0.0397 | +2 | +89 |
| 11 Apr | 0.4888 | 0.4195 | −0.0693 | −44 | −97 |
| 12 Apr | 0.1513 | 0.1617 | +0.0105 | −1 | −109 |
| 13 Apr | 0.4403 | 0.1876 | −0.2527 | −15 | +1,466 |
| 14 Apr | 0.2735 | 0.1660 | −0.1075 | −33 | −168 |
| 15 Apr | 0.5190 | 0.4686 | −0.0504 | +1 | +134 |

## Review budgets and recall-first profiles

| Held score | 247 reviews at 2/h | 1,233 reviews at 10/h | 6,166 reviews at 50/h |
|---|---:|---:|---:|
| 0.075 acoustic comparator | 73 | 240 | 466 |
| 0.05 acoustic comparator | 76 | 228 | 458 |
| 0.075 calibration-selected | **76** | **285** | **677** |
| 0.05 calibration-selected | 50 | 162 | 471 |

| Calibration-selected profile and cutoff source | Chirps / 834 | Trills / 240 | TP | Unmatched | Precision |
|---|---:|---:|---:|---:|---:|
| 0.075 recall-first, calibration | Infeasible in A and C | — | — | — | — |
| 0.05 recall-first, calibration | 739 | 218 | 957 | 474,346 | 0.201% |
| 0.075 recall-first, hindsight | 751 | 217 | 968 | 234,423 | 0.411% |
| 0.05 recall-first, hindsight | 751 | 223 | 974 | 357,557 | 0.272% |

At fixed calibration cuts, 0.05 recall-first yielded 88.61% chirp recall,
90.83% trill recall and 3,846.50 unmatched selections per hour. The
hindsight rows pick a common cutoff using held labels. Their cost shows
how far the ranking remains from the joint >90% recall and >80% precision
gate even when those labels are available.

## Proposal and localization checks

| Admission floor | Admitted proposals | Timing ceiling, chirps / trills | Joint time-and-band ceiling, chirps / trills |
|---|---:|---:|---:|
| 0.075 | 839,159 | 780 / 227 | 757 / 223 |
| 0.05 | 2,201,620 | 815 / 232 | 801 / 230 |

The .05 admission recovered 35 chirps and five trills in the time-only ceiling,
and 44 chirps and seven trills after joint rematching at band IoU ≥0.10. At
the selected F2 cutoff the 0.05 joint ledger assigns 402 chirps and 115
trills to verifier threshold or competition. The lower-floor model matched
25/106 faint, 44/88 isolated and 11/47 high-band events at F2, compared with
37/106, 49/88 and 14/47 for the primary. At temporal IoU 0.50, the 0.05 arm
retained 434 matches with 4,671 unmatched and 640 misses. Its median
absolute start and end errors were 23.27 and 21.83 ms. The annotated band
midpoint fell inside 471/521 matched boxes. The classifier assigned the
Raven subtype correctly for 390/403 matched chirps and 102/118 matched
trills. The within-file 37% time shift yielded zero matches at the same
5,105 selections.

Files without marked targets accounted for 2,123 of the 0.05 F2 arm's
unmatched selections across 82.49 hours. The primary had 791 unmatched on
that exposure. Files with targets accounted for 2,461 and 2,531 unmatched,
respectively. These are annotation-relative counts.

## Exact research freeze and evidence

The lower-floor event-only scanner was selected using the A+D fit's
calibration on C, then fitted on A+C+D and calibrated on the full 40 hours
of B. It shares the final A+C+D generator with the 0.075 scanner.

| Profile | Fixed score cutoff | B chirps / 149 | B trills / 74 | Unmatched | Precision |
|---|---:|---:|---:|---:|---:|
| F2 | 0.999841570854187 | 53 | 31 | 856 | 8.94% |
| F1 | 0.9998840093612671 | 27 | 25 | 427 | 10.86% |
| Recall-first | 0.00628990214318037 | 142 | 67 | 120,342 | 0.173% |

The RTX 4090 run completed 348 full-recording scoring passes. Median
wall time for a 3,000-second recording was 33.44 s. The full lower-floor
experiment finished in about four hours. The recheck recounted all held
profiles at IoU 0.30 and 0.50, read the exported Raven selections and
verified the frozen model, source hashes and B calibration counts.

Three full-file scanner replays reproduced archived proposal rows, scores,
subtypes and Raven exports from the same authorities used by the batch
evaluator. The latest two also verified the exact selected candidate IDs
against the frozen cutoff.

| Replay | Proposals | TP | Unmatched | FN |
|---|---:|---:|---:|---:|
| Final event-only, B calibration, F2 | 10,833 | 57 | 225 | 80 |
| Final event-only, B calibration, recall-first | 10,833 | 135 | 5,188 | 2 |
| Rotation D held pilot, F2 | 14,166 | 150 | 274 | 171 |

![Lower-floor held event precision–recall, FROC and candidate ROC](artifacts/evaluation/box-only/floor-0.05/calibration_selected/f2/metrics_curves.png)

- [Frozen 0.05 scanner manifest](FROZEN_LOWER_FLOOR.json)
- [Exact held counts, frozen-pair verification and scanner replay receipts](lower_floor_verification.json)
- [Exact counts, cutoffs, per-day scores and subgroup results](artifacts/evaluation/box-only/floor-0.05/summary.json)
- [Per-target loss ledger](artifacts/evaluation/box-only/floor-0.05/stage_audit.json)
- [Event-only PR, FROC and candidate ROC](artifacts/evaluation/box-only/floor-0.05/event/f2/metrics_curves.png)
- [Primary 0.075 held-date results](APRIL_RESULTS.md)
- [Scanner invocation and weight locations](REPRODUCE.md#scan-new-recordings)

## Review and independent qualification

Owner review responses were unavailable at closeout. Both measured trials
used April Raven boxes and their declared weak trace supervision. A
review-supervised comparison and human-point frequency-error assessment
remain pending. Independently reviewed continuous recordings from fresh
dates were unavailable. Neither April trial met the simultaneous
qualification thresholds. Independent confirmation is pending and the
Julia backend promotion stays gated on a fresh fixed-cutoff pass above
90% recall for each subtype and 80% precision. The earlier June benchmark
was a separate archival experiment. Its manifest matched the published
SHA-256 during closeout.
