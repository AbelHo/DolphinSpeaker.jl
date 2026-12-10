# DRASDIC held April qualification

The frozen DRASDIC configuration matched **19 of 1,074 Raven calls** in 1,233 reviews. On the same 150 recording entries and 123.31889 hours, the archived extent control matched 330 calls and the prior research geometry ranker matched 384. At its calibration-selected F2 cut, DRASDIC matched 90 calls with 4,503 Raven-unmatched alerts. It did not qualify for deployment. The fixed local feedback episode is a separate test.

## Split and operating points

Four date rotations used five chirp and five trill prompts drawn from fitting recordings, with a separate two-date calibration group and two held dates. The held scan independently scored all 150 entries at both 16 kHz ordinary speed and half speed. Both clocks invert exactly to source samples. Rotation A selected ordinary speed with a sigmoid cut of 0.15. B, C, and D selected half speed with cuts of 0.35, 0.30, and 0.30. These cuts were frozen before the held scan. The original-clock Raven reference has 834 chirps and 240 trills. Both controls were replayed with their original scores, folds, and tie ordering on the same exposure. [Protocol](PROTOCOL.md) · [Calibration verification](CALIBRATION_VERIFICATION.json)

| Configuration at its fixed F2 cut | Alerts | Chirps / trills matched at IoU .30 | Precision .30 | Unmatched/h .30 | F2 .30 | Chirps / trills matched at IoU .50 | F2 .50 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DRASDIC, speed selected on calibration | 4,593 | 26 / 64 | 1.96% | 36.52 | .0506 | 20 / 49 | .0388 |
| DRASDIC, ordinary speed only | 2,857 | 23 / 53 | 2.66% | 22.55 | .0531 | 18 / 39 | .0398 |
| DRASDIC, half speed only | 4,854 | 35 / 66 | 2.08% | 38.54 | .0552 | 29 / 52 | .0443 |
| Archived extent | 3,301 | 473 / 140 | 18.57% | 21.80 | .4034 | 424 / 119 | .3574 |
| Prior research geometry ranker | 2,284 | 361 / 143 | 22.07% | 14.43 | .3830 | 322 / 120 | .3359 |

At IoU .30, the selected DRASDIC configuration recovered 3.1% of chirps and 26.7% of trills by time. Requiring the corresponding prompt stream in the one-to-one match lowered those recalls to 2.4% and 25.4%. For matched events, median absolute onset and offset errors were 46.3 and 42.5 ms. The selected run matched one of 106 faint calls, four of 47 high-band calls, 21 of 88 isolated calls, and none of the 16 calls at or below 60 ms. Every annotated call was longer than one frame at its evaluated speed.

## Matched review burden

Each method filled every review budget. Cells give matched Raven events at temporal IoU .30 / .50.

| Configuration | 2/h · 247 reviews | 10/h · 1,233 reviews | 50/h · 6,166 reviews |
| --- | ---: | ---: | ---: |
| DRASDIC, speed selected on calibration | 9 / 4 | 19 / 10 | 46 / 29 |
| DRASDIC, ordinary speed only | 11 / 4 | 29 / 13 | 56 / 29 |
| DRASDIC, half speed only | 10 / 4 | 21 / 10 | 50 / 29 |
| Archived extent | 83 / 64 | 330 / 268 | 702 / 629 |
| Prior research geometry ranker | 107 / 83 | 384 / 335 | 664 / 590 |

At 10 reviews/h and IoU .30, the selected DRASDIC run matched six chirps and 13 trills, for 1.54% precision and 9.84 unmatched alerts/h. Archived extent reached 26.76% and 7.32 unmatched/h. Prior research geometry reached 31.14% and 6.88 unmatched/h. DRASDIC gained three target IDs and lost 314 relative to archived extent. All 19 DRASDIC hits were also present in the prior geometry shortlist, which found 365 additional targets. The selected DRASDIC shortlist matched zero faint, high-band, or ≤60 ms targets.

| Date in April | Chirps / trills in reference | DRASDIC F2 matches | DRASDIC F2 unmatched | Extent F2 matches | DRASDIC 10/h matches | Research geometry 10/h matches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0 / 1 | 1 | 177 | 1 | 0 | 1 |
| 9 | 30 / 48 | 5 | 100 | 11 | 2 | 8 |
| 10 | 35 / 27 | 11 | 193 | 30 | 0 | 25 |
| 11 | 326 / 59 | 13 | 202 | 227 | 4 | 136 |
| 12 | 0 / 46 | 21 | 2,860 | 37 | 5 | 35 |
| 13 | 157 / 15 | 21 | 352 | 120 | 6 | 94 |
| 14 | 119 / 26 | 7 | 100 | 67 | 1 | 24 |
| 15 | 167 / 18 | 11 | 519 | 120 | 1 | 61 |

## Where the losses occur

- **Calibration and ranking.** In rotations A and D, no calibration-grid cut met archived extent recall for both types. No rotation attained over 90% for each type. On the held dates, no retrospective common-cut grid point met the archived extent F2 counts for both types or exceeded 90% recall for both. The best held chirp count anywhere on that grid was 385 at IoU .30 and 265 at .50, below extent’s 473 and 424. These are bounds for the evaluated grid and decoder.
- **Boundary choice and score separation.** The selected speed's union of 25 decoded cuts admits 588 chirps and 219 trills at IoU .30 under oracle assignment, or 393 and 183 at .50. Keeping one extent per peak reduces the .30 oracle total from 807 to 570. Cross-stream suppression reduces it by one more target to 569. The final 1,514,865-candidate pool yielded only 19 matches in its top 1,233. The losses therefore include both interval selection and poor score ordering. Even the full cut union falls short of the >90% per-type gate on chirps.
- **Duration and duplicate controls.** Removing the duration heuristics at the frozen cut left .30 matches at 90 and increased unmatched alerts from 4,503 to 11,269. The original 0.50 cutoff with corrected edge handling emitted 591 alerts with 42 matches and 7.11% precision. Cross-stream suppression removed three alerts at the selected F2 cut. April 12 accounted for 2,860 of the 4,503 unmatched alerts at that cut. The audio sources of those unmatched alerts remain unverified.

The held scan took 19,473 seconds for 300 recording-speed passes. The readback verified checksums, role lineage, original-sample coverage and all 900 exported waveform tables at both IoUs. Waveform selections carry times and prompt streams, with no predicted frequency limits. The reference is the archived April annotation, and its unmatched counts do not establish the true false-alarm rate. No independent confirmation result is available. [Held score receipt](HELD_VERIFICATION.json) · [Waveform readback receipt](HELD_EVENT_VERIFICATION.json) · [Compact metrics](held_metrics.json) · [Full local result](artifacts/APRIL_RESULTS.json) · [Raven waveform tables](artifacts/raven/selected/)
