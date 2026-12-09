# Corrected Raven review comparison

The corrected-review fit reduced held April F2 from **0.3729 to 0.3363**
at the calibration-selected F2 cuts. It matched 11 additional Raven calls
and produced 1,049 additional unmatched selections. At 2 and 10 reviews
per hour it matched 18 and 17 fewer calls, respectively. At 50 reviews per
hour it matched 24 more. The 0.075 mined-trace scanner remains the
preferred frozen research scanner.

## Held comparison at floor 0.075

Both runs used the same proposal pools and 150 held recordings (123.31889
hours) across eight April dates. All fits excluded their held and
calibration groups, including the acquisition ancestry of review marks.
The corrected overlay provided 37 fit-eligible marks across groups,
including six owner-confirmed corrections from trill to chirp. The review
run combined added geometric supervision and label correction, so the
aggregate differences cannot isolate either contribution.
The official comparison uses the original 834 chirps and 240 trills.
Chirp and trill columns count time-matched reference calls of each type.
Precision is relative to the reference, whose coverage can be incomplete.
[Annotation decisions and overlay](REVIEW_RAVEN_20261209.md).

| Profile | Fit | Raven rows | Chirps | Trills | Matched | Unmatched | Missed | Precision | F1 | F2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F2 cut | Box-only | 3,936 | 474 | 140 | 614 | 3,322 | 460 | 15.60% | 0.2451 | 0.3729 |
| F2 cut | Reviewed | 4,996 | 486 | 139 | 625 | 4,371 | 449 | 12.51% | 0.2059 | 0.3363 |
| F1 cut | Box-only | 2,324 | 361 | 103 | 464 | 1,860 | 610 | 19.97% | 0.2731 | 0.3505 |
| F1 cut | Reviewed | 2,685 | 355 | 112 | 467 | 2,218 | 607 | 17.39% | 0.2485 | 0.3345 |
| 2 reviews/h | Box-only | 247 | 59 | 17 | 76 | 171 | 998 | 30.77% | 0.1151 | 0.0836 |
| 2 reviews/h | Reviewed | 247 | 32 | 26 | 58 | 189 | 1,016 | 23.48% | 0.0878 | 0.0638 |
| 10 reviews/h | Box-only | 1,233 | 217 | 68 | 285 | 948 | 789 | 23.11% | 0.2471 | 0.2577 |
| 10 reviews/h | Reviewed | 1,233 | 191 | 77 | 268 | 965 | 806 | 21.74% | 0.2323 | 0.2424 |
| 50 reviews/h | Box-only | 6,166 | 524 | 153 | 677 | 5,489 | 397 | 10.98% | 0.1870 | 0.3236 |
| 50 reviews/h | Reviewed | 6,166 | 546 | 155 | 701 | 5,465 | 373 | 11.37% | 0.1936 | 0.3350 |

The F2 and F1 cuts come from each rotation's disjoint calibration group.
The fixed budgets rank the same total number of held candidates across
recordings for each fit. The table uses one-to-one temporal IoU ≥0.30.
At IoU ≥0.50, matches went from 546 to 553 at the F2 cut, from 392 to
396 at the F1 cut, and from 58 to 26, 233 to 202, and 609 to 631 at the
three review budgets. The fixed F2 unmatched burden rose from 26.94 to
35.44 per hour. Neither fit's calibration-selected pipeline supplied a
recall-first cut in all four rotations.

The scoring choices changed on group C (mined trace to event) and D
(trace to mined trace). A and B retained trace and mined trace respectively.
With scoring method fixed, the event arm improved while both trace arms
regressed. The generator-only scores reproduced exactly.

| Scoring method | Box-only matched / unmatched | Reviewed matched / unmatched | Box-only F2 | Reviewed F2 |
|---|---:|---:|---:|---:|
| CNN generator | 349 / 11,327 | 349 / 11,327 | 0.1093 | 0.1093 |
| Acoustic | 369 / 3,058 | 357 / 2,644 | 0.2389 | 0.2446 |
| Event | 573 / 4,366 | 608 / 4,202 | 0.3102 | 0.3338 |
| Trace | 596 / 4,194 | 576 / 4,824 | 0.3280 | 0.2970 |
| Mined trace | 565 / 2,970 | 627 / 4,502 | 0.3607 | 0.3326 |

## Paired dates at the F2 cut

Deltas are reviewed minus box-only. F2 improved on four of the eight
dates. April 13 contributed 642 of the pooled 1,049 additional unmatched
selections.

| April date | Box-only matched / unmatched | Reviewed matched / unmatched | Δ matched | Δ unmatched | Δ F2 |
|---|---:|---:|---:|---:|---:|
| 08 | 1 / 59 | 1 / 108 | 0 | +49 | −0.0339 |
| 09 | 12 / 114 | 17 / 224 | +5 | +110 | +0.0167 |
| 10 | 29 / 153 | 34 / 201 | +5 | +48 | +0.0148 |
| 11 | 227 / 555 | 198 / 470 | −29 | −85 | −0.0404 |
| 12 | 37 / 1,002 | 38 / 960 | +1 | −42 | +0.0095 |
| 13 | 121 / 565 | 118 / 1,207 | −3 | +642 | −0.1472 |
| 14 | 67 / 578 | 91 / 825 | +24 | +247 | +0.0307 |
| 15 | 120 / 296 | 128 / 376 | +8 | +80 | −0.0046 |

## Six owner-corrected chirps

The table records the predicted subtype of the detection matched by time.
Each timing hit also had a match under the separate time-and-band audit
(temporal IoU ≥0.30 and band IoU ≥0.10). These calls retain their original
coordinates. The owner-confirmed chirp type applies to this case audit.

| Clip and selection | Box-only F2 | Reviewed F2 | Box-only 10/h | Reviewed 10/h |
|---|---|---|---|---|
| I036 / 40 | Trill | Chirp | Miss | Miss |
| I036 / 41 | Trill | Trill | Trill | Trill |
| I036 / 42 | Trill | Trill | Trill | Trill |
| I036 / 43 | Trill | Chirp | Trill | Chirp |
| I036 / 44 | Trill | Chirp | Trill | Chirp |
| I051 / 68 | Trill | Trill | Miss | Miss |

Timing hits and correct chirp subtypes out of six were **6 and 0 → 6 and 3**
at the F2 cut and **4 and 0 → 4 and 2** at 10 reviews/h. At the F1 cut,
they were 4 and 0 → 6 and 2. At 2 reviews/h they were 1 and 0 → 0 and 0.
At 50 reviews/h they were 6 and 0 → 6 and 3. Five of the six calls come
from the same reviewed clip, which limits what this audit says about
broader subtype accuracy.

## Raven and scanner receipts

The held verification reconstructed cuts and budgets from the saved
proposal and score files and reproduced exact counts at both IoUs for
all ten arms, including the group-B ablations. For the selected pipelines,
the two replays checked 150 per-recording Raven tables per profile in
each fit (1,500 tables total). The checker matched exported candidate IDs
to the saved selection masks, verified each table's SHA-256 and recounted
the exact Raven rows above. The corrected fit finished from recording
checkpoints after two CUDA-interrupted attempts.
[Original held receipt](primary_held_verification.json) ·
[Corrected held receipt](review_held_verification_20261209.json) ·
[Detailed comparison and matched candidate IDs](artifacts/evaluation/raven-20261209-corrected/floor-0.075/paired_comparison.json) ·
[Box-only F2 Raven tables](artifacts/evaluation/box-only/floor-0.075/calibration_selected/f2/raven/) ·
[Reviewed F2 Raven tables](artifacts/evaluation/raven-20261209-corrected/floor-0.075/calibration_selected/f2/raven/).

Both scanner manifests matched their recorded SHA-256 values. Each
manifest's source files, generator, model manifest, selected verifier
weights and calibration receipt also matched. Both scanners loaded on CPU.

| Research scanner | Frozen method | Manifest SHA-256 |
|---|---|---|
| [Primary 0.075](FROZEN_APRIL.json) | Mined trace | `a349d619969dbca0a2577190540d046e2bba3964ce001d49bd91684bc4a52237` |
| [Lower floor 0.05](FROZEN_LOWER_FLOOR.json) | Event | `ae022dbe586d914430b9cb9124b63b9a6ebfbaad7c1ac659df5f203b326e9acd` |

The review trial used `--no-freeze`. The Julia gate still requires
both recalls above 90% and precision above 80% at one frozen operating
point on independently annotated continuous audio. This April clip
review leaves independent confirmation pending. A separate April
ablation could measure the effect of label corrections alone at the
same review budget. Fresh continuous annotation would then test
whether the chosen scanner transfers.
[Box-only event PR, FROC and candidate ROC](artifacts/evaluation/box-only/floor-0.075/calibration_selected/f2/metrics_curves.png) ·
[Reviewed event PR, FROC and candidate ROC](artifacts/evaluation/raven-20261209-corrected/floor-0.075/calibration_selected/f2/metrics_curves.png).
