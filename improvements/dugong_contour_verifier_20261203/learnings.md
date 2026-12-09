# Dugong contour-verifier findings

## 2026-12-03

- Historical acoustic scores maximize pooled F2 at 373 chirps and 119 trills
  in 2,571 reviews (0.3582). At the F1 cut, 1,430 reviews match 276 chirps and
  91 trills. The higher F2 count costs 1,141 additional reviews, so the two
  thresholds serve different review loads.
- Adding the band constraint reduces the historical 0.075 reduced-pool chirp
  ceiling from 772 to 763. At 0.05 the same joint ceiling reaches 796 chirps
  and 235 trills. The broader pool contains 2,364,995 proposals, about 2.5
  times the 0.075 pool. [Archived baseline](BASELINE.md).
- On the same archived ranker weights, opening the admission floor from 0.075
  to 0.05 changed retrospective F2 from 0.3582 to 0.3519. The strict
  recall-first profile gained three trills and incurred 22,530 additional
  unmatched alerts. The larger proposal ceiling alone did not improve the
  archived ranker's event trade-off. [Paired replay](BASELINE.md#paired-acoustic-replay-at-005-and-0075).
- The real pilot's 633/634 call centers differ by about 3.05 ms and have
  separate bands near 7.0 and 11.3 kHz. Both crops retain their own band and
  agree across both tested chunk grids. Temporal matching alone can miss
  this coordinate error class.
- Pool event counts after matching within recordings. Concatenating
  recording-relative times creates collisions across files. The regression
  test places a prediction at the same time offset as a target in another
  recording and requires zero matches.

- On the matched April splits, a verifier selected by calibration F2 improved
  held F2 from 0.2389 to 0.3729. The mined recipe alone achieved 0.3607 with
  196 additional matches and 88 fewer unmatched selections. The gain was
  strongest for chirps. At a 10/h review budget the calibration-selected
  verifier matched 285 calls versus 240 with its matched acoustic comparator.
  The older neighbor score reached 345 on a different generator and training
  scheme. [April held results](APRIL_RESULTS.md).
- At 0.075 the new joint proposal ceiling reaches 757 chirps and 223 trills.
  Lowering the floor can recover 44 chirps and seven trills at this stage.
  Most joint misses at the fixed F2 cut occur after admission. A held-label
  retrospective threshold at both recalls above 90% still yields 234,423
  unmatched selections. [April loss ledger](APRIL_RESULTS.md#localization-stage-losses-and-sensitivity).

## 2026-12-04

- In the new matched-split trial, lowering admission to 0.05 raised the joint
  proposal ceiling by 44 chirps and seven trills. Event-only and trace
  verifiers fitted at that floor achieved lower held F2 than their respective
  0.075 fits. The acoustic comparator improved from 0.2389 to 0.2528. The
  effect of admitting weak proposals depended on the scorer.
- Recall-first cuts became feasible on all four calibration rotations at
  0.05. Transferred to the held recordings, the selected cuts matched
  739/834 chirps and 218/240 trills and produced 474,346 unmatched
  selections. Recovering more candidates before verification did not solve
  the high-recall ranking bottleneck. [Lower-floor results](LOWER_FLOOR_RESULTS.md).

## 2026-12-09

- The split-eligible review overlay improved subtype predictions on three
  of six owner-corrected chirps at the F2 cut, with six timing matches in
  each fit. It lowered the calibration-selected pipeline's held F2 from
  0.3729 to 0.3363 and yielded fewer matches at 2 and 10 reviews per hour.
  At 50 reviews per hour it gained 24 matches. Track subtype repair and
  low-budget event ranking separately. The overlay mixes geometry and
  label corrections, and five of the six adjudicated calls share a clip.
  [Paired April review results](REVIEW_COMPARISON_20261209.md).
