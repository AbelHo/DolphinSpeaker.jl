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
