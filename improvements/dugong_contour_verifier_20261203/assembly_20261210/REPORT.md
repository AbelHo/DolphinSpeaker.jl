# April dugong event assembly

**Acoustic assembly improved review yield, with little effect on the
high-recall burden.** At exactly 1,233 reviews, supported extents raised
Raven matches from **285 to 330** (+15.8%) on box-only scores and from
**268 to 311** (+16.0%) on reviewed-fit scores. Representative selection
alone reached 320 and 297. The extent treatment recovered additional
trills on both fits. The best review gain falls below the proposed
20% advancement margin. At the retrospective >90% per-type recall
point, extent removed only 1,043 and 1,033 unmatched selections from
pools of 234,423 and 186,180 respectively. Neither fit met the stated
recall-and-precision gate.

## Comparison design

Both archived 0.075 fits retained their original verification scores,
estimated subtypes, proposal identities and per-rotation method choices.
Assembly used decoded waveform and proposal boxes. It received neither
Raven nor owner geometries. The comparison covers 150 April entries,
123.31889 h, and the original 834 chirp and 240 trill references.
The four variants are the unchanged baseline, greedy direct geometric
suppression, acoustic groups with only their top-ranked original box
exported, and those same groups with waveform-supported extents.
All four ranked the full admission pool before review selection and
used the same score and original tie order. Date groups for calibration
and held scoring follow the original fitting rotations. [Frozen protocol](PROTOCOL.md).

Geometry reproduced the baseline at every listed operating point and
is included as a direct overlap control. Its time IoU 0.50 and band IoU
0.35 requirements are close to the generator's upstream suppression
(time 0.50, band 0.30), which explains the lack of an additional effect.
The result does not compare against a more permissive geometry rule for
linking successive fragments. Representative versus extent isolates the
effect of changing boundaries while holding groups, ranks and review
slots fixed.

## Matched review budgets

Primary matching is one-to-one temporal IoU ≥0.30. Chirp/trill counts
use the reference subtype. Precision is relative to Raven coverage.
The last column gives matches under the stricter temporal IoU ≥0.50.

| Fit | Reviews/h | Slots | Method | Chirps / trills | Matches | Unmatched | Precision | Matches at 0.50 |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| Box-only | 2 | 247 | Baseline / geometry | 59 / 17 | 76 | 171 | 30.77% | 58 |
| Box-only | 2 | 247 | Representative | 62 / 18 | 80 | 167 | 32.39% | 62 |
| Box-only | 2 | 247 | Extent | 62 / 21 | 83 | 164 | 33.60% | 64 |
| Box-only | **10** | **1,233** | Baseline / geometry | 217 / 68 | 285 | 948 | 23.11% | 233 |
| Box-only | **10** | **1,233** | Representative | 243 / 77 | 320 | 913 | 25.95% | 258 |
| Box-only | **10** | **1,233** | Extent | 242 / 88 | **330** | 903 | **26.76%** | **268** |
| Box-only | 50 | 6,166 | Baseline / geometry | 524 / 153 | 677 | 5,489 | 10.98% | 609 |
| Box-only | 50 | 6,166 | Representative | 541 / 160 | 701 | 5,465 | 11.37% | 617 |
| Box-only | 50 | 6,166 | Extent | 541 / 161 | 702 | 5,464 | 11.39% | 629 |
| Reviewed | 2 | 247 | Baseline / geometry | 32 / 26 | 58 | 189 | 23.48% | 26 |
| Reviewed | 2 | 247 | Representative | 32 / 24 | 56 | 191 | 22.67% | 27 |
| Reviewed | 2 | 247 | Extent | 32 / 31 | 63 | 184 | 25.51% | 36 |
| Reviewed | **10** | **1,233** | Baseline / geometry | 191 / 77 | 268 | 965 | 21.74% | 202 |
| Reviewed | **10** | **1,233** | Representative | 221 / 76 | 297 | 936 | 24.09% | 226 |
| Reviewed | **10** | **1,233** | Extent | 220 / 91 | **311** | 922 | **25.22%** | **241** |
| Reviewed | 50 | 6,166 | Baseline / geometry | 546 / 155 | 701 | 5,465 | 11.37% | 631 |
| Reviewed | 50 | 6,166 | Representative | 565 / 156 | 721 | 5,445 | 11.69% | 642 |
| Reviewed | 50 | 6,166 | Extent | 565 / 161 | 726 | 5,440 | 11.77% | 658 |

Assembly backfilled 17, 189 and 766 box-only review slots and 17, 209
and 711 reviewed-fit slots at the three budgets. The baseline and
assembled lists had the same number of unique events. At 10/h the
box-only extent treatment gained 26 chirps and 20 trills and lost one
chirp. The reviewed-fit extent gained 30 chirps and 15 trills and lost
one of each. These counts track target identities rather than subtracting
aggregate hits. [Gained and lost Raven selection IDs at 10/h and both IoUs](target_changes_primary_10h.tsv) ·
[Complete paired identities for all profiles](../artifacts/assembly_20261210/target_changes.tsv.gz).

| 10/h comparison | Faint / 106 | Isolated / 88 | High-band / 47 | Median absolute start / end error (ms) |
|---|---:|---:|---:|---:|
| Box-only baseline | 7 | 21 | 8 | 26.3 / 25.1 |
| Box-only representative | 8 | 24 | 8 | 26.8 / 25.2 |
| Box-only extent | 9 | 28 | 8 | 27.3 / 24.7 |
| Reviewed baseline | 10 | 23 | 7 | 31.5 / 26.7 |
| Reviewed representative | 11 | 23 | 8 | 29.6 / 25.8 |
| Reviewed extent | 12 | 26 | 8 | 30.9 / 24.7 |

Timing errors summarize each method's matched set, which changes with the
method. Median time IoU on the box-only matched sets fell from 0.670 to
0.654 with extent. The reviewed median changed from 0.648 to 0.651.
The higher count at temporal IoU 0.50 demonstrates an increase in
well-overlapping calls at the fixed budget, alongside variable boundary
accuracy.

| April date | Box-only Δ matches / unmatched at 10/h | Reviewed Δ matches / unmatched at 10/h | Box-only Δ matches / unmatched at saved F2 | Reviewed Δ matches / unmatched at saved F2 |
|---|---:|---:|---:|---:|
| 8 | 0 / −3 | 0 / −7 | 0 / −10 | 0 / −13 |
| 9 | +2 / 0 | 0 / +5 | −1 / −14 | −1 / −10 |
| 10 | +3 / +6 | +2 / +3 | +1 / −15 | +2 / −40 |
| 11 | +11 / −19 | +16 / −32 | 0 / −149 | +2 / −123 |
| 12 | +7 / −34 | +2 / −23 | 0 / −295 | +1 / −266 |
| 13 | +8 / −12 | +7 / +8 | −1 / −71 | 0 / −82 |
| 14 | +4 / +8 | +10 / +10 | 0 / −34 | 0 / −41 |
| 15 | +10 / +9 | +6 / −7 | 0 / −46 | 0 / −51 |

Deltas compare extent with the unchanged method within the same fit.
The assembled reviewed fit still exported 1,125 unmatched detections on
April 13 at the saved cut, compared with 494 for assembled box-only.
Assembly accounts for a similar reduction in each fit and leaves most of
their April 13 gap.

## Fixed-cutoff and matched-recall outcomes

“Saved” applies the original fit-specific F2 cuts to all variants unchanged.
“Recalibrated” uses an F2-optimized cut for that method on the same
disjoint calibration group. “Calibration recall” chooses the lowest
unmatched burden meeting both of that rotation's baseline hit counts
on calibration audio, then applies that cut once to the held dates.

| Fit | Method and cut | Chirps / trills | Matches | Unmatched | Unmatched/h | Precision | F2 | Matches at 0.50 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Box-only | Baseline / geometry saved | 474 / 140 | 614 | 3,322 | 26.94 | 15.60% | 0.3729 | 546 |
| Box-only | Representative saved | 474 / 137 | 611 | 2,690 | 21.81 | 18.51% | 0.4021 | 531 |
| Box-only | Extent saved | 473 / 140 | 613 | 2,688 | 21.80 | 18.57% | 0.4034 | 543 |
| Box-only | Representative recalibrated | 480 / 140 | 620 | 2,870 | 23.27 | 17.77% | 0.3982 | 539 |
| Box-only | Extent recalibrated | 461 / 136 | 597 | 2,606 | 21.13 | 18.64% | 0.3981 | 530 |
| Box-only | Representative calibration recall | 481 / 140 | 621 | 2,908 | 23.58 | 17.60% | 0.3968 | 541 |
| Box-only | Extent calibration recall | 475 / 140 | 615 | 2,780 | 22.54 | 18.11% | 0.3998 | 546 |
| Reviewed | Baseline / geometry saved | 486 / 139 | 625 | 4,371 | 35.44 | 12.51% | 0.3363 | 553 |
| Reviewed | Representative saved | 486 / 135 | 621 | 3,753 | 30.43 | 14.20% | 0.3581 | 539 |
| Reviewed | Extent saved | 486 / 143 | 629 | 3,745 | 30.37 | 14.38% | 0.3627 | 556 |
| Reviewed | Representative recalibrated | 494 / 138 | 632 | 3,791 | 30.74 | 14.29% | 0.3624 | 551 |
| Reviewed | Extent recalibrated | 460 / 138 | 598 | 3,354 | 27.20 | 15.13% | 0.3625 | 529 |
| Reviewed | Representative calibration recall | 517 / 141 | 658 | 4,588 | 37.20 | 12.54% | 0.3448 | 575 |
| Reviewed | Extent calibration recall | 493 / 147 | 640 | 3,955 | 32.07 | 13.93% | 0.3599 | 565 |

Both calibration-recall extent schedules transferred at equal or higher
held recall for each type at IoU 0.30. Unmatched/hour fell 26.94 → 22.54
and 35.44 → 32.07. At IoU 0.50, the corresponding extent cuts recovered
427 chirps and 119 trills for box-only, matching both baseline counts,
and 438 chirps and 127 trills for reviewed (baseline 436/117).
The calibration objective was IoU 0.30.

The table below uses retrospective common thresholds on held scores.
Each row minimizes unmatched at or above both requested counts. The
moderate count targets come from the corresponding saved baseline.
Exact matches to both moderate counts were infeasible for every
method and fit under a single pooled cutoff at either IoU. The methods
therefore attain slightly different counts. The fixed calibration
comparison above preserves the out-of-calibration outcome.

| Fit | Held recall target | Method | Chirps / trills at 0.30 | Unmatched | Unmatched/h | Precision |
|---|---|---|---:|---:|---:|---:|
| Box-only | ≥474 / 140 | Baseline | 474 / 144 | 4,061 | 32.93 | 13.21% |
| Box-only | ≥474 / 140 | Extent | 474 / 143 | 3,369 | 27.32 | 15.48% |
| Reviewed | ≥486 / 139 | Baseline | 486 / 141 | 3,907 | 31.68 | 13.83% |
| Reviewed | ≥486 / 139 | Extent | 486 / 144 | 3,269 | 26.51 | 16.16% |
| Box-only | Both >90% | Baseline | 751 / 217 | 234,423 | 1,900.95 | 0.411% |
| Box-only | Both >90% | Extent | 751 / 217 | 233,380 | 1,892.49 | 0.413% |
| Reviewed | Both >90% | Baseline | 751 / 218 | 186,180 | 1,509.74 | 0.518% |
| Reviewed | Both >90% | Extent | 751 / 218 | 185,147 | 1,501.37 | 0.521% |

At IoU 0.50 the moderate box-only comparison was 429/122 and 3,910
unmatched versus 427/123 and 3,298 for extent. The reviewed comparison
was 456/117 and 4,298 versus 437/117 and 3,310. Both >90% was infeasible
at 0.50 in every arm. No fit and method had feasible recall-first cuts
in all four calibration groups. Representative-only
grouping raised the 0.30 high-recall burden to 335,484 and 262,407.
Extent offsets part of that loss. No setting simultaneously achieved
>90% recall for each type and >80% Raven-relative precision, and no
fresh continuous confirmation is available. [Exact cuts and full retrospective counts](metrics_compact.json).

## Fragments, boundaries and close pairs

At 10/h the extent lists included 212 box-only groups and 227 reviewed
groups with more than one member. They changed 327 and 345 selected
extents. Compared with baseline, references with two or more
time-and-band-eligible selections rose 97 → 115 and 79 → 90 at the
backfilled budgets. Unused time-and-band-compatible selections rose
138 → 154 and 109 → 115. Selections overlapping at least half of the
shorter interval with two distinct band-compatible references rose
35 → 40 and 33 → 35. This flags possible merges or ambiguities and does
not identify merged callers. Backfill can reintroduce repeated boxes.
At the unchanged F2 cuts, unused time-and-band-compatible selections
fell from 419 to 379 and 417 to 381. The possible multi-reference
outputs also fell by one in each fit, from 66 to 65 and from 65 to 64.
[All-profile split and merge metrics](../artifacts/assembly_20261210/metrics.json).

On April 12 at 15:00, the box-only saved-cut counts intersecting Raven
trills 77/84/109 in time and band fell from 60/47/39 to 44/24/12.
The reviewed run went from 50/49/39 to 40/22/12. Both retained matches
for 77 and 109 and still missed 84, including at 10/h. The isolated
group rule cannot cross an extended visible gap or an ambiguous turn,
which limits how far it can repair very long fragmented trills.

The real 633/634 pair has centers about 3.05 ms apart in disjoint bands.
Both held proposal lists retained separate band-compatible candidates
60 and 589 at both IoUs across all four methods. An additional replay
of the historical real-file pilot retained its original pair 86 and 162.
Neither held verifier fit selected these candidates or another qualifying
band-compatible pair at the reported cutoffs or 10/h. The retention
check demonstrates separate proposals through assembly. The published
review rankings still miss the pair. Synthetic tests also cover short
same-band paths, crossings, a transitive-bridge attempt and clock edges.
[Fixture results](metrics_compact.json).

## Owner challenge and nuisance check

The diagnostic packet contains eight confirmed calls and four verified
box-level false alarms. Displays 02 and 05 are water sound, and 09 and
11 are diffuse noise. Display 06 is a confirmed chirp without an original
chirp/trill annotation. These cases are separate from the full-April
reference used for performance. The 90 contour points retain their
segment IDs; box-coverage checks test marked points individually and
never interpolate across the owner's gaps. [Owner case report](../alert_review/OWNER_REVIEW_RESULTS.md) ·
[Complete challenge results](../artifacts/assembly_20261210/diagnostics.json).

| Display | Owner verdict | Ridge coverage | Side contrast (dB) | Broadband excess (dB) | Track (s) | Qualifying path | Group survives at 10/h baseline → extent | Owner time IoU baseline → extent |
|---|---|---:|---:|---:|---:|---|---|---:|
| 01 | Partial trill | 0.241 | 16.56 | 0.69 | 0.155 | No | No → No | 0.508 → 0.508 |
| 02 | Water sound | 0.538 | 15.63 | 0.04 | 0.043 | Yes | No → No | — |
| 03 | Whole chirp | 0.346 | 12.61 | 0.52 | 0.059 | No | Yes → Yes | 0.811 → 0.811 |
| 04 | Partial trill | 0.840 | 17.96 | 0.23 | 1.227 | Yes | Yes → Yes | 0.037 → 0.344 |
| 05 | Water sound | 0.917 | 19.36 | 0.20 | 0.085 | Yes | No → Yes | — |
| 06 | Unlabeled chirp | 0.250 | 16.72 | 1.13 | 0.043 | No | No → No | 0.439 → 0.439 |
| 07 | Misaligned chirp | 0.130 | 10.11 | 0.12 | 0.016 | No | No → No | 0.236 → 0.236 |
| 08 | Whole trill | 0.241 | 14.31 | 0.87 | 0.347 | No | No → No | 0.748 → 0.748 |
| 09 | Diffuse noise | 0.064 | 10.20 | 0.63 | 0.069 | No | No → No | — |
| 10 | Partial trill | 0.412 | 15.19 | 1.55 | 0.192 | No | No → No | 0.426 → 0.426 |
| 11 | Diffuse noise | 0.200 | 18.68 | 0.94 | 0.032 | No | No → No | — |
| 12 | Whole chirp | 0.524 | 16.51 | 0.06 | 0.059 | Yes | Yes → Yes | 0.466 → 0.466 |

A qualifying ridge appeared on 2/8 calls and 2/4 verified false alarms.
Side contrast and local excess ranked the call higher on only 11/32
and 10/32 call–negative comparisons. Coverage was 16/32. Track duration
was more favorable (21/32, one tie) and is confounded by case duration.
All four original negative candidates survived both F2 extent cuts
and the water-sound case 05 entered the 10/h list after backfill.
A generic continuity or water-sound veto has no support here.

For display 04, the original alert became one of 21 members supporting
the selected path. The extent covered eight of 23 marked points,
up from one. The detector-selected example challenges the event
boundaries, and its improvement is separate from held April metrics.
Three other partial examples were unchanged. Hindsight using the
original emitted boxes can find a better time- and point-supported
alternative for every partial case, with time IoU 0.677, 0.464,
0.706 and 0.536 for displays 01, 04, 07 and 10. Selecting by time
alone on display 01 found a different box at IoU 0.904 that contained
zero marked points. The inference rules did not use any of these
hindsight choices.

## Result and reproduction

Keep extent assembly as an April review candidate. It raised event
yield at the tested budgets and reduced moderate-cut review burden,
with residual fragmentation and possible merges. A subsequent
comparison should test a direct anchored geometry link that can
handle true gaps, then test under independently annotated continuous
coverage including confirmed water, other interference and calls
overlaid on those sounds. The present experiment neither supports
a nuisance veto nor reaches the original high-recall requirement.
No production scanner, Julia backend or June run was used for
the new measurements. [Durable findings](learnings.md).

Run from the repository root in the existing research environment.
The feature pass reads 300 proposal roles in 150 audio entries
and checkpoints each role in the ignored experiment artifact directory.

```bash
run=improvements/dugong_contour_verifier_20261203
method="$run/assembly_20261210"
launcher=improvements/dugong_chirp_trill_20261201/run_job.py
out="$run/artifacts/assembly_20261210"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python "$launcher" "$run/runs/assembly_april_cache.log" python -u "$method/cache.py" --workers 5
stage=both
if test -f "$out/CALIBRATION_FREEZE.json"; then stage=held; fi
python "$launcher" "$run/runs/assembly_april_replay.log" python -u "$method/replay.py" "$stage"
python "$method/diagnose.py"
python "$method/verify.py"
(cd "$method" && python -m unittest -v test_assembly)
```

The completed cache took 308.27 s with five workers. The resumed
calibration and held replay took 48.44 s. The first feature job found a
freeze receipt JSON round-trip mismatch. The first held replay finished
the scoring and table export but could not serialize a diagnostic integer.
The recovered run compared the full calibration contents to the original
freeze before evaluating held dates. The original freeze is retained
locally, and the only evaluator change affecting output was writing
the diagnostic count as a native integer. Verification read all
6,000 new Raven tables, checked the existing baseline identities and
two IoU counts, and verified unique representative IDs and member
coverage. Output content is reproducible; gzip transport hashes
record this run's timestamped exports. The compact receipt pins the
inference and verified calibration hashes and contains both operating
points and fixed-budget counts. [Saved-cut and budget Raven outputs](../artifacts/assembly_20261210/predictions/) ·
[Compact verification receipt](metrics_compact.json).
