# 1. April baseline loss attribution

The first test for a finer pass is whether it adds observed support on the **28 chirps with no saved ridge center on either front end**. Sixteen of these are under 96 ms and 12 are marked faint. Neither front supplies a compatible fragment for 35 chirps at time IoU .30 and band IoU .10. Five of the remaining seven fail time on both. A second test is whether new intervals preserve the existing .30 matches while improving .50 localization.

This is a retrospective audit of 834 chirps and 240 trills on the same April recordings. M denotes `june_b2` and R denotes `april_b`. Paired counts below are M/R. The names identify front ends. The annotation set is April only. Unmarked audio has unknown status.

## Where chirps disappear

All rows use the saved lead and actual companions. Each row partitions the 834 marks into four causes of missing edges, the number with any compatible edge, and the assignment deficit within that last count. The maximum is the number attainable after competition.

| Time IoU | Parents | No ridge | Time | Band | Ranking | Any edge | Deficit | Maximum |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| .30 | All | 31/35 | 10/8 | 2/3 | 0/0 | 791/788 | 2/3 | 789/785 |
| .30 | R28 | 31/35 | 10/8 | 2/3 | 20/20 | 771/768 | 2/3 | 769/765 |
| .30 | score_peak | 31/35 | 10/8 | 2/3 | 36/28 | 755/760 | 2/3 | 753/757 |
| .50 | All | 31/35 | 53/66 | 12/9 | 0/0 | 738/724 | 2/4 | 736/720 |
| .50 | R28 | 31/35 | 53/66 | 12/9 | 20/20 | 718/704 | 2/4 | 716/700 |
| .50 | score_peak | 31/35 | 53/66 | 12/9 | 31/29 | 707/695 | 2/4 | 705/691 |

- **Acquisition.** All 31/35 no-ridge marks also lack observations in the saved archive before eligibility filtering. None has even a touching fragment. This is a statement about the retained lines. A pass restricted to existing neighborhoods needs its own coverage check.
- **Localization.** Nine of ten and seven of eight .30 time failures have at least one observed point inside the marked band and time. Ref 817 on M has nine such points and best time IoU .2963. Ref 828 has just one point, outside the band, and best time IoU .0683. At .50, 35 time failures are shared. The larger .50 losses concentrate in 96–192 ms chirps, with 42/51 time failures among 593.
- **Ranking.** At .30, score_peak removes 16/8 compatible chirps beyond the 20/20 already lost at R28. Of the full 36/28 ranking losses, 31/28 have zero selected ridge centers in the marked time. Among 35 isolated chirps, both fronts have edges for 32 with all parents and 27 with either queue.
- **Competition.** At .30 the conflicting chirp pairs are 465 and 466, and 610 and 612, on both fronts. R also has 609 and 611. Each pair shares one parent and every compatible interval for one overlaps every compatible interval for the other. Either identity can be served. At .50 R also loses one of 664 and 665. No individual chirp with an edge is excluded from every subtype optimum.

The all-parent maxima fall 4/8 short of 793 chirps. On score_peak the gaps are 40/36. Compare the new pass at fixed parent burden as well as against the unrestricted ceiling.

## Geometry and discrete evidence

| Parents M/R | Original joint .30 chirps | Lead .30 chirps | Members .30 chirps | Lead .50 chirps | Members .50 chirps | Lead .30 trills | Members .30 trills | Members .50 trills |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All 10661/8529 | 762/754 | 780/766 | 789/785 | 725/704 | 736/720 | 224/224 | 233/232 | 229/224 |
| R28 3240/3141 | 743/736 | 760/747 | 769/765 | 705/685 | 716/700 | 217/214 | 227/222 | 223/214 |
| score_peak 2814/2766 | 727/728 | 744/739 | 753/757 | 694/676 | 705/691 | 214/211 | 223/219 | 220/211 |

Original joint uses the archived one-box assignment maximizing total matches then summed time IoU. Fragment columns are subtype maxima with free truth-informed interval selection. For trills at .30, all members leave 3/4 without a ridge, 1/2 time failures, 2/2 band failures and 1/0 assignment losses. The reduced lists fall 5/9 short of 228.

At .30, 790/787 of the 791/788 compatible chirps have at least one real in-band frame **on a qualifying fragment**. Ref 89 passes on both through the expanded band despite zero in-band centers. At .50 this check gives 737/722 of 738/724. A fixed 20-point requirement would exclude every chirp shorter than 96 ms here. Frame centers lie on a 5.33 ms grid.

## Strata with all parents and members

Counts are references, before assignment. `Any` means compatible at the stated time threshold with band IoU .10. Noise bins use fixed cuts near pooled April quartiles. The side-window proxy includes other sounds. The quietest bin has more missing ridges than the loudest, so these counts alone give little support for broadband masking as the dominant explanation.

| Chirp stratum | N | No ridge | Any .30 | Any .50 |
|---|---:|---:|---:|---:|
| <64 ms | 29 | 5/5 | 23/23 | 23/23 |
| 64–<96 | 178 | 13/15 | 164/161 | 161/153 |
| 96–<128 | 338 | 6/7 | 330/329 | 309/309 |
| 128–<192 | 255 | 7/8 | 243/244 | 219/213 |
| ≥192 | 34 | 0/0 | 31/31 | 26/26 |
| <3 kHz | 150 | 12/13 | 137/136 | 130/122 |
| 3–<4 | 473 | 8/13 | 456/453 | 429/419 |
| 4–<6 | 117 | 5/4 | 112/112 | 102/104 |
| 6–<8 | 51 | 2/1 | 48/48 | 41/42 |
| ≥8 | 43 | 4/4 | 38/39 | 36/37 |
| <−41.25 dBFS | 160 | 9/9 | 148/145 | 135/131 |
| −41.25 to <−40.65 | 219 | 12/14 | 201/202 | 187/184 |
| −40.65 to <−40.25 | 242 | 5/6 | 235/234 | 216/216 |
| ≥−40.25 | 213 | 5/6 | 207/207 | 200/193 |
| Faint | 78 | 14/14 | 63/61 | 56/54 |
| Isolated | 35 | 3/3 | 32/32 | 30/29 |

The missing-ridge fraction is 18/207 and 20/207 below 96 ms versus 13/627 and 15/627 at longer durations. Faint marks account for 14/31 and 14/35 missing ridges. The two attributes overlap.

| April day or fit dates | N | No ridge | Any .30 | Any .50 | score_peak rank loss .30 |
|---|---:|---:|---:|---:|---:|
| 9 | 30 | 4/4 | 26/24 | 26/24 | 7/8 |
| 10 | 35 | 0/0 | 35/35 | 35/34 | 12/12 |
| 11 | 326 | 10/12 | 314/312 | 302/304 | 6/4 |
| 13 | 157 | 4/3 | 151/152 | 140/135 | 9/3 |
| 14 | 119 | 11/12 | 104/104 | 90/84 | 2/1 |
| 15 | 167 | 2/4 | 161/161 | 145/143 | 0/0 |
| A fits CD | 518 | 14/15 | 500/499 | 477/473 | 27/19 |
| B fits AD | 493 | 12/16 | 475/473 | 447/447 | 6/4 |
| C fits AB | 316 | 17/20 | 291/289 | 261/251 | 9/9 |
| D fits BC | 341 | 19/19 | 316/315 | 291/277 | 30/24 |

Fit rows use the dates given by [spec.json](../../20261213_contour_identity/spec.json) for each held group. Each mark enters two fit subsets. Queue masks are the frozen transferred predictions for each recording's own held group. The fit rows are subsets of that ledger for diagnosis. April 8 and 12 have trills only. April 10 shows a ranking bottleneck and April 14 a support bottleneck.

## Reading and rebuilding the ledger

- [references.tsv](references.tsv) joins by zero-based `ref` to [ledger.tsv](ledger.tsv). Each reference has 12 rows for two fronts, three queues and two line policies. Pitch is the marked band midpoint. `iso10` means no other marked midpoint less than 10 s away in the recording. Faint is the archived flag.
- `raw_max` is the maximum number of real frame centers inside the half-open reference span on one archived line before eligibility. `obs_max` and `in_band_max` use the current queue and line policy, the latter also requiring frequency inside the closed marked band. `edge_in_band30/50` restricts that maximum to compatible fragments. All these counts use the saved frequencies without interpolation.
- `touching` counts positive time intersections. `time_max`, `time_if_band` and `band_if_time30/50` report separate best overlap values, with zero for empty sets. `edges` and `parents` count joint candidates and distinct parent rows. `witness` indexes the highest-time-IoU candidate in the front's `fragments.npz`, with archive order breaking ties. `lead` indicates any compatible lead. These witnesses show feasibility independent of assignment.
- Losses use the same line policy on all eligible parents first. No compatible edge gives `no_ridge` for zero observed centers and no touching fragment, `gap` for zero centers with a touching fragment, `time` if no fragment reaches the time cutoff, then `band` if none of the time-qualified fragments reaches .10 band IoU. A compatible all-parent edge absent from the selected queue gives `rank`. Blank loss means an edge survives. No gap cases occurred.
- `status30/50` and `box_status30/50` describe subtype-optimal membership for fragments and original parent boxes respectively. `fixed` means every optimum, `exchange` some optima, `blocked` no optimum despite an edge, and `none` no edge. [conflicts.tsv](conflicts.tsv) lists all maximal subtype alternatives for deficient fragment components, with zero-based eligible parent rows. `found`, `found_observed`, `matched` and `parent_joint` preserve the historical assignments from [matches.py](../../20261226_owner_audit/matches.py). Found includes a time match or at least 20 of 40 traversed grid points. The observed version restricts those grid points to observed frames.
- [summary.tsv](summary.tsv) gives all strata for both types. `any` plus the five loss counts equals N. `fixed`, `exchange` and `blocked` partition `any`. [bounds.tsv](bounds.tsv) reproduces all 36 individual-front rows of [support.tsv](../../20261226_owner_audit/results/support.tsv), including inherited type and the 751-chirp floor. The six paired-front rows fall outside this comparison.

The [owner support protocol](../../20261226_owner_audit/SUPPORT.md) uses full lines and six window lengths from 64 to 2048 ms, with at least half the frames observed for subwindows. Fragments span the first to last observed center plus half a hop at either end. Bands use observed extrema expanded by the larger of 150 Hz or 8% of median frequency. A parent can serve distinct references using disjoint half-open intervals across all its members. Each reference can be used once. Enumerating attainable reference subsets per connected component gives all optimal identities. Combining nondominated chirp/trill counts across components also gives the joint floor and total maximum.

Run from this directory with the existing Python environment and sibling study caches. The first two commands use the saved [background.tsv](background.tsv) and need no PCM access.

```sh
python -B baseline.py
python -B -m unittest -v test_baseline
```

To refresh the background first, run `python -B pcm_background.py` with `DUGONG_AUDIO` or the existing signal-machine mount. This checks the April FLAC headers and reads two 960 ms windows per reference, ending 250 ms before onset and beginning 250 ms after offset. The cache is the median of 60 nonoverlapping 32 ms block powers in 1–12 kHz, expressed in dBFS. Only scalar measurements are saved. The tests check the frequency and time exclusions, family conflicts, subtype tradeoffs and every regenerated table field.
