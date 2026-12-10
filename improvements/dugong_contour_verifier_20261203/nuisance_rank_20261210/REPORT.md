# April nuisance-aware ranking

The strongest tested shortlist found **384 distinct Raven calls in 1,233
reviews**, up from 330 (+16.4%). It combined the new morphology score
with the archived verifier and retained one original box per direct
geometry group. The calibration-selected guarded-extent variant found
**337** (+2.1%). Neither reached the **396-call** target. The shortlist
gain did not transfer to the broader review budget or the high-recall
tail. Keep the earlier research scanner for those operating regimes.

## Frozen design and checks

All 13 variants used the same 839,159 admitted proposals on the original
150 April entries covering 123.31889 hours. The reference contains 834
chirps and 240 trills. Each fit used two April groups. Proposals for
either fitting group came from the singleton generator fitted on the
other fitting group. The held and calibration recordings used that
rotation's paired generator. A separate calibration group fixed
percentile maps, method choices and cutoffs before held evaluation.
All four calibration groups independently chose the prespecified 55%
morphology and 45% archived box-only percentile fusion under guarded
extent assembly. Method labels below distinguish that selected variant
from the separately prespecified geometry component check.

The old-only and morphology classifiers used identical fitting rows.
They used up to four jointly time-and-band-compatible examples per
Raven call and nearby weak backgrounds matched within recording on
CNN confidence, duration, band and contrast. “Matched” in the sampling
step describes similarities between proposals. It supplies no
confirmed nuisance labels. Target-adjacent and other annotated regions
were excluded from weak-background draws. The fixed shape bank
learned separate fitting-side centroids for chirps, trills and weak
backgrounds. It compared soft patches under small translations.
The morphology model added transient, modulation, harmonic and
persistence measurements without requiring a continuous ridge.
No fit used the 12 owner cases as case supervision or scores from
an in-sample archived verifier. All subtype predictions shown in the
exports come from the archived verifier.

The readback verified all 600 role feature receipts, four fit-model
digests and their input lineages, all held and calibration score
digests, four frozen calibration receipts and **11,700 Raven tables**
at both temporal IoUs. The unchanged controls reproduced identical
saved-cut and review-budget table hashes against the previous assembly
run. The feature stage took 519.22 s after a four-role pilot and the
main fit/calibration/replay took 108.16 s. Four focused tests passed.
[Protocol](PROTOCOL.md) · [Reproduction](REPRODUCE.md) ·
[Exact calibration and compact metrics](metrics_compact.json) ·
[Fit receipts](../artifacts/nuisance_rank_20261210/fits/) ·
[Held and calibration score receipts](../artifacts/nuisance_rank_20261210/scores/).

## Exact review budgets

Each column uses the indicated number of unique events after grouping
and backfilling. Values are one-to-one temporal IoU 0.30 / 0.50 matches.
Raven-unmatched is an annotation-relative outcome.

| Score and grouping | 247 slots, 2/h | 1,233 slots, 10/h | 6,166 slots, 50/h |
|---|---:|---:|---:|
| Archived box-only, original boxes | 76 / 58 | 285 / 233 | 677 / 609 |
| Archived box-only, prior extent | 83 / 64 | 330 / 268 | 702 / 629 |
| Archived reviewed, original boxes | 58 / 26 | 268 / 202 | 701 / 631 |
| Archived reviewed, prior extent | 63 / 36 | 311 / 241 | 726 / 658 |
| Matched old-feature fit, guarded extent | 61 / 50 | 169 / 148 | 354 / 306 |
| Morphology fit, guarded extent | 79 / 62 | 283 / 242 | 516 / 455 |
| Template contrast, guarded extent | 33 / 25 | 77 / 51 | 201 / 158 |
| Fusion with templates, guarded extent | 95 / 79 | 275 / 230 | 492 / 423 |
| Calibration-selected fusion, original boxes | 92 / 72 | 306 / 265 | 642 / 579 |
| Calibration-selected fusion, unguarded extent | 101 / 79 | 337 / 288 | 666 / 599 |
| **Calibration-selected fusion, guarded extent** | **101 / 79** | **337 / 291** | **666 / 602** |
| **Same fusion, direct geometry** | **107 / 83** | **384 / 335** | **664 / 590** |

The morphology features gained 114 matches on identical supervised
examples relative to the old-feature fit. Alone they shifted the list
toward trills (168 chirps and 115 trills at 10/h) and underperformed
the archived extent score. The alternative template fit and its fusion
also underperformed. At the candidate level, AP on joint-eligible
boxes was 0.219 for the archived box-only score, 0.082 for the matched
old-feature fit, 0.165 with morphology, 0.011 with templates and 0.241
for the selected fusion. There were 1,864 joint-eligible candidates out
of 839,159, including repeated boxes per event. The median within-file
rank of a target's highest-ranked joint-eligible proposal improved
from 198 to 179 for chirps and 62 to 31 for trills.

I crossed the archived scores with the identical direct-geometry rule
as a post-freeze component check. At the three budgets it found
78/325/659 with box-only scores and 56/298/686 with reviewed scores.
The fusion therefore gained **59 calls** at 10/h on the same geometry
rule (325 → 384), including 86 additional matches at IoU 0.50
(249 → 335). The geometry rule alone underperformed the prior
box-only extent. At 50/h all new variants fell below the two
archived extent controls. The geometry shortlist result is a measured
April comparison. The experiment selected its ranking and primary
guarded assembly on the prespecified protocol, and it does not
establish a deployment recipe. [Crossed geometry receipt](../artifacts/nuisance_rank_20261210/CROSSED_GEOMETRY.json).

### Which calls changed at 10/h

| Compared with archived box-only extent | Chirps | Trills | Faint / 106 | Isolated / 88 | High band / 47 | Matched / unmatched | Precision |
|---|---:|---:|---:|---:|---:|---:|---:|
| Archived box-only extent | 242 | 88 | 9 | 28 | 8 | 330 / 903 | 26.76% |
| Fusion, guarded extent | 231 | 106 | 10 | 33 | 10 | 337 / 896 | 27.33% |
| Fusion, direct geometry | 270 | 114 | 11 | 38 | 10 | 384 / 849 | 31.14% |

Guarded extent exchanged 554 candidate identities and gained 60 chirps
and 33 trills while losing 71 chirps and 15 trills. Direct geometry
exchanged 660 identities and gained 85 chirps and 39 trills while
losing 57 chirps and 13 trills. It gained eight faint, 15 isolated
and four high-band targets and lost six faint, five isolated and two
high-band targets. These overlapping strata describe paired identities.
The median absolute start/end error on each method's matched set was
27.3/24.7 ms with archived extent, 26.3/22.0 with guarded extent and
26.3/23.7 with direct geometry. [Paired target identities at both IoUs](target_changes_10h.tsv) ·
[Full candidate exchanges](../artifacts/nuisance_rank_20261210/review10_candidate_changes.tsv.gz).

| April date | Guarded extent Δ matches / unmatched | Direct geometry Δ matches / unmatched |
|---|---:|---:|
| 08 | 0 / +3 | 0 / 0 |
| 09 | +2 / −12 | +4 / −9 |
| 10 | +9 / +7 | +12 / +17 |
| 11 | −22 / −43 | −1 / −40 |
| 12 | +9 / +120 | +7 / +13 |
| 13 | −3 / −31 | +4 / −11 |
| 14 | +3 / −50 | +7 / −38 |
| 15 | +9 / −1 | +21 / +14 |

At April 12 the guarded variant spent many more slots for nine extra
matches. The geometry variant spent fewer extra slots on that date.
Date comparisons reflect global backfill. They include both within-date
rank changes and changes in how reviewed slots are distributed.

## Moderate and high-recall operating points

The saved F2 cut was applied in each rotation's original score domain.
New score distributions entered that domain through their calibration
percentiles. Recalibrated F2 maximized F2 on disjoint calibration
recordings. The calibration-recall schedule minimized unmatched on the
same calibration recordings while meeting both archived extent counts
at its saved cut, then transferred those cuts to held recordings.

| Variant and cut | Chirps / trills at 0.30 | Unmatched | Unmatched/h | F2 | Chirps / trills at 0.50 |
|---|---:|---:|---:|---:|---:|
| Archived extent, original F2 | 473 / 140 | 2,688 | 21.80 | 0.4034 | 424 / 119 |
| Archived extent, recalibrated F2 | 461 / 136 | 2,606 | 21.13 | 0.3981 | 413 / 117 |
| Guarded fusion, saved F2 | 311 / 122 | 1,386 | 11.24 | 0.3540 | 282 / 102 |
| Guarded fusion, recalibrated F2 | 368 / 144 | 2,004 | 16.25 | 0.3758 | 338 / 122 |
| Guarded fusion, calibration recall | 477 / 163 | 3,350 | 27.17 | 0.3862 | 441 / 140 |
| Geometry fusion, saved F2 | 305 / 119 | 1,002 | 8.13 | 0.3705 | 273 / 100 |
| Geometry fusion, recalibrated F2 | 361 / 143 | 1,780 | 14.43 | 0.3830 | 322 / 120 |
| Geometry fusion, calibration recall | 471 / 159 | 2,709 | 21.97 | 0.4126 | 429 / 133 |

The saved cut has a lower burden at the price of losing many calls.
Guarded fusion achieved equal-or-higher held recall for each type
under the recall schedule, while adding **662 unmatched** (+5.37/h).
Geometry missed the original moderate chirp count by two at 0.30
and added 21 unmatched. At 0.50, geometry exceeded both baseline
hit counts and still increased unmatched (2,758 → 2,777).
No tested new schedule lowered unmatched at equal-or-better recall
for each subtype. At the original F2 cut the guarded fusion lost
22 of the 36 faint matches that archived extent found.

Retrospective pooled thresholds tell the same story. To reach at
least 473 chirps and 140 trills at 0.30, archived extent found
474/143 for 3,369 unmatched, guarded fusion 473/171 for 4,830,
and geometry fusion 473/171 for 4,462. This is matching minimum
recall targets in hindsight. An exactly matched per-type point was
infeasible for these pooled curves. At >90% per type the guarded
fusion incurred **275,696 unmatched** for 751/219 hits (0.351%
precision), compared with **233,380** at 751/217 (0.413%) for
archived extent. The geometry shortlist could not reach >90% for
both classes even retrospectively. At IoU 0.50 none of the variants
met the >90% per-type recall target.

The strict shape-compatible ceiling at 0.30 was 757/834 chirps
and 223/240 trills before the ranking. Guarded fusion preserved
757/223. Geometry retained only 727/215. That falls below the
751/217 minimum for the strict recall requirement even before a
cutoff. The tighter 0.50 joint ceiling is 702/194 before assembly.
There is no fixed-cutoff >90%/>80% pass and no independent
continuous set for biological precision. [Full operating-point and ceiling receipts](metrics_compact.json).

## Case checks and false alarms

Neither guarded nor geometry fusion selected the two distinct
band-compatible 633/634 cases at the F2 cuts or 10/h. Both remained
separate in the guarded pool (candidate IDs 60 and 589). The
calibration-recall schedules recovered 633 and missed 634.
April 13 chirp 153 was matched by geometry at 10/h (ID 48, time
IoU 0.360). Guarded extent recovered it at recalibrated F2
(ID 826, IoU 0.595) and missed it at 10/h. April 9 faint trill
141 was missed by both new variants at the evaluated cuts and
10/h despite a joint-eligible guarded-pool candidate. These are
post-freeze checks and supplied no recipe decisions.

| Owner display | Confirmed observation | Within-file rank box-only → fusion | Original box emitted at 10/h, old extent → guarded fusion → geometry |
|---|---|---:|---|
| 02 | Water sound | 69 → 26 | No → No → No |
| 05 | Water sound | 14 → 6 | No → No → No |
| 06 | Real chirp missing from Raven reference | 1 → 1 | Yes → Yes → Yes |
| 09 | Diffuse noise | 47 → 3,078 | No → No → No |
| 11 | Diffuse noise | 3 → 2 | No → Yes → Yes |

The reviewed extent had selected water case 05 at 10/h. The new
fusion drops it at that budget, but both water cases rank better
within their own files than with box-only scores. All four known
false alarms are box-level judgments. Display 11 remains an
actual known false alarm in the new shortlist. Neither the change
in ordinal rank nor this diagnostic packet supports a water veto
or a population false-alert estimate. Original owner contour points
are checked independently in each segment without filling gaps.
[All twelve owner and boundary cases](../artifacts/nuisance_rank_20261210/DIAGNOSTICS.json).

Canonical April labels contained no chirp/trill temporally
overlapping an explicit boat or pulse label, so they could not
supply a measured mixed-call subset. I ran a separate fixed-crop
stress check mixing each of eight reviewed call boxes with each
of the four real nuisance excerpts. These were additive waveform
probes of the morphology branch only. Original plus added audio
levels are measured in the candidate band, not as clean-call
signal-to-noise ratio. At +6 dB original-over-added level one of
32 probes lost more than ten calibration-percentile points.
At 0 dB five of 32 did, with a worst loss of 63.6 percentile
points. Median changes were −0.06 and −0.39 points. This exposes
a risk to calls under strong interference and cannot establish
end-to-end performance on natural overlaps. [Mixed-waveform stress probe](../artifacts/nuisance_rank_20261210/MIXED_PROBE.json).

## Next evidence

The review-limited error modes warrant a specific new packet.
It contains four water-like high-ranking alerts each paired
with a comparable Raven-matched chirp, plus four uncued
eight-second continuous windows sampled without scoring.
All 12 come from distinct recordings and avoid the previous
packet's recordings. The audio readback matches the source
sample clock to PCM16 quantization. The local viewer offers
optional candidate overlays and downloads for Raven. The
viewer and clip provenance are stored separately from the
acquisition key. “Water-like” refers to resemblance in the
diagnostic feature space. This sample asks which confusions
persist after reranking and whether the quiet windows contain
unmarked calls. Its acquisition ancestry makes it
diagnostic-only for these fits. [Open the review packet](../artifacts/nuisance_rank_20261210/review_packet/public/index.html).

Use the measured shortlist for further April research.
Improving the high-recall regime requires trusted nuisance
examples and proposals that retain both subtypes at high
joint coverage. None of the tested ranks or postprocessing
arms is qualified to replace the archived high-recall mode.
No June run or production integration was performed.
[April archive controls](../assembly_20261210/REPORT.md) ·
[Learnings](learnings.md) · [All local Raven outputs](../artifacts/nuisance_rank_20261210/predictions/).
