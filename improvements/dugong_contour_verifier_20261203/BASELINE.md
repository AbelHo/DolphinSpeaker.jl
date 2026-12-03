# Archived baseline reproduction

This note records the pre-verifier reference values and the first real-file
smoke evidence. It reads the 1 December archive and does not fit or scan a new
model. The current script recalculates score curves from saved arrays, checks
archive digests, streams the pilot PCM on CPU, and checks Raven coordinates:

```bash
python improvements/dugong_contour_verifier_20261203/baseline.py \
  --out /tmp/dugong-contour-baseline.json
```

## Data generation and archive lineage

The source is the earlier experiment at
`improvements/dugong_chirp_trill_20261201/`. Its four date-pair CNN fits each
generated a held-date base pool. For each April recording, the baseline loads
the array paired to its held fold with
`precision_followup.data.source_path(item, item.fold, "base")`; the `raw` and
`reduced` arrays preserve pre-suppression and post-suppression proposals. The
saved held pools contain scores down to 0.0503306314, allowing both the 0.075 and 0.05
ceilings to be recalculated without a GPU.

For the five ranker operating points, the archived acoustic score arrays are
the 150 recordings scored on their matched base-generator proposals at the
historical admission floor 0.075. The contextual score arrays were produced
from those acoustic arrays by the fixed same-band neighboring-event rule. The
script checks all contextual input-score digests against the context manifest,
checks the context metrics digest, and recomputes the event threshold curves
from the 150 acoustic and 150 contextual score files. The original source
digests match for five of six recorded Python files. `export_raven.py` differs:
archived `4fa0490727be6b57e11b58236b41a9345b9a2c6dc7f449afe5795379546afeb5`,
current `b039a3a761cda9134ebda679ba0c843ab216f7a206a3d0de4d0344b7700566f5`.
This is reported as source drift; score data and the linked metrics digest
remain verified. The archive's ranker metrics SHA-256 is
`aa0249d34b6f0c5460d630973f6b6f69706ec6a3191d42eaedf487aa51839f04`.

The score table below uses the official April **temporal** IoU 0.30 event
matcher, common score cutoff, and archived Raven truth. These hindsight oracle
cutoffs reproduce the earlier reference calculation; they are not deployable
calibration thresholds.

| Scoring method and hindsight objective | Cutoff | Chirps | Trills | Reviews | Precision | F1 | F2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Acoustic, maximize F1 | 0.78681541 | 276/834 | 91/240 | 1,430 | 25.66% | 0.2931 | 0.3205 |
| Acoustic, maximize F2 | 0.66513779 | 373/834 | 119/240 | 2,571 | 19.14% | 0.2700 | 0.3582 |
| Acoustic + neighbors, maximize F1 | 0.90825572 | 271/834 | 80/240 | 1,257 | 27.92% | 0.3012 | 0.3160 |
| Acoustic + neighbors, maximize F2 | 0.77773654 | 392/834 | 125/240 | 3,005 | 17.20% | 0.2535 | 0.3541 |
| Acoustic + neighbors, max precision with both recalls >90% | 0.00866124 | 751/834 | 223/240 | 246,036 | 0.396% | 0.0079 | 0.0195 |

The first four rows and the constrained fifth row are recalculated from the
saved per-recording arrays. The acoustic F1/F2 cutoffs and F scores match the
archived `arms.acoustic.oracle_curve` exactly (zero cutoff and score delta).

## Paired acoustic replay at 0.05 and 0.075

The same four archived acoustic rankers scored both pools over all 150 files
and 123.31889 h. The 949,673 shared scores and proposal rows at 0.075 matched
exactly. The replay computed the same independent acoustic features for the
1,415,322 additional candidates at 0.05. It verified all four ranker weights
and every source proposal shard against its receipt. A separate file-local
event matching pass reproduced the six counts below. The zero-frame file
contributed zero boxes and zero hours.

| Admission | Hindsight objective | Rank cut | Chirps | Trills | TP | Unmatched | Reviews | Precision | F1 | F2 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.075 | F1 | 0.7868154058 | 276/834 | 91/240 | 367 | 1,063 | 1,430 | 25.66% | 0.2931 | 0.3205 |
| 0.05 | F1 | 0.8395437036 | 235/834 | 68/240 | 303 | 719 | 1,022 | 29.65% | 0.2891 | 0.2849 |
| 0.075 | F2 | 0.6651377883 | 373/834 | 119/240 | 492 | 2,079 | 2,571 | 19.14% | 0.2700 | 0.3582 |
| 0.05 | F2 | 0.6741979645 | 369/834 | 117/240 | 486 | 2,124 | 2,610 | 18.62% | 0.2638 | 0.3519 |
| 0.075 | Both recalls >90% | 0.00493320134 | 751/834 | 226/240 | 977 | 320,902 | 321,879 | 0.304% | 0.0061 | 0.0150 |
| 0.05 | Both recalls >90% | 0.00866966299 | 751/834 | 229/240 | 980 | 343,432 | 344,412 | 0.285% | 0.0057 | 0.0141 |

The lower admission floor adds 45 timing-compatible targets to the proposal
ceiling. At the best retrospective F2 cut it yields six fewer matched targets
and 45 more unmatched predictions. At the best strict recall-first cut it adds
three trills and 22,530 unmatched predictions. Each threshold uses held labels.
This replay measures transfer of the existing 0.075-trained rankers to the
larger pool. The new 0.05 rotation fits and calibrates at its own admission floor.

Run `experiment.py baseline --include-floor-replay` to reproduce it.
[Metrics and exact cuts](artifacts/archive_floor/metrics.json), SHA-256
`284a90d170230f77afb0da9443a433e9e63da1b0e6cf2b9142347a565f7cc4e3`.

## April proposal coverage and stage losses

All 150 inventory entries are retained, including the zero-frame
`D1_120426/20260415_120000.flac`; 149 files contribute audio, totaling
123.31889 h and 834 chirps plus 240 trills. For each floor and proposal stage,
the ceiling uses maximum-cardinality, one-to-one matching with temporal IoU
at least 0.30 **and** frequency-band IoU at least 0.10. Timing-only matches
are shown alongside them because that is the official Raven event metric.

| Admission floor | Stage | Proposal rows | Time-only hits (chirp, trill) | Time + band hits (chirp, trill) | Band-compatible recall |
|---:|---|---:|---:|---:|---:|
| 0.075 | Raw before suppression | 1,307,657 | 773, 229 | 764, 229 | 91.61%, 95.42% |
| 0.075 | Reduced after suppression | 949,673 | 772, 227 | 763, 227 | 91.49%, 94.58% |
| 0.05 | Raw before suppression | 3,563,651 | 810, 236 | 797, 235 | 95.56%, 97.92% |
| 0.05 | Reduced after suppression | 2,364,995 | 808, 236 | 796, 235 | 95.44%, 97.92% |

The 0.075 timing-only reduced counts reproduce the previous coverage report.
Frequency compatibility lowers the chirp ceiling by nine. At the 0.05 floor,
frequency-compatible recall is 796/834 chirps and 235/240 trills after
suppression. These are proposal ceilings, not verifier results.

The mutually exclusive time-and-band target ledger is:

| Type | No time-compatible raw proposal at 0.05 | Time match but wrong/incompatible band at 0.05 | Recovered above 0.05 but below 0.075 | Suppression loss at 0.075 | Survives 0.075 suppression |
|---|---:|---:|---:|---:|---:|
| Chirp | 24 | 13 | 33 | 1 | 763 |
| Trill | 4 | 1 | 6 | 2 | 227 |

The entries sum to each Raven denominator. This ledger separates missing time
proposals, frequency mismatch, score-floor loss, suppression loss, and calls
still available to the verifier at 0.075.

## Real-file full-duration smoke

The earlier pilot's existing inference arrays cover the full
`D1_080426/20260411_020000.flac`: 144,000,000 mono samples at 48 kHz (3,000 s),
with 313 chirps and eight trills across 21 contiguous coverage regions. This
run streamed and decoded all 144,000,000 source samples in 30-second CPU
chunks, then used the existing full-file arrays rather than running a new
model. The pilot audio SHA-256 is
`8ebcf83e3960e7357611a988ddb3e42d5dbf5c77787c8163da4ee9e72f23d33b`; the
saved mined replay array SHA-256 is
`4130fed874650c15f2d2d6237ff9712a51bbcc5b837d1a309a48e1faf251def2`.

The saved array contains 11,161 raw proposals and 7,923 suppressed proposals.
At either 0.075 or 0.05, time-and-band compatible matching reaches 312/313
chirps and 8/8 trills in both layers. The two checked events share almost
the same time but have separate bands, so the check uses band-aware matching.
The saved Raven full-refit table parses back as 1,470 rows and has SHA-256
`d7938c2702d52dc1ba2b58b1e9bb40833f01525ce635a1cd7fe3e0e07591ae03`.

Source Raven selections 633 and 634 have centers 3.05 ms apart and band
midpoints 7.019 and 11.314 kHz. Their source coordinates use `File Offset (s)`
as start and `End Time - Begin Time` as duration. The permissive saved
proposal coordinates produce separate time-and-band compatible matches:

| Selection | Raven interval (s) | Raven band (Hz) | Matched proposal interval (s) | Proposal band (Hz) | Time/band match score |
|---|---|---|---|---|---:|
| 633 | 2949.747600–2949.814000 | 6075.880–7961.499 | 2949.734848–2949.831184 | 6367.949–8207.521 | 0.690 |
| 634 | 2949.745600–2949.809900 | 9742.360–12885.057 | 2949.729638–2949.821830 | 10144.352–12283.629 | 0.698 |

This checks the saved candidate and Raven coordinate round trip. The published
full-refit export uses a higher selected cutoff and is not expected to contain
every permissive proposal.

## Measurements and scope

On the recorded `giantv` run, the full script took 9.54 s and reported
953.7 MiB process peak RSS. It read 191,444,640 bytes of FLAC, the replay NPZ
was 627,779 bytes, and the Raven table was 143,437 bytes. The measurement
covers archive loading, score-curve reproduction, proposal matching, bounded
full-file PCM decoding, and Raven checks. It does not measure fresh neural
inference or training. No GPU, June audio, or June artifacts were accessed.
The subsequent contour branch should still run its own crop smoke; this
baseline's role is archived whole-file coverage and coordinate evidence.

The new contour view extractor processed the full real pilot using 3,481
archived held-date proposals. It exercised independent local and wide
spectrograms, the overlapping 633/634 pair, and exact crop parity when a box
crossed two choices of chunk boundary. A 6.342 s test geometry retained both
ends in the local and wide tiles. The verifier was randomly initialized for
this engineering test.

The run took 34.18 s, including 5.48 s for acoustic summary features. It
processed about 102 proposals per wall second with 2,064 MiB peak RSS and
305 MiB allocated CUDA memory. The compact proposal, feature and score array
is 362,288 bytes, SHA-256
`7abd0aa4cc8de920af3a61de017d86ab9d0a7167e334630d17fa147310ce92dd`.
The local Raven table contains 25 rows, SHA-256
`f8abec66bfbd2bf943c86fb3fc42e250762d87bee8183a77f5dd1f659b0492aa`.
The run receipt is at `artifacts/smoke/smoke.json`.
