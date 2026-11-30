# Dugong chirp and trill pilot

The detector was fitted from random initialization using just `D1_080426/20260411_020000.flac`.
The independent held-bout pool covers 3,000 seconds, with 313 chirps and eight trills. The first target starts at 1740.8479 s. All predictions count against Raven, including background between bouts and the prefix with no target rows.

The mined held-bout result **missed** the three-part gate of both recalls above 90% and pooled precision above 80%. Each fold uses a cutoff shared by both subtypes. Full-pilot replay measures performance on audio used for fitting.

## Full-duration scores

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| base held, IoU 0.30 | 224/313 | 2/8 | 226 / 6708 / 95 | 3.26% | 8049.60 |
| base held, IoU 0.50 | 219/313 | 0/8 | 219 / 6715 / 102 | 3.16% | 8058.00 |
| base refit, IoU 0.30 | 304/313 | 8/8 | 312 / 1072 / 9 | 22.54% | 1286.40 |
| base refit, IoU 0.50 | 304/313 | 8/8 | 312 / 1072 / 9 | 22.54% | 1286.40 |
| mined held, IoU 0.30 | 235/313 | 1/8 | 236 / 4810 / 85 | 4.68% | 5772.00 |
| mined held, IoU 0.50 | 231/313 | 0/8 | 231 / 4815 / 90 | 4.58% | 5778.00 |
| mined refit, IoU 0.30 | 309/313 | 8/8 | 317 / 1153 / 4 | 21.56% | 1383.60 |
| mined refit, IoU 0.50 | 309/313 | 8/8 | 317 / 1153 / 4 | 21.56% | 1383.60 |

## Thresholds and independent held folds

Each cutoff came from the two complementary inner holdouts, using singleton fits trained on the opposite fold. The pooled full-refit setting was picked on outer-fold predictions, then applied to the continuous refit scan.

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| base fold 1 at 0.37754068 | 40/104 | 0/2 | 40 / 13 / 66 | 75.47% | 48.54 |
| base fold 2 at 0.05500529 | 89/105 | 2/5 | 91 / 2298 / 19 | 3.81% | 8218.88 |
| base fold 3 at 0.05665243 | 95/104 | 0/1 | 95 / 4397 / 10 | 2.11% | 15378.67 |
| base replay at 0.14223190 | 304/313 | 8/8 | 312 / 1072 / 9 | 22.54% | 1286.40 |
| mined fold 1 at 0.27825680 | 73/104 | 0/2 | 73 / 28 / 33 | 72.28% | 104.55 |
| mined fold 2 at 0.21469143 | 68/105 | 1/5 | 69 / 149 / 41 | 31.65% | 532.90 |
| mined fold 3 at 0.05834584 | 94/104 | 0/1 | 94 / 4633 / 11 | 1.99% | 16204.09 |
| mined replay at 0.10970578 | 309/313 | 8/8 | 317 / 1153 / 4 | 21.56% | 1383.60 |

| Setting | Unmatched in first 29 min | Unmatched before first target |
|---|---:|---:|
| base held | 3633 | 3633 |
| base refit | 552 | 552 |
| mined held | 2561 | 2561 |
| mined refit | 600 | 600 |

## Proposal and timing diagnostics

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| base held permissive before suppression | 290/313 | 2/8 | 292 / 20970 / 29 | 1.37% | 25164.00 |
| base held permissive after suppression | 289/313 | 2/8 | 291 / 13917 / 30 | 2.05% | 16700.40 |
| mined held permissive before suppression | 294/313 | 2/8 | 296 / 18867 / 25 | 1.54% | 22640.40 |
| mined held permissive after suppression | 294/313 | 2/8 | 296 / 12827 / 25 | 2.26% | 15392.40 |

In the base held fit, 65 below threshold, 1 duplicate suppression, 5 misplaced boundaries or competing match, 24 no proposal.

In the mined held fit, 60 below threshold, 6 misplaced boundaries or competing match, 19 no proposal.

## Trills and overlapping chirps

| Raven selection | Type | Time (s) | Frequency (kHz) | Held fit | Full replay |
|---|---|---:|---:|---|---|
| 295 | trill | 1740.8479–1741.0367 | 1.45–2.18 | no proposal | IoU 0.982 |
| 296 | trill | 1741.4162–1741.9141 | 1.54–2.72 | misplaced boundaries or competing match | IoU 0.990 |
| 509 | trill | 2502.8035–2503.3781 | 1.85–4.22 | below threshold | IoU 0.987 |
| 510 | trill | 2504.4148–2505.8854 | 1.98–4.22 | misplaced boundaries or competing match | IoU 0.995 |
| 511 | trill | 2506.3128–2508.5426 | 3.16–5.14 | misplaced boundaries or competing match | IoU 0.988 |
| 512 | trill | 2509.1183–2509.4709 | 3.30–5.41 | IoU 0.309 | IoU 0.984 |
| 513 | trill | 2509.8958–2511.4474 | 3.69–5.27 | misplaced boundaries or competing match | IoU 0.974 |
| 588 | trill | 2778.4801–2779.0007 | 1.24–2.40 | misplaced boundaries or competing match | IoU 0.998 |
| 633 | chirp | 2949.7476–2949.8140 | 6.08–7.96 | below threshold | IoU 0.720 |
| 634 | chirp | 2949.7456–2949.8099 | 9.74–12.89 | below threshold | IoU 0.667 |

The per-selection ledger covers every target. Miss categories use maximum-cardinality one-to-one matching at each stage. A candidate centered inside a label that still loses the pre-suppression match is classified under boundaries or competition.

## Reproduction and evidence

`python run_job.py runs/pilot.log python -u pilot_run.py` trains all seven roles. `python pilot_report.py` runs whole-file replay, scores at both IoUs, and regenerates this report. See the [execution notes](REPRODUCE.md) for the CUDA environment.

The seven fits and their held scans used `377a69d`. The whole-file replay used integer sample-grid decoding. The earlier decoder's equivalent 16/32 s partition check differed by at most 1.954 μs because the offset was added in float32 before conversion to absolute time.

- [Sample ownership and annotation inventory](artifacts/pilot/coverage.json)
- Artifact manifest SHA-256 `b657e38f2f4fc58f9a16e511544132e801511d9fb9638fc0f8c3b21c1f1a2591`. [Model and prediction digests](artifacts/pilot/manifest.json).
- [Counts, thresholds, precise timing errors, curves, and per-selection ledger](artifacts/pilot/metrics.json)
- [Precision–recall curves](artifacts/pilot/precision_recall.png)
- [Spectrograms with Raven and predicted boxes](artifacts/pilot/trills_and_overlap.png)
- Raven prediction exports are in `artifacts/pilot/raven/`. Permissive pre- and post-suppression arrays and both checkpoints are retained per training role.
