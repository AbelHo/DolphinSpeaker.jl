# Device A checkerboard intrinsics: all runs

Generated from each run's `intrinsics.json` by `calibration_runs/intrinsics/scratch/summary.py`. Held-out = pooled RMS over whole-clip folds (leave-one-clip-out for the 2026-11-27 runs; 5 whole-clip folds per session plus both cross-session splits for 2025-09). Floor = model-free central camera on the same folds.

| run | EIS | ZFOV | views | selected | held-out (px) | cross (px) | floor (px) | fallback (contract) | fallback held-out | diag / h / v FOV (deg) | central f h / v (px) | fx/fy | flat-port pred. diag | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `A/off` (2026-11-27) | Off | 148.277 | 56 | `superview2d_pinhole` | 1.39 | nan | 1.14 | `superview_pinhole_a2` | 5.11 | 91.1 / 80.1 / 65.5 | 1326 / 1289 | 1.028 | 92.4 | underwater_flat_port |
| `A/hs_boost` (2026-11-27) | HS Boost | 122.113 | 68 | `superview2d_pinhole` | 1.52 | nan | 0.82 | `superview_pinhole_a2` | 6.05 | 83.2 / 71.4 / 57.2 | 1567 / 1520 | 1.031 | 82.1 | underwater_flat_port |
| `A/hs_eis` (2026-11-27) | HS EIS | 138.034 | 61 | `superview2d_pinhole` | 1.34 | nan | 0.87 | `superview_pinhole_a2` | 5.58 | 89.8 / 78.3 / 63.8 | 1372 / 1333 | 1.029 | 88.9 | underwater_flat_port |
| `A/hs_boost__2025-09` (2025-09-19/22) | HS Boost | 122.113 | 136 | `superview2d_pinhole` | 1.96 | 2.10 | 0.93 | `superview_pinhole_a2` | 7.47 | 86.5 / 74.4 / 59.6 | 1491 / 1452 | 1.027 | 82.1 | underwater_flat_port |

## superview2d parameters

| run | f | cx | cy | k1 | k2 | a1 | a3 | b3 | b5 | c | fold f range |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `off` | 1289.8 | 1007.8 | 731.8 | 0.0013 | 0.0815 | 0.7704 | 0.1011 | -0.1453 | 0.0531 | -0.0220 | 1281..1309 |
| `hs_boost` | 1520.1 | 1010.1 | 751.4 | 0.0495 | 0.0365 | 0.7726 | 0.0992 | -0.1391 | 0.0477 | -0.0225 | 1463..1567 |
| `hs_eis` | 1333.7 | 997.8 | 735.2 | 0.0299 | 0.0532 | 0.7708 | 0.0980 | -0.1487 | 0.0531 | -0.0237 | 1151..1364 |
| `hs_boost__2025-09` | 1451.9 | 1032.9 | 742.8 | 0.0272 | 0.0257 | 0.7698 | 0.1029 | -0.1376 | 0.0472 | -0.0178 | 1424..1459 |

## Crop / scale relation to Off (reference)

Each run's rays (selected model, over its corner extent) are projected through Off's model and compared with u_Off = (u_X - t)/s. Residuals are in Off pixels.

| run | relation | scale s | ray zoom | crop size in Off px | crop centre in Off px | rotation (deg) | residual RMS / median / p90 (px) | tan(ZFOV/2) ratio Off/X |
|---|---|---|---|---|---|---|---|---|
| `hs_boost` | crop_scale | 1.2028 | 1.0000 | 2248 x 1264 | 1348, 739 | 0.00 | 16.58 / 12.07 / 28.52 | 1.9464 |
| `hs_boost` | crop_scale_rotation | 1.2022 | 1.0000 | 2249 x 1264 | 1359, 731 | 0.52 | 16.90 / 11.98 / 27.96 | 1.9464 |
| `hs_boost` | crop_scale_rotation_rayzoom | 1.0399 | 1.1395 | 2600 x 1462 | 1349, 737 | 0.13 | 6.70 / 3.32 / 7.49 | 1.9464 |
| `hs_eis` | crop_scale | 1.0413 | 1.0000 | 2597 x 1460 | 1362, 755 | 0.00 | 4.30 / 3.13 / 6.98 | 1.3498 |
| `hs_eis` | crop_scale_rotation | 1.0416 | 1.0000 | 2596 x 1459 | 1359, 755 | 0.11 | 3.95 / 3.45 / 6.08 | 1.3498 |
| `hs_eis` | crop_scale_rotation_rayzoom | 1.0126 | 1.0241 | 2670 x 1501 | 1359, 756 | 0.11 | 2.68 / 1.25 / 3.15 | 1.3498 |
| `hs_boost__2025-09` | crop_scale | 1.1367 | 1.0000 | 2379 x 1337 | 1327, 747 | 0.00 | 11.71 / 8.27 / 20.38 | 1.9464 |
| `hs_boost__2025-09` | crop_scale_rotation | 1.1387 | 1.0000 | 2375 x 1335 | 1335, 744 | 0.31 | 10.93 / 9.01 / 17.06 | 1.9464 |
| `hs_boost__2025-09` | crop_scale_rotation_rayzoom | 1.0557 | 1.0675 | 2561 x 1440 | 1335, 745 | 0.35 | 7.99 / 3.81 / 10.38 | 1.9464 |

## Findings

- **Family selection (all four runs):** `superview2d_pinhole` wins on held-out whole clips: 1.34 to 1.97 px, within 0.2 to 1.0 px of the model-free floor (0.82 to 1.14 px). The best contract family (`superview_*`) is 5.1 to 7.5 px, and pinhole/fisheye 9 to 16 px. Each `intrinsics.json` carries `superview_pinhole_a2` as `fallback_model`.
- **Medium:** every mode is consistent with underwater behind a flat port: model diagonal vs 2*asin(sin(ZFOV/2)/1.333) = 91.1/92.4 (Off), 89.8/88.9 (HS EIS), 83.2/82.1 and 86.5/82.1 (HS Boost 2026/2025).
- **Effective central fx/fy is 1.027 to 1.031 in every mode** (reported, not tuned). That is below the 1.1 to 1.2 implied by T3's clicker residuals, and the gap needs explaining on the clicker side.
- **Boost stability, Sept 2025 vs Nov 2026:** the 2025 superview2d model predicts the 2026 corners at 1.46 px RMS (pose-only refit), the same as the 2026 model's own fit (1.46). The reverse costs +0.28 px (2.21 vs 1.93). So the mode is stable in pixel terms. The 4.7% difference in inner f (1452 vs 1520) lies along the near-degenerate focal-vs-board-distance direction (mostly frontal boards); it is not a physical change. See `boost_stability_2025_vs_2026.json`.
- **2-D dewarp across EIS modes:** the frame-normalised dewarp terms are nearly identical in Off, HS EIS and HS Boost (a1 0.770 to 0.773, a3 0.098 to 0.103, b3 -0.138 to -0.149, b5 0.047 to 0.053, c -0.018 to -0.024). So the 2-D terms are present with EIS **off**: they belong to the SuperView rendering, not to the EIS warp. The prediction that Off differs most is not supported; Off differs mainly in focal scale (f 1290 vs 1334 HS EIS vs 1452 to 1520 HS Boost).
- **Crop relation to Off:** HS EIS matches a small crop of Off (s 1.013) plus a 2.4% ray zoom, with a 1.25 px median residual (2.7 RMS). HS Boost is **not** a crop/zoom of Off: 3.3 to 3.8 px median, 7.5 to 10.4 px p90 even with a free zoom and rotation. So Boost is rendered differently (larger stabilisation margin); give each mode its own intrinsics, as planned.
- **Off caveats:** the housing port's image circle is visible in Off (black frame corners), so corner coverage is 50% and the Off FOV at the frame corners extrapolates beyond the port. In the 2026-11-27 sets, the corner clips give only 2 to 4 distinct views each (the board is held still). The sweep clip carries most views and is essential: HS EIS fold f ranges 1151 to 1364 px, the low value coming from the fold without the sweep.
- **EIS per-view structure:** after free 6-dof poses, 9 to 12% of views show a residual image rotation above 3 sigma (median 0.2 mrad) in every mode, Off included. There is no EIS-specific per-view warp beyond corner noise.
