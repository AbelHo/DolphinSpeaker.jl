# Checkerboard intrinsics, device A, EIS mode HS Boost (2025-09) (GoPro HERO9, CASN C3441325988007)

Generated 2026-11-28T15:33:25 by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), EIS HS Boost, ZFOV 122.113.

## Summary

- **Selected model: `superview2d_pinhole`** (family `superview2d`). Held-out RMS 1.965 px (within-session whole-clip folds), 2.097 px cross-session; train RMS 1.927 px (median 1.114 px).
- Best held-out variant: `superview2d_pinhole` at 1.965 px; within 5%: `superview2d_pinhole`.
- Contract-only selection: `superview_pinhole_a2` (held-out 7.468 px) -> written as `fallback_model`.
- Floor (model-free generic central camera, same folds): held-out 0.934 px within, 27.074 px cross-session.
- FOV of the selected model: horizontal 74.39 deg, vertical 59.62 deg, diagonal 86.46 deg; effective central focal 1491.5 px (h) / 1451.6 px (v), **central fx/fy = 1.027** (reported, not tuned).
- **Medium verdict: `underwater_flat_port`.** Model diagonal 86.5 deg vs GPMF ZFOV 122.113 deg (in air); a flat port in water predicts 82.1 deg.
- Pattern: inner-corner winner [9, 6] (cols x rows); 136 views used, 9 rejected as outliers (per-view RMS of the generic central model > max(4 x median, 3 px); threshold 3.16 px). Corner source: `corners_sb`.
- Model-free check: a generic central camera (degree-5 pixel-to-ray polynomials) fits the kept views with median 0.599 px, p90 1.187 px, which bounds what any central lens model can reach on these corners.
- Robust loss: `soft_l1` with f_scale 1.0 px (scipy least_squares, trf). Each fit estimates the intrinsics plus a 6-dof pose for every view.

## Held-out selection (whole clips)

Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.

| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag / h / v FOV (deg) | f_h / f_v (px) | fx/fy |
|---|---|---|---|---|---|---|---|---|---|
| *floor: generic central (degree 5)* | model-free | 41 | 0.934 | 27.074 | 0.602 | | | | |
| `pinhole_k5` | pinhole | 8 | 16.041 | 19.042 | 8.565 | 14.335 | 44.9 / 38.1 / 26.6 | 3487.3 / 3487.6 | 1.000 |
| `pinhole_k5_fxfy` (comparison only) | pinhole | 9 | 15.968 | 45.531 | 7.957 | 15.970 | 79.2 / 72.7 / 53.1 | 1640.2 / 1475.4 | 1.112 |
| `fisheye_k4` | fisheye | 7 | 15.714 | 22.319 | 7.851 | 15.588 | 23.9 / 21.8 / 13.6 | 6073.3 / 6073.3 | 1.000 |
| `fisheye_k4_fxfy` (comparison only) | fisheye | 8 | 16.108 | 23.172 | 7.407 | 16.061 | 75.3 / 68.8 / 50.0 | 1734.3 / 1562.4 | 1.110 |
| `superview_pinhole_a2` | superview/pinhole | 7 | 7.468 | 8.761 | 5.050 | 7.378 | 85.6 / 74.8 / 56.9 | 1535.4 / 1433.9 | 1.071 |
| `superview_pinhole_a3` | superview/pinhole | 8 | 7.459 | 8.760 | 5.045 | 7.372 | 85.2 / 74.6 / 56.7 | 1539.5 / 1440.3 | 1.069 |
| `superview_fisheye_a2` | superview/fisheye | 9 | 7.294 | 8.584 | 4.845 | 7.248 | 87.1 / 75.5 / 57.5 | 1551.7 / 1448.9 | 1.071 |
| `superview_fisheye_a3` | superview/fisheye | 10 | 7.215 | 8.611 | 4.629 | 7.174 | 86.6 / 75.3 / 57.2 | 1558.5 / 1463.9 | 1.065 |
| `superview2d_pinhole` (candidate) **selected** | superview2d/pinhole | 10 | 1.965 | 2.097 | 1.144 | 1.927 | 86.5 / 74.4 / 59.6 | 1491.5 / 1451.6 | 1.027 |

Rule: primary score = pooled held-out RMS over the within-session whole-clip folds; pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye < superview2d, then fewer intrinsics) whose score is within 5% of the best, so superview2d (the 2-D dewarp candidate) is chosen only if it beats every contract family by more than 5% held-out; fx!=fy variants are comparison only; the cross-session score is a stability check; the generic central camera is the floor, not a candidate.

Folds: `within_2025-09-19_fold0` test=GH011265,GH011270,GH011275 (17 views); `within_2025-09-19_fold1` test=GH011266,GH011271,GH011276 (11 views); `within_2025-09-19_fold2` test=GH011267,GH011272,GH011277 (6 views); `within_2025-09-19_fold3` test=GH011268,GH011273,GH011278 (43 views); `within_2025-09-19_fold4` test=GH011269,GH011274,GH011280 (42 views); `within_2025-09-22_fold0` test=GH011293,GH011298 (5 views); `within_2025-09-22_fold1` test=GH011294,GH011299 (6 views); `within_2025-09-22_fold2` test=GH011295,GH011300 (3 views); `within_2025-09-22_fold3` test=GH011296,GH011301 (2 views); `within_2025-09-22_loco_GH011297` test=GH011297 (1 views); `cross_train_2025-09-19_test_2025-09-22` test=GH011293,GH011294,GH011295,GH011296,GH011297,GH011298,GH011299,GH011300,GH011301 (17 views); `cross_train_2025-09-22_test_2025-09-19` test=GH011265,GH011266,GH011267,GH011268,GH011269,GH011270,GH011271,GH011272,GH011273,GH011274,GH011275,GH011276,GH011277,GH011278,GH011280 (119 views)

Per-fold held-out RMS (px):

| variant | within_2025-09-19_fold0 | within_2025-09-19_fold1 | within_2025-09-19_fold2 | within_2025-09-19_fold3 | within_2025-09-19_fold4 | within_2025-09-22_fold0 | within_2025-09-22_fold1 | within_2025-09-22_fold2 | within_2025-09-22_fold3 | within_2025-09-22_loco_GH011297 | cross_train_2025-09-19_test_2025-09-22 | cross_train_2025-09-22_test_2025-09-19 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `pinhole_k5` | 18.498 | 18.060 | 15.276 | 15.718 | 14.413 | 17.582 | 15.733 | 17.300 | 15.886 | 17.141 | 17.594 | 19.243 |
| `pinhole_k5_fxfy` | 18.398 | 19.146 | 15.215 | 15.272 | 14.151 | 16.777 | 16.532 | 18.158 | 16.847 | 18.551 | 16.861 | 48.294 |
| `fisheye_k4` | 18.058 | 16.727 | 15.765 | 15.909 | 14.482 | 15.499 | 13.782 | 15.781 | 13.883 | 15.104 | 14.696 | 23.217 |
| `fisheye_k4_fxfy` | 18.324 | 18.513 | 16.696 | 15.352 | 14.328 | 18.621 | 16.381 | 18.388 | 16.694 | 18.430 | 17.667 | 23.865 |
| `superview_pinhole_a2` | 8.183 | 8.512 | 7.678 | 7.163 | 7.063 | 7.938 | 6.900 | 8.166 | 7.139 | 8.455 | 7.897 | 8.880 |
| `superview_pinhole_a3` | 8.220 | 8.484 | 7.676 | 7.149 | 7.046 | 7.909 | 6.887 | 8.184 | 7.114 | 8.402 | 7.838 | 8.885 |
| `superview_fisheye_a2` | 7.823 | 8.269 | 7.524 | 7.055 | 6.907 | 7.772 | 6.607 | 8.145 | 7.197 | 8.695 | 7.645 | 8.712 |
| `superview_fisheye_a3` | 7.784 | 8.184 | 7.457 | 6.977 | 6.834 | 7.626 | 6.497 | 8.029 | 7.025 | 8.441 | 7.456 | 8.765 |
| `superview2d_pinhole` | 2.106 | 2.402 | 2.160 | 1.973 | 1.817 | 1.803 | 1.529 | 1.948 | 1.675 | 1.967 | 1.753 | 2.142 |

SuperView with fx != fy is not fitted: the horizontal focal length and the remap polynomial are exactly degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there. The effective central fx/fy of a SuperView model comes from its remap (a1*W/Ws).

## Fold stability of the selected model

| fold | fx | fy | cx | cy | k1 | k2 | a1 | a3 |
|---|---|---|---|---|---|---|---|---|
| within_2025-09-19_fold0 | 1448 | 1448 | 1028 | 747.7 | 0.02515 | 0.02663 | 0.7699 | 0.1025 |
| within_2025-09-19_fold1 | 1456 | 1456 | 1031 | 743.7 | 0.02526 | 0.02766 | 0.77 | 0.1027 |
| within_2025-09-19_fold2 | 1456 | 1456 | 1034 | 742.4 | 0.02686 | 0.02644 | 0.7699 | 0.1027 |
| within_2025-09-19_fold3 | 1454 | 1454 | 1042 | 728.4 | 0.02882 | 0.02528 | 0.77 | 0.1034 |
| within_2025-09-19_fold4 | 1424 | 1424 | 1036 | 756.1 | 0.03395 | 0.01949 | 0.7697 | 0.1032 |
| within_2025-09-22_fold0 | 1453 | 1453 | 1032 | 741.9 | 0.027 | 0.02569 | 0.7698 | 0.1029 |
| within_2025-09-22_fold1 | 1451 | 1451 | 1032 | 742.1 | 0.02661 | 0.02591 | 0.7698 | 0.1029 |
| within_2025-09-22_fold2 | 1453 | 1453 | 1033 | 742.2 | 0.02715 | 0.0259 | 0.7698 | 0.1028 |
| within_2025-09-22_fold3 | 1452 | 1452 | 1033 | 742.3 | 0.02714 | 0.02571 | 0.7698 | 0.1028 |
| within_2025-09-22_loco_GH011297 | 1452 | 1452 | 1033 | 742.8 | 0.02726 | 0.02569 | 0.7698 | 0.1028 |
| cross_train_2025-09-19_test_2025-09-22 | 1453 | 1453 | 1031 | 739.6 | 0.02623 | 0.02598 | 0.7698 | 0.1026 |
| cross_train_2025-09-22_test_2025-09-19 | 1459 | 1459 | 1101 | 762.1 | 0.05177 | 0.01566 | 0.7686 | 0.1028 |
| **final (all clips)** | 1452 | 1452 | 1033 | 742.8 | 0.02722 | 0.02571 | 0.7698 | 0.1029 |

## Coverage

- corner: 8/8 cells covered (100%), 134 corners
- left_right_edge: 28/28 cells covered (100%), 705 corners
- top_bottom_edge: 24/24 cells covered (100%), 805 corners
- central: 18/18 cells covered (100%), 1456 corners
- interior_other: 66/66 cells covered (100%), 3299 corners
- extent: u 6..2696, v 10..1507 px; corners within 5% of left/right edges: 248, of top/bottom: 391
- warnings: none

## Medium and port

- Model FOV (selected): h 74.39, v 59.62, d 86.46 deg.
- GPMF ZFOV 122.113 deg is the nominal in-air diagonal FOV. Snell for a flat port (n=1.333): 2*asin(sin(ZFOV/2)/n) = 82.1 deg.
- Ratio ZFOV / model diagonal = 1.412.
- Diagonal FOV per variant: `pinhole_k5` 44.9, `pinhole_k5_fxfy` 79.2, `fisheye_k4` 23.9, `fisheye_k4_fxfy` 75.3, `superview_pinhole_a2` 85.6, `superview_pinhole_a3` 85.2, `superview_fisheye_a2` 87.1, `superview_fisheye_a3` 86.6, `superview2d_pinhole` 86.5.

## Per-view residual structure (EIS check)

- Corner noise sigma 0.946 px; median per-view mean shift 0.099 px; views with shift > 3 sigma: 1%, rotation > 3 sigma: 12% (median |rot| 0.234 mrad), scale > 3 sigma: 2%.
- the free 6-dof board pose absorbs most of a per-frame rotation; what remains here is view-dependent structure beyond corner noise (EIS warp, rolling shutter, board shape or model error).

## Comparison with camera_params.json (3D-modelling tool, GH011326)

- 27 per-view pinhole intrinsics; median fx 283.5, fy 282.9, cx 259.3, cy 147.5 at an assumed width 518.7 px (2*cx; the resolution is not stored).
- Scaled to 2704 px: fx 1478, fy 1475 (width 518 would give 1480).
- This model's central focal: 1491 px (h), 1452 px (v); ratios ref/model: 0.991 (h), 1.016 (v).
- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.

## Best pinhole approximation (`pinhole` block of intrinsics.json)

- `pinhole_k5_fxfy` on all clips: train RMS 15.970 px; held-out within 15.968 px; FOV d 79.19 deg; fx/fy = 1.1117.

## QA material (for T2v)

- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).
- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.
- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.
- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.

## Detection

- Frame status counts: {'detected': 260, 'near_duplicate': 735, 'irregular_grid': 15, 'blurred': 1}.
- Pattern probe (largest pattern found on the 2 sharpest frames per clip): {'9x5': 3, '8x6': 19, '9x6': 3, '7x6': 7, '7x5': 4, '6x6': 3, '8x5': 7, '8x4': 1}.
- Grid sizes used: {'9x5': 11, '9x6': 51, '8x6': 34, '7x6': 13, '8x5': 10, '8x4': 4, '7x5': 6, '6x6': 2, '9x4': 4, '6x3': 1}.
- Corner-source check (generic-model median error): {'corners_sb': 0.6271182339635923, 'corners_subpix': 0.6809983494791901}.
- cv2.calibrateCamera diagnostic (pinhole k5 from fx=fy=1500, all views): RMS 13.36 px.
