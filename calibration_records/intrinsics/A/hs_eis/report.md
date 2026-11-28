# Checkerboard intrinsics, device A, EIS mode HS EIS (GoPro HERO9, CASN C3441325988007)

Generated 2026-11-28T15:24:56 by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), EIS HS EIS, ZFOV 138.034.

## Summary

- **Selected model: `superview2d_pinhole`** (family `superview2d`). Held-out RMS 1.338 px (within-session whole-clip folds); train RMS 1.230 px (median 0.740 px).
- Best held-out variant: `superview2d_pinhole` at 1.338 px; within 5%: `superview2d_pinhole`.
- Contract-only selection: `superview_pinhole_a2` (held-out 5.581 px) -> written as `fallback_model`.
- Floor (model-free generic central camera, same folds): held-out 0.866 px within.
- FOV of the selected model: horizontal 78.33 deg, vertical 63.79 deg, diagonal 89.80 deg; effective central focal 1371.8 px (h) / 1333.1 px (v), **central fx/fy = 1.029** (reported, not tuned).
- **Medium verdict: `underwater_flat_port`.** Model diagonal 89.8 deg vs GPMF ZFOV 138.034 deg (in air); a flat port in water predicts 88.9 deg.
- Pattern: inner-corner winner [9, 6] (cols x rows); 61 views used, 0 rejected as outliers (per-view RMS of the generic central model > max(4 x median, 3 px); threshold 3.00 px). Corner source: `corners_sb`.
- Model-free check: a generic central camera (degree-5 pixel-to-ray polynomials) fits the kept views with median 0.468 px, p90 0.917 px, which bounds what any central lens model can reach on these corners.
- Robust loss: `soft_l1` with f_scale 1.0 px (scipy least_squares, trf). Each fit estimates the intrinsics plus a 6-dof pose for every view.

## Held-out selection (whole clips)

Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.

| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag / h / v FOV (deg) | f_h / f_v (px) | fx/fy |
|---|---|---|---|---|---|---|---|---|---|
| *floor: generic central (degree 5)* | model-free | 41 | 0.866 | nan | 0.602 | | | | |
| `pinhole_k5` | pinhole | 8 | 10.508 | nan | 6.044 | 9.287 | 33.9 / 28.6 / 20.7 | 4632.4 / 4632.9 | 1.000 |
| `pinhole_k5_fxfy` (comparison only) | pinhole | 9 | 10.701 | nan | 5.514 | 10.616 | 78.9 / 72.0 / 52.6 | 1660.2 / 1494.6 | 1.111 |
| `fisheye_k4` | fisheye | 7 | 10.758 | nan | 5.118 | 10.633 | 26.8 / 24.6 / 15.6 | 5345.1 / 5345.1 | 1.000 |
| `fisheye_k4_fxfy` (comparison only) | fisheye | 8 | 10.616 | nan | 5.094 | 10.517 | 66.2 / 60.4 / 43.2 | 2081.6 / 1877.7 | 1.109 |
| `superview_pinhole_a2` | superview/pinhole | 7 | 5.581 | nan | 4.088 | 5.216 | 83.1 / 73.0 / 55.1 | 1581.3 / 1488.8 | 1.062 |
| `superview_pinhole_a3` | superview/pinhole | 8 | 5.597 | nan | 4.074 | 5.217 | 81.4 / 71.8 / 54.0 | 1617.1 / 1525.2 | 1.060 |
| `superview_fisheye_a2` | superview/fisheye | 9 | 5.447 | nan | 3.901 | 5.169 | 85.2 / 74.4 / 56.3 | 1584.2 / 1485.6 | 1.066 |
| `superview_fisheye_a3` | superview/fisheye | 10 | 5.428 | nan | 3.931 | 5.144 | 84.5 / 74.2 / 55.8 | 1594.8 / 1502.4 | 1.061 |
| `superview2d_pinhole` (candidate) **selected** | superview2d/pinhole | 10 | 1.338 | nan | 0.831 | 1.230 | 89.8 / 78.3 / 63.8 | 1371.8 / 1333.1 | 1.029 |

Rule: primary score = pooled held-out RMS over the within-session whole-clip folds; pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye < superview2d, then fewer intrinsics) whose score is within 5% of the best, so superview2d (the 2-D dewarp candidate) is chosen only if it beats every contract family by more than 5% held-out; fx!=fy variants are comparison only; the generic central camera is the floor, not a candidate.

Folds: `within_2026-11-27_loco_GH012093` test=GH012093 (3 views); `within_2026-11-27_loco_GH012094` test=GH012094 (1 views); `within_2026-11-27_loco_GH012095` test=GH012095 (3 views); `within_2026-11-27_loco_GH012096` test=GH012096 (7 views); `within_2026-11-27_loco_GH012097` test=GH012097 (4 views); `within_2026-11-27_loco_GH012098` test=GH012098 (3 views); `within_2026-11-27_loco_GH012100` test=GH012100 (40 views)

Per-fold held-out RMS (px):

| variant | within_2026-11-27_loco_GH012093 | within_2026-11-27_loco_GH012094 | within_2026-11-27_loco_GH012095 | within_2026-11-27_loco_GH012096 | within_2026-11-27_loco_GH012097 | within_2026-11-27_loco_GH012098 | within_2026-11-27_loco_GH012100 |
|---|---|---|---|---|---|---|---|
| `pinhole_k5` | 10.255 | 11.074 | 8.200 | 13.962 | 11.807 | 10.531 | 9.877 |
| `pinhole_k5_fxfy` | 13.871 | 13.004 | 6.082 | 9.079 | 14.236 | 12.540 | 10.109 |
| `fisheye_k4` | 11.826 | 10.673 | 4.592 | 9.096 | 12.725 | 11.388 | 10.797 |
| `fisheye_k4_fxfy` | 13.402 | 12.467 | 6.414 | 9.186 | 14.220 | 12.216 | 10.056 |
| `superview_pinhole_a2` | 6.673 | 6.048 | 1.971 | 3.812 | 6.443 | 6.282 | 5.630 |
| `superview_pinhole_a3` | 6.789 | 6.114 | 1.928 | 3.734 | 6.558 | 6.316 | 5.631 |
| `superview_fisheye_a2` | 6.972 | 6.418 | 1.903 | 3.492 | 6.493 | 6.551 | 5.393 |
| `superview_fisheye_a3` | 7.024 | 6.531 | 1.996 | 3.563 | 6.525 | 6.570 | 5.341 |
| `superview2d_pinhole` | 1.500 | 1.414 | 0.853 | 1.121 | 1.459 | 1.683 | 1.323 |

SuperView with fx != fy is not fitted: the horizontal focal length and the remap polynomial are exactly degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there. The effective central fx/fy of a SuperView model comes from its remap (a1*W/Ws).

## Fold stability of the selected model

| fold | fx | fy | cx | cy | k1 | k2 | a1 | a3 |
|---|---|---|---|---|---|---|---|---|
| within_2026-11-27_loco_GH012093 | 1340 | 1340 | 998.8 | 734.7 | 0.03195 | 0.05304 | 0.771 | 0.0973 |
| within_2026-11-27_loco_GH012094 | 1319 | 1319 | 999.4 | 735.4 | 0.02953 | 0.0505 | 0.7709 | 0.09784 |
| within_2026-11-27_loco_GH012095 | 1326 | 1326 | 997.1 | 737.1 | 0.02922 | 0.05177 | 0.7707 | 0.09824 |
| within_2026-11-27_loco_GH012096 | 1325 | 1325 | 997.1 | 743 | 0.02882 | 0.051 | 0.7705 | 0.09779 |
| within_2026-11-27_loco_GH012097 | 1358 | 1358 | 997.8 | 732.7 | 0.0273 | 0.06065 | 0.7711 | 0.09804 |
| within_2026-11-27_loco_GH012098 | 1364 | 1364 | 996.2 | 735 | 0.02906 | 0.05958 | 0.7709 | 0.09765 |
| within_2026-11-27_loco_GH012100 | 1151 | 1151 | 990.2 | 717.6 | 0.03196 | 0.02663 | 0.771 | 0.103 |
| **final (all clips)** | 1334 | 1334 | 997.8 | 735.2 | 0.02985 | 0.05321 | 0.7708 | 0.09804 |

## Coverage

- corner: 5/8 cells covered (62%), 23 corners
- left_right_edge: 23/28 cells covered (82%), 292 corners
- top_bottom_edge: 18/24 cells covered (75%), 151 corners
- central: 18/18 cells covered (100%), 741 corners
- interior_other: 63/66 cells covered (95%), 1832 corners
- extent: u 14..2665, v 63..1386 px; corners within 5% of left/right edges: 56, of top/bottom: 10
- warnings: none

## Medium and port

- Model FOV (selected): h 78.33, v 63.79, d 89.80 deg.
- GPMF ZFOV 138.034 deg is the nominal in-air diagonal FOV. Snell for a flat port (n=1.333): 2*asin(sin(ZFOV/2)/n) = 88.9 deg.
- Ratio ZFOV / model diagonal = 1.537.
- Diagonal FOV per variant: `pinhole_k5` 33.9, `pinhole_k5_fxfy` 78.9, `fisheye_k4` 26.8, `fisheye_k4_fxfy` 66.2, `superview_pinhole_a2` 83.1, `superview_pinhole_a3` 81.4, `superview_fisheye_a2` 85.2, `superview_fisheye_a3` 84.5, `superview2d_pinhole` 89.8.

## Per-view residual structure (EIS check)

- Corner noise sigma 0.629 px; median per-view mean shift 0.051 px; views with shift > 3 sigma: 0%, rotation > 3 sigma: 5% (median |rot| 0.177 mrad), scale > 3 sigma: 3%.
- the free 6-dof board pose absorbs most of a per-frame rotation; what remains here is view-dependent structure beyond corner noise (EIS warp, rolling shutter, board shape or model error).

## Comparison with camera_params.json (3D-modelling tool, GH011326)

- 27 per-view pinhole intrinsics; median fx 283.5, fy 282.9, cx 259.3, cy 147.5 at an assumed width 518.7 px (2*cx; the resolution is not stored).
- Scaled to 2704 px: fx 1478, fy 1475 (width 518 would give 1480).
- This model's central focal: 1372 px (h), 1333 px (v); ratios ref/model: 1.078 (h), 1.106 (v).
- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.

## Best pinhole approximation (`pinhole` block of intrinsics.json)

- `pinhole_k5_fxfy` on all clips: train RMS 10.616 px; held-out within 10.701 px; FOV d 78.89 deg; fx/fy = 1.1108.

## QA material (for T2v)

- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).
- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.
- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.
- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.

## Detection

- Frame status counts: {'near_duplicate': 304, 'detected': 81, 'blurred': 65, 'irregular_grid': 58}.
- Pattern probe (largest pattern found on the 2 sharpest frames per clip): {'9x6': 10, '5x4': 2, '8x5': 2}.
- Grid sizes used: {'9x6': 42, '7x4': 2, '8x4': 1, '8x5': 2, '9x4': 2, '9x5': 1, '8x6': 6, '7x6': 3, '6x6': 2}.
- Corner-source check (generic-model median error): {'corners_sb': 0.46812004086331965, 'corners_subpix': 0.4958536780338571}.
- cv2.calibrateCamera diagnostic (pinhole k5 from fx=fy=1500, all views): RMS 11.27 px.
