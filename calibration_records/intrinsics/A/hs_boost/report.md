# Checkerboard intrinsics, device A, EIS mode HS Boost (GoPro HERO9, CASN C3441325988007)

Generated 2026-11-28T15:28:26 by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), EIS HS Boost, ZFOV 122.113.

## Summary

- **Selected model: `superview2d_pinhole`** (family `superview2d`). Held-out RMS 1.522 px (within-session whole-clip folds); train RMS 1.457 px (median 0.856 px).
- Best held-out variant: `superview2d_pinhole` at 1.522 px; within 5%: `superview2d_pinhole`.
- Contract-only selection: `superview_pinhole_a2` (held-out 6.047 px) -> written as `fallback_model`.
- Floor (model-free generic central camera, same folds): held-out 0.819 px within.
- FOV of the selected model: horizontal 71.38 deg, vertical 57.16 deg, diagonal 83.18 deg; effective central focal 1567.0 px (h) / 1520.0 px (v), **central fx/fy = 1.031** (reported, not tuned).
- **Medium verdict: `underwater_flat_port`.** Model diagonal 83.2 deg vs GPMF ZFOV 122.113 deg (in air); a flat port in water predicts 82.1 deg.
- Pattern: inner-corner winner [9, 6] (cols x rows); 68 views used, 3 rejected as outliers (per-view RMS of the generic central model > max(4 x median, 3 px); threshold 3.00 px). Corner source: `corners_sb`.
- Model-free check: a generic central camera (degree-5 pixel-to-ray polynomials) fits the kept views with median 0.512 px, p90 1.038 px, which bounds what any central lens model can reach on these corners.
- Robust loss: `soft_l1` with f_scale 1.0 px (scipy least_squares, trf). Each fit estimates the intrinsics plus a 6-dof pose for every view.

## Held-out selection (whole clips)

Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.

| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag / h / v FOV (deg) | f_h / f_v (px) | fx/fy |
|---|---|---|---|---|---|---|---|---|---|
| *floor: generic central (degree 5)* | model-free | 41 | 0.819 | nan | 0.578 | | | | |
| `pinhole_k5` | pinhole | 8 | 11.945 | nan | 6.556 | 10.983 | 40.4 / 33.9 / 23.6 | 3980.5 / 3980.8 | 1.000 |
| `pinhole_k5_fxfy` (comparison only) | pinhole | 9 | 12.262 | nan | 6.113 | 12.112 | 66.2 / 60.4 / 42.9 | 2057.5 / 1872.4 | 1.099 |
| `fisheye_k4` | fisheye | 7 | 12.691 | nan | 6.417 | 12.370 | 24.8 / 22.6 / 14.1 | 5922.1 / 5922.1 | 1.000 |
| `fisheye_k4_fxfy` (comparison only) | fisheye | 8 | 12.117 | nan | 6.002 | 12.053 | 63.0 / 57.3 / 40.5 | 2188.2 / 1993.0 | 1.098 |
| `superview_pinhole_a2` | superview/pinhole | 7 | 6.047 | nan | 3.709 | 5.935 | 80.3 / 70.2 / 52.5 | 1674.8 / 1575.6 | 1.063 |
| `superview_pinhole_a3` | superview/pinhole | 8 | 6.062 | nan | 3.725 | 5.933 | 79.8 / 69.9 / 52.2 | 1685.9 / 1586.9 | 1.062 |
| `superview_fisheye_a2` | superview/fisheye | 9 | 5.932 | nan | 3.409 | 5.847 | 86.4 / 75.2 / 56.5 | 1575.8 / 1481.9 | 1.063 |
| `superview_fisheye_a3` | superview/fisheye | 10 | 5.898 | nan | 3.341 | 5.815 | 86.1 / 75.1 / 56.3 | 1578.8 / 1490.0 | 1.060 |
| `superview2d_pinhole` (candidate) **selected** | superview2d/pinhole | 10 | 1.522 | nan | 0.910 | 1.457 | 83.2 / 71.4 / 57.2 | 1567.0 / 1520.0 | 1.031 |

Rule: primary score = pooled held-out RMS over the within-session whole-clip folds; pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye < superview2d, then fewer intrinsics) whose score is within 5% of the best, so superview2d (the 2-D dewarp candidate) is chosen only if it beats every contract family by more than 5% held-out; fx!=fy variants are comparison only; the generic central camera is the floor, not a candidate.

Folds: `within_2026-11-27_loco_GH012087` test=GH012087 (2 views); `within_2026-11-27_loco_GH012088` test=GH012088 (6 views); `within_2026-11-27_loco_GH012089` test=GH012089 (5 views); `within_2026-11-27_loco_GH012090` test=GH012090 (12 views); `within_2026-11-27_loco_GH012091` test=GH012091 (3 views); `within_2026-11-27_loco_GH012092` test=GH012092 (40 views)

Per-fold held-out RMS (px):

| variant | within_2026-11-27_loco_GH012087 | within_2026-11-27_loco_GH012088 | within_2026-11-27_loco_GH012089 | within_2026-11-27_loco_GH012090 | within_2026-11-27_loco_GH012091 | within_2026-11-27_loco_GH012092 |
|---|---|---|---|---|---|---|
| `pinhole_k5` | 10.438 | 15.054 | 6.863 | 13.846 | 13.662 | 10.973 |
| `pinhole_k5_fxfy` | 8.958 | 16.323 | 7.833 | 13.851 | 14.178 | 11.198 |
| `fisheye_k4` | 9.591 | 14.897 | 7.163 | 15.160 | 13.069 | 11.918 |
| `fisheye_k4_fxfy` | 10.077 | 16.002 | 7.699 | 13.429 | 14.167 | 11.132 |
| `superview_pinhole_a2` | 3.124 | 7.685 | 3.789 | 6.819 | 6.935 | 5.648 |
| `superview_pinhole_a3` | 3.114 | 7.692 | 3.776 | 6.850 | 6.940 | 5.663 |
| `superview_fisheye_a2` | 2.833 | 7.903 | 3.761 | 6.707 | 6.933 | 5.443 |
| `superview_fisheye_a3` | 2.794 | 7.901 | 3.807 | 6.729 | 6.832 | 5.385 |
| `superview2d_pinhole` | 1.257 | 2.187 | 1.073 | 1.626 | 1.625 | 1.386 |

SuperView with fx != fy is not fitted: the horizontal focal length and the remap polynomial are exactly degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there. The effective central fx/fy of a SuperView model comes from its remap (a1*W/Ws).

## Fold stability of the selected model

| fold | fx | fy | cx | cy | k1 | k2 | a1 | a3 |
|---|---|---|---|---|---|---|---|---|
| within_2026-11-27_loco_GH012087 | 1522 | 1522 | 1010 | 751.2 | 0.04945 | 0.03659 | 0.7726 | 0.0994 |
| within_2026-11-27_loco_GH012088 | 1551 | 1551 | 1005 | 749.3 | 0.0525 | 0.03972 | 0.7729 | 0.09839 |
| within_2026-11-27_loco_GH012089 | 1513 | 1513 | 1011 | 751.4 | 0.04835 | 0.03578 | 0.7724 | 0.09946 |
| within_2026-11-27_loco_GH012090 | 1463 | 1463 | 1019 | 746.6 | 0.05325 | 0.02865 | 0.7725 | 0.09833 |
| within_2026-11-27_loco_GH012091 | 1532 | 1532 | 1010 | 751 | 0.04825 | 0.04024 | 0.7728 | 0.09929 |
| within_2026-11-27_loco_GH012092 | 1567 | 1567 | 1001 | 747.3 | 0.04443 | 0.04157 | 0.7731 | 0.1021 |
| **final (all clips)** | 1520 | 1520 | 1010 | 751.4 | 0.04951 | 0.03653 | 0.7726 | 0.09925 |

## Coverage

- corner: 6/8 cells covered (75%), 25 corners
- left_right_edge: 28/28 cells covered (100%), 339 corners
- top_bottom_edge: 21/24 cells covered (88%), 216 corners
- central: 18/18 cells covered (100%), 885 corners
- interior_other: 66/66 cells covered (100%), 1807 corners
- extent: u 42..2695, v 7..1504 px; corners within 5% of left/right edges: 73, of top/bottom: 65
- warnings: none

## Medium and port

- Model FOV (selected): h 71.38, v 57.16, d 83.18 deg.
- GPMF ZFOV 122.113 deg is the nominal in-air diagonal FOV. Snell for a flat port (n=1.333): 2*asin(sin(ZFOV/2)/n) = 82.1 deg.
- Ratio ZFOV / model diagonal = 1.468.
- Diagonal FOV per variant: `pinhole_k5` 40.4, `pinhole_k5_fxfy` 66.2, `fisheye_k4` 24.8, `fisheye_k4_fxfy` 63.0, `superview_pinhole_a2` 80.3, `superview_pinhole_a3` 79.8, `superview_fisheye_a2` 86.4, `superview_fisheye_a3` 86.1, `superview2d_pinhole` 83.2.

## Per-view residual structure (EIS check)

- Corner noise sigma 0.727 px; median per-view mean shift 0.067 px; views with shift > 3 sigma: 1%, rotation > 3 sigma: 13% (median |rot| 0.119 mrad), scale > 3 sigma: 0%.
- the free 6-dof board pose absorbs most of a per-frame rotation; what remains here is view-dependent structure beyond corner noise (EIS warp, rolling shutter, board shape or model error).

## Comparison with camera_params.json (3D-modelling tool, GH011326)

- 27 per-view pinhole intrinsics; median fx 283.5, fy 282.9, cx 259.3, cy 147.5 at an assumed width 518.7 px (2*cx; the resolution is not stored).
- Scaled to 2704 px: fx 1478, fy 1475 (width 518 would give 1480).
- This model's central focal: 1567 px (h), 1520 px (v); ratios ref/model: 0.943 (h), 0.970 (v).
- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.

## Best pinhole approximation (`pinhole` block of intrinsics.json)

- `pinhole_k5_fxfy` on all clips: train RMS 12.112 px; held-out within 12.262 px; FOV d 66.21 deg; fx/fy = 1.0988.

## QA material (for T2v)

- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).
- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.
- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.
- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.

## Detection

- Frame status counts: {'near_duplicate': 272, 'irregular_grid': 10, 'detected': 100, 'blurred': 44}.
- Pattern probe (largest pattern found on the 2 sharpest frames per clip): {'9x4': 2, '9x6': 5, '4x4': 2, '5x4': 1, '9x5': 1, '5x5': 1}.
- Grid sizes used: {'9x4': 6, '9x6': 38, '8x6': 9, '7x5': 1, '7x4': 2, '6x5': 1, '6x4': 1, '9x3': 1, '9x5': 8, '8x5': 1}.
- Corner-source check (generic-model median error): {'corners_sb': 0.5242073470840429, 'corners_subpix': 0.5708733212836848}.
- cv2.calibrateCamera diagnostic (pinhole k5 from fx=fy=1500, all views): RMS 10.94 px.
