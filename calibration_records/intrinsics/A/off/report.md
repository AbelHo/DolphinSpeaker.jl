# Checkerboard intrinsics, device A, EIS mode Off (GoPro HERO9, CASN C3441325988007)

Generated 2026-11-28T15:26:50 by `tools/checkerboard_intrinsics.py` (task T2). Lens mode S (SuperView), EIS Off, ZFOV 148.277.

## Summary

- **Selected model: `superview2d_pinhole`** (family `superview2d`). Held-out RMS 1.387 px (within-session whole-clip folds); train RMS 1.251 px (median 0.687 px).
- Best held-out variant: `superview2d_pinhole` at 1.387 px; within 5%: `superview2d_pinhole`.
- Contract-only selection: `superview_pinhole_a2` (held-out 5.110 px) -> written as `fallback_model`.
- Floor (model-free generic central camera, same folds): held-out 1.141 px within.
- FOV of the selected model: horizontal 80.13 deg, vertical 65.52 deg, diagonal 91.06 deg; effective central focal 1325.7 px (h) / 1289.0 px (v), **central fx/fy = 1.028** (reported, not tuned).
- **Medium verdict: `underwater_flat_port`.** Model diagonal 91.1 deg vs GPMF ZFOV 148.277 deg (in air); a flat port in water predicts 92.4 deg.
- Pattern: inner-corner winner [9, 6] (cols x rows); 56 views used, 0 rejected as outliers (per-view RMS of the generic central model > max(4 x median, 3 px); threshold 3.00 px). Corner source: `corners_sb`.
- Model-free check: a generic central camera (degree-5 pixel-to-ray polynomials) fits the kept views with median 0.515 px, p90 0.978 px, which bounds what any central lens model can reach on these corners.
- Robust loss: `soft_l1` with f_scale 1.0 px (scipy least_squares, trf). Each fit estimates the intrinsics plus a 6-dof pose for every view.

## Held-out selection (whole clips)

Held-out views keep the fitted intrinsics fixed; only their 6-dof board poses are fitted. RMS is pooled over all held-out corners.

| variant | family | #intr | held-out RMS within (px) | held-out RMS cross (px) | median within (px) | train RMS final (px) | diag / h / v FOV (deg) | f_h / f_v (px) | fx/fy |
|---|---|---|---|---|---|---|---|---|---|
| *floor: generic central (degree 5)* | model-free | 41 | 1.141 | nan | 0.656 | | | | |
| `pinhole_k5` | pinhole | 8 | 672.377 | nan | 5.598 | 9.453 | 35.3 / 30.2 / 21.1 | 4411.4 / 4411.8 | 1.000 |
| `pinhole_k5_fxfy` (comparison only) | pinhole | 9 | 9.074 | nan | 4.412 | 8.832 | 57.4 / 52.5 / 37.4 | 2379.6 / 2160.3 | 1.102 |
| `fisheye_k4` | fisheye | 7 | 9.057 | nan | 5.292 | 8.942 | 22.1 / 20.2 / 12.7 | 6409.8 / 6409.8 | 1.000 |
| `fisheye_k4_fxfy` (comparison only) | fisheye | 8 | 9.061 | nan | 4.443 | 8.734 | 53.7 / 48.9 / 34.7 | 2579.2 / 2341.4 | 1.102 |
| `superview_pinhole_a2` | superview/pinhole | 7 | 5.110 | nan | 3.481 | 4.768 | 81.9 / 72.3 / 55.0 | 1599.5 / 1495.9 | 1.069 |
| `superview_pinhole_a3` | superview/pinhole | 8 | 5.145 | nan | 3.457 | 4.796 | 80.7 / 71.7 / 54.3 | 1617.6 / 1516.7 | 1.067 |
| `superview_fisheye_a2` | superview/fisheye | 9 | 5.010 | nan | 3.213 | 4.713 | 84.3 / 74.1 / 56.4 | 1582.4 / 1476.7 | 1.072 |
| `superview_fisheye_a3` | superview/fisheye | 10 | 5.031 | nan | 3.269 | 4.722 | 81.2 / 71.5 / 54.0 | 1655.3 / 1550.9 | 1.067 |
| `superview2d_pinhole` (candidate) **selected** | superview2d/pinhole | 10 | 1.387 | nan | 0.707 | 1.251 | 91.1 / 80.1 / 65.5 | 1325.7 / 1289.0 | 1.028 |

Rule: primary score = pooled held-out RMS over the within-session whole-clip folds; pick the simplest family (pinhole < fisheye < superview-pinhole < superview-fisheye < superview2d, then fewer intrinsics) whose score is within 5% of the best, so superview2d (the 2-D dewarp candidate) is chosen only if it beats every contract family by more than 5% held-out; fx!=fy variants are comparison only; the generic central camera is the floor, not a candidate.

Folds: `within_2026-11-27_loco_GH012101` test=GH012101 (4 views); `within_2026-11-27_loco_GH012102` test=GH012102 (3 views); `within_2026-11-27_loco_GH012103` test=GH012103 (2 views); `within_2026-11-27_loco_GH012104` test=GH012104 (3 views); `within_2026-11-27_loco_GH012107` test=GH012107 (4 views); `within_2026-11-27_loco_GH012108` test=GH012108 (40 views)

Per-fold held-out RMS (px):

| variant | within_2026-11-27_loco_GH012101 | within_2026-11-27_loco_GH012102 | within_2026-11-27_loco_GH012103 | within_2026-11-27_loco_GH012104 | within_2026-11-27_loco_GH012107 | within_2026-11-27_loco_GH012108 |
|---|---|---|---|---|---|---|
| `pinhole_k5` | 10.843 | 10.005 | 8.342 | 3207.869 | 10.219 | 9.176 |
| `pinhole_k5_fxfy` | 10.514 | 10.001 | 6.157 | 7.515 | 10.544 | 8.843 |
| `fisheye_k4` | 9.500 | 8.987 | 6.956 | 7.620 | 9.538 | 9.113 |
| `fisheye_k4_fxfy` | 10.313 | 9.879 | 6.304 | 7.610 | 10.147 | 8.899 |
| `superview_pinhole_a2` | 5.061 | 5.391 | 2.559 | 2.999 | 5.058 | 5.268 |
| `superview_pinhole_a3` | 5.153 | 5.462 | 2.480 | 2.908 | 5.121 | 5.298 |
| `superview_fisheye_a2` | 5.237 | 5.480 | 2.478 | 2.818 | 5.114 | 5.109 |
| `superview_fisheye_a3` | 5.223 | 5.534 | 2.513 | 2.939 | 5.143 | 5.127 |
| `superview2d_pinhole` | 1.056 | 1.316 | 0.820 | 0.902 | 1.359 | 1.466 |

SuperView with fx != fy is not fitted: the horizontal focal length and the remap polynomial are exactly degenerate (scaling fx by l and a_k by l^-k leaves the projection unchanged), so fx = fy is required there. The effective central fx/fy of a SuperView model comes from its remap (a1*W/Ws).

## Fold stability of the selected model

| fold | fx | fy | cx | cy | k1 | k2 | a1 | a3 |
|---|---|---|---|---|---|---|---|---|
| within_2026-11-27_loco_GH012101 | 1281 | 1281 | 1011 | 732.1 | 0.001764 | 0.07821 | 0.7706 | 0.1007 |
| within_2026-11-27_loco_GH012102 | 1281 | 1281 | 1010 | 731.5 | 0.001325 | 0.07862 | 0.7705 | 0.1006 |
| within_2026-11-27_loco_GH012103 | 1292 | 1292 | 1008 | 732.6 | 0.0008051 | 0.08212 | 0.7703 | 0.1014 |
| within_2026-11-27_loco_GH012104 | 1294 | 1294 | 1007 | 733.4 | 0.0004893 | 0.08249 | 0.7704 | 0.1011 |
| within_2026-11-27_loco_GH012107 | 1309 | 1309 | 1007 | 732.5 | -0.001637 | 0.08831 | 0.7707 | 0.1007 |
| within_2026-11-27_loco_GH012108 | 1290 | 1290 | 1006 | 712.2 | 0.0307 | 0.07959 | 0.7727 | 0.1026 |
| **final (all clips)** | 1290 | 1290 | 1008 | 731.8 | 0.001296 | 0.08153 | 0.7704 | 0.1011 |

## Coverage

- corner: 4/8 cells covered (50%), 24 corners
- left_right_edge: 23/28 cells covered (82%), 192 corners
- top_bottom_edge: 17/24 cells covered (71%), 242 corners
- central: 18/18 cells covered (100%), 655 corners
- interior_other: 66/66 cells covered (100%), 1710 corners
- extent: u 84..2669, v 6..1390 px; corners within 5% of left/right edges: 31, of top/bottom: 60
- warnings: none

## Medium and port

- Model FOV (selected): h 80.13, v 65.52, d 91.06 deg.
- GPMF ZFOV 148.277 deg is the nominal in-air diagonal FOV. Snell for a flat port (n=1.333): 2*asin(sin(ZFOV/2)/n) = 92.4 deg.
- Ratio ZFOV / model diagonal = 1.628.
- Diagonal FOV per variant: `pinhole_k5` 35.3, `pinhole_k5_fxfy` 57.4, `fisheye_k4` 22.1, `fisheye_k4_fxfy` 53.7, `superview_pinhole_a2` 81.9, `superview_pinhole_a3` 80.7, `superview_fisheye_a2` 84.3, `superview_fisheye_a3` 81.2, `superview2d_pinhole` 91.1.

## Per-view residual structure (EIS check)

- Corner noise sigma 0.584 px; median per-view mean shift 0.045 px; views with shift > 3 sigma: 2%, rotation > 3 sigma: 9% (median |rot| 0.208 mrad), scale > 3 sigma: 4%.
- the free 6-dof board pose absorbs most of a per-frame rotation; what remains here is view-dependent structure beyond corner noise (EIS warp, rolling shutter, board shape or model error).

## Comparison with camera_params.json (3D-modelling tool, GH011326)

- 27 per-view pinhole intrinsics; median fx 283.5, fy 282.9, cx 259.3, cy 147.5 at an assumed width 518.7 px (2*cx; the resolution is not stored).
- Scaled to 2704 px: fx 1478, fy 1475 (width 518 would give 1480).
- This model's central focal: 1326 px (h), 1289 px (v); ratios ref/model: 1.115 (h), 1.144 (v).
- camera_params.json has no distortion, so its single focal length is an average over the frame, not the central value; it is a sanity check only.

## Best pinhole approximation (`pinhole` block of intrinsics.json)

- `pinhole_k5_fxfy` on all clips: train RMS 8.832 px; held-out within 9.074 px; FOV d 57.36 deg; fx/fy = 1.1015.

## QA material (for T2v)

- `qa/contact_corners_*.jpg`: detected corners on sample views (red = first corner).
- `qa/coverage_map.png`: corner occupancy and scatter with the 15% edge bands.
- `qa/undistorted_*.jpg`: original | rectified by the selected model (red chords join the end corners of the outer board rows and columns, so the board lines should lie on them) | rectified by the pinhole approximation.
- `qa/residual_vectors_<variant>.png`, `qa/residual_field_<variant>.png`, `qa/residuals_<variant>.csv`, `qa/per_view_rms.csv`.

## Detection

- Frame status counts: {'near_duplicate': 231, 'detected': 80, 'blurred': 72, 'irregular_grid': 3, 'not_found': 5}.
- Pattern probe (largest pattern found on the 2 sharpest frames per clip): {'9x6': 6, '4x4': 1, '9x4': 1, '5x5': 1, '8x5': 1, '8x6': 2}.
- Grid sizes used: {'9x6': 40, '8x5': 2, '9x4': 2, '8x6': 8, '6x5': 1, '7x4': 1, '8x3': 1, '9x5': 1}.
- Corner-source check (generic-model median error): {'corners_sb': 0.5153852071138968, 'corners_subpix': 0.5348422595272346}.
- cv2.calibrateCamera diagnostic (pinhole k5 from fx=fy=1500, all views): RMS 7.70 px.
