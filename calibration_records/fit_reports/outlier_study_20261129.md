# Outlier study: the > 15° tail of gated clicks (2026-11-29, T17)

Pre-registration: `calibration_records/preregistration/preregistration_v7.json` (sha256 `e8377f37…b799`), frozen
before any feature was computed. Driver: `calibration_records/fit_drivers/outlier_study_20261129.jl`; figures:
`plot_outlier_study_20261129.py`. Per-click table and numbers: `calibration_runs/t17/outlier_study/{events.csv,summary.json}`.
No new data were recorded.

## In short

- **The large errors point upward, and only when the clicker is low in the picture.** 71 of 97 outliers (73%) put
  the sound above the marked clicker (p = 3·10⁻⁶; control clicks with 2–15° error: 46%). For a clicker in the
  bottom third of the picture, **54 of 54** outliers point up, in every mode. The median elevation error is +17°
  (+30° in the bottom third). This fits a surface reflection that the array hears as strongly as the direct sound.
- **The outliers are acoustic, not calibration errors:** 90 of the 97 are also > 15° off with the uncalibrated array.
- **Outliers are quiet clicks.** Received level separates them best (AUC 0.83). In the quietest third of the
  clicks, 56% are outliers, against 12% and 7% in the other two thirds.
- **No single-rig flag passes the pre-registered bar** ("separates": pooled AUC ≥ 0.75 and ≥ 0.70 in every
  left-out mode). Level comes closest, but it fails in Off (AUC 0.67), where the outliers are almost as loud as the
  good clicks. **No flag is recommended as a filter.** At most, level can be reported as a per-click confidence
  hint (below).

## Data and checks

385 gated, marked clicks from the six fits in `calibration_runs/clicker_20261125/constrained_v2_gated_r2`
(Off/On/Boost × A/B). An outlier is a click where the v2 deployment profile misses the marked clicker by more than
15°: 97 clicks (Off 11–14%, On 30–31%, Boost 30–32%). A and B clicks of one mode are the same clicks heard twice,
so they are not independent.

QA: the angles recomputed from the pixels through each profile's lens equal the fitter's `v2_deploy_angle_deg`
to 4·10⁻¹² ° (all six fits). No pixel had to use the fallback.

## (a) Error direction

![direction](figures/outlier_study_direction.png)

| group | n | prediction above the clicker | p (one-sided) | median elevation error | median abs. azimuth error |
|---|---|---|---|---|---|
| outliers (> 15°) | 97 | 71 (73%) | 2.7·10⁻⁶ | +17.0° | 13.4° |
| acoustic outliers (v2 and baseline > 15°) | 90 | 69 (77%) | 1.9·10⁻⁷ | +19.1° | 13.6° |
| control: 2° < error ≤ 15° | 95 | 44 (46%) | 0.79 | −0.4° | 2.0° |

By where the clicker is in the picture (outliers only):

| clicker in the picture | outliers | up |
|---|---|---|
| bottom third | 54 | **54 (100%)**: Off 13/13, On 19/19, Boost 22/22 |
| middle third | 40 | 16 (40%) |
| top third | 3 | 1 |

By received level (tertiles of all clicks; outliers only): low 48/72 up (67%), middle 14/16, high 9/9.
Per fit: Off A 7/7, Off B 7/8, On A 15/22, On B 12/17, Boost A 16/22, Boost B 14/21 up.

Interpretation:
- H1 (the errors point mostly upward) is supported.
- The bottom-third result is the strongest evidence for surface reflections. When the clicker is below the
  camera's line of sight (deeper, or closer to the array), the surface-reflected path arrives from well above it.
- The middle-third outliers are mixed. They partly come from a few time windows (Boost block 11 on both rigs:
  11 clicks). Echoes from other directions, or another sound source, may be at work there.
- **Limits:**
  - "Up" is the camera's up. The camera's tilt to gravity was not used.
  - Depth and range were not recorded, so the surface hypothesis is tested only indirectly, through the image row
    and the received level.
  - A direct test needs a session with the clicker depth and range written down. Alternatively, the GPMF gravity
    vector could give the true vertical.

## (b) Single-rig features

![features](figures/outlier_study_features.png)

AUC of outlier vs inlier, oriented so that 0.5 means no separation (LOMO = each mode left out in turn). "Flags at
10%" is the share of outliers flagged when at most 10% of inliers are flagged (all data).

| feature | pooled | A | B | LOMO Off / On / Boost | flags at 10% | separates? |
|---|---|---|---|---|---|---|
| received level (lower is worse) | **0.83** | 0.81 | 0.86 | 0.67 / 0.85 / 0.87 | 65% | no (Off < 0.70) |
| GCC vs SRP direction disagreement | 0.63 | 0.64 | 0.62 | 0.68 / 0.61 / 0.62 | 22% | no |
| grazing ray, \|uv\|² | 0.62 | 0.61 | 0.62 | 0.76 / 0.53 / 0.68 | 32% | no |
| \|GCC closure\| | 0.58 | 0.58 | 0.57 | 0.56 / 0.58 / 0.56 | 19% | no |
| angle gain (° per sample) | 0.56 | 0.53 | 0.59 | 0.70 / 0.56 / 0.56 | 23% | no |
| peak sharpness | 0.55 | 0.52 | 0.59 | 0.68 / 0.51 / 0.54 | 19% | no |
| minmax2 vs fit-estimator disagreement | 0.46 | 0.42 | 0.50 | 0.41 / 0.46 / 0.45 | n/a | no |
| echo ratio | 0.44 | 0.44 | 0.44 | 0.45 / 0.56 / 0.32 | 12% | no |

Notes on the features (no definitions were changed after the freeze):
- **Closure** is truncated: the gate already removed every click with closure ≥ 0.5 sample. Within the gated set it
  carries little information.
- **echo_ratio** did not work as defined. Its median is 0.93 for outliers and inliers alike: a 24-sample (0.125 ms)
  gap still falls inside the clicker's own ringing, so the "second arrival" is the click itself. This is a failed
  feature definition, not evidence against echoes. A fresh pre-registration would need a gap set from the
  clicker's measured pulse length, or a matched-filter arrival detector.
- **minmax2** gives an impossible ray for 54% of the gated clicks, so the minmax2 disagreement is mostly infinite
  and uninformative.
- The least-squares residual of T20's array model is zero by construction for the 3-sensor D3, so it could not be
  tested. It becomes available with four or more sensors.

## (c) Deployment flag

By the pre-registered rule, **no single-rig flag is recommended**. The best feature (received level) fails the
left-out-mode test in Off.

What can be used, as a **confidence hint, not a filter** (exploratory):
- **Level threshold.** Clicks with log10(peak envelope) < −3.71 flag 65% of outliers and 9.7% of inliers on these
  sessions (9.9% of the clean ≤ 5° clicks). Left-out-mode performance:

  | left-out mode | outliers flagged | inliers wrongly flagged |
  |---|---|---|
  | On | 77% | 17% |
  | Boost | 70% | 11% |
  | Off | 27% | 2% |

- **The threshold does not transfer.** The absolute level depends on the recorder gain, the clicker or dolphin
  source level and its beam direction. It would have to be relative (for example, to the session's median click
  level) and re-validated on an untouched session, under a new pre-registration (v8).
- **Two rigs remain the effective gate.** The cross-rig match is what made the gate work. With one rig, single
  clicks stay unreliable (12–35% beyond 15°), and results should be reported as medians or densities over many
  clicks, not as single-click positions.

What this means elsewhere:
- **Acceptance (`acceptance_v1`).** The held-out criteria use medians, which this tail does not move much. The
  anomaly-block fallback (both estimators > 15° in one block) matches the acoustic nature of the tail found here.
- **Recording advice for the clicker session** (already in the acceptance actions):
  - keep the clicker away from the surface and walls;
  - avoid long stretches with the clicker low in the picture at long range;
  - prefer loud clicks, at short range.
  The bottom-third result says the surface echo matters most there.

## Disclosure

Known before the freeze:
- the 12–35% tail (process doc §5);
- the upward impression from `results_frame_coverage.png` (the source of H1);
- each fit's summary metrics (from the acceptance step).

Deviations from v7: none. The two failed feature definitions (echo ratio, minmax2) are reported, not replaced. The
image-row and per-block breakdowns are descriptive, as pre-registered. The block-11 observation is post hoc.
