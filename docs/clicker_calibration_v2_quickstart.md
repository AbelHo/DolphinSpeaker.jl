# Camera–hydrophone calibration v2: quickstart

How to calibrate a rig (camera + hydrophone/microphone array) and use the result. Works for any camera and
any array of 3 or more channels; GoPro + D3 rigs A and B are built-in presets. No AI is needed: everything
runs as code. The only person step is confirming the clicker in the review page. The optional AI pre-marking
can be switched off.

| You are… | Read |
|---|---|
| a biologist running a calibration | this page, then [`docs/calibrate_rig_biologist_guide.md`](../docs/calibrate_rig_biologist_guide.md) (one page, every screen) |
| installing it on a computer | [`tools/launchers/SETUP.md`](../tools/launchers/SETUP.md) |
| adding a new rig | [`docs/calibrate_rig_contract.md`](../docs/calibrate_rig_contract.md) §1 (`rig.json`) |
| a developer / command line | [`docs/calibrate_rig_driver.md`](../docs/calibrate_rig_driver.md) |
| looking for results, decisions, history | [`docs/clicker_calibration_v2_process.md`](../docs/clicker_calibration_v2_process.md) |
| picking up the work (state, decisions, open items) | `docs/clicker_calibration_v2_handoff.md` |

## 1. Record

Record each camera setting you will deploy in. **Current choice: Stabilisation Off on both rigs** (most
accurate on clean clicks: 1.4–1.5°), to be confirmed with the next Off session.

**Checkerboard** (underwater, same housing; one set per camera and setting):
- Hold the board still for ~3 s in every corner and edge region, including the **bottom third and the
  bottom corners** (the 2026-11-27 A boards missed those). All board corners must be in the picture.
- Add one slow sweep across the whole frame.
- Reference: what was missing for A is in [`calibration_runs/intrinsics/A/COVERAGE.md`](../calibration_runs/intrinsics/A/COVERAGE.md) (maps per mode,
  hatched cells = where to add board positions) and in the latest data check
  `$CALF_ROOT/upload/results/calibrate_rig_dev/t18_e2e/precheck/report.html` (board galleries).

**Clicker** (with the recorder; both rigs at the same time when possible):
- Hold the clicker still at many positions across the picture: top, bottom, left, right, corners, centre.
  Pause at each. Use 1–4 m distances, not only one.
- Fill the **top third** especially: in 2026-11-25 every session had no marked clicks there.
- Reference: the marked positions of the last sessions are in
  `$CALF_ROOT/upload/results/calibrate_rig_dev/precheck_demo/precheck_after_review/report.html` and
  `calibration_records/fit_reports/figures/results_frame_coverage.png`.
- If the camera records no sound, clap once in view at the start (and once at the end).

## 2. Start the app

Double-click **Calibration Assistant** (Linux `.desktop`, macOS `.command`, Windows `.bat`, in
[`tools/launchers/`](../tools/launchers/); setup in [`tools/launchers/SETUP.md`](../tools/launchers/SETUP.md)). It opens in the browser; nothing needs a terminal.

## 3. Check my data first

Choose the recording folders (any file types; folder names don't matter). Press **Check my data**. For
each camera setting you get a coverage map, galleries of every detected frame, and one verdict:
- **green, enough:** continue;
- **amber, probably enough:** the result may be provisional;
- **red, record more first:** it says exactly what to record.

Nothing is fitted or installed in this step.

## 4. Run, review, results

1. **Start / Continue.** The lens is measured from the checkerboards, then the clicker sessions are prepared.
2. **Review.** When asked, the review page opens. Click the clicker in each frame (drag sets the radius), or
   leave the frame unmarked if the clicker isn't there. Type your name and press **Finish review**.
   Optional: AI pre-marks (default codex terra, then claude haiku, then none) can be chosen or switched off
   in the AI settings.
3. **Continue.** The fit and checks run, and the profile is **installed automatically**:
   - *fitted* when it passes every check;
   - *provisional* (still usable, with a warning and the reasons) when it doesn't.

   Existing profiles are never overwritten.
4. **Results.** The final report shows the verdict per setting, the errors, the figures and what to record
   next. If the camera or hydrophones were moved, tick **Moved or re-mounted?** with the date on the rig
   screen before step 3.

## 5. Use it on recordings

The right profile is picked automatically from the camera, its setting and the recording date:
- GoPro + D3 (rigs A, B): `run_contiguous_folders_calibrated(folder, :A; res_dir)`;
- any rig: `run_contiguous_folders_calibrated_2_1(folder, "path/to/rig.json"; res_dir)`.

Outputs include `calibration_used.json` (which profile, and why) and a per-detection status with a reason
(e.g. `impossible_tdoa` = the delays fit no direction, usually an echo or noise).

## 6. Installed profiles today (2026-11-30)

| Rig | Setting | Profile | Status |
|---|---|---|---|
| A | HS Boost, 2025-09-01 → 2026-11-24 | `clicker_20260209_A_v2.json` (2025-09 board + Feb clicker) | fitted |
| A | Off / HS EIS / HS Boost, from 2026-11-25 | `clicker_20261125_A_*_v2.json` | provisional (board coverage LOW; see reasons in the registry) |
| B | HS EIS, 2026-02-01 → 2026-11-24 | `clicker_20260209_B_v2.json` | provisional (A's lens) |
| B | Off / HS EIS / HS Boost, from 2026-11-25 | `clicker_20261125_B_*_v2.json` | provisional (A's lens; B checkerboards pending) |

Registry: `src/clicker_calibration/calibrations/registry_v2.json` (+ `registry_v2_1.json` for new installs).

## 7. Notes

- Untested on Windows and macOS so far.
- On this lab computer only: heavy Julia runs are pinned to the E-cores (local CPU fault; see
  `calibration_runs/crash_probe/REPORT.md`). This is not part of the code.
