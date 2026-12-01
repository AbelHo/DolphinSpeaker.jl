# Plan: calibrated multitdoa runner + dolphin spot check (replaces S8) — 2026-11-30

Status: **reviewed by the user (edits d0176d5) and the lead.** Owner: **a fresh claude sonnet / high agent**
(`cal2-t26-multitdoa-1130`). Most of the work is in the Julia runtime and the multitdoa code, not in T15's driver;
the driver part is documented in `docs/calibrate_rig_driver.md`. One agent does everything; small fixes go in any
of the files below, with no hand-offs.

## Goal

Test a new calibration where it matters: do the user's preferred localizations (`Impulse6_srpPhat`) land on
the dolphin in the video?
- Cheaply: minutes and a few GB, not 22 GB.
- With the calibrated pipeline the user actually uses (`run_contiguous_folders_multitdoa`).

This becomes the default S8 of the turnkey driver. The current full test run stays as an option.

## User decisions (2026-11-30)

- Use `run_contiguous_folders_multitdoa` (`src/run_multitdoa.jl`). It writes one overlay CSV per method
  (Impulse1–6, gated twins). The preferred method is **`Impulse6_srpPhat`**.
- **Device setup as in `src/run_syncVid.jl`:** a setter before the run (like `set_device__ophk_acoustic_D3()`),
  either explicit or automatic from the video metadata (hybrid).
- **Skip what the check doesn't need:** joining the video and wav files, and the other rendering (overlay
  video etc.). The CSVs feed the pixel overlay directly.
- **Spot check instead of a full run:** audio-only detection, then ~20–50 of the most likely dolphin
  detections, sampled evenly across time. Show the video frame with the localization dot for each, so a person
  can judge whether it is on a dolphin. Not a short excerpt: recordings start with set-up time.
- Replace S8 with this once it exists. S8 is optional and off by default meanwhile (commit 3189d37).

## Findings that shape the design (lead, from the code)

1. **Impulse5/6 bypass the calibration.** `process_detections_multitdoa` computes
   `px5/px6 = angle2px(tdoa2dir_ls(T, rx, fs), fov_angle)`. `tdoa2dir_ls` (`src/localization.jl`) does not
   consult the active clicker calibration, and it CLAMPS impossible delays onto the unit disk. v2 refuses
   those, with the reason `impossible_tdoa`. With a calibration active, Impulse1–4 (which go through
   `process_detections` → `tdoa2dir`) would be calibrated, and Impulse5/6 would not. The new code must send
   T5/T6 through the calibrated direction path (`calibrated_tdoa2dir` for `ClickerCalibration21` →
   `project_tdoas_2_1`), with per-click status reasons.
2. **Old sync and frames.** `run_contiguous_folders_multitdoa` uses `run_analysis_split_vidau`: a constant
   delay plus the joined video. That path is 1–2 frames late and ignores the 60–67 ppm clock drift (15–136 ms
   over a recording; `docs/sync_drift_study.md`). The new runner uses the drift-aware affine sync (with T12's
   drift prior, `fit_folder_sync_affine_2(...; rig=)`) and exact chapter-aware frames, as
   `run_contiguous_folders_2` / `run_contiguous_folders_calibrated_2_1` do.
3. **Three channels assumed.** `process_detections_multitdoa` errors unless there are exactly 3 hydrophones
   (its closure). First version: D3 rigs (A, B) fully. Other arrays get a plain refusal for the GCC closure
   gate. Use T20's `click_quality` for N≠3 if that is cheap; otherwise list it as open.
4. **Memory.** The 22–24 GB peak is the detection pipeline holding whole recordings. The spot check does not
   need every click. Measure peak RSS first. If it is still far above ~8 GB for a 15-min recording, add chunked
   processing (fixed-length audio blocks with overlap, detections merged by time) in the new runner only.

## Design

### 1. Setter (in `src/config.jl`, next to `set_device__ophk_acoustic_D3()`)

`config.jl` includes `clicker_calibration/preset_bridge.jl` on line 2, and through it T23's `preset_bridge_2_1.jl`,
so the setters are thin NEW functions in `config.jl` that call T23's code. Keep them small: the selection and
activation logic stays in the clicker-calibration files, where it is tested. `config.jl` is included several
times, so definitions only, with no top-level state that a re-include would reset (guard it like
`preset_bridge_2.jl` does). The existing `set_device__…` functions stay untouched.

- **Explicit:** `set_rig_calibration!(rig; calibration_path=:auto, recording=nothing, c_m_s=nothing, setting_id=nothing)`.
  - `rig` = a preset id (`:A`, `:B`, `"gopro_d3_A"`), a `rig.json` path or a Dict.
  - Activates the profile **persistently** (a global, like `set_device__…`) through T23's
    `_activate_clicker_calibration_2_1!`.
  - `calibration_path=:auto` selects with `select_profile_v2_1` when `recording` (a folder or video) is given,
    from its camera identity + setting + date.
- **Automatic:** `set_rig_calibration_auto!(folder)`.
  - Rig from the camera serial (`tools/media_identity.py` + rig presets), profile as above.
  - Prints what it chose and why, and writes it to `calibration_used.json` at run time.
- `clear_rig_calibration!()` and `current_rig_calibration()`.
- Refusals and warnings exactly as `select_profile_v2_1` gives them (plain language).
- **Bypass:** `force=true` uses the rig and the given `calibration_path` (or the auto-selected candidate) even when
  `select_profile_v2_1` refuses: outside the validity window, no unique match, an undeclared remount gap (e.g. B on
  2026-11-13). The override and the refusal text are recorded as a warning in `calibration_used.json`, and the run
  prints it. It never overrides a hard mismatch that would make the pixels wrong: frame size, sample rate,
  channel count, or a different camera serial than the profile.
- Usage, as in `run_syncVid.jl`:
  ```julia
  include("run_example.jl"); include("run_multitdoa_2.jl")
  set_rig_calibration_auto!(folder)                # or set_rig_calibration!(:A; recording=folder)
  res = run_contiguous_folders_multitdoa_2(folder; res_dir=res_dir)
  ```

### 2. Runner (new file `src/run_multitdoa_2.jl`; `run_multitdoa.jl` stays untouched)

`run_contiguous_folders_multitdoa_2(folder; res_dir, methods=MULTITDOA_VARIANTS, render=false, closure_max=1.0, max_parallel_files=nothing, kwargs...)`:
- **Requires an active rig calibration.** It refuses plainly otherwise, unless `uncalibrated=true` is passed
  explicitly.
- **Sync:** drift-aware affine (`fit_folder_sync_affine_2` with the rig), exact chapter frames. No joined
  video and no overlay video unless `render=true`. Otherwise follow the existing conventions of
  `run_contiguous_folders_multitdoa`: the same result folder layout and file names, the per-method webui CSVs, the
  combined audacity label files, and the summary table.
- **Per file:** `process_detections_multitdoa_2`.
  - Impulse1–4 as now (calibrated via the active calibration).
  - Impulse5/6 directions via the calibrated path (finding 1).
  - A per-click status reason (T17's `pixel_status_reasons_2` / spec §5.4).
  - Per-click quality kept for the spot check: closure, `click_quality`, received level, click-train id/size,
    time.
- **Output:**
  - the same per-method overlay CSVs and columns as `run_contiguous_folders_multitdoa` (`frame,px,py,radius,r,g,b,a,shape`);
  - `<method>_status.csv` (row, frame, time_s, status, quality…);
  - `calibration_used.json`, `sync_affine.json`, and the ffmpeg pins as T23 writes them.
- Keeps `run_memory_adaptive` for parallel files. Chunking only if finding 4 requires it.

### 3. Spot check (new functions in `tools/calibrate_rig_reports.py`, or a small new `tools/calibrate_rig_spotcheck.py`)

`spotcheck(res_dir, method="Impulse6_srpPhat", n=30, bins=15, out=None)`:
- **Pick by ACOUSTIC quality only, never by where the dot lands:**
  - status not `impossible_tdoa` / `nonfinite_*`. SRP-PHAT (Impulse6) always returns a feasible direction, so
    for it this filter removes nothing; use the gated twin's flag instead (GCC closure ≤ `closure_max`, as
    `Impulse6g_srpPhat-gated` does);
  - part of a click train;
  - high received level;
  - low closure / residual.

  Take the best ⌈n/bins⌉ per equal time bin, so the picks spread evenly across the recording and skip silent
  set-up periods. The rule goes in the report.
- **For each pick:**
  - extract that ONE video frame (ffmpeg seek to the exact frame time from the runner's frame mapping; no full
    decode);
  - draw the dot plus an uncertainty circle (from `angle_gain_deg_per_sample` × ~1 sample, through the lens);
  - add a caption with time, method and quality.
- **Picks whose dot falls outside the picture** are listed separately, with the counts ("n of N good
  detections land in the picture").
- **`spotcheck/index.html`:** a gallery with optional "On a dolphin? yes / no / can't tell" ticks, saved to
  `spotcheck/answers.json`. When answered, the final report shows the hit rate ("24 of 30 on a dolphin").
- **Runtime target:** ≤ 3 min plus the detection pass for a 15-min recording.

### 4. Driver and app

- **S8 becomes the spot check.** Driver option `smoke` = a dolphin recording folder (or `{rig_id: folder}`).
  - New options: `smoke_method` (default `Impulse6_srpPhat`), `smoke_n` (30), `smoke_mode` (`"spotcheck"`
    default | `"full"` = today's `run_contiguous_folders_calibrated_2_1`).
  - Without a folder S8 is skipped with a note, as now. Spot check cheap enough → consider turning S8 on by
    default when a non-clicker recording is among the inputs.
- **App, Results tab** ("Optional: test on a dolphin recording", added in 3189d37): runs the spot check and
  embeds its gallery with the ticks. The S9 report includes the gallery and the hit rate.
- **Docs:**
  - `docs/calibrate_rig_driver.md`;
  - quickstart §5 (using profiles: the setter and `run_contiguous_folders_multitdoa_2`);
  - the guide only if a screen changes.

## Validation

1. **D3 equivalence:** on Tutti 2026-11-13 A, the Impulse1 pixels of `run_contiguous_folders_multitdoa_2`
   equal T23's calibrated runner (`run_contiguous_folders_calibrated_2_1`), with the same profile, sync and
   frames. Statuses may only be more specific.
2. **Impulse6 through the calibrated path:** the same clicks as before, with directions now through the
   profile. Report how many move, by how much in pixels, and how many become `impossible_tdoa` instead of
   clamped.
3. **Spot check on Tutti 2026-11-13 A and B**, the in-water part (≈160–361 s): the galleries go to the lead.
   The user judges whether the dots are on the dolphin; nothing is decided automatically.
4. **Peak memory and wall time** for both runs, before/after (finding 4).
5. **Tests:**
   - synthetic: the 4-channel / non-GoPro fixtures from T21/T23, a refusal for N≠3 where the closure is
     needed, setter selection and refusal;
   - spot-check selection: time bins, independence of the landing point, the off-picture list;
   - the gallery and ticks;
   - all existing suites stay green.

## Rules (for the agent)

- No git (the lead commits).
- Functions that existed before 2026-11-16 (including `run_contiguous_folders_multitdoa`,
  `process_detections_multitdoa`, `tdoa2dir_ls`) stay untouched: new `_2` functions/files only.
- No AI annotation runs. Heavy Julia on this machine: prefix your own launches with `taskset -c 16-27`, one at
  a time (local note, never in code).
- Ask the lead before runs > 30 min. DONE with the validation table, the gallery paths, the files touched, and
  open issues.

## Out of scope

- Proving which TDOA method is best. The user's visual preference stands. The ticks give a first hit rate per
  method if wanted later.
- Chunked processing for every runner.
- Windows/macOS testing.
