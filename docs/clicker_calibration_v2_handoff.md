# Camera–hydrophone calibration v2: hand-off (2026-11-30)

Wrap-up of the lead session that ran from 2026-11-16 to 2026-11-30: what was built, what was decided, where
everything lives, and what is still open. Start here, then use:
- `docs/clicker_calibration_v2_quickstart.md`: how to use it;
- `docs/clicker_calibration_v2_process.md`: results, history, change log;
- `docs/calibrate_rig_driver.md`: the driver API;
- `docs/calibrate_rig_contract.md`: rig file, profile and registry formats;
- `docs/calibrate_rig_biologist_guide.md`: the one-page user guide.

## 1. Where it started

`reviews/camera_calib_review_2026-11-15.md` showed the v1 clicker calibration was degenerate:
- delay offsets traded off against rotation, and the centre against the focal length;
- B collapsed to fy = 204 px.

The goal became:
- calibrations that work for rigs A and B on real recordings;
- in the end, a **reproducible, mostly code-driven, turnkey process for any new rig**, with exact feedback when
  data is insufficient.

Plans: `reviews/plans/read-reviews-camera-calib-review-2026-11-jaunty-nova.md` (v2),
`reviews/plans/calibrate-rig-turnkey-driver-2026-11-29.md` (turnkey),
`reviews/plans/calibrate-rig-multitdoa-spotcheck-2026-11-30.md` (in progress).

## 2. What exists now

**The physical model v2**:
- zero delay offsets, runtime sound speed, a robust rotation;
- a model ladder: M0 = rotation only, M1 = rotation + focal-length scale;
- pre-registered held-out selection (preregistrations v1–v7 in `calibration_records/preregistration/`).

**Lens.** GoPro SuperView needs the 2-D dewarp family `superview2d`, measured from checkerboards per
stabilisation mode (1.3–2.0 px held-out). The Off mode has a round image circle (r ≈ 1395 px); outside it
nothing is valid.

**Acoustic gate**: a click is used when heard by both rigs and GCC closure < 0.5 sample. Even after the gate,
12–35% of clicks are > 15° off for v2 and the uncalibrated baseline alike. These are acoustic outliers, mostly
pointing up (surface reflections?) — `calibration_records/fit_reports/outlier_study_20261129.md`.

**Installed profiles**: table in quickstart §6. Briefly:
- A HS Boost Sep-2025 → 2026-11-24: fitted (Feb session + 2025-09 board).
- The Nov-2026 A profiles: **provisional** (board coverage LOW). Still usable.
- All B profiles: provisional (A's lens; B checkerboards pending).

Registry: `src/clicker_calibration/calibrations/registry_v2.json` (1.0) + `registry_v2_1.json` (new installs).

**Turnkey system** (T15–T25):
- **App.** "Calibration Assistant": a local web app (`tools/calibrate_rig_app.py`, launchers in
  `tools/launchers/`).
- **Driver.** `tools/calibrate_rig.py`. Stages:
  - S0 discover → S1 "Check my data" (pre-check with galleries and verdicts) → S2 lens (+ image circle);
  - S3 prepare → S4 optional AI pre-marks → S5 human review (mark/unmark);
  - S6 fit + pre-registered acceptance (`acceptance_v1`) → S7 auto-install (never overwrites; failing checks →
    provisional; same-campaign re-installs supersede their own entry) → S8 optional dolphin spot check → S9 final
    report.
- **Generality.** Any camera, any array of ≥ 3 channels (`rig.json`), any audio format, three sync methods
  (camera audio, marked clap(s) with a drift prior, an offset).
- **Generic runtime.**
  - `run_contiguous_folders_calibrated_2_1(folder, rig; res_dir)`, with per-detection status reasons;
  - the user's multitdoa workflow, calibrated: `set_rig_calibration_auto!(folder)`, then
    `run_contiguous_folders_multitdoa_2(folder; res_dir)` (quickstart §5).
- **End-to-end verified on the real A/B data** (T18). It reproduces the hand-made lenses, events, fits (rotation
  within 0.018°) and verdicts. Report: `calibration_records/fit_reports/t18_turnkey_e2e_20261130.md`.
- **Speed** (T25): one configuration 119 → 21.8 min; the full A/B campaign 94 → 56 min.
- **Defaults since 2026-11-30:**
  - checkerboard detection runs one fresh process per frame (bit-identical runs, ~3% slower;
    `--shared-board-detection` restores the old pool);
  - S8 is off unless a dolphin recording is given.
- **Tests:** `test/clicker_calibration/runtests_v2.jl` (Julia, ~67k checks),
  `test/clicker_calibration/run_v2_python_tests.sh`, `tools/test_calibrate_rig*.py`, `test/calibrate_rig/`.

**Clock drift study** (another session, committed): recorder–GoPro drift is +60…+67 ppm and stable per rig. A
per-recording affine sync is within ¼ frame; the old constant delay is wrong by 1–8 frames.
`docs/sync_drift_study.md`.

## 3. User decisions (chronological, still in force)

- **Review = mark or unmark the clicker only.** Medium is an optional note, never used for fitting.
- **Install A now; B is provisional** until its checkerboards exist.
- **B remount: unknown.** The user will investigate another day (B's Feb→Nov rotation differs by 3.1–3.6°).
- **The end user is a non-technical biologist:** a web app, no CLI, plain language, the review UI opens
  automatically.
- **Turnkey:**
  - auto-discovery (any media extension, via ffprobe);
  - generic rigs;
  - "Check my data" before the full suite;
  - a final report;
  - automatic install that never overwrites (failing checks → provisional, but usable).
- **AI pre-labels:** optional and OFF by default (since 2026-12-07); when chosen: codex terra → claude haiku → manual; the user may choose harness, model
  and effort. **No real AI annotation runs for testing** (token cost); not today either.
- **Must run on Linux, macOS and Windows** (only Linux is tested so far — fine for now).
- **The Nov-2026 A profiles are marked provisional** per acceptance_v1 (files unchanged, still selectable).
- **Deployment mode: Stabilisation Off on both rigs**, to be confirmed with a new Off session.
- **Reproducible board detection is the default;** shared workers stay as an option.
- **The results folder is chosen in the app** (default `~/CalibrationAssistant/calibrations` when `CALF_ROOT` is
  unset).
- **S8:** no short-excerpt test (recordings start with set-up time). It is replaced by the multitdoa spot check
  (in progress, §5). Meanwhile S8 is optional and off.
- **The machine freezes were local CPU hardware (i7-14700K machine-check errors), not code.** Code stays general
  and uses all cores. Only agents running heavy Julia on this machine prefix `taskset -c 16-27`.
  `calibration_runs/crash_probe/REPORT.md`. The user's fix: BIOS update + Intel Default Settings.

## 4. Working conventions (for the next lead or agent)

- **Git:**
  - commit only this work, by explicit paths;
  - never stage others' pending files (`.CondaPkg/meta`, `.gitignore`, `docs/error.log`, `src/run_hydromoth.jl`,
    `src/run_syncVid.jl`, `scripts/`, `tools/clicktrain_agent_template/`, other sessions' `sync_drift_*`);
  - agents never use git;
  - **run `sync` after every commit** (a crash once wiped a fresh commit);
  - `.gitattributes`: Windows scripts keep CRLF, JPEGs are binary.
- **Existing functions** that predate 2026-11-16 are never edited: new `*_2` copies.
- **Agents (Herdr):**
  - at most 2 Opus + 3 Sonnet working at once;
  - a model and effort per task in every plan;
  - small fixes are done by whoever finds them, with no hand-offs;
  - before a NEW task, `/compact` an agent with a large context (send the raw `herdr agent prompt NAME "/compact"`)
    or start a fresh one;
  - briefs live in files (`calibration_runs/lead_notes/*.txt`);
  - the shared rules are in `calibration_runs/lead_notes/common.txt`.
- **Questions to the user** go through the question tool or the Telegram skill, never buried in a long reply.
- **hagent:**
  - the lead's Herdr name can be lost after a restart; restore it with
    `herdr agent rename "$HERDR_PANE_ID" cal2-lead-1116`;
  - a patched hagent (state dir independent of the current folder; name restore; send retry) is in
    `ai_coder_stuff/.claude/skills/herdr-agent/hagent`, for the user to install;
  - until it is installed, run hagent from the repo root.
- **Data:**
  - the calf root moves between mounts (`$CALF_ROOT`, now `/media/spin/anas2/data/calf`);
  - source data is read-only;
  - large outputs go under `$CALF_ROOT/upload/results/calibrate_rig_dev/`, not the repo (disk nearly full).

## 5. Open items and next steps

1. **Done (T26, 2026-11-30):** `reviews/plans/calibrate-rig-multitdoa-spotcheck-2026-11-30.md`.
   - **Setters** in `config.jl`: `set_rig_calibration!` (explicit, `force=`), `set_rig_calibration_auto!`,
     `clear_rig_calibration!`, `current_rig_calibration`; the logic is in
     `src/clicker_calibration/rig_setter_2_1.jl`.
   - **`run_contiguous_folders_multitdoa_2`** (`src/run_multitdoa_2.jl`): affine sync, exact frames, Impulse5/6
     through the profile, `<method>_status.csv`, no video work unless `render=true`. Long plain-WAV files run in
     3-minute blocks, with one click threshold per file.
   - **The S8 spot check** (`tools/calibrate_rig_spotcheck.py`): the default S8 mode, still off unless a recording
     is given. Option `smoke_force` and an app checkbox were added beyond the plan.
   - **Validation, Tutti 2026-11-13:**
     - Impulse1 equals T23's runner (17355/17355 rows; the blocks are identical to whole files).
     - Impulse5/6 move by a median of 37–52 px.
     - About 210 T5 clicks per rig become `impossible_tdoa` instead of being clamped.
     - Before → after: about 3 min and 12 GB whole-file; the 3-min blocks take 8.3 GB.
     - Galleries: `$CALF_ROOT/upload/results/calibrate_rig_dev/t26_multitdoa/blocks/{A,B}/spotcheck/index.html`.
       The user still has to judge them; no hit rate was decided.
   - **Open from T26:**
     - N ≠ 3 arrays have no closure gate (the gated methods are refused);
     - a pre-existing `process_detections` BoundsError (tonal clip past the end of a file; the blocks avoid it);
     - off-picture pixels can be huge in the CSVs;
     - picks can fall where the camera is above water;
     - the new Results card has not been looked at in a browser.
2. **S8 stays off by default** (user, 2026-12-01): it needs a dolphin recording picked on the Results tab.
3. **Final code review done** (T27, codex gpt-6.2-sol/xhigh): `reviews/calibrate_rig_review_2026-12-01.md`, 1 critical,
   21 important, 3 minor.
   - Groups A + C (18 findings: affect A/B use or a fresh install; hardening) were fixed by T28 (claude opus/high,
     2026-12-01), each with a test: registry lock + one atomic replace per registry file, source fingerprints in
     stage keys, content-keyed fit/acceptance/install resume, exact-PTS frames and sample-based file starts in the
     multitdoa runner, per-chapter setting checks, unique campaign/recording ids, per-rig validity dates, a
     separate origin for campaign pages. Tutti A: every filmed row keeps its frame.
   - Group B (the generic-rig promise: I03, I05, I06, I08, I12, I21, M02, plus T28's leftovers) is the draft plan
     `reviews/plans/calibrate-rig-generic-rigs-2026-12-01.md`, to finish before a non-D3 or non-GoPro rig is
     calibrated.
4. **New recordings (the user):**
   - B checkerboards (Off, other modes if they will be used);
   - A Off/On checkerboards including the bottom third and middle-right;
   - one new **Off** clicker session with A+B together, covering the top third and corners at 1–4 m.

   Run them through the app. This gives B its own profiles, improves A Off, confirms Off, and gives the
   untouched test for the gate and the level flag (preregistration v8).
5. **Later or optional:**
   - the B remount date;
   - one small real AI pre-label test;
   - Windows/macOS runs (known risks: OpenCV with non-ASCII paths, `QUICK_COVERAGE.md` encoding, old
     `.venv/bin` defaults in `prepare_v2.jl`/`calibration_v2.jl`);
   - `brown_conrady` focal scaling for non-GoPro cameras (refused clearly today);
   - M3 offsets for arrays with N > 3 (diagnostic only);
   - the full test run peaks at 22–24 GB per 15-min recording;
   - the guide's screenshots predate the one-card checklist.
6. **Agents at hand-off:**
   - `cal2-t3-fit-1116`: compacted; the fitter author; for the B refit.
   - `cal2-t15-driver-1129`: compacted; the driver author.
   - Closed 2026-12-01 (work committed): T12, T16, T17, T22, T26, T27, T28.
   - `cal2-t25-syncdrift-1130`: the user's drift-study agent.

## 7. Old device (2026-12-07, done; provisional)

Plan `reviews/plans/calibrate-rig-generic-rigs-2026-12-01.md` phase 2, rig `rigs/calf_hk_old.json` (IP camera 3840x2160
20 fps + NI recorder 500 kHz, calf_hk 0.4 m triangle, ch4 sync bursts).
- **Sync:** matched filter on the start (3 kHz) and end (2 kHz) bursts, per recording pair (protocol generic_v4,
  e2cf3b3); it agrees with the sync agent's `scripts/flac_video_sync_drift.py` to 0.0005 ms. Drift is per campaign
  (2023-10-06 clicker +20.8 ppm; 2025-10-06 -38..-59 ppm).
- **Picture lag:** the IP camera's picture lags its own audio; the rig declares +0.207 s (SD 0.027 s, measured on the
  2018 sync_test IP camera by the sync agent). The clicker data could not pin it down (flat criterion, estimate 0 ms),
  so the prior is used and the profile is provisional (v4 rule).
- **Lens:** brown_conrady fx != fy (generic_v2), 2.74 px held-out; board misses the bottom-left.
- **Profile:** `calf_hk_old__uhd_20__20231006__r2.json`, PROVISIONAL: held-out 2.32 deg vs uncalibrated 2.17 deg
  (28 clicks). Installed files in `src/clicker_calibration/calibrations/` are untracked (the user decides).
- **Comparison** (same 28 held-out clicks, median / within 5 deg): old `process_folder` Impulse2 4.75/57%; new
  method without profile Impulse5 4.33/54%; with profile Impulse2 2.39/79%, Impulse6 2.94/82%. The gain comes mostly
  from the measured lens and the sync, not from the clicker rotation fit.
- **Dolphin spot check** (2025 Old_device, six pairs): 15 of 30 picks in the picture; the lead's impression: only
  about 4 on a dolphin, the rest in open water. Not yet judged by the user. Gallery:
  `$CALF_ROOT/upload/results/calibrate_rig_dev/t29_old/campaign/smoke/calf_hk_old__d97d11d906/spotcheck/index.html`.
- **Open:** the 20-s pair 14.58.00 fails in the runner (BoundsError in the pre-2026-11-16 `extract_clips` when a file
  has no click; needs a guard in the new runner); runtime Impulse5 vs fit prediction ~53 px; the report could not read
  driver fit results before 92b2d1b (fixed).
- Details: `calibration_runs/lead_notes/t29_phase2_handoff.md` (local), `<t29_old>/compare_v4/comparison_v4.md`.

## 8. New boards and clickers, merged fits (2026-12-07, waiting for the user's review)

- **Boards** (5815611; `calibration_records/fit_reports/t30_boards_20261207.md`):
  - dense scan, partial boards and a smart view picker are the driver default;
  - B's own lenses: Off 1.46 px, HS EIS 1.40 px. B's focal length is 6% longer than A's, so B's profiles need a refit;
  - A Off 1.49 px, with the bottom row covered.
  - The user's earlier "0 usable pictures" was a CPU fault (kernel core_id 24 = CPUs 12-13) that killed the worker
    pool. The pool now retries.
- **Clicker 2026-12-03** (4633a2a; `.../t30_clicker_20261207.md`):
  - A+B Off/Off and A Boost + B On, prepared in `$CALF_ROOT/upload/results/calibrate_rig_dev/t30_clicker/campaign`;
  - the A/B offset search was widened to 60 s (12-03: 2.19 s).
- **Merged fits** (a2e3851 v8 merge rules, 2c35dd1 code; `.../t30_merge_20261207.md`):
  - one rotation per (rig, setting) from 2026-11-25 + 2026-12-03, with per-session held-out, mount check and transfer test;
  - partner rig by simultaneous recording;
  - review scope (everything / gated) chosen in the app per campaign or recording.
  - The 11-25 sessions are the campaign's `extra_sessions`.
- **Done 2026-12-07:** the user reviewed (gated scope, no AI); merged fits installed and committed (c20d2bf):
  B off FITTED (M1, 1.81 deg held-out), B hs_eis FITTED (2.63), A off provisional (1.76), A hs_boost provisional
  (2.32, not better than uncalibrated). Transfer analysis and the focal-bounds bug fix (ac45ecf):
  `calibration_records/fit_reports/t30_transfer_20261207.md`. Registry tests now read a committed snapshot (8b1b173).
  Profile table: quickstart §6.

## 9. FOLLOW-UP when new checkerboard data arrive (agreed 2026-12-07)

**Why:** the clicks and the board lenses disagree on the focal length (B Off +11%, B On +4%; A Boost board focal 1520 vs 1601
px from the same clips), see `calibration_records/fit_reports/t30_transfer_20261207.md`. The lens tool's own check flags B Off
(diagonal FOV 88.8 deg vs about 92.4 expected). 103 of B Off's 115 views came from 2 of its 11 clips, probably a narrow
range of board angles. Square-on boards pin the distortion; only tilted boards pin the focal length.

**Recording routine** (B Off first; also A Boost; A Off bottom-right; B On optional), per setting:
- Same camera, setting, housing, underwater. The board is flat and rigid, with no glare.
- Distances: mostly 0.7-1.5 m (board about 1/4-1/2 of the picture width) plus a few at 2 m or more.
- 9 positions: centre, 4 corners, 4 edge middles (Off mode: inside the round picture).
- At each position, hold still 2-3 s for each pose:
  - square-on;
  - top edge away, then bottom edge away (30-45 deg);
  - left edge away, then right edge away (30-45 deg);
  - optionally a diagonal (one corner away).
- At a couple of positions, also turn the board 30-45 deg within its own plane.
- Keep all board corners visible where possible.
- About 45 poses, about 5 min per setting; one or several clips.

**Then:**
- Run S1/S2 (dense scan).
- Check that the board focal agrees with the clicks (B Off clicks: about 1230 px) and that the medium check passes.
- Rerun the merged fits.

**Optional tool addition (offered, not decided):** a data-check item that reports the spread of board tilts per setting and
warns when tilted views are missing.

**Not agreed:** a lens amendment "always refine the focal from the clicks (M1)". Discuss with the user before writing it. M1 already
competes under the current rule (after the `_cf_focal_bounds_2` fix).
