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
    provisional; same-campaign re-installs supersede their own entry) → S8 optional test run → S9 final report.
- **Generality.** Any camera, any array of ≥ 3 channels (`rig.json`), any audio format, three sync methods
  (camera audio, marked clap(s) with a drift prior, an offset).
- **Generic runtime.** `run_contiguous_folders_calibrated_2_1(folder, rig; res_dir)`, with per-detection
  status reasons.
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
- **AI pre-labels:** optional; default codex terra → claude haiku → manual; the user may choose harness, model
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

1. **In progress:** `cal2-t26-multitdoa-1130` (Sonnet/high) implements
   `reviews/plans/calibrate-rig-multitdoa-spotcheck-2026-11-30.md`:
   - the setter in `config.jl` (explicit, auto and `force=`);
   - `run_contiguous_folders_multitdoa_2` (drift-aware sync, exact frames, Impulse5/6 through the profile,
     multitdoa conventions, no joined or overlay video);
   - the dolphin spot check (~30 `Impulse6_srpPhat` detections, gallery, optional yes/no ticks), which replaces
     S8.

   On its DONE: verify the tests, commit by explicit paths, `sync`, then decide whether S8 turns on by default.
2. **Then:** a final code review of the turnkey + step 2 (the last plan item), before calling the process
   established.
3. **New recordings (the user):**
   - B checkerboards (Off, other modes if they will be used);
   - A Off/On checkerboards including the bottom third and middle-right;
   - one new **Off** clicker session with A+B together, covering the top third and corners at 1–4 m.

   Run them through the app. This gives B its own profiles, improves A Off, confirms Off, and gives the
   untouched test for the gate and the level flag (preregistration v8).
4. **Later or optional:**
   - the B remount date;
   - one small real AI pre-label test;
   - Windows/macOS runs (known risks: OpenCV with non-ASCII paths, `QUICK_COVERAGE.md` encoding, old
     `.venv/bin` defaults in `prepare_v2.jl`/`calibration_v2.jl`);
   - `brown_conrady` focal scaling for non-GoPro cameras (refused clearly today);
   - M3 offsets for arrays with N > 3 (diagnostic only);
   - the full test run peaks at 22–24 GB per 15-min recording;
   - the guide's screenshots predate the one-card checklist.
5. **Agents at hand-off:**
   - `cal2-t26-multitdoa-1130`: working.
   - `cal2-t3-fit-1116`: compacted; the fitter author; for the B refit.
   - `cal2-t15-driver-1129`: compacted; the driver author.
   - `cal2-t12-prep-1128`, `cal2-t16-app-1129`, `cal2-t17-accept-1129`, `cal2-t22-report-1129`: idle; their
     work is committed; close with `hagent close --check-safe NAME` when the user agrees.
   - `cal2-t25-syncdrift-1130`: the user's drift-study agent.
