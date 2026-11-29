# Plan: turnkey calibration driver `calibrate_rig` (2026-11-29, rev 3.1: +T23 generic runtime)

Lead: cal2-lead-1116. **Status: draft for user review. Do not spawn until approved.**

**Goal (user):** a reproducible, mostly code-driven calibration of **any camera + hydrophone/microphone
array rig**. It must work for any generic video and audio dataset, not only GoPro + D3. It must be usable by
a **non-technical biologist** who cannot use a CLI. People or AI only review a few steps. When data is
insufficient, it says exactly what is missing. Process notes stay in
`docs/clicker_calibration_v2_process.md`.

## User decisions (2026-11-29)
- **Generic rigs.** Any camera:
  - GoPro metadata is used when present, never required.
  - The array is any acoustic array of ≥ 3 channels, of any recorder and file format.
  - GoPro + D3 (rigs A, B) becomes one preset among others.
- **Auto-discovery.** Pass one or more folders or files; folder names do not matter.
  - Every valid media file counts, whatever its extension: classify by `ffprobe`. A real video stream
    (not cover art) means video; audio streams only means audio. Unreadable files are listed as
    skipped, with the reason.
  - A folder with video + audio is a clicker session; video only is a checkerboard.
- **AI pre-labelling is optional and ON by default.** If the user specifies nothing, the default chain is:
  1. codex, latest terra model, if codex is installed and logged in;
  2. otherwise claude code with haiku;
  3. otherwise straight to human review.

  The user can choose **their own coding-agent harness and model** (and effort), in the app (drop-down)
  and on the CLI (`--prelabel-harness`, `--prelabel-model`, `--prelabel-effort`).
  - Harnesses are listed in `tools/prelabel_harnesses.json`: codex, claude code, and a generic
    command-template entry for any other CLI agent, using placeholders for prompt, images, output path and
    model.
  - The choice is checked before use (installed, logged in, model accepted by a dry call). A failure falls
    back to manual review with a plain message.
  - The review UI opens automatically.
- **Pre-check before the full calibration (user request).** A "Check my data" mode runs on the
  checkerboard and clicker recordings without fitting anything. It shows:
  - **summary coverage plots**: detected checkerboard corners on the image grid; detected clicker
    positions on the image grid;
  - **every video's detected frames** (galleries: the board with its corners drawn; each clicker event
    frame with its estimated position marked), for the user to verify;
  - **where data is missing** (by setting, image region, distance, count);
  - **a recommendation**: *sufficient, proceed* / *marginal, proceed but the result may be provisional* /
    *insufficient, record more first*, with what to record.
- **Reports (user request).**
  - A coverage report: checkerboard and clicker.
  - Error plots with **directional arrows** (marked clicker → calibrated prediction; dashed when it leaves
    the panel), as in `calibration_records/fit_reports/figures/results_frame_coverage.png`.
  - A **final report with all the calibration results** of the campaign.
- **Install is always automatic.** Failing acceptance criteria → status `provisional`, with the reasons
  listed. **Never overwrite an existing profile file**: new files get a campaign-dated name and new
  registry entries. The one registry edit allowed: closing the `valid_until` of the previous open-ended
  entry for the same rig and mode, so that selection stays unique. Back the registry up first and log the
  change.

## What is D3/GoPro-specific today (to be generalised with new functions; v2.0 profiles stay valid)
| Area | Today | Generic replacement |
|---|---|---|
| Array geometry | fixed planar 3-sensor D3 (`clicker_geometry()`, checked in `calibration_v2.jl`, `physical_fit.jl`, `constrained_fit.jl`) | `rig.json` array block: N ≥ 3 sensors, positions in metres, recorder channel map, reference channel |
| Audio input | 5-channel integer WAV, channels 3–5, 192 kHz (`prepare_v2.jl`) | any ffmpeg-decodable file (WAV fast path kept); channels from the rig file; fs read from the file; multi-file/multi-recorder chapters |
| Direction from delays | planar disk test, front hemisphere | N-channel far-field least squares with a residual and validity test. Planar arrays keep the front-hemisphere assumption and the disk test; non-planar arrays give the full sphere. 2 channels or collinear arrays → refused, with a message. |
| Camera identity / mode | GPMF CASN, EISA, ZFOV | GPMF when present; otherwise container metadata (make, model, serial, resolution, fps, codec) via ffprobe, plus a user-named camera and setting. Stabilisation is assumed off unless the metadata says otherwise. |
| Lens | GoPro SuperView families + superview2d | the family is chosen from the checkerboard by held-out error, among pinhole + radial/tangential, fisheye (equidistant/Kannala–Brandt) and superview/superview2d; no SuperView assumption for other cameras |
| Sync | camera audio track ↔ recorder waveform correlation | the same when the camera records audio. Otherwise a marked sync event (clap or flash, picked in the UI) or a user-entered offset. Without any of these the driver refuses, explaining what to record. |
| Calibration source | clicker detection preset | band, threshold and inter-click spacing in the rig file, with defaults for the clicker. Other impulsive sources (pinger, tapping) are allowed. |
| Profile contract | schema 2.0 (D3 geometry fixed) | schema 2.1: geometry_m N×3 + channel map + array_id + camera identity block. A loader accepts 2.0 and 2.1; the runtime selects by rig identity. |

`rig.json` is written by a short wizard in the web app (pick a preset, or enter sensor positions and
channel map). The A/B presets are prefilled. It is stored with the campaign and copied into every
profile.

## Architecture
1. **Core** `tools/calibrate_rig.py`: Python API + a thin CLI. A resumable state machine over a work dir:
   - default `$CALF_ROOT/upload/results/calibrate_rig/<campaign>/`, never the repo (disk full) and never
     inside the source folders;
   - `state.json`;
   - `checklist.json`/`.md` (plain-language PASS/WARN/MISSING/FAIL items, each with "what to record
     next").
2. **Pre-check mode** (`Campaign.precheck()`; the app's "Check my data" button; nothing is fitted or
   installed):
   - **PC1 checkerboard.** Board detection on sampled frames of every checkerboard video (the existing
     `checkerboard_coverage_report.py quick` engine), producing:
     - the summary occupancy map per setting, with LOW regions hatched;
     - per-video galleries of detected frames with the corners drawn (and undetected samples greyed, so
       the user sees why);
     - per-region counts and distinct views;
     - the PASS/LOW verdict.
   - **PC2 clicker.**
     - Light preparation: generic audio decode, click detection, sync, event frames.
     - A rough position per event: the uncalibrated direction through the nominal or checkerboard lens and
       the rig's mount prior (or the previous profile), plus the visual screening (background difference)
       that says whether a clicker is likely visible.
     - Outputs:
       - the summary coverage map of estimated positions per setting;
       - a distance-spread proxy (click level);
       - counts after the acoustic quality gate;
       - per-video galleries of event frames with the estimated position circled, for the user to verify.
   - **PC3 recommendation.** Combines PC1, PC2 and the lessons in process doc §2 into one verdict per
     setting (sufficient / marginal / insufficient), with the missing regions, settings and counts and
     concrete recording instructions. Thresholds start from today's evidence:
     - board: the 9-region rule;
     - clicker: ≥ 6 of 9 regions, ≥ 50 gated events, events at ≥ 2 distances.
     The thresholds are written to the report so they can be tuned.
   - Shown as an HTML page in the app, and saved as `precheck/report.html` + PNGs.
3. **Stages** (idempotent; a rerun continues; PC1/PC2 outputs are reused):
   - S0 discover + identify (ffprobe; GPMF if present) and the rig file;
   - S1 checkerboard coverage (= PC1);
   - S2 intrinsics per (camera, setting), plus the image circle when the frame has black corners
     (detected, not assumed);
   - S3 prepare sessions (generic audio, channel map, sync method chosen per session) plus a **pre-fit
     event-coverage gate** (positions across image regions, distance spread, enough clean clicks,
     multi-rig match if available);
   - S4 AI pre-labels (optional chain);
   - S5 **human review**: the UI opens automatically; a "Finish review" button runs ingest;
   - S6 delay tables + gated constrained fit (N-channel);
   - S7 acceptance + auto-install;
   - S8 optional smoke run on one recording;
   - S9 **final report** (`report/index.html`, self-contained, offline, printable). Contents:
     - rig and data inventory (files used and skipped);
     - pre-check verdicts;
     - checkerboard coverage and lens results per setting (family chosen, held-out px error, residual map);
     - clicker coverage;
     - fit results per setting: error CDFs v2 vs the uncalibrated baseline, held-out vs all, the frame
       plot with directional error arrows, the acoustic-gate yield and the outlier tail;
     - acceptance verdict and installed profile (fitted or provisional, with reasons);
     - the smoke-run overlay frames;
     - what to record next.
4. **Front end** `tools/calibrate_rig_app.py`: a local web app (stdlib HTTP, 127.0.0.1) with a desktop
   launcher (Linux `.desktop`, macOS `.command`). Pages:
   - folder picker (server-side browser);
   - rig wizard;
   - **Check my data** (pre-check report and galleries);
   - AI pre-label settings (harness/model/effort, default chain shown);
   - start/resume;
   - live progress;
   - plain-language checklist;
   - review hand-off;
   - final report.
   Long stages go through `tools/run_clicker_job.py`. Nothing needs a terminal.
5. **Julia (new files only)**:
   - `array_model.jl`: rig/array spec, generic N-channel delays → direction, validity;
   - `calibration_v2_1.jl`: loader and validation for schema 2.1 (2.0 accepted);
   - generic fit entry `fit_constrained_v2_1_session`, wrapping the constrained fit with the array from
     the profile;
   - `prepare_generic.jl`: ffmpeg decode, channel map, configurable detection, sync methods;
   - `acceptance_v2.jl` and `install_v2.jl`;
   - the event-coverage gate;
   - pixel status reasons (`impossible_tdoa`, `behind_camera`, `outside_image_circle`, `outside_image`).
6. **Acoustic outlier tail (found 2026-11-29).** Even after the gate, 12–35% of clicks are > 15° off,
   for v2 and the uncalibrated baseline alike (multipath or echoes). The fit must stay robust to them,
   and deployment output needs a per-click quality flag usable with a single rig (closure/residual
   based). Evaluate on the existing sessions before the driver relies on it. The frame plot suggests
   most large errors point upward (surface reflections?); test that hypothesis.

## Acceptance criteria (draft, T3 to finalise and pre-register before use)
- Lens coverage PASS for the setting.
- Gated held-out (or leave-block-out) median < 3°.
- Beats the uncalibrated baseline on the same events.
- Clicks in at least 6 of the 9 image regions.
- Rotation within 2° of the rig's previous profile, unless a remount is declared.

Any failure → provisional, with the failing items in the registry entry and the checklist.

## Tasks, owners, model/effort
| Task | Owner | Model / effort | Depends on |
|---|---|---|---|
| T20 generic array + contract 2.1: `array_model.jl`, N-channel direction and validity, schema 2.1 loader, generic fit entry, runtime selection by rig identity; synthetic tests with a 4-channel non-planar array and a pinhole non-GoPro camera; D3 results must be bit-identical through the generic path | `cal2-t3-fit-1116` (idle, fitter author) | claude opus / xhigh | — |
| T21 generic prepare: ffmpeg decode for any audio format, rig channel map, configurable source detection, sync methods (camera audio / marked event / offset) with refusal messages; generic camera identity (ffprobe) beside GPMF | `cal2-t12-prep-1128` (idle, prepare_v2 author) | claude opus / high | T20 rig spec |
| T15 core driver: discovery (ffprobe, any extension), rig file, pre-check orchestration, S0–S9 state machine, checklist, CLI, tests on synthetic folders (generated with ffmpeg: a non-GoPro test video with audio + a 4-channel FLAC) | new `cal2-t15-driver-1129` | claude opus / high | T20/T21 interfaces |
| T16 front end + pre-label runner: web app, folder picker, rig wizard, Check-my-data page, progress, review hand-off (auto-open, Finish → ingest), report viewer, launchers; pre-label runner with the default codex terra → claude haiku → manual chain **and user-selected harness/model/effort** (`tools/prelabel_harnesses.json` incl. a generic command template; availability and model check, timeouts, fallback to manual on any failure) | new `cal2-t16-app-1129` | claude sonnet / high | T15 API |
| T17 acceptance criteria, pre-fit event-coverage gate, auto-install (never overwrite), pixel status reasons, single-rig outlier flag study, registry test tolerant of added profiles | new `cal2-t17-accept-1129` | claude opus / high | T20 |
| T22 pre-check + reports: PC1 galleries and coverage (extending `checkerboard_coverage_report.py`), PC2 clicker coverage from light prepare + rough positions + screening, galleries, PC3 recommendation verdicts and recording instructions; fit figures (CDFs, frame plot with directional arrows); S9 final HTML report | new `cal2-t22-report-1129` | claude sonnet / high (opus / high for PC3 thresholds if sonnet struggles) | T21 (light prepare), T17 (gate/criteria) |
| T23 generic runtime runner: `run_contiguous_folders_calibrated_2_1(folder, rig; ...)` for ordinary recordings of any rig: generic audio decode + channel map (T21), N-channel delays, `project_tdoas_2_1` (T20), `select_profile_v2_1`, drift-aware sync, NaN-safe overlay, status reasons (T17); the D3 path must reproduce the current runner's output | T21's agent after T21, or a new opus/high agent | claude opus / high | T20, T21, T17 status reasons |
| T18 integration: the whole driver on `clicker_20261125` + `checkerboard_20261127` (A) into a scratch registry, compared with the hand-made profiles; then the B checkerboard when it arrives | lead | — | T15–T17, T20–T23 |
| T19 biologist guide: one page with screens and what to record | T16 after T18 | sonnet / medium | T18 |

Order: T20 first (it fixes the rig spec). T21, T15 and T17 start once the rig spec is written (lead
reviews it). T22 starts with PC1 right away (checkerboard only, no dependency), then PC2/PC3 after T21.
T16 starts once the T15 API exists. **Milestone 1 = pre-check working on the A/B data and the B
checkerboard (next week)**, before the full suite.

## Interfaces fixed by the lead
- `rig.json` (`calibrate_rig/rig/1`):
  - `rig_id`, `camera {name, match: {casn?|make/model/serial?}, settings}`;
  - `array {sensors: [{id, position_m: [x,y,z], recorder_channel}], reference, recorder}`;
  - `source {kind, band_hz, threshold, min_spacing_s}`;
  - `sync {method: camera_audio|marked_event|offset}`;
  - `sound_speed_m_s`.
  - Frames: array x right, y up, z forward (as now).
- `calibrate_rig.py` API:
  - `discover(paths) -> Inventory`;
  - `open_campaign(work_dir, paths=None, rig=None, options=None)`;
  - `Campaign.status()`;
  - `Campaign.precheck(on_progress=cb) -> dict` (PC1–PC3; writes `precheck/report.html`, `precheck/verdict.json`: per setting `{verdict: sufficient|marginal|insufficient, missing: [...], instructions: [...]}`);
  - `Campaign.advance(until=None, on_progress=cb)` (runs until a person is needed or a stage fails);
  - `Campaign.checklist()` items `{id, stage, level, title, detail, action}`;
  - `Campaign.review_targets()`;
  - `Campaign.finish_review(session_dir, reviewer)`.
- Pre-label harness: `tools/prelabel_harnesses.json` entries `{id, label, detect_cmd, models_cmd?, default_model, run_template}`; campaign option `prelabel: {harness, model, effort} | "default" | "off"`.
- State: `state.json` (`calibrate_rig/1`). Stages are `S0_discover` … `S9_report`, each
  `{status: pending|running|needs_person|done|failed|skipped, started, finished, outputs, verdict, message}`.
- Julia entry for S6/S7: `tools/run_clicker_fit_install_v2.jl CONFIG.json`, which writes `fit/`,
  `acceptance.json` and `install.json`. The registry path is overridable (`CLICKER_REGISTRY_V2`), so tests
  never touch the installed registry.

## Rules for all agents
Common brief header (`calibration_runs/lead_notes/common.txt`): no git, new functions only (existing
functions untouched), read-only source data, large outputs outside the repo, DONE message to the lead.
