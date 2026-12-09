# Overlay colour bands (`rgb_bands`) as a per-device analysis setting

Saved to `reviews/plans/rgb-bands-analysis-setting-2026-12-10.md` on approval.

## Context
Overlay dots are coloured from three frequency bands (R, G, B).
- **Fixed in code.** The bands are hard-coded in `process_detections` (`src/aspod.jl:217` clicks, `:280` and `:333` whistles). The `rgb_bands` global that `set_device__ophk_acoustic_D3` sets (`config.jl:195`) was never used.
- **Old device.** It records at 500 kHz with click energy up to about 150 kHz, but every band above 96 kHz was ignored.
- **The notebook.** `tools/analysis/rgb_bands_click_colours.ipynb` shows the spectra and colours.
- **Out of scope.** The bands are a downstream analysis setting, not calibration: rig and profile JSON files are not touched.

Agreed values:
| Device (rig id) | Click bands `rgb_bands` | Whistle bands `rgb_bands_tonal` |
|---|---|---|
| A `gopro_d3_A`, B `gopro_d3_B` | 1–30 / 30–60 / 60–96 kHz (as today) | not set = same as `rgb_bands` |
| Old `calf_hk_old` | 1–30 / 30–60 / 60–160 kHz | not set = same as `rgb_bands` |

Most specific wins:
1. the runner keyword;
2. a global you set yourself after the setter;
3. the per-rig table applied by `set_rig_calibration!`;
4. the `config.jl` default.

Option 2 (a separate analysis-settings file) is KIV; see the end of this plan.

## Changes

1. **`src/config.jl`: defaults and the per-rig table.**
   - Next to `OVERLAY_RADIUS`, replacing the commented line 60:
     - `rgb_bands = [[1000,30000],[30000,60000],[60000,96000]]`;
     - `rgb_bands_tonal = nothing` (nothing = use `rgb_bands`).
   - `ANALYSIS_SETTINGS_BY_RIG = Dict(rig_id => (; rgb_bands=..., ...))` with the three entries above. A, B and Old are written out, even where they equal the default.
   - The table is meant to take more analysis settings later.
   - **Device setters** (user-approved edits):
     - `set_device__ophk_acoustic_D3` keeps its line 195;
     - `set_device__calf_hk` gets `global rgb_bands = [[1000,30000],[30000,60000],[60000,160000]]`.
     - Other setters are unchanged: they keep whatever is set.
   - **`set_rig_calibration!` wrapper:**
     - after `_set_rig_calibration!` returns, look up the rig id and set each listed global from the table;
     - print one line, e.g. "colour bands for calf_hk_old: …";
     - remember what it applied (`ANALYSIS_SETTINGS_APPLIED`) so the run record can tell table values from a later user override.
   - **Only the user's own call** applies the table; the per-folder re-selection never does. `clear_rig_calibration!` leaves the bands as they are.
   - **A rig id not in the table** leaves the globals as they are.

2. **`src/clicker_calibration/preset_bridge_2_1.jl`: the internal detection preset must not clobber the bands.**
   - Problem: `_activate_clicker_calibration_2_1!` calls `set_device__ophk_acoustic_D3()` for every rig, Old included, on every per-folder activation.
   - Fix: save `rgb_bands` and `rgb_bands_tonal` before that call and put them back right after.
   - Effect: Old keeps its 160 kHz bands, and a user override holds during the run.
   - This function is T23 code (after 2026-11-16), so it may be edited.

3. **`src/aspod.jl` `process_detections`: approved exception to the no-edit rule.**
   - Add keywords `rgb_bands=rgb_bands, rgb_bands_tonal=rgb_bands_tonal`. Each default reads the global at call time, as `default_radius=OVERLAY_RADIUS` does.
   - Line 217 (clicks) uses `rgb_bands`; lines 280 and 333 (whistles) use `something(rgb_bands_tonal, rgb_bands)`.
   - All three call `sig2rgb_2` instead of `sig2rgb`, after one band check per call (change 4).
   - Nothing else in the function changes.
   - The old runners (`run_contiguous_folders`, `run_multitdoa.jl`) also pick up the global.

4. **`src/dsp.jl`: new `sig2rgb_2` and `_rgb_bands_check_2`.** `sig2rgb` stays untouched.
   - **Output** has the same shape as `sig2rgb` (4×frames, RGBA view), so the `argmax(alpha)` selection in `process_detections` works unchanged.
   - **Never NaN, never an error.** Each case:

     | Case | What happens |
     |---|---|
     | Band above Nyquist | Cut at fs/2 |
     | Band entirely above Nyquist, low ≥ high, negative or NaN | That colour = 0 |
     | Band narrower than one frequency bin | Nearest bin is used |
     | Not exactly 3 bands, or not numbers | The `config.jl` defaults are used |
     | NaN values in a channel (irrelevant channels) | Treated as 0 |
     | Silent clip (all zero) | Neutral grey, alpha 0 |
     | Every frame silent | Alpha 0 (no division by zero) |

   - **`_rgb_bands_check_2(bands, fs; kind, clip_len)`** returns the cleaned bands and plain-language messages.
   - **Reporting:**
     - `process_detections` shows each message once as a yellow `@warn`;
     - it appends it once to `<res_dir>/error.txt`, with time, file, kind (clicks or whistles) and what was done;
     - repeats are deduplicated per results folder and message, so blocks and files of one run add one line.
   - **With the agreed values** nothing is cut, so no warning and no `error.txt`.

5. **`src/run_multitdoa_2.jl`: runner keyword and record.**
   - `run_contiguous_folders_multitdoa_2(...; rgb_bands=nothing, rgb_bands_tonal=nothing)`: given values are used for this run only.
   - The keywords are threaded through:
     - the set-once recursion (the explicit keyword list in the pending hook);
     - the `invokelatest` call into `_run_multitdoa_2`;
     - `process_detections_multitdoa_2` and `_mt2_process_chunked`, then on to `process_detections`.
   - **`calibration_used.json` → `colour_bands`** records:
     - `clicks` and `whistles` as used;
     - `source`: runner keyword, table for `<rig_id>`, set by the user (global differs from what the table applied) or `config.jl` default;
     - any band messages.
   - **The video:** the overlay CSV used for it is built from the same rows, so it follows automatically.

6. **Template file** `config/analysis_settings.template.json` (new folder `config/`).
   - Documentation only; nothing reads it yet (KIV).
   - One section per device (A, B, Old) plus a `default` section.
   - **Contents:** every dolphin-analysis setting with today's actual values and a one-line description each:
     - detection: impulsive band-pass, threshold, auto-threshold ratio, `dist_impulsive`, `window_impulsive`;
     - click-train rules;
     - tonal: band-pass, threshold, `freq_maxbandwidth`, `freq_width_db`, `nfft_inS`, `PARAM_TONALSPREAD`;
     - overlay: radius, alpha, `DETECTION_TYPES`, `rgb_bands`, `rgb_bands_tonal`;
     - runner keywords: methods, `render`, `render_method`, `closure_max`, `chunk_s`, `chunk_overlap_s`, `overlay_radius`, `video_lag_s`, `max_parallel_files`, …
   - **No calibration settings** (rig and profile stay separate).
   - **Values are generated, not typed:**
     - a small script calls the real setters (`set_device__ophk_acoustic_D3`, `set_device__calf_hk`) and the calibrated activation (`set_rig_calibration!` + one folder);
     - it dumps the globals, so Old shows the values the calibrated runner really uses: the D3 preset scaled to 500 kHz.
     - The script is kept as `tools/analysis/make_analysis_settings_template.jl` so the template can be regenerated.
   - **Descriptions:** JSON has no comments, so each section gets a `"_doc"` map (setting → description).

7. **Notebook.**
   - Add a "chosen scheme" row: A/B 1–30/30–60/60–96, Old 1–30/30–60/60–160, whistles = click bands.
   - Its R/G/B shares are what the re-rendered Old should show.

8. **Docs.**
   - Hand-off §12: the setting, precedence, how to change it and the KIV.
   - Change log line.
   - Quickstart "how to change the dot colours" (setter table, global override, runner keyword).
   - A note in `config.jl` next to the table.
   - `config/README.md`: what the template is.

9. **Commit** with explicit paths only:
   - `src/config.jl`, `src/aspod.jl`, `src/dsp.jl`;
   - `src/clicker_calibration/preset_bridge_2_1.jl`, `src/run_multitdoa_2.jl`;
   - the tests, the notebook, the template script, `config/`, the docs;
   - the plan copy.

## Verification
- **Baseline before any edit.**
  - Run the synthetic runner test folder (`test_multitdoa_2.jl` FOLDER3) and keep its CSVs.
  - After the change, the same run with default settings must give byte-identical CSVs. That shows colours are unchanged for today's bands.
- **Unit tests** (new `test/calibrate_rig/runtime/test_rgb_bands_2.jl`):
  - `sig2rgb_2` equals `sig2rgb` on ordinary clips;
  - every edge case above gives no NaN, the expected 0, grey or cut, and the messages;
  - order of precedence: keyword > user global > table > default;
  - a user global set after `set_rig_calibration!(rig)` holds across two folders in set-once mode;
  - Old's table value survives the internal D3 preset;
  - `rgb_bands_tonal = nothing` follows `rgb_bands`; a set value colours the whistle squares only;
  - an out-of-range band runs to the end with one warning and one `error.txt` line;
  - `calibration_used.json` records `colour_bands` and `source`.
- **Suites:** existing runtime tests (`test_multitdoa_2`, `test_render_2`, T28, T29) and the Julia v2 suite.
- **Real data:**
  - B rerun on TDA: CSVs byte-identical to `TDA_06022026_multitdoa_3.1/B` (same bands).
  - Old rerun with `render=true` into `TDA_06022026_render_3/Old`: its click colour shares match the notebook's chosen-scheme row, and no `error.txt`.
  - Full CPU, unpinned.
- **Template:** the generator script reproduces the committed template exactly.

## KIV (not today): Option 2, a separate analysis-settings file
- **Goal:** move every dolphin-analysis setting (detection, tonal, click trains, overlay, colour bands, runner defaults) out of `config.jl` setters into a per-device JSON (or TOML) file, starting from `config/analysis_settings.template.json`.
- **How it would work:**
  1. `set_rig_calibration!` / the setters load the device's section and set the globals; precedence stays the same, with the file replacing the `config.jl` table.
  2. `calibration_used.json` records the file path and hash.
  3. Setters keep working for old scripts until everything has moved.
- **Separation:** calibration (rig and profile JSON) and analysis settings stay separate.
