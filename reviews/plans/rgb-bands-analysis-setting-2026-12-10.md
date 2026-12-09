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

How a run gets its bands, simply:
- **The global** `rgb_bands` (and `rgb_bands_tonal`) is what `process_detections` reads by default.
- **Who sets the global:** the `config.jl` default; the device setters; `set_rig_calibration!` from a small per-rig table; or you, with `global rgb_bands = ...`.
- **The last one set wins.**
- **For one run only:** the runner keyword `rgb_bands=` overrides the global.

There is no extra override machinery: no tracking of who set what, and nothing restored on clear.

Option 2 (a separate analysis-settings file) is KIV; see the end of this plan.

## Changes, in commits (each one small and reviewable on its own)

**Commit 1: "Dot colours: sig2rgb never returns NaN; bands outside the recording are cut or skipped"**
- **`src/dsp.jl` `sig2rgb`: edited in place, backward compatible.**
  - Identical output for every input that worked before.
  - Only the cases that used to give NaN change:

    | Case | What happens now |
    |---|---|
    | Band above Nyquist | Cut at fs/2 |
    | Band entirely above Nyquist, low ≥ high, negative or NaN | That colour = 0 |
    | Band narrower than one frequency bin | Nearest bin is used |
    | Not exactly 3 bands, or not numbers | The `config.jl` defaults are used |
    | NaN values in a channel | Treated as 0 |
    | Silent clip | Neutral grey, alpha 0 |
    | All frames silent | Alpha 0, no division by zero |
- **New small helper `check_rgb_bands(bands, fs; clip_len)`:** returns the cleaned bands and plain-language messages. It is a new function, so no `_2`.
- **Tests:**
  - ordinary clips give exactly the old output;
  - every case above gives no NaN and the expected value and message.

**Commit 2: "Dot colours: process_detections takes rgb_bands / rgb_bands_tonal (default: the config.jl globals)"**
- **`src/aspod.jl` `process_detections`** (approved exception): keywords `rgb_bands=rgb_bands, rgb_bands_tonal=rgb_bands_tonal`. Each default reads the global at call time, as `default_radius=OVERLAY_RADIUS` does.
  - Line 217 (clicks) uses `rgb_bands`.
  - Lines 280 and 333 (whistles) use `something(rgb_bands_tonal, rgb_bands)`.
  - It calls `check_rgb_bands` once per call; each message becomes a yellow `@warn` and one line in `<res_dir>/error.txt`. Repeats within a run are written once.
- **`src/config.jl` defaults** next to `OVERLAY_RADIUS` (replacing the commented line 60):
  - `rgb_bands = [[1000,30000],[30000,60000],[60000,96000]]`;
  - `rgb_bands_tonal = nothing` (= same as `rgb_bands`).
- **Check:** CSVs from the synthetic runner folder (FOLDER3) are byte-identical to a baseline made before any edit.

**Commit 3: "Dot colours per device: old device up to 160 kHz (set_device__calf_hk, set_rig_calibration!)"**
- **`src/config.jl`:**
  - `ANALYSIS_SETTINGS_BY_RIG = Dict("gopro_d3_A" => (; rgb_bands=...), "gopro_d3_B" => ..., "calf_hk_old" => (; rgb_bands=[[1000,30000],[30000,60000],[60000,160000]]))`;
  - `set_rig_calibration!` sets the listed globals for its rig and prints one line, e.g. "colour bands for calf_hk_old: …";
  - `set_device__calf_hk` sets the same Old bands. `set_device__ophk_acoustic_D3` keeps its line 195.
- **`preset_bridge_2_1.jl` `_activate_clicker_calibration_2_1!`** (T23 code), two lines:
  - Why: it calls `set_device__ophk_acoustic_D3()` internally as the detection preset for every rig, on every folder. Without a fix, that line 195 would reset the old device's bands to 96 kHz while each folder runs.
  - Fix: keep `rgb_bands` / `rgb_bands_tonal` as they were around that call.
  - This is not an override mechanism: it only stops an internal call from changing an analysis setting.
- **Tests:**
  - `set_rig_calibration!` for Old gives 160 kHz, and it stays during a set-once run of two folders;
  - A and B give 96 kHz;
  - `global rgb_bands = ...` after the setter is used.

**Commit 4: "Runner: rgb_bands / rgb_bands_tonal keywords for one run; bands recorded in calibration_used.json"**
- **`src/run_multitdoa_2.jl`:** `run_contiguous_folders_multitdoa_2(...; rgb_bands=nothing, rgb_bands_tonal=nothing)`.
  - Threaded through the set-once recursion, the `_run_multitdoa_2` call, `process_detections_multitdoa_2` and `_mt2_process_chunked`.
  - `calibration_used.json` → `colour_bands`: the click and whistle bands used, `from` ("runner keyword" or "global"), and any band messages.
- **The video's overlay CSV** comes from the same rows, so it follows.
- **Tests:**
  - the keyword wins over the global for that run only;
  - whistles follow the click bands when `rgb_bands_tonal` is not set, and use their own when it is;
  - an out-of-range band runs to the end with one warning and one `error.txt` line.

**Commit 5: "Analysis settings: template file (documentation only, for the planned move to a config file)"**
- **`config/analysis_settings.template.json` plus `config/README.md`:**
  - a `default` section and one section each for A, B and Old;
  - every dolphin-analysis setting, with a `"_doc"` description each: detection, click trains, tonal, overlay including both band sets, and the runner keywords;
  - no calibration settings; nothing reads the file yet.
- **`tools/analysis/make_analysis_settings_template.jl`** generates the values from the real setters and a calibrated activation. Old therefore shows what the calibrated runner really uses (the D3 preset scaled to 500 kHz).

**Commit 6: "Notebook: where click and whistle energy sits per device, and the colours each band set gives"**
- **`tools/analysis/rgb_bands_click_colours.ipynb`,** plus a "chosen scheme" row (A/B to 96 kHz, Old to 160 kHz). Its colour shares are what the Old re-render should show.

**Commit 7: "Docs: how to set the dot colours"**
- Hand-off §12, change log line, a quickstart section (setter table, global, runner keyword), and the plan copy.

**Commit 8 (after the real-data check): "Docs: Old re-rendered with its own colour bands"** — the measured numbers.

Each commit has its tests passing before it is made; explicit paths only.

## Verification
- **Before any edit:** baseline CSVs of the synthetic runner folder (for the byte-identical check in commit 2).
- **Per commit:** the tests listed above, in a new `test/calibrate_rig/runtime/test_rgb_bands.jl`, plus the existing runtime tests (`test_multitdoa_2`, `test_render_2`, T28, T29).
- **Before the last code commit:** the Julia v2 suite.
- **Real data** (full CPU, unpinned):
  - B rerun on TDA: CSVs byte-identical to `TDA_06022026_multitdoa_3.1/B`.
  - Old rerun with `render=true` into `TDA_06022026_render_3/Old`: colour shares match the notebook's chosen-scheme row, and no `error.txt`.
- **Template:** the generator reproduces the committed template.

## KIV (not today): Option 2, a separate analysis-settings file
- **Goal:** move every dolphin-analysis setting (detection, tonal, click trains, overlay, colour bands, runner defaults) out of `config.jl` setters into a per-device JSON (or TOML) file, starting from `config/analysis_settings.template.json`.
- **How it would work:**
  1. `set_rig_calibration!` / the setters load the device's section and set the globals; precedence stays the same, with the file replacing the `config.jl` table.
  2. `calibration_used.json` records the file path and hash.
  3. Setters keep working for old scripts until everything has moved.
- **Separation:** calibration (rig and profile JSON) and analysis settings stay separate.
