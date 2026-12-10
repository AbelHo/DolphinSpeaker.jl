# Camera–hydrophone calibration profiles

This folder holds the installed calibration profiles (one JSON file per profile) and the two registries that say which
profile applies to which recording. You normally never pick a file by hand: the code picks it from the **rig**, the
**camera setting** and the **recording date**. Retired profiles are in [`archive/`](archive/README.md); nothing selects
them.

How profiles are made: [`docs/clicker_calibration_v2_quickstart.md`](../../../docs/clicker_calibration_v2_quickstart.md)
(Calibration Assistant app). Full history: [`docs/clicker_calibration_v2_handoff.md`](../../../docs/clicker_calibration_v2_handoff.md).

## 1. Which profile is used (as of 2026-12-07)

The table lists every profile in this folder, grouped by rig and camera setting. "Held-out" is the median angle error on
clicker clicks the fit never saw; "uncal." is the same clicks without calibration.

**Status:**
- **fitted** = passed every pre-registered check.
- **provisional** = usable, but at least one check failed; the reason is in the registry entry and is printed as a
  warning when the profile is selected.

### Rig A (GoPro HERO9 serial C3441325988007 + D3 array)

| Setting | Valid for recordings | Profile | Status | Notes |
|---|---|---|---|---|
| HS Boost | 2025-09-01 → 2026-11-24 | `clicker_20260209_A_v2.json` | fitted | 2025-09 board lens + Feb 2026 clicker |
| HS Boost | 2026-11-25 → 2026-12-02 | `clicker_20261125_A_hs_boost_v2.json` | provisional | board coverage low; not better than uncalibrated |
| HS Boost | from 2026-12-03 | `gopro_d3_A__hs_boost__20261203__r2.json` | provisional | 11-25 + 12-03 clicker merged; held-out 2.39° vs 2.15° uncal. (not better); Boost lens focal poorly pinned by its boards |
| HS EIS | from 2026-11-25 | `clicker_20261125_A_hs_eis_v2.json` | provisional | board coverage low (bottom row) |
| Off | 2026-11-25 → 2026-12-02 | `clicker_20261125_A_off_v2.json` | provisional | board coverage low; one anomalous held-out block |
| Off | from 2026-12-03 | `gopro_d3_A__off__20261203__r2.json` | provisional | 11-25 + 12-03 merged, new A Off lens (11-27 + 12-01 boards); held-out 1.76° vs 5.35° uncal.; board misses the bottom-right; rotation 2.0° from the 11-25 profile (limit 2.0°) |

### Rig B (GoPro HERO9 serial C3441327549773 + D3 array)

| Setting | Valid for recordings | Profile | Status | Notes |
|---|---|---|---|---|
| HS EIS | 2026-02-01 → 2026-11-24 | `clicker_20260209_B_v2.json` | provisional | borrowed A's lens (no B boards then); B may have been re-mounted after Feb |
| HS EIS ("On") | 2026-11-25 → 2026-12-02 | `clicker_20261125_B_hs_eis_v2.json` | provisional | A's lens |
| HS EIS ("On") | from 2026-12-03 | `gopro_d3_B__hs_eis__20261203__r2.json` | **fitted** | 11-25 + 12-03 merged, B's own lens (2026-12-01 boards); held-out 2.63° vs 5.11° uncal. |
| HS Boost | from 2026-11-25 | `clicker_20261125_B_hs_boost_v2.json` | provisional | A's lens |
| Off | 2026-11-25 → 2026-12-02 | `clicker_20261125_B_off_v2.json` | provisional | A's lens (with a focal correction, M1) |
| Off | from 2026-12-03 | `gopro_d3_B__off__20261203__r2.json` | **fitted** | 11-25 + 12-03 merged, B's own lens with a focal correction (M1, 1240 px); held-out 1.81° vs 5.93° uncal. |

### Old device (IP camera 3840×2160 at 20 fps + NI recorder 500 kHz, calf_hk 0.4 m array)

| Setting | Valid for recordings | Profile | Status | Notes |
|---|---|---|---|---|
| uhd_20 (4K, 20 fps) | from 2023-10-06 | `calf_hk_old__uhd_20__20231006__r2.json` | provisional | 2023-03-31 boards + 2023-10-06 clicker. Recorder ↔ camera sync from the 3 kHz / 2 kHz bursts on channel 4, each recording on its own. Picture lags the camera sound by 0.207 s (measured on the sync-test IP camera). Held-out 2.32° vs 2.17° uncal. (not better), but about half the error of the old `process_folder` method (4.75°). Board misses the bottom-left. |

### Combinations with no profile

These are refused, with a plain message:
- A Off or HS EIS before 2026-11-25;
- B Off or HS Boost before 2026-11-25;
- any rig in a setting it was never calibrated in.

### Legacy files (do not use for new work)

- **`clicker_20260209_A.json`, `clicker_20260209_B.json`** — v1 profiles (Feb 2026). Their fit was degenerate
  (`reviews/camera_calib_review_2026-11-15.md`). They stay here only because the legacy presets
  `set_device__ophk_acoustic_D3_clicker_A()` / `_B()` load them from this exact path. Not in any registry.

## 2. How a profile is chosen

1. **Rig.**
   - GoPro rigs: from the camera serial in the video (GPMF `CASN`) — A or B.
   - The old device: its camera has no serial, so you name its rig file, `rigs/calf_hk_old.json`.
2. **Setting.** From the video: GoPro stabilisation mode (EISA / ZFOV), or the old camera's picture size and frame rate.
3. **Date.** From the video's `creation_time`; the old device has none, so it comes from the file name, e.g.
   `20251006_14.27.56_log.mkv`.
4. **Lookup.** The registries are searched for the one active entry with that rig, camera, setting and a validity window
   containing the date.
   - The file's sha256 must match the entry.
   - Superseded entries are skipped.
   - No match or two matches → refused, with the reason.
   - Provisional profiles and dates near a window edge give warnings.
5. **Recorded in the results.** `calibration_used.json` in the results folder says which profile was used and why.

**The two registry files:**
- `registry_v2.json` is the older 1.0 index (Feb and 11-25 profiles).
- `registry_v2_1.json` holds every install since the turnkey system (12-03 profiles, old device, superseded entries
  pointing into `archive/`).
- Both are read together.

**Other files here:**
- `registry_changes.log` records every install, window close, supersede and archive step.
- `registry_backups/` holds automatic copies of a registry from before each change (for recovery only; not used at
  runtime, not committed).

## 3. Using a profile on real recordings

**Set the rig once; every folder then gets its own profile.** `set_rig_calibration!(rig)` needs no folder. Each
`run_contiguous_folders_multitdoa_2(folder; res_dir)` picks the installed profile for that folder (its camera setting
and recording date), records it in `<res_dir>/<folder>/calibration_used.json`, and puts every setting back afterwards.
So one call covers any number of folders, even with mixed settings and dates. A folder with no valid profile is refused
on its own, with the reason.

A complete, runnable example for all three devices is [`src/run_multitdoa_3.jl`](../../run_multitdoa_3.jl):
`julia --project=. --threads=auto src/run_multitdoa_3.jl [A] [B] [Old] [data folder] [results folder]`.
For one recording folder: `src/run_multitdoa_3.jl A --folder <recording folder> <results folder>`. Optional, off by
default: `--click-features` (click feature table), `--click-trains` (click trains with Audacity and Raven labels),
`--clicktrain-preset`, `--close-copies`, `--whole-files`; see the script's header and
[the quickstart](../../../docs/clicker_calibration_v2_quickstart.md).

Interactive use: run Julia from the repository's `src/` folder (the scripts include each other by relative path).
`res_dir` is where the results go; it must not be inside a recording folder.

```julia
cd("/path/to/DolphinSpeaker.jl/src")
include("run_example.jl"); include("run_multitdoa_2.jl")
REPO = dirname(pwd())
res_dir = "/path/to/results"
```

### Rig A or B (GoPro + D3)

```julia
set_rig_calibration!(:A)                                   # or :B — once
for folder in ["/media/spin/anas2/data/calf/upload/<session1>/A", "/media/spin/anas2/data/calf/upload/<session2>/A"]
    run_contiguous_folders_multitdoa_2(folder; res_dir=res_dir)   # Impulse1–6 + gated twins, one overlay CSV each
end
clear_rig_calibration!()                                   # optional: until then the rig stays set
```

- **Outputs** (in `res_dir/<folder name>/`):
  - the per-method overlay CSVs and the Audacity labels, as with `run_contiguous_folders_multitdoa`;
  - `<method>_status.csv` (why a click has no dot);
  - `calibration_used.json` (which profile, why, warnings), `sync_affine.json`.

  The joined, overlay and final videos are made only with `render=true`; the final video's recorder sound is placed
  like the CSV frames (per-recording sync, drift and the old device's picture lag), so clicks are heard on their dot's frame.
- **Preferred method:** `Impulse6_srpPhat`.
- **Rig from the camera serial instead:** `set_rig_calibration_auto!(folder)` recognises A or B from a folder and chooses
  for that folder now.

### Old device (IP camera + NI recorder)

Its camera has no serial, so name its rig file. Everything else is automatic:
- each recording pair is synced on its own;
- the 0.207 s picture lag comes from the profile;
- the date comes from the file names;
- audio is processed in blocks when memory needs it.

```julia
set_rig_calibration!(joinpath(REPO, "rigs", "calf_hk_old.json"))                 # once
run_contiguous_folders_multitdoa_2("/path/to/folder_with_only_the_recordings"; res_dir=res_dir)
```

**Subfolders are included**, so point at a folder that holds only the recordings (pairs like
`20251006_14.27.56_log.mkv` + `.flac`). For example, `Two-way/Two-way_2males_06_10_2025/Old_device` also contains
`UW taptest/`: make a folder of links to the six pairs, or move the extra folder out.

### Pinning one profile instead

- **By setting:** `set_rig_calibration!(:A; setting="off")` uses the newest installed A Off profile for every folder.
  - Settings: `off`, `hs_eis`, `hs_boost`; `uhd_20` for the old device.
  - Each folder is still checked: a warning when another profile would be the installed choice for its date; a refusal
    when the folder is in another setting, picture size, sample rate or camera.
- **By file:** `set_rig_calibration!(:A; calibration_path=joinpath(REPO, "src", "clicker_calibration", "calibrations",
  "gopro_d3_A__off__20261203__r2.json"))`.
- **For one folder, chosen now:** `set_rig_calibration!(:A; recording=folder)` (the earlier way; still works).

**Checked on 2026-12-08**, on `TT-shape/TDA_06022026`, with one `set_rig_calibration!` per device (see
`run_multitdoa_3.jl`):

| Device | Profile chosen | Status |
|---|---|---|
| A | `clicker_20260209_A_v2.json` (HS Boost) | fitted |
| B | `clicker_20260209_B_v2.json` (HS EIS) | provisional, with a warning that B's remount date is unknown |
| Old | `calf_hk_old__uhd_20__20231006__r2.json` | provisional |

Earlier checks (2026-12-07): on the 2026-12-03 folders it picks the `gopro_d3_*__20261203__r2.json` profiles; on the
2025-10-06 old-device pairs it picks `calf_hk_old__uhd_20__20231006__r2.json`.

### Other options

- **Force a refused profile** (e.g. a recording just outside a validity window, same camera and mounting):
  `set_rig_calibration!(:B; force=true)` (or with `recording=folder`).
  - The refusal is recorded as a warning in `calibration_used.json`.
  - A different camera, picture size, sample rate or channel count is never forced.
- **Standard overlay** (Impulse1 + tonal, with video), any rig and the same selection. It takes a rig file:
  - A: `run_contiguous_folders_calibrated_2_1(folder, joinpath(REPO, "src", "clicker_calibration", "rigs", "gopro_d3_A.json"); res_dir)`
    (B: `gopro_d3_B.json`);
  - old device: `run_contiguous_folders_calibrated_2_1(folder, joinpath(REPO, "rigs", "calf_hk_old.json"); res_dir)`.
- **Check that the dots land on the dolphin:**
  ```sh
  .venv/bin/python -I tools/calibrate_rig_spotcheck.py make "<res_dir>/<folder name>"
  ```
  This gives about 30 pictures to tick.
- **Older runner:** `run_contiguous_folders_calibrated(folder, :A; res_dir)` (v2.0) reads only `registry_v2.json`, so it
  cannot use the 2026-12-03 profiles or the old device. Use the commands above.
