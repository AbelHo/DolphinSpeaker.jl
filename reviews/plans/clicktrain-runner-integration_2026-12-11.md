# Plan: optional click features and click-train association in the full-dataset runner

## Context

The full-dataset entry point is `src/run_multitdoa_3.jl`. Its `process_device(device, folders; res_dir, kwargs...)`
sets the rig and calls `run_contiguous_folders_multitdoa_2` (`src/run_multitdoa_2.jl:1094`), passing the keywords on.
The script is documented in `src/run_multitdoa_3.1.jl` and in commits 17e3867 and 05e91ad.

That runner writes the per-folder detection labels `combined_impulse__audacity.txt` (`_mt2_audacity`, line 722):
per-file impulse labels shifted by each recorder file's start `starts[i]` (line 1234). It does not make the click
feature table, and it does not run the click-train association. Both were done by hand for the D3 recording
(`results/tmp_20261007/.../New_device_short`).

The user wants two optional steps in the runner, both off by default:
1. the feature table;
2. the static click-train association (the light method, now the skill's scripts);

with Audacity and Raven files listing every click with its train, and every train. The check: run it on
`/media/spin/anas2/data/calf/upload/Two-way/Two-way_2males_06_10_2025/New_device` (rig A: GoPro + D3, 3 WAVs) and get
the same results as the light run (md5 `7f04107b…` clicktrains, `4d144526…` impulses_relabeled; 1,204 trains).

User decisions: copy the Python to `src/python/`. Small explorations may use Haiku or Sonnet agents, never several Opus.

## 1. Copy the Python (`src/python/clicktrain/`)

- Byte-identical copy of the skill at commit 6431e7d, same layout, so `params.py` finds its presets unchanged:
  - `scripts/` (all `.py` + `run_pipeline.sh`);
  - `assets/presets/*.toml`;
  - `assets/params.example.toml`.
- A short `README.md`: what it is, the source, how to rerun it standalone.
- `improvements/clicktrain_light_skill_20261210/regression/tests/test_runner_copy.py` fails when the copy and the
  skill differ (file list + bytes), so the two cannot drift silently.

## 2. Julia glue: new `src/clicktrain_runner.jl` (included by `run_multitdoa_2.jl`)

Reuses `extract_click_features` + `read_audio_for_features` (`src/click_features.jl`), `raven_label`
(`src/raven.jl:5`), the combined label file and `starts`.

- **`clicktrain_features_2(res_dir2, audlist, starts; channels, ref_channel, band_pass, max_tdoa_s, kw...)`**
  - Reads `combined_impulse__audacity.txt` and assigns each row to its recorder file by `starts`.
  - For each recorder file, it reads that file plus a few ms of each neighbour, so that clicks at file boundaries
    see the same samples as in one joined recording. The reference table was made from the joined WAV.
    - The neighbour reads use a WAV.jl subrange, or the whole file for other formats.
  - It runs `extract_click_features(data, fs, labels; …)` and moves peak times back to the joined timeline.
  - It copies `t_start`, `t_end` and `label` verbatim from the combined file, renumbers `idx`, and recomputes
    `bout_id` and `ici_*` over the whole table.
  - It writes `combined_impulse__audacity__features.csv` next to the label file.
  - `noise_rms_db` and `snr_db` use per-file noise blocks; the click-train method does not read them.
- **Settings by device** (each overridable):
  - D3 array (`FILE_device_ID` starts with `ophk_acoustic_D3`, i.e. rigs A and B): channels 3:5, ref 5, band
    5 kHz high-pass, `max_tdoa_s` 0.15 ms (the reference table's settings).
  - Otherwise: channels `get_relevant_channels(rx_vect)`, the global `ref_channel` and `impulsive_band_pass`,
    and `max_tdoa_s = max(0.15 ms, 1.15 × aperture / c)`.
- **`clicktrain_params_2(out_dir, features, labels; preset=:auto, overrides)`** writes `clicktrains/params.toml`.
  - `:auto` gives `d3_dolphin_pool` for the D3 array.
  - Otherwise it gives `generic`, with `[[array.sensors]]` from the `rx_vect` columns, the reference channel,
    the sample rate and the sound speed (global). It stops with a clear message if `rx_vect` has no real positions.
  - `overrides` (Dict / NamedTuple of sections) are merged in, e.g. decisions or species.
- **`run_clicktrains_2(params; python="python3")`** runs `bash src/python/clicktrain/scripts/run_pipeline.sh` with
  `PYTHON` set, and returns the counts from `notes.md` / `work/summary.json`.
- **`clicktrain_raven_2(out_dir, audlist, starts)`** writes the Raven files with `raven_label(times, path; label_list)`:
  - `impulses_relabeled__raven.txt` (every click with `train_NNN` or `false <tag>`) and `clicktrains__raven.txt`
    (every train), on the joined recorder timeline like the Audacity files;
  - the same per recorder file, with file times: `<wav>__impulses_relabeled__raven.txt` and
    `<wav>__clicktrains__raven.txt`. These open directly on one WAV in Raven.
- **`clicktrains_for_results_2(res_dir2, audlist, starts; click_trains=true, …)`** chains the above. The runner
  calls it, and it also works on an existing result folder, which is how the reference check below uses it.

## 3. Runner keywords (`run_contiguous_folders_multitdoa_2`, an in-place extension, default off)

- `click_features=false`: write the feature table.
- `click_trains=false`: run the association (implies `click_features`).
- `clicktrain_preset=:auto`.
- `clicktrain_params=nothing`: overrides merged into params.toml.
- `click_features_kw=(;)`.
- `clicktrain_python="python3"`.

Wiring:
- The step runs after `_mt2_audacity` (line 1238).
- A failure there is caught like `render`: a warning, `record["click_trains_error"]`, status `completed_with_errors`;
  the CSV results stay.
- `calibration_used.json` gains `click_features` / `click_trains` (settings, files, counts).
- The keywords are threaded through `_run_multitdoa_2` and the pending-rig recursion (line 1107). Docstring updated.

Outputs in `<res>/<folder>/`:
- `combined_impulse__audacity__features.csv`;
- `clicktrains/` with the skill's outputs (`impulses_relabeled__audacity.txt`, `clicktrains__audacity.txt`,
  `notes.md`, `review/`, `reading_*/`, `work/`) plus the Raven files above.

## 4. Command line (`src/run_multitdoa_3.jl`)

- New flags: `--click-features`, `--click-trains`, `--clicktrain-preset NAME`.
- `--folder PATH`: one recording folder that is not inside an A/B/Old layout, e.g. `New_device`.
- `main_3` passes the flags as keywords to `process_device`.
- `run_multitdoa_3.1.jl`: one comment line showing the keywords.

## 5. Verification

1. Python tests stay green (`pytest regression/tests`, plus the copy check).
2. **Reference check** (exactness of the new steps alone). In scratch, `clicktrains_for_results_2` runs on:
   - the reference `combined_impulse__audacity.txt` and the 3 New_device WAVs;
   - starts = cumulative sample counts.

   Expected:
   - the feature columns the method reads equal the reference table's;
   - both label md5s equal light's;
   - the Raven files hold the same labels and times as the Audacity ones.
3. **Full run.** First invoke the long-task-error-log skill, since the run will take over 30 min. Then:
   `process_device(:A, [New_device]; res_dir=<scratch>, click_trains=true)`, with `chunk_s=nothing` like the
   reference's whole-file detection. Then:
   - compare its `combined_impulse__audacity.txt` with the reference (count, times);
   - if they are identical, check the md5s;
   - otherwise report the detection differences (detector or runner changes since 2026-10-09) and the agreement
     with light (`regression/compare_labels.py`).
4. Report the command and every option.

Nothing is written into the data folder; results go to scratch. Commits: small, explicit paths.
