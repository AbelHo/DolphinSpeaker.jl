# Process a session, or a folder of sessions

`src/runners.jl` finds every recording below a folder, picks its rig and calibration, and writes the detections to a
results folder. It handles the GoPro rigs (A and B) and the old device. The data folder is only read.

```
julia --project=. --threads=auto src/runners.jl "<session or parent folder>" "<results folder>" --dry-run
julia --project=. --threads=auto src/runners.jl "<session or parent folder>" "<results folder>"
```

Start with `--dry-run`: it lists what would run, where the results go and what is left out. `--help` lists all options.

| Option | Effect |
|---|---|
| `--only=A,B,New,Old` | only these devices; `New` is a GoPro folder not named A or B |
| `--mirror` | repeat the data folders below the results folder |
| `--skip-list=FILE` | another list of names to leave out, instead of `config/skip_recordings.txt` |
| `--methods=M1,M2` | only these methods, e.g. `Impulse1_minmax,Impulse6_srpPhat` |
| `--chunk-s=600` | block length for long sound files, in seconds; `Inf` = no blocks (below) |
| `--skip-done` | skip the recordings that are already finished, e.g. to resume a stopped batch (below) |
| `--force-calibration` | use the nearest calibration when none is valid for the recording date |
| `--render` | also make the video with the detections drawn on it |
| `--sync-refit` | fit the video/sound sync again |
| `--sync-rigs` | after each session, put its rigs on one clock (below) |
| `--click-features`, `--click-trains` | also write the click feature table / the click trains |

From the Julia REPL:

```julia
include("src/runners.jl")
load_pipeline()
run_recordings(plan_runs(input, output)...; render=true, sync_rigs=true)
```

## Which folders are processed

A recording is recognised by its files, not by the folder's name:

- a folder with videos and recorder files (`Old_device`, `Old device`, `Old_acoustics`, `Acoustics`, `New_device/A`, ...);
- a folder with `GoPro/` (videos) and `Recorder/` or `Recording/` (sound) inside.

`.mkv` videos mean the old device. For a GoPro folder not named A or B, the rig comes from the camera's serial number.

**Skip list.** `config/skip_recordings.txt` holds the names that are left out: tap tests, equipment tests, annotations and
earlier results. Edit it freely; one name pattern per line. Only names *below* the input folder are checked, so a tap
test can still be run by giving its own folder as input.

## Where the results go

| Input | Results of `.../04. 23_12_2026/Acoustics/Old_device` |
|---|---|
| one session | `<results>/Old_device` |
| several sessions (`Coop`) | `<results>/TT-shape-7males-04. 23_12_2026-Acoustics/Old_device` |
| `--mirror` (`Coop`) | `<results>/TT-shape/7males/04. 23_12_2026/Acoustics/Old_device` |

Give each single session its own results folder: two sessions written to the same one overwrite each other.
`error.log` in the results folder has the technical errors. `calibration_used.json` in each device folder records the
calibration, the sync, the warnings and, under `file_errors`, the files that were not analysed and why.

## Lining up the rigs of a session

Each rig is processed on its own. To play A, B and the old device side by side, put them on one clock with `--sync-rigs` (`sync_rigs=true` in
Julia; off by default). It writes `session_sync.csv` next to the rigs' result folders: [session_sync_format.md](session_sync_format.md).

- With several sessions, each one is finished completely before the next starts: its rigs, then lining them up.
- It needs only the sound, not the results of the rigs. So it also runs when a rig failed, and includes the rigs left out by `--only` or `--skip-done`.
- Sessions with one rig are passed over. If lining up fails, the error goes to `error.log`, the next session starts, and the exit status is 1.
  Recordings that could not be placed are `failed` in the table; that is a warning, not an error.
- With `--skip-done`, a session with nothing left to run is lined up only if it has no `session_sync.csv` yet.

For one session, without the detections:

```
julia --project=. --threads=auto src/sync_rigs.jl "<session folder>" "<results folder>"
```

## Blocks (chunking)

Long sound files are worked through in blocks to save memory, and the detections are merged again. Set the block length with
`--chunk-s`, with `chunk_s` in `config/runner_settings.json`, or with `run_recordings(...; chunk_s=600)` in Julia. The option
wins over the file. The plan (`--dry-run`) shows the value in use.

| `chunk_s` | Effect |
|---|---|
| `auto` (default) | a fixed rule, not adapted to memory or content: files longer than 3 min 45 s in blocks of 3 min |
| a number, e.g. `600` | blocks of that many seconds (more than 10), for files longer than 1.25 times that |
| `Inf` (in the file `"Inf"` or `null`) | no blocks |

- Without blocks a 12-minute GoPro file or a 6-minute old-device file needs about 19 GB. The old detector could also crash at the very end of a whole file.
- Clicks practically do not depend on the blocks (16 Dec 2026: none of 75,512 on rig A, about 15 of 21,650 on the old device). Tones and `snr_db` do: each block has its own noise level. A tone that crosses a block border can be cut or listed twice there.
- `--skip-done` does not compare the block length.

## Resuming a stopped batch

Give the same command again with `--skip-done`; `--dry-run --skip-done` lists what would be skipped and why the rest
runs. A recording counts as finished when `calibration_used.json` in its results folder says `completed` or
`completed_with_errors`. It runs again when:

- the last run was interrupted (`started`) or `failed`, or the file is missing or unreadable;
- the finished run lacks something asked for now: a method in `--methods` (default all), `--render`, `--click-features`
  or `--click-trains` (also when that step failed);
- the results there are of another recording (the last five folder names differ, so another mount point is fine). They
  are overwritten, as without the option.

The calibration, the sync, the block length, the code version and the files listed under `file_errors` are not looked at. To redo results
after one of these changed (e.g. with `--sync-refit`), run without `--skip-done`.

## Old device

- **`.mat` files are read directly**; no conversion to FLAC is needed. `<name>_1.mat` and `<name>_2.mat` are one recording.
- **Videos and sound are paired by the date and time in their names.** When the same recording exists as `.mat`, FLAC and
  WAV, the `.mat` is used.
- **Files that cannot be used are left out and the rest is analysed:** empty videos, damaged sound files, a video without
  sound or sound without a video, and recordings whose sync tone cannot be found.
- **Sync tone.** Each recording is lined up by the tones at its start and end. The end tone alone is enough. In some
  sessions (18-21 May 2021, 2 June 2021, early May 2023, 15 March 2024) the camera did not record the tone at all, so they
  cannot be synced and fail with a message. Details: `improvements/old_device_sync_tone/REPORT.md`.
- **Before 2023-10-06 no calibration is valid.** Those recordings fail unless `--force-calibration` is given; the directions
  can then be wrong, and the results record that it was forced.

**No sound for a device.** A device folder with videos but no recorder files is not analysed: the runner shows a warning,
writes it to `error.log` in the results folder and goes on with the other recordings. This does not count as a failure.

GoPro recorder files follow each other without a gap, so there a damaged file between two good ones stops that recording:
leaving it out would put all later sound on the wrong video frames.

## Tests

```
julia --project=. --startup-file=no test/test_recording_folders.jl
julia --project=. --startup-file=no test/calibrate_rig/runtime/test_mat_recordings.jl
```
