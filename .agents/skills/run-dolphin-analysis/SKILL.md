---
name: run-dolphin-analysis
description: Run the DolphinSpeaker.jl analysis on recordings of a camera with several hydrophones (GoPro rigs A and B, the old device, or another calibrated rig), check the outcome and report it. It finds clicks and whistles, works out their direction, marks them in the video, puts several rigs on one clock and groups clicks into click trains. Use this skill whenever someone wants a session, a folder of sessions or an overnight batch processed, resumed, repeated or checked, asks why a recording failed or is missing, wants error.md or warning.md explained, wants rigs lined up, or asks what a results folder contains, even if they only say "run the new data" or "is it done?". Not for making a calibration, and not for dugong recordings from a single hydrophone.
---

# Run the dolphin analysis

One program, `src/runners.jl`, does everything: it finds the recordings below a folder, chooses rig and calibration, and writes the
results. What fails is skipped and logged, and the rest goes on. Your job: agree on what to run, look at the plan, start it so
that it survives, check the logs, and report honestly what is missing.

Run every command in the root of the repository. Placeholders are in `<...>`; always quote paths, they often contain spaces.

## Rules

- **Recordings are only read.** Never write, move, rename or convert anything in the data folder, and never put the results inside it.
- **Results in the same place are replaced without asking.** Look first whether `<results>` holds something. If it does, use another
  folder, or `--skip-done` to continue it. Ask before you replace results that you did not make.
- **Always look at `--dry-run` before a real run.**
- **`--force-calibration` only when the user agrees.** It uses a calibration that is not valid for the date, so directions can be wrong.
- **Do not change the analysis to make a run succeed** (code, thresholds, calibration files, `config/`). Report the problem instead.
- One batch at a time on a computer: it uses all cores and sizes itself to the free memory when it starts.
- When a drive gives read errors, stop and tell the user. Do not retry and do not repair.

## 1. Settle what to run

You need a data folder (one session or any folder above it) and a results folder. Take the rest from this table; ask only when the
request leaves it open and it matters.

| The user wants | Add |
|---|---|
| the usual results | nothing |
| a video with the marks in it | `--render` (slow, large files) |
| all rigs of a session on one clock, or a viewer with several rigs | `--sync-rigs` |
| click trains, or animals told apart by their clicks | `--click-trains` (needs uv; about 15 min for 164,000 clicks) |
| only some devices | `--only=A,B,New,Old` |
| it quicker, one method is enough | `--methods=Impulse6_srpPhat` |
| a stopped or partly finished batch continued | `--skip-done` |
| what failed or is incomplete done again | `--redo-errors` |

Default is all eight methods. They find the same clicks and differ in the direction. For showing marks, `Impulse6_srpPhat` is usual.

First time on a computer: `julia --version` must say 1.12, `ffmpeg` and `ffprobe` must be there, and
`julia --project=. -e "using Pkg; Pkg.instantiate()"` must have run once. More: [QUICKSTART.md](../../../QUICKSTART.md).

## 2. Look at the plan

```
julia --project=. --threads=auto src/runners.jl "<data>" "<results>" <options> --dry-run
```

It writes nothing and takes seconds. Check:

- Is every device the user expects listed, with its own results folder?
- **Left out**: does each reason make sense? Names in `config/skip_recordings.txt` (tap tests, earlier results) are always left out.
  "Recorder files but no video" is normal for folders of extra `.mat` files.
- Is there room? Without `--render` about 1 GB for 30 minutes of two rigs; with it several times more.

If something expected is missing, say so before you start.

## 3. Start it

A run takes very roughly as long as the recordings, and a batch many hours. So start it detached from your own session, with the
output in a file, and never under a tool time limit. The first minute only loads the program.

**One session**

```
julia --project=. --threads=auto src/runners.jl "<data>" "<results>" <options>
```

**Many sessions, or overnight**: `run_batch.jl` adds `--skip-done` by itself, starts again when Julia crashes, and keeps the output
in `<results>/run_1.log`, `run_2.log`, ...

```
julia scripts/run_batch.jl "<data>" "<results>" <options>
```

Detached on Linux (survives the end of your session; `OOMPolicy=continue` lets `run_batch.jl` go on after a memory crash):

```
systemd-run --user --unit=dolphin -p MemoryMax=70G -p OOMPolicy=continue --working-directory="$PWD" --setenv=PATH="$PATH" \
  julia scripts/run_batch.jl "<data>" "<results>" <options>
```

Fit `MemoryMax` to the computer. On a Mac: `nohup caffeinate -i julia scripts/run_batch.jl ... > /dev/null 2>&1 &`. On Windows use a
window that stays open.

**While it runs**
- Do not edit `src/` and do not switch the branch. For other work use a clone.
- Look at the results folders, not only at the log, which can lag behind. `calibration_used.json` of the recording in work says `started`.
- "The drive ... cannot be read. Looking again in ..." means it waits for the drive, up to an hour. Tell the user; it goes on by itself.
- To stop it, end only your own process (Ctrl-C, or `systemctl --user stop dolphin`). `--skip-done` continues later.

## 4. Check the outcome

```
julia --project=. --startup-file=no .agents/skills/run-dolphin-analysis/scripts/summarize_results.jl "<results>"
```

It only reads, and shows per recording the status, calibration, sounds and share inside the picture, then the rigs' common clock and the
headings of the last run in `error.md` and `warning.md`. Then read those two files yourself.

| | Means |
|---|---|
| exit status 0 | nothing is missing |
| 1 | something is missing: `error.md` says what and why. The rest is complete |
| 2 | wrong arguments, or nothing to run |
| 3 (`run_batch.jl`) | Julia died too often; the same command goes on |
| `error.md` | something is **missing** from the results |
| `warning.md` | complete, but worth a look |

Both files keep earlier runs; the newest is at the end. If neither file is there, nothing went wrong.

Status of a recording: `completed`; `completed_with_errors` (a part is missing); `failed`; `started` (still running, or Julia died).

**Is the result plausible?** Finished is not the same as right.
- No clicks at all, or far fewer than in similar sessions: check the sound before you call it a quiet session.
- `no_sync/` instead of the usual files: sound and video could not be lined up. The clicks and tones are there, without the video.
- A small share inside the picture is normal for many methods, because animals are often out of view. In a good session of rig A it was
  25 % for `Impulse1_minmax` and 59 % for `Impulse6_srpPhat`. Close to zero for all methods is suspicious.
  A higher share does not mean a more accurate method.
- `session_sync.csv`: `ok` can be used, `check` needs a person to look, `failed` has no place on the clock.
- "Provisional" calibration: usable, but it did not pass all its checks. Pass this on.

## 5. When something is missing

The reason in `error.md` is written for people and often ends with "What to do". Common ones:

| Reason | Do |
|---|---|
| no calibration is valid for the date | tell the user. The old device before 2023-10-06 has none. `--force-calibration` only if they agree |
| no readable recorder file, damaged file | the copy may be broken: compare its size with the original. Do not repair it |
| sound and video do not match, no sync tone | often really not recorded (known for some old-device sessions). Use what is in `no_sync/` |
| no sound track in the video | the camera's sound was off; same as above |
| a sound file "was not filmed" (warning) | normal when the recorder ran longer than the camera |
| Python, uv or packages (click trains) | [python_environment.md](../../../docs/python_environment.md), then again with `--skip-done --click-trains` |
| Julia ended in the middle of it, signal 9 | no memory left: `--chunk-s=120`, close other programs, then `--skip-done` |

After the cause is gone, use `--redo-errors`: it repeats only what failed or is incomplete. Running it again with the cause unchanged gives
the same error, so do not loop.

If it looks like a mistake in the program, show the user the entry with its technical details. Fix code only when asked.

## 6. Report

Say, in this order: how many recordings were processed out of how many; what is missing and why, in plain words; what needs a look;
where the results are; what you suggest next. Name every skipped recording. Give numbers from the files, not from memory. Do not call a
run successful while `error.md` has entries from it.

## The results

One folder per device below `<results>`; with several sessions one folder per session above that.

| File | Holds |
|---|---|
| `<method>_status.csv` | every sound: time in recorder and video, frame, pixel, `status` (why there is no pixel). Clicks (`impulsive`) first, then tones (`tonal`); not sorted by time |
| `multitdoa_summary.csv` | clicks per method, and how many are inside the picture |
| `detection_pixels__color255_webui__<method>.csv` | the marks for the web viewer, same rows as the status file |
| `combined_*__audacity.txt`, `..._video.txt` | labels in recorder time, in video time |
| `sync_delay.csv` | how recorder and video belong together |
| `calibration_used.json` | status, calibration, warnings, `file_errors` |
| `clicktrains/` | click trains, with `notes.md` as the summary |
| `../session_sync.csv` | all rigs on one clock |

For click trains use `clicktrains/`, not `train_id` in the status file, which is a much simpler grouping.

## Read more, only when needed

| Question | |
|---|---|
| any option, what is skipped when, resuming, old device | [session_runner.md](../../../docs/session_runner.md) |
| every column, how exact the sync is | [sync_guide.md](../../../docs/sync_guide.md) |
| which calibration is used when | [calibrations/README.md](../../../src/clicker_calibration/calibrations/README.md) |
| lining up rigs without the analysis | `julia --project=. --threads=auto src/sync_rigs.jl "<session>" "<results>"`, [format](../../../docs/session_sync_format.md) |
| is a new run the same as an old one | `julia --project=. scripts/compare_results.jl "<new device folder>" "<old device folder>"` |
| making a calibration | [calibration quick start](../../../docs/clicker_calibration_v2_quickstart.md) |
| dugongs, a single hydrophone | [marine-sound](../../../improvements/marine_sound/README.md) |
