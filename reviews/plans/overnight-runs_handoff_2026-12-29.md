# Handoff: overnight runs that finish (steps 2 to 5)

For the session that goes on after `/compact`. Plan: [overnight-runs-that-finish_2026-12-29.md](overnight-runs-that-finish_2026-12-29.md).
Known facts and rules: [overnight-runs_opus-prompt_2026-12-29.md](overnight-runs_opus-prompt_2026-12-29.md) (written for a second
agent; now the main session's own work list). How it behaves for users: [docs/session_runner.md](../../docs/session_runner.md).

## Where it stands

| Step | State | Commits (branch `dev2`, not pushed) |
|---|---|---|
| 1 test folder | done | before |
| 2 `error.md`, `warning.md`, skip and continue, `run_batch.jl` | done; full suite passed | c110793, 03523bd, 5cf9402 |
| 3 sync: unfilmed sound, damaged middle file, `no_sync/` | done; real-data checks passed (below) | 9dcc1c0, 4d643cd |
| 4 camera identity and summary plot in Julia | **not started** | |
| 5 Python for `--click-trains` | **not started** | |
| final checks, then one review by a fresh agent | not started | |

Full suite on step 3 (9dcc1c0, in a clone): 86 of 89 files passed. The two that failed are fixed and pass now: 463fc56 (a test that
needs a local file) and 4d643cd (a real mistake in a message). The whole suite has not been run again since.

Real data, 29 Dec:

| Check of the plan | Result |
|---|---|
| 31 Aug session (the one that failed on the Mac) | `completed`, exit 0; only a warning that the 4th sound file was not filmed. Sync and all 244,039 detections of files 1 to 3 (methods 1 and 6) equal the Mac's `-partial` results, except the train columns (fixed on 28 Dec) |
| 16 Dec, rig A with only two videos | `completed`, exit 0, warning for the 3rd sound file. The same detections as the reference; sync within 0.2 ms |
| rig A (1 file) and the old device's 98 s file through `run_batch.jl --sync-rigs` | both `completed`; `error.md` says the old-device file cannot be placed on the clock (it was recorded half an hour later: right) |

Still to do at the end: the whole 16 Dec rig A and old device against `results/20261216_runner_sync_rigs`, a batch with faults on
purpose, and a run without Python. Compare with `scripts/compare_results.jl`.

## How it is built (what the code does not say in one place)

- `src/problem_log.jl` is the only place that catches: `attempt`, `log_error`, `log_warning`, `with_problem_log`. State is one
  global, `PROBLEMS`. A run without an open log keeps its entries until one opens. `plan_runs` forgets older ones.
- An inner `attempt` without `needs` throws `DriveGone` to the outer one, which waits and starts the recording again.
- `process_one` in `run_multitdoa_2.jl` keeps such an exception in `stopped`, because `run_memory_adaptive` would swallow it.
- In `_run_multitdoa_2`, `warnings` go to `calibration_used.json` and `warning.md`; `note!(text)` only to the first (routine, or
  in `error.md` already). Every `@warn` of any code ends up in `warning.md`, so routine messages must be `@info`.
- `log_failure` (calibration code) goes to `ClickerCalibration.FAILURE_HOOK[]` during a run: a detail of the next real error.
- `calibration_used.json` says `started` from the first moment on. `--skip-crashed` looks for that; for lining up rigs it is the
  file `session_sync.running`.
- Exit status 1 now means "`error.md` has an entry", also for a sound file or a rig that could not be lined up.
- Sync rule: `prep_coverage`, `prep_more_starts`, `prep_sync_problem` in `src/clicker_calibration/prepare.jl`; used by
  `prep_synchronize`, `pg_synchronize` and `p2_exact_sync`. More windows are only tried where a session failed before.

## Differs from the plan

- Date taken from the file name stays in `calibration_used.json`, but is no warning.
- "Rows outside the filmed time" is `@info`: every GoPro recording has some.
- `run_batch.jl` first runs `--dry-run`: it checks the arguments before anything is written.
- `--click-trains` also runs on `no_sync/`.

## Next: step 4

- Read `tools/media_identity.py`, `tools/gpmf_lens_info.py`, `tools/plot_validity_summary_2.py`, and their callers `_rs21_identify`
  (`rig_setter_2_1.jl`), `_v2_gpmf_lens_infos` (`calibration_v2.jl`), `validity_summary_2` (`pixel_status_2.jl`: calls Python and only
  warns when it fails, so a computer without matplotlib gets a `warning.md` every time), `_mt2_write`, `preset_bridge_2_1.jl:530`.
- The two identity tools are named with their hashes in frozen calibration records. Check that nothing compares them before adding even a comment.
- Add the summary plot to the failing steps in `test/calibrate_rig/runtime/test_runner_faults.jl` (`summary_plot_error`).

## Then: step 5

- As in the plan. Also: a recording without any click makes `--click-trains` fail (`clicktrain_features_2`: "has no labels").
  That is no error: write 0 trains, with the keys `features_csv` and `trains`, which `why_not_done` looks for.

## Open points found on the way

- `sync_rigs`: when lining up fails, a `session_sync.csv` of an earlier run stays.
- Nothing was tried on Windows.

## To clean up at the end

- `/media/spin/anas2/data/calf/upload/tmp_31_08_2026_test` (23 GB): my own copy of the 31 Aug session. Its check is done. Kept for a
  last run after step 5, then delete it (agreed in the plan).
- Scratch folder of the session: clones `wt`, `wt3`, outputs `out31`, `out_two`, `small_out`.

## Practical

- Do not edit `src/` while a test run or a real run reads it. Use a clone (`git clone --shared`, plus a copy of `Manifest.toml` and a
  link to `.venv`) for long runs.
- Test files run side by side with `test/runtests.jl <words>`; the full suite takes about 10 minutes.
- A run redirected to a file (`> file 2>&1`) shows its messages there only from time to time; look at the results folder instead.
- `warning.md` keeps earlier runs, so tests must delete their results folder first.
