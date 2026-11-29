# T25 report: speed and a per-setting checklist (2026-11-30)

All runs on this machine pinned to the 12 E-cores (`taskset -c 16-27`, the CPU-fault rule), prelabel off, reviews
reused with the T18 mapping, scratch registries (the installed registry was never touched by these runs; its one
change today is the lead's commit 089feaa).

## Benchmark: 1 configuration (Off: A checkerboard + the A+B clicker session, smoke on its own clicker folders)

| stage | BEFORE (HEAD code), s | AFTER (final code), s | what changed |
|---|---:|---:|---|
| S0+S1 data check | 531 | 505 | full prepare once (kept for S3), board size probed once, detections cached |
| S2 lens | 473 | 229 | cached detections (1.9 s instead of 80 s), every core, no repeated generic refit |
| S3 prepare | 263 | 35 | reuses the data check's sessions; only the rough positions are redone |
| S6 fit | 126 | 85 | one Julia process for all settings |
| S7 install | 49 | 25 | one Julia process |
| S8 smoke | 5693 | 424 | no overlay video (encoded twice at ~1x real time), packet timestamps, one Julia |
| S9 report | 5 | 6 | |
| **total** | **7140 (119 min)** | **1309 (21.8 min)** | |
| **without smoke** | **1447 (24.1 min)** | **885 (14.8 min)** | |

The AFTER row is the repeat with the final code (t25_after2), with the 269 s that two of its jobs waited for another
agent's heavy job removed (receipts' `queue_wait_s`); the first AFTER run (t25_after, no waiting) took 884 s without
smoke, the same. BEFORE was measured, not estimated: my earlier "about 30 min" missed that the default smoke runs on the
whole 15-min clicker folder and encodes its overlay video twice (48 min per rig).

Target 8-12 min: not reached on 12 E-cores (14.8 min without smoke). What is left is CPU-bound work:
- frame extraction, about 70 s per session (two sessions at once took 2x as long each: ffmpeg already fills the CPU);
- the board size probe, about 95 s (the user can skip it by entering the size, e.g. 9x6);
- board detection, about 85 s (it does not scale past about 8 of these E-cores);
- the lens fits, about 150 s;
- the smoke detection, about 3.5 min per 15-min recording.

The 8-12 min estimate assumed all 28 cores; it could not be measured here (CPU fault).

## Full A/B campaign (6 sessions, 3 boards, Tutti smoke) against T18

| | T18 | T25 (t25_full) |
|---|---:|---:|
| total | 94 min | 56 min (about 49 without the forced re-prepare below) |
| without smoke | 77 min | 49.5 min |
| S1 data check | 28.0 min | 25.8 min |
| S2 lens (3 settings) | 26.9 min | 13.3 min |
| S6 + S7 | 8.0 min | 2.5 min |
| S8 smoke (Tutti A, B) | 17.4 min | 6.7 min |

S3 took 469 s instead of about 60 s because another agent edited `prepare_generic.jl` at 03:30 during the run (drift
prior, pg_sync_session_2): T21's stage cache correctly re-ran the five sessions prepared before the edit.

## Identity (compare script: scratchpad t25/compare_t25.py; JSON next to the work dirs)

- 1 configuration, AFTER vs BEFORE (`t25_compare_after2_vs_before.json`): identical.
  - Lens numbers are identical.
  - Data-check verdicts and missing lists are identical.
  - Events, frames and split are identical, and `event_snippets.f64` is bit-identical.
  - Fits: rotation and camera are bit-identical, with identical metrics and acceptance criteria.
  - Smoke: `detection_pixels_status.csv` and the sync are bit-identical.
- Full campaign vs T18 (`t25_compare_full_vs_t18.json`):
  - Off is identical (lens, fits).
  - On: the lens is identical (one extra detected view is rejected as an outlier, leaving the same 61 views).
  - Events/snippets/split/frames identical in all 6 sessions; acceptance status identical in all 6.
  - Smoke pixel-status files are bit-identical for A and B.
  - Boost differs by one board view, and the two Boost fits then differ by 0.020 deg (A) and 0.018 deg (B), with
    the same provisional verdict and the same pass/fail per criterion (e.g. held-out 3.600 vs 3.599 deg).
- Why Boost differs: OpenCV's `findChessboardCornersSB` depends on the earlier calls in its process.
  - Shown with the unchanged T18 code: each of the 8 differing frames gives T18's corners in one order and T25's in
    the other (frame alone in a fresh process vs after another frame).
  - So T18's own S2 result depended on which worker got which frame: it is not reproducible bit for bit by any rerun.
  - The same effect made me keep the pattern probe as one in-order task per frame (a per-size split changed small
    sub-sizes; reverted).
  - The data-check verdict words are identical to T18. Its click counts per region differ because T18's run-2 data
    check already had S2's lens for the rough positions; the like-for-like Off comparison is identical.
- Option (not done): a fresh worker process per frame would make the detection repeatable. It would cost about 30 s
  per setting, and it would change a few frames vs T18 once.

## Checklist: one card per camera setting

44 items became 7: one card per (rig, setting) plus the final report. Each card has one verdict
(Ready / Provisional / Needs more recordings / Not installed), at most 3 actions under 200 characters, and "Details in
the report". Data-check items are replaced by the card once a fit exists. The step items stay in
`checklist_details.json`. The A/B campaign (t25_full/checklist.md):

```
Provisional: GoPro A, HyperSmooth Boost. Installed, marked provisional: the checkerboard misses part of the picture; it misses the clicker by 3.6° on clicks it was not fitted to; it is not better than the uncalibrated array.
  1. Film the checkerboard again in this setting: hold it still for 3 s in the top-left and bottom-right parts of the picture, then sweep it slowly across that area.
  2. Record a new clicker session in open water, 1 to 4 m from the array, with the clicker held still at many places in the picture (top, bottom, corners).
Provisional: GoPro A, HyperSmooth On. Installed, marked provisional: the checkerboard misses part of the picture.
  1. Film the checkerboard again in this setting: hold it still for 3 s in the bottom third of the picture, then sweep it slowly across that area.
Provisional: GoPro A, Stabilisation off. ... misses part of the picture; it misses the clicker by 3.2° on clicks it was not fitted to.
  1. Film the checkerboard again ... in the bottom third and the middle-right part of the picture ...
  2. Record a new clicker session in open water ...
Provisional: GoPro B, HyperSmooth Boost / HyperSmooth On / Stabilisation off. Installed, marked provisional: the lens was measured on another camera; (Boost) it is not better than the uncalibrated array / (On) misses the clicker by 8.3° / (Off) by 5.2°; the camera angle changed by 3.1-3.6° since the last calibration.
  1. Film the checkerboard with GoPro B in this setting: hold it still for 3 s in every corner and edge, then sweep it slowly across the whole picture.
  2. Record a new clicker session in open water ...
  3. If the camera or the array was re-mounted, say so in Rig settings with the date; otherwise check that the mount is tight.
OK: Final report ready.
```

## Open issues

- Board detection is not repeatable bit for bit (OpenCV, above).
- The runtime's validity plot (tools/plot_validity_summary_2.py) fails in the smoke run with "No module named
  matplotlib", although the repo .venv has it and `_v2_default_python()` points there in a plain session. This already
  happened in T18. Only the plot is missing; the CSV is written.
- The smoke peak memory is 22-24 GB for a 15-min recording, as before T25 (the runtime, not the driver). That is too much
  for a 16 GB laptop.
- Another agent was editing `prepare_generic.jl` / `preset_bridge_2_1.jl` (drift prior) during these runs. Its edits
  keep the T25 additions.
