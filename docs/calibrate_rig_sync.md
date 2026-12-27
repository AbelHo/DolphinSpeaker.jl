# calibrate_rig: recorder ↔ camera sync

How the recorder's clock is mapped onto the video, for preparation (`prepare_session_generic`, light and full) and for
the calibrated runtime (`run_contiguous_folders_calibrated_2_1`). Code: `src/clicker_calibration/prepare_generic.jl`
(sync functions) and `src/clicker_calibration/preset_bridge_2_1.jl` (runtime). Evidence:
`reviews/sync_drift_study_2026-11-30.md`.

## Quickstart

Preparation of one session with a sync fallback, through the plan runner
(`tools/run_calibrate_prepare_generic.jl PLAN.json`; any session's `sync` block overrides rig.json `sync`):

```json
{"sessions": [{"session_dir": "OUT/Off/A", "session": "Off", "mode": "light", "rig_path": "rig.json",
               "audio": ["rec_0001.WAV", "rec_0002.WAV"], "videos": ["GH010001.MP4", "GH020001.MP4"],
               "sync": {"claps": [{"video_file": "GH010001.MP4", "t_video_s": 3.20, "t_rec_s": 12.481},
                                  {"video_file": "GH020001.MP4", "t_video_s": 641.07, "t_rec_s": 1290.322}]}}]}
```

```bash
julia --project=. --startup-file=no --threads=auto tools/run_calibrate_prepare_generic.jl PLAN.json
```

The `sync` block, by case (use only the keys you need):

| case | `sync` block |
|---|---|
| camera records sound (default) | nothing, or `{"recorder_channel": 1}` |
| single clap | `{"claps": [{"t_video_s": 3.20, "t_rec_s": 12.481, "video_file": "GH010001.MP4"}]}` |
| double clap (recommended without camera sound) | two entries in `claps`, one near the start and one near the end |
| typed offset | `{"offset_s": -9.61, "offset_at_recorder_s": 0, "offset_uncertainty_s": 0.02}` |
| sync tone (T29) | `{"method": "sync_tone", "recorder_channel": 4, "band_hz": [2900, 3100]}` (band optional; `"end_band_hz": [1900, 2100]` adds the end tone) |
| each video with its own recorder file (T29) | add `"mode": "per_recording"` (any method; marks are per `video_file`) |
| known drift for a rig without a preset | add `"drift_ppm": 63.0, "drift_ppm_bound": 3.0` |
| force one method | add `"only": "camera_audio"` (or `"marked_event"`, `"offset"`) |

`t_video_s` is the time inside `video_file` (or on the session's video timeline when `video_file` is omitted);
`t_rec_s` is the time on the recorder take (files of one take joined end to end). `events` is accepted as a synonym
of `claps`. The same keys can be stored in rig.json `sync`.

Runtime on an ordinary recording folder (the sync is fitted first, then reused by the pipeline):

```julia
run_contiguous_folders_calibrated_2_1(folder, "rig.json"; res_dir="results",
    sync_spec=Dict("claps"=>[...]))          # optional; default: camera sound
```

## Methods, in the order they are tried

All produce `t_video_global = scale × t_recorder + offset_s` (`scale = 1 + drift`).

1. **Camera sound** (`pg_sync_session` → `prep_synchronize` for integer WAV synced on channel 1, else `pg_synchronize`;
   chapter bases by `p2_exact_sync`). Many 6 s waveform windows, robust straight-line fit, drift measured per
   recording. Used whenever every chapter has an audio track; the others are tried only if it fails.
2. **Marked claps or flashes** (`pg_sync_from_marks_2`): one, two or more marks.
3. **Typed offset** (`pg_sync_from_offset_2`).

**Sync tone** (T29, rig.json `sync.method = "sync_tone"`, `sync_generic_2.jl`): a tone fed to the camera's sound
input and to one recorder channel (`recorder_channel`, not a hydrophone channel). Tried first (instead of the camera
sound, which then carries the tone, not the scene), then the marks and the offset. The onset is found with the logic of
`findVidAudioBlip` / `findAudioBlip` (`src/synchronization.jl`, as `process_one_set` uses them; those functions are
untouched): zero-phase Butterworth-4 band-pass (`band_hz`, default 2900–3100 Hz), then the first sample whose
envelope exceeds 0.5 × its maximum (`tone_threshold`, the same for the first video's sound and the first 4 s of the
recorder channel, so the onset bias cancels). findTrigger's last step (the largest sample within 0.5 s) is dropped: for
a steady tone it lands anywhere inside the tone. A tone must stand out (envelope peak ≥ 8 × its median). One mark (timing sd `tone_uncertainty_s`, default 2 ms) plus the drift prior, as a single clap. No tone found:
status `tone_not_found` with a message.
**End tone** (T29 phase 2, optional `end_band_hz`): the old device (rig `calf_hk_old`) plays 3 kHz at the start and
2 kHz about 5 min later (near the end of each 6-min file), on recorder channel 4 and in the camera sound. With
`end_band_hz` set, the end tone's onset is found the same way in the camera sound after the start tone, then on the
recorder channel within ±2 s (`end_search_s`) of where the start tone puts it; the two marks plus the drift prior
give offset AND drift (as a double clap; `tone.end_tone` reports both times and `drift_ppm_from_tones`). End tone
missing in either: one mark, as without `end_band_hz` (`tone.end_tone.status` says where it was missing).

**Matched filter** (T29 v4, `sync.timing = "matched_filter"`, the default; `pg_sync_from_tone_mf_2`): the old device's
sync signals are short Hann-windowed bursts (0.25 s, 3 kHz at the start, 2 kHz ~27 s before the end) on a camera input
that clips, has AGC and 50 Hz hum whose harmonics sit on 2 and 3 kHz, so the onset rule above moves by more than 100 ms
with the pre-filter. The matched filter is a port of `scripts/flac_video_sync_drift.py`: at 20 kHz, band-pass ±150 Hz
around the band's centre; the burst is found on the clean recorder channel (start: first 30 s, end: last 90 s of the
file; envelope peak ≥ 30 × median, length 0.15–0.40 s, frequency within 15 Hz), an ideal Hann tone with that frequency
and length is the template, its peak gives the recorder time and, within ±30 s, the camera time; the camera time axis
comes from the decoded audio-frame timestamps (gaps respected). Camera match: peak ≥ 8 × median and ≥ 2.5 × the second
peak. If the start burst cannot be used (on either side), the end burst alone gives the offset, with the drift from
the session's other pairs or the prior; such an end burst may be faint: ≥ 4 × median (`faint_mf_snr`) with the same
2.5 × second peak and an offset within ±5 s (`faint_max_offset_s`); a start burst that agrees with that end burst
(≥ 4 × median, implied drift within 130 ppm, `faint_max_drift_ppm`) is still used as the first mark. Same results as the script (≤ 0.0005 ms on the 2023 clicker pairs and the 2025 Old_device pairs,
`calibration_runs/t29/v4/`). Start + end burst give offset and drift; a pair without an end burst takes the drift of the
session's other pairs (below). `sync.timing = "onset"` keeps the rule above.

**Picture lag** (T29 v4, rig `camera.video_lag_s`): the sync lines the recorder up with the camera's SOUND; the
picture can lag that sound (≈ 0.2 s for the IP cameras of the old device). Preparation maps a click to the frame shown
at its camera-audio time + the lag (events.csv `video_global_time_s` is that picture time); the runners
(`run_contiguous_folders_multitdoa_2`, `run_contiguous_folders_calibrated_2_1`) and the spot check use the profile's
`timing.video_lag_s` (else the rig's value, else 0) and record it in `calibration_used.json` (`video_lag`).

**Per-recording sync** (T29, `sync.mode = "per_recording"`; `pg_sync_per_recording_2`): for recordings that stop and
start again, video file k was recorded with recorder file k (same count, in order). Each pair is synced on its own by
the order above; the result has one affine per recorder file (`pieces`: `recorder_start_s`, `recorder_end_s`,
`offset_s`, `scale` on the session's concatenated recorder timeline and global video timeline). Preparation
(`pg_map_stage` via `pg_video_time_2` / `pg_sync_uncertainty_2`), the multitdoa runner (`_mt2_video_time`), the
classic calibrated runner and the spot check use the piece that holds each click. Discovery (driver) makes one
clicker session of such a folder: declared by the rig's `sync.mode`, or found for a generic rig (not a GoPro + D3
preset) whose folder holds two or more separate video recordings, each with one recorder file.
`run_contiguous_folders_multitdoa_2` leaves a pair that cannot be synced out of the session (`file_errors` in
calibration_used.json) and analyses the others; it stops only when no pair can be synced.

Nothing works → status `needs_sync` with a plain message that says what to mark now and what to record next time
("clap twice: at the start and at the end").

The runtime (`fit_folder_sync_affine_2`) uses the D3 runner's own fit (`fit_folder_sync_affine`) for integer WAV +
2704×1520 video with 48 kHz camera audio, so D3 results stay identical; any other rig uses the order above. A missing
ffmpeg/ffprobe (`FFMPEG`/`FFPROBE`, else the PATH) or a failed sync stops the run with a plain message instead of
falling back silently to a constant delay (`allow_constant_fallback=true` restores the old fallback, with a warning).

## Clock drift prior (single clap, double clap, typed offset)

The camera and recorder clocks run at slightly different rates. The drift study (23 recordings) found it stable per
rig: A 60.2–64.0 ppm (median 61.7), B 64.2–66.7 ppm (median 65.1). Ignoring it costs 64 ppm × elapsed time:
38 ms (≈ 2.3 frames at 60 fps) after 10 minutes. The prior (`pg_drift_prior_2`) is taken from, in order:

1. the session's `sync` block: `drift_ppm`, `drift_ppm_bound` (default bound 5 ppm);
2. rig.json `sync`: the same keys;
3. the preset table `PG_DRIFT_PRIORS_2`: `gopro_d3_A` 61.7 ± 3 ppm, `gopro_d3_B` 65.1 ± 3 ppm;
4. otherwise 0 ± 100 ppm (unknown device).

The marks and the prior are combined by least squares (`_pg_marked_fit_2`): each mark has a timing sd
(`mark_uncertainty_s`, default half a video frame), the drift has the prior's sd. So:

- **single clap:** offset from the clap, drift from the prior. With a preset prior the error 10 minutes from the
  clap is about the mark error plus 3 ppm × 600 s ≈ 2 ms, instead of 38 ms without one;
- **double clap:** two claps far apart measure the drift; with a good prior the result is never worse than either.
  Two claps that disagree with the prior by more than 4 sd (typically one mark on the wrong clap), or three or more
  marks off a straight line, give `marks_inconsistent` with a message naming the problem;
- **typed offset:** valid at `offset_at_recorder_s` (default 0, the start of the take); the clock runs at the prior
  drift from there.

The sync record (`sync_affine.json`) keeps `drift_prior`, `drift_from_marks_ppm` (± sd), `marks_vs_prior_z`,
`mark_kind`, `mark_sigma_s`, `mark_span_s`. Event-time uncertainty: 2 sd at the marks, growing by 2 sd of the drift
per second outside them (`max_residual_s`, `clock_scale_uncertainty`, read by `pg_sync_uncertainty`).

## Tests

```bash
julia --project=. --startup-file=no --threads=auto test/calibrate_rig/prepare/test_prepare_generic.jl
julia --project=. --startup-file=no --threads=auto test/calibrate_rig/runtime/test_runtime_2_1.jl
```
