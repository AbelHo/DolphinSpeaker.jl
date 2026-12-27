# Playing raw video and raw recorder sound in sync (`sync_delay.csv`)

`run_contiguous_folders_multitdoa_2` writes `sync_delay.csv` into every results folder. It holds everything a player
needs to put the camera files and the recorder files back together, with no other file:
- the clock drift between camera and recorder (A/B about +63 to +66 ppm, about 0.1 s over 26 min);
- for the old device, a separate offset and drift for each recording;
- the picture lag (old device 0.207 s; GoPro 0).

This page gives the formulas and the player algorithm. For the whole picture (rigs, sync methods, all output files, how to
build a viewer), start with [sync_guide.md](sync_guide.md).

Short version for joining files with ffmpeg (two numbers per session for A/B, per recording for the old
device): [sync_simple.md](sync_simple.md).
In a browser, without joining anything: [sync_browser.md](sync_browser.md) (`tools/web/sync_player.js`).

> **No sync needed?** Use the rendered video (`render=true`, `..._DYnormalized-audio.mp4`): its recorder sound is
> already placed this way.

## The table

One row = one stretch of one recorder file that one video file filmed. Rows are in recorder order. A recorder moment
that is in no row was not filmed: for example before the camera started, after it stopped, or in the tiny gap
between two GoPro chapters.

| column | meaning |
|---|---|
| `foldername` | the recording folder |
| `delay_s` | **old meaning**, kept for old scripts: on the joined timelines, video time = recorder time + `delay_s`, at the start of this row. Approximate (see the end of this page). |
| `confidence` | empty (the old runner's score; fit quality is in `sync_affine.json`) |
| `recorder_file`, `video_file` | the two files this row links |
| `recorder_from_s`, `recorder_to_s` | the stretch, in **recorder file time** (s from that file's first sample) |
| `offset_s`, `drift_ppm` | the link: see below |
| `video_lag_s` | how much later the camera's picture shows a moment than its own sound (s) |
| `recorder_file_start_s`, `video_file_start_s` | where the two files start on the joined timelines (files one after another) |

All times are in seconds. A **video file time** is the player's position in that file (`video.currentTime`), with
time 0 at the file's start. This assumes the file's first frame has time stamp 0, as on the GoPros and the old
device's camera; otherwise subtract `first_pts_s` from `frame_map.json`.

## The formulas

Let `k = 1 + drift_ppm / 1e6`. In a row, for a recorder file time `r` with `recorder_from_s <= r < recorder_to_s`:

```
camera-sound time in video_file:  s = offset_s + k * r
picture time in video_file:       v = offset_s + k * r + video_lag_s
```

The other way: for the picture at video file time `v`, the recorder file time is

```
r = (v - video_lag_s - offset_s) / k      valid only if recorder_from_s <= r < recorder_to_s
```

Joined timelines (as in the CSVs' `time_s` / `t_video_s` and `combined_*__audacity_video.txt`):
- recorder time = `recorder_file_start_s + r`;
- video time = `video_file_start_s + v`.

**Frames.** In a video file, the frame shown at `v` is the last frame whose time stamp is at or before `v`. For the
GoPros that is `floor(v * fps)`. **Not for the old device:** its videos have missing frames, so this is wrong for about a
third of the detections. Use `chapter` and `frame_pts_s` from `<method>_status.csv` instead. The overlay CSVs count frames over all video files in order: add the
frames of the earlier files (`frame_map.json`, `cum_frames_before`).

## Player algorithm (the video is the master clock)

1. **Find the sound for the picture.**
   - When video file `F` is at time `v` (start, after a seek, after switching files), look at the rows with
     `video_file == F`.
   - For each row, compute `r` with the inverse formula. Take the row where `recorder_from_s <= r < recorder_to_s`.
   - Play that row's `recorder_file` from `r`. If no row fits, this moment has no recorder sound: stay silent.
2. **Play at the right rate.**
   - The recorder must play `1/k` times as fast as the video: `audio.playbackRate = video.playbackRate / k`, for
     example 0.9999342 for B.
   - Browsers may round the rate, so also step 3.
3. **Keep it locked.**
   - About every 250 ms (and on `timeupdate`), recompute `r` from `video.currentTime` and compare it with
     `audio.currentTime`.
   - **More than 20 ms off but less than 0.25 s:** correct gently. Set the audio rate a little faster or slower,
     for example ×(1 ± 0.01), until the error is under 5 ms, then go back to `video.playbackRate / k`.
   - **0.25 s or more off** (or after a seek): set `audio.currentTime = r`.
4. **Moving to the next row.**
   - When `r` reaches `recorder_to_s`, find the row again (step 1).
   - On A and B a recorder file can change in the middle of a video file (row 2 → 3 below). Start the next
     recorder file at its `recorder_from_s`.
   - Between GoPro chapters there is a gap of about 10 ms with no row, which the player can ignore.
5. **Pause and seek.** Pause both together. On seek or file change, go to step 1.

To show a label or a click given in recorder time on the video, use the forward formula with the row that contains
`r`. It gives the video file and the picture time `v`; seek the video there. The `combined_*__audacity_video.txt`
labels are already converted: they are in joined video time. Subtract the `video_file_start_s` of the video file
they fall in.

**Recorder files a browser cannot play.** Examples: 500 kHz FLAC, or 5-channel 24-bit WAV. Make a playback copy
with ffmpeg, e.g. `ffmpeg -i rec.flac -ac 2 -ar 48000 rec_play.m4a`. Resampling does not change times, as long as
the copy starts at the first sample: do not trim it.

## Example: rig B, TDA 2026-02-06

| recorder_file | video_file | recorder_from_s | recorder_to_s | offset_s | drift_ppm |
|---|---|---|---|---|---|
| 260206_002_0001.WAV | GH010059.MP4 | 38.665 | 570.161 | −38.667 | 65.756 |
| 260206_002_0001.WAV | GH020059.MP4 | 570.171 | 745.011 | −570.209 | 65.756 |
| 260206_002_0002.WAV | GH020059.MP4 | 0 | 356.657 | 174.851 | 65.756 |
| 260206_002_0002.WAV | GH030059.MP4 | 356.667 | 745.011 | −356.690 | 65.756 |
| 260206_002_0003.WAV | GH030059.MP4 | 0 | 143.152 | 388.369 | 65.756 |

Here `k = 1.0000657564`.
- **Example 1.** GH020059 at `v` = 300 s: row 2 gives `r = (300 + 570.209)/k = 870.152`, outside 570.171–745.011.
  Row 3 gives `r = (300 − 174.851)/k = 125.141`, inside. So play 260206_002_0002.WAV from 125.141 s.
- **Example 2.** The recorder ran 38.7 s before the camera started, so the first 38.665 s of file 0001 are not in
  any row (not filmed).
- **Example 3.** File 0003 runs past the end of GH030059, so it is filmed only up to 143.152 s.

The old device has one row per recording, each with its own `video_file`, offset and drift, and
`video_lag_s = 0.207`.

## Old scripts that read `delay_s`

Old scripts take `delay_s` of the first row and treat it as constant, for example
`add_offset_to_audacity_file(...; offset=:auto)` in `src/run_hydromoth.jl` and the web UI frame offset in
`src/compare_tdoa.jl`. That ignores the drift:
- A/B: the error grows by about 66 ms per 1000 s, reaching about 0.1 s, or 6 frames at 60 fps, at the end of a
  26-minute video.
- Old device: it also ignores each recording's own offset (−0.49 … 3.05 s on TDA) and the picture lag.

For anything exact, use the formulas above or the `_video` label files.
