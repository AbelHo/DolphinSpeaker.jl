# Rendered overlay video: correct sync, drift and picture lag (and one CSV edge case)

## Context

You asked whether `render=true` in `run_contiguous_folders_multitdoa_2` produces a correct video with the new
per-recording sync, clock drift and picture lag, and whether the CSVs use the latest methods. I read the code
(`src/run_multitdoa_2.jl`, `src/video.jl`, `src/media_info.jl`) and the TDA_06022026 results.

### The CSVs: correct (one edge case to guard)
- **Frame numbers.** Every row goes through `_mt2_frames_2`. That applies:
  - the per-recording sync pieces (Old) or the single drift fit (A/B);
  - the picture lag (Old: 0.207 s);
  - the exact frame times of every chapter.

  A sound from a time the camera wasn't filming is marked `in_video=false` and gets no pixel.
- **Times.** `time_s` is on the recorder timeline and `t_video_s` is the picture time. `chapter` and `frame_pts_s` give the frame's position within its file.
- **Pixels.** Pixels come from the installed profile chosen for that folder:
  - Impulse1–4 and tonal sounds go through the active calibration;
  - Impulse5/6 go through the calibrated `tdoa2dir`;
  - the image size comes from the profile.
- **Edge case, not hit on TDA.** In per-recording mode, a sound recorded after its own video file ended would be mapped into the *next* recording's first frames. It should be marked not filmed instead. I checked all 5 TDA Old recordings: each one's sound falls inside its own video, so no TDA output changes.

### The rendered video: not correct
`_mt2_render` draws the markers on the right frames, because it uses the same CSV. But:
1. **Old device: no video at all.** The join step stream-copies the old camera's .mkv, including its μ-law sound, into an .mp4. MP4 cannot hold μ-law, so ffmpeg stops. I checked this: "Could not find tag for codec pcm_mulaw".
2. **The sound is placed with one fixed shift.** `combine_vidau(...; vidau_syncdiff=sync_model.offset)` glues the recorder files end to end and shifts them all by one number. That ignores:
   - **Drift.** A and B run 63–66 ppm fast. By the end of the 26-minute TDA video the sound is about 0.1 s (≈6 frames) off; over an hour it would be about 0.23 s.
   - **Old's per-recording offsets** (−0.49, 0.40, 1.25, 2.15, 3.05 s). The 5th recording's sound would be about 3.5 s early.
   - **The picture lag.** On Old the click would be heard about 0.2 s before its marker appears.
   - **Timing of the overlay video.** The overlay is re-encoded at a constant frame rate, frame k at k/fps. For Old that removes the small gaps between recordings: 0.27 s by the 5th recording.
3. **A negative shift** (A and B: the recorder started 38 s before the camera) relies on how ffmpeg handles negative timestamps, which is fragile.
4. `calibration_used.json` → `rendered_video` names the joined copy, not the final video.
5. **Leftover file.** A full concatenated copy of the recorder audio stays in the results folder (6.4 GB for A).
6. **No test checks alignment.** The render test only checks that the files exist.

## Proposal (all new code in `src/run_multitdoa_2.jl`; pre-2026-11-16 functions untouched)

**Principle.** The rendered video keeps the camera's own frames, so frame k in the video = `frame` k in the CSV. The recorder sound is placed on that video's timeline with the same mapping the CSV uses. A click is then heard on the frame where its marker is drawn, including the picture lag.

1. **`_mt2_join_video_2`.** Joins the video only (`-map 0:v:0 -an -c copy`), which fixes Old. It then checks that the joined frame count equals the sum of the frame tables; if not, it stops with a plain message, because the markers would shift.
2. **`_mt2_output_map_2`.** Turns recorder time into time in the rendered video.
   - It starts from `_mt2_video_time` (pieces, drift, lag).
   - Fractional frame index: a straight line fitted to each chapter's frame times (exact for GoPro and the old camera, the average rate for a camera with uneven frame times).
   - It divides that index by the overlay's frame rate (`get_fps` of the joined video, the same value the overlay writer uses).
   - The result is a short list of straight-line segments: one per (recorder file × sync piece × chapter) overlap. A per-recording piece only maps into its own video file.
3. **`_mt2_mux_2`.** One ffmpeg command builds the soundtrack and the final file.
   - For each segment, it takes the exact sample range of the recorder file and corrects the speed (`asetrate`, then resampling to 96 kHz, AAC's maximum). It places the segment at its exact sample position (`adelay …S`).
   - It mixes the segments, puts silence where no recorder sound exists, and trims the track to the video's length.
   - Loudness is normalised as before.
   - The video stream is copied without re-encoding when it is already yuv420p. That saves the current second full encode, about half the render time.
   - Every segment is placed at an absolute position, so rounding never builds up: under 1.5 ms per chapter at 192 kHz.
   - All recorder channels are kept, as now. No concatenated recorder copy is written.
4. **`_mt2_render_2`** replaces the `_mt2_render` call. `calibration_used.json` records:
   - the final video path;
   - a `render_audio` block: segments, lag used, the largest rounding error.

   The joined copy and the silent overlay are kept as now.
5. **CSV guard.** Each sync piece carries the index of its own video file (from `pieces[*].video_file`). `_mt2_frames_2` and the render map mark a sound outside its own video as not filmed.

## Verification
- **Unit tests** (`test/calibrate_rig/runtime/test_multitdoa_2.jl`). The map with pieces, drift, lag and several chapters must satisfy one rule: for every filmed row, `floor(output time × fps) == frame` in the CSV. Also checked:
  - no overlapping segments;
  - a negative start is cut at 0;
  - the edge-case sound is marked not filmed.
- **End-to-end synthetic render** with lag and drift. Decode the final MP4's sound, find the clicks, and check that each is within half a frame of its marker's frame time.
- **TDA, CSV unchanged.** Recompute the frames from the saved `*_status.csv` times with the new code; they must be identical for A, B and Old. This is a short script; detection is not rerun.
- **TDA renders.** Render Old and B with `render=true` in the background, unpinned as you allowed. My estimate is about 30–40 min each; this hasn't been timed. For about 30 loud clicks per device, spread over every recording or chapter, measure the click in the final video's sound against its marker's frame time. Target: within one frame (Old 50 ms, B 17 ms). I'll report the measured offsets, run times and file sizes.
- **Test suites.** The runtime and Julia v2 suites.
- **Docs and commit.** Update hand-off §10, the change log, and the quickstart and `calibrations/README.md` render notes. Commit with explicit paths only.
