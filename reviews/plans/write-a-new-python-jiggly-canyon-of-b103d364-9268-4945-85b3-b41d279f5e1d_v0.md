# Plan: audio-transient → video-pixel A/V offset and clock-drift script

## Context
`/media/spin/anas2/data/calf/sync_test/2/` holds 2018 sync-test captures from an RTSP IP camera (ffmpeg 4.0.2 stream copy
to Matroska; H.264 1920x1080 25 fps + MP2 16 kHz mono). The user wants a new Python script in `scripts/` that, for ANY
video file, (1) finds transients in the audio track, (2) finds video pixels whose changes are time-locked to them,
(3) prints the offset and clock drift between video and audio. Build/test on `vidSy2.mkv` (35.9 s), then run on
`vidSyLong2.mkv` (4.53 h, 3.5 GB), then write a small markdown report about the recording into the same folder.

## What the data showed (read-only exploration, nothing written to the data folder)
- Audio: 5-10 ms full-scale clicks. vidSy2: 8 clicks (3.24 ... 33.22 s), noise floor rms 0.037. vidSyLong2: digital
  silence (rms 1e-4) + 54 clicks in 6 clusters (155 s, 1129 s, 1180 s, 2095 s, 15458 s, 16300 s); a 3.7 h gap between the
  3rd and 4th cluster gives the drift baseline.
- Video: an indicator patch near x 1068-1080, y 772-784 (1080p) toggles state ~0.2 s after every click (121 <-> 189).
  A global lights-on step at 11.12 s (vidSy2) and a 2 s codec refresh pattern are confounders; keyframes every 11.04 s.
- Container timestamps: first 7 video packets share pts 0.40 s (non-monotonic-DTS clamp); long file has 76 video gaps
  (50.7 s missing, first at 3219 s) and audio pts gaps totalling 1.584 s (largest 1.0 s at 3874 s). Mapping audio
  samples by sample count would put the last two clusters 1.58 s too early, so audio time MUST come from packet pts.
- PyAV prototype (independent decoder): per-cluster median offsets +0.222, +0.215, +0.219, +0.220 s, so about +0.22 s
  with no visible drift (< 1 ppm over 4.3 h).

## Design (single file `scripts/av_sync_offset_drift.py`; stdlib + numpy + scipy + matplotlib; ffmpeg/ffprobe via subprocess)
Runs under `.venv/bin/python -I` (repo standard, no PyAV there) and under miniconda python3.
1. probe (ffprobe json) -> audio packet pts/duration (ffprobe csv) -> decode audio (ffmpeg s16le mono, native rate).
2. sample index -> container time through packet pts (handles gaps); fall back to sample counting with a warning.
3. Click detection: 2.5 ms block energy (dB), rising-edge peaks with >= `--ratio-db` prominence over the local
   background and `--min-db` floor, refractory `--min-sep`; event time = max-|x| sample. Cluster events (gap > 30 s).
4. Video windows: ffmpeg `-copyts -ss` window decode to small gray frames (default width 480) with `showinfo` pts_time
   per frame, `-fps_mode passthrough`. Short videos (<= 300 s): decode all. Long: merged windows around the events
   (<= 400 events, evenly spread) + 6 quiet control windows.
5. Localisation: z = |frame diff| / per-pixel robust scale (control frames), clipped at 20. Event-locked mean A(lag, pixel)
   over lags +-`--max-lag` (default 1 s). Peak = best (lag, pixel). Significance: 100 surrogate event sets drawn at random
   control times (same N) -> p-value; mask = connected pixels >= max(0.5 peak, null q99) around the peak (+1 px dilation).
6. Timing: per event, mean |diff| over the mask in a narrow window around event + best lag (half-width limited by the
   neighbour-event gap); response must exceed control median + 8 MAD; video time = |diff|-weighted centroid over +-2 frames
   (sub-frame). QC per event; phase-diversity warning if event times lock to the frame grid.
7. Fit: d_e = t_video - t_audio vs t_audio, outlier screening (MAD), OLS on inliers, bootstrap 95% CI.
   Convention (same as docs/calibrate_rig_sync.md): `t_video = (1 + drift) * t_audio + offset`; drift in ppm and ms/hour.
8. Outputs in `--out-dir` (default `<video dir>/<stem>_avsync/`): `avsync_result.json`, `events.csv`, `avsync_summary.png`;
   console summary. `--selftest` builds a synthetic clip with known offset/drift and asserts recovery.

## Verification
1. Synthetic self-test (offset +0.220 s, drift +150 ppm, decoys): recovered within 5 ms / 15 ppm.
2. vidSy2: 8 clicks found, mask at the indicator patch, offset about +0.2 s, p < 0.05; negative control with shifted
   events is not significant; numbers agree with the PyAV prototype.
3. vidSyLong2 (run pinned with `taskset -c 16-27`, local machine only; not in code/docs): all 54 events,
   per-cluster offsets, drift with CI; expected runtime minutes (< 30 min, so no long-task log needed).
4. Report `sync_test_2_report.md` in the data folder (recording facts, stimulus, results, caveats, how to reproduce).
   RTSP credentials in the logs are NOT copied into the report (flag only).

## Out of scope / rules
New files only (no edits to existing functions). No commit unless asked (stage explicit paths if so).
