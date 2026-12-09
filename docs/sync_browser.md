# Synced playback in a browser (JavaScript)

Play the raw camera files and the raw recorder files in a web page, in sync, **without joining them first**. Use
`tools/web/sync_player.js` with the `sync_delay.csv` of the results folder ([what the table means](sync_delay.md)).
- The same code works for rigs A/B (one sync per session) and the old device (one sync per recording, with its
  0.207 s picture lag): both are described the same way in the table.
- To make files instead, see [sync_simple.md](sync_simple.md).

## Use

```html
<video id="v" muted controls></video>   <!-- muted: the camera's own sound is not wanted -->
<audio id="a"></audio>
<script type="module">
  import { parseSyncDelay, SyncedPlayer } from "./sync_player.js";
  const rows = parseSyncDelay(await (await fetch("results/B/sync_delay.csv")).text());
  const player = new SyncedPlayer(document.getElementById("v"), document.getElementById("a"), rows, {
    videoUrl: (name) => `media/B/${name}`,                      // the camera files
    audioUrl: (name) => `media/B/play/${name}.m4a`,             // playback copies of the recorder files
  });
  player.open(0);                                               // first video file, time 0
  // a seek bar over the whole session:  player.seekSession(seconds)
</script>
```

## How it works

- **Playlist, not joining.** `videoFiles(rows)` lists the video files in order. Each plays in the `<video>`
  element, and the next one opens when it ends. `seekSession(T)` turns a time on the whole session into
  (file, time) through `video_file_start_s`.
- **The video is the master clock.** About every 200 ms, and on play, seek and rate change, the player:
  1. reads the picture time `v` (with `requestVideoFrameCallback` where available, else `currentTime`);
  2. finds the row of `sync_delay.csv` for this video file that contains
     `r = (v − video_lag_s − offset_s) / k`, where `k = 1 + drift_ppm/1e6`;
  3. plays that row's recorder file at `r`. No row: the recorder was not running, so the sound pauses.
- **Rate and drift.** The sound plays at `video rate / k`.
  - **Off by more than 20 ms:** it plays up to 5 % faster or slower until within 5 ms (no audible jump).
  - **Off by more than 0.25 s:** it seeks.
  - **When the recorder file changes** (A/B mid-chapter, the old device per recording): it loads the next one and
    re-aligns.
- **Labels and clicks.**
  - `pictureAt(rows, recorderFile, r)` gives the video file and the picture time to seek to;
  - `recorderAt(rows, videoFile, v)` gives the way back.

## Before you serve the files

- **Recorder files:** browsers cannot play the Zoom's 5-channel 24-bit 192 kHz WAV or the old device's 500 kHz
  FLAC. Make playback copies, e.g. `ffmpeg -i rec.WAV -ac 2 -ar 48000 rec.WAV.m4a`. This does not change any time,
  as long as you don't trim them.
- **Old-device video:** if a browser will not play the `.mkv`, remux it without its own sound, keeping the time
  stamps: `ffmpeg -i rec.mkv -map 0:v -c copy rec.mp4`. Keep the original file name in `sync_delay.csv`, or map it
  in `videoUrl`.
- **Do not re-encode the GoPro chapters** at a constant frame rate. The time stamps carry the chapter joins.

## Accuracy (checked: `node tools/web/test_sync_player.mjs`)

- **The mapping:** for every detection of the TDA 2026-02-06 runs (Old 78,820, B 264,745), the picture time from
  `sync_delay.csv` equals the runner's own `t_video_s` (the CSV frames) to within 0.001 µs, both ways.
- **The player loop:** in a simulated 600 s playback with the drift and a sound started 0.1 s off, the error stays
  within 4.3 ms after the first 10 s.
- **In a real browser,** the limit is how precisely `currentTime` and `playbackRate` are honoured (usually a few
  ms), well within one frame (17 ms at 60 fps, 50 ms at 20 fps).
