# Putting video and recorder sound together: the two-number recipe

Two numbers, an **offset** and a **drift**, are enough to lay recorder sound on video. For rigs A and B one pair
covers the whole session; for the old device each recording has its own pair. Both come from `sync_delay.csv` in
the results folder. The full table and a browser-player algorithm are in [sync_delay.md](sync_delay.md). A ready JavaScript
player: [sync_browser.md](sync_browser.md).

In all cases, with `k = 1 + drift_ppm / 1e6`:

```
picture time in the video = offset_s + k × recorder time + video_lag_s
recorder time             = (picture time − offset_s − video_lag_s) / k
```

## Rigs A and B (GoPro + Zoom): one pair per session

1. **Join the GoPro chapters,** picture only, keeping their time stamps:
   `ffmpeg -f concat -safe 0 -i chapters.txt -map 0:v -c copy gopro_joined.mp4`
2. **Join the Zoom files** end to end (a WAV concat; no gap, no trim).
3. **Take `offset_s` and `drift_ppm` from the first row of `sync_delay.csv`.** That row is Zoom file 1 with chapter
   1, which both start the session. GoPro: `video_lag_s` = 0.
4. **Merge:** cut the Zoom sound before the video's start (`a = −offset_s / k`) and correct its speed:
   ```
   ffmpeg -i gopro_joined.mp4 -i zoom_joined.wav -filter_complex \
     "[1:a]atrim=start=<a>,asetpts=PTS-STARTPTS,asetrate=<round(fs / k)>,aresample=48000[a]" \
     -map 0:v -map "[a]" -c:v copy -c:a aac merged.mp4
   ```

   For rig B on TDA 2026-02-06 (offset −38.667402 s, drift +65.756 ppm, fs 192000): `a = 38.664859` and
   `asetrate=191987`.

**Without merging, in a browser:**
- seek the sound to `(v − offset_s)/k` for video time `v`;
- set `audio.playbackRate = video.playbackRate / k`;
- re-check now and then.

**Don't:**
- re-encode the joined video at a constant frame rate. GoPro chapters have about 10 ms more sound than picture, and
  a constant-rate copy loses that: 10 ms off at chapter 2, 20 ms at chapter 3;
- skip the drift. It is about 0.1 s by the end of a 26-minute session.

## Old device (IP camera + NI recorder): one pair per recording

Each `.mkv` was recorded with its own `.flac`, with an unknown gap before the next pair. So each recording is put
together on its own, with its own row of `sync_delay.csv`: `offset_s`, `drift_ppm`, and `video_lag_s` = 0.207 s. The
camera's picture shows a moment 0.207 s after its own sound.

For each pair, let `s = offset_s + video_lag_s` (where FLAC time 0 falls in the video's picture time):
- **`s` < 0:** the FLAC started first. Cut `−s / k` seconds from its start: `atrim=start=<−s/k>,asetpts=PTS-STARTPTS`.
- **`s` > 0:** the FLAC started later. Delay it by `s` seconds: `adelay=delays=<round(s × 48000)>S:all=1`, placed
  after `aresample=48000`.

```
ffmpeg -i rec.mkv -i rec.flac -filter_complex \
  "[1:a]<atrim or nothing>,asetrate=<round(500000 / k)>,aresample=48000<,adelay if s > 0>[a]" \
  -map 0:v -map "[a]" -c:v copy -c:a aac rec_merged.mp4
```

The `.mkv`'s own sound (the 8 kHz sync-burst channel) is left out with `-map 0:v`.

TDA 2026-02-06:

| recording | offset_s | drift_ppm | s = offset + lag | do | asetrate |
|---|---|---|---|---|---|
| 20260206_10.49.47 | −0.493169 | −38.93 | −0.286169 | cut 0.286180 s | 500019 |
| 20260206_10.55.48 | −0.095360 | −53.42 | +0.111640 | delay 0.111640 s (5359 samples at 48 kHz) | 500027 |

Don't join the old device's recordings and use one pair: the offset changes by about 0.9 s from one recording to the
next.
