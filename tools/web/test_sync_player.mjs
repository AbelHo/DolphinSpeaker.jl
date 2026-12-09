// Checks tools/web/sync_player.js:  node tools/web/test_sync_player.mjs [results folder ...]
// 1. On real results: for every detection of <method>_status.csv, recorder time -> picture time through
//    sync_delay.csv equals the runner's own t_video_s (the CSV frames' mapping), and back again.
// 2. The player loop on simulated media elements: a sound that starts 0.1 s off, with the camera/recorder drift,
//    is pulled in and stays within the tolerance.
import { readFileSync, existsSync } from "node:fs";
import { join } from "node:path";
import { parseSyncDelay, recorderAt, pictureAt, videoFiles, sessionToVideo, SyncedPlayer } from "./sync_player.js";

let failures = 0;
const check = (ok, msg) => { if (!ok) { failures++; console.log("FAIL", msg); } };

const R = "/media/spin/anas2/data/calf/upload/results/TT-shape";
const folders = process.argv.length > 2 ? process.argv.slice(2) :
  [join(R, "TDA_06022026_render_3", "Old"), join(R, "TDA_06022026_rgb_check", "B")];
for (const dir of folders) {
  if (!existsSync(join(dir, "sync_delay.csv"))) { console.log("skip (no data):", dir); continue; }
  const rows = parseSyncDelay(readFileSync(join(dir, "sync_delay.csv"), "utf8"));
  const recStart = new Map(rows.map((r) => [r.recorderFile, r.recorderStart]));
  const vidStart = new Map(rows.map((r) => [r.videoFile, r.videoStart]));
  const lines = readFileSync(join(dir, "Impulse6_srpPhat_status.csv"), "utf8").trim().split(/\r?\n/);
  const head = lines[0].split(","); const c = (n) => head.indexOf(n);
  let n = 0, worst = 0, filmedNoRow = 0, rowNotFilmed = 0;
  for (const line of lines.slice(1)) {
    const f = line.split(",");
    const t = Number(f[c("time_s")]), tv = Number(f[c("t_video_s")]), inVideo = f[c("in_video")] === "true";
    const r = t - recStart.get(f[c("file")]);
    const p = pictureAt(rows, f[c("file")], r);
    if (!p) { if (inVideo) filmedNoRow++; continue; }
    if (!inVideo) { rowNotFilmed++; continue; }
    n++; worst = Math.max(worst, Math.abs(vidStart.get(p.videoFile) + p.v - tv));
    const back = recorderAt(rows, p.videoFile, p.v);
    // the same instant (a moment on the boundary of two recorder files may come back as the start of the next one)
    check(back && Math.abs(recStart.get(back.recorderFile) + back.r - t) < 1e-6, `round trip at ${t} in ${dir}`);
  }
  console.log(`${dir}: ${n} filmed detections, max |picture time - t_video_s| = ${(worst * 1e6).toFixed(3)} us; ` +
    `filmed but in no row: ${filmedNoRow}; in a row but not filmed: ${rowNotFilmed}`);
  check(n > 1000 && worst < 1e-6, `picture times in ${dir}`);
  check(filmedNoRow + rowNotFilmed <= 0.001 * n, `filmed/not-filmed agree in ${dir}`);   // only frame-edge rounding
  const files = videoFiles(rows);
  check(files.length >= 1 && sessionToVideo(files, files.at(-1).start + 1).file === files.at(-1).file, `session seek in ${dir}`);
}

// ---- the player loop on simulated elements -------------------------------------------------------------------
class FakeMedia extends EventTarget {
  constructor() { super(); Object.assign(this, { currentTime: 0, playbackRate: 1, paused: true, readyState: 4, src: "" }); }
  play() { this.paused = false; this.dispatchEvent(new Event("play")); return Promise.resolve(); }
  pause() { this.paused = true; }
}
const rows = parseSyncDelay(
  "foldername,delay_s,confidence,recorder_file,video_file,recorder_from_s,recorder_to_s,offset_s,drift_ppm,video_lag_s,recorder_file_start_s,video_file_start_s\n" +
  "S,-38.66,,rec1.wav,cam1.mp4,38.66,1000,-38.667,65.76,0.0,0,0\n");
const video = new FakeMedia(), audio = new FakeMedia();
const player = new SyncedPlayer(video, audio, rows, { videoUrl: (f) => f, audioUrl: (f) => f });
clearInterval(player.timer);                       // the test steps the clock itself
video.currentTime = 100; video.paused = false;
player.tick(); player.audioFile = "rec1.wav"; player.resync();
const truth = (v) => (v + 38.667) / (1 + 65.76e-6);
check(Math.abs(audio.currentTime - truth(100)) < 1e-9, "first alignment");
audio.currentTime += 0.1;                          // knock the sound 0.1 s ahead
let maxErrLate = 0;
for (let s = 0; s < 600 * 5; s++) {                // 600 s in 0.2 s steps; the sound runs at its own rate
  video.currentTime += 0.2;
  audio.currentTime += 0.2 * audio.playbackRate;
  player.tick();
  if (s > 50) maxErrLate = Math.max(maxErrLate, Math.abs(audio.currentTime - truth(video.currentTime)));
}
console.log(`player loop: error after the first 10 s at most ${(maxErrLate * 1000).toFixed(2)} ms over 600 s`);
check(maxErrLate < 0.02, "player stays within the tolerance");
console.log(failures === 0 ? "ALL PASS" : `${failures} FAILURES`);
process.exit(failures === 0 ? 0 : 1);
