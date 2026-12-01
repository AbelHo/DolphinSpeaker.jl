#!/usr/bin/env python3
"""T29 validation: three synthetic rigs that are neither GoPro nor a D3 array, calibrated end to end through the driver
(real hooks: lens tool, generic preparation, fit, acceptance, install; prelabels off; the review is simulated with the true
marks), then each installed profile is selected at runtime and the dots are compared with the true clicker pixels.
Plan: reviews/plans/calibrate-rig-generic-rigs-2026-12-01.md, Validation (a)-(c):
  (a) non-GoPro camera without a serial (make/model tags), Brown-Conrady lens, four-hydrophone tetrahedron, FLAC (+ a
      sync tone on channel 5), two video+recorder pairs with a gap (per-recording sync);
  (b) planar three-microphone array in air (343 m/s), AIFF audio, a camera with no identifying metadata at all, typed offset;
  (c) a triangle in the XZ plane with a front hint, WAV, a camera with a serial tag, camera-audio sync.
Usage:  .venv/bin/python -I test/calibrate_rig/driver/generic_e2e.py OUT_DIR [--rigs a,b,c] [--workers N]
Writes OUT_DIR/e2e_report.json (and the media, the campaign and the registry under OUT_DIR). About 20-30 min per rig
(60 board views per rig, enough for the 9-region coverage check; the lens step dominates).
"""
import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import cv2

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import calibrate_rig as cr  # noqa: E402

W, H, FPS = 1280, 720, 10.0


def ff(*args, inp=None):
    subprocess.run(["ffmpeg", "-v", "error", "-nostdin", "-y", *map(str, args)], check=True, input=inp)


def rot(rx, ry, rz):
    cx, sx, cy, sy, cz, sz = math.cos(rx), math.sin(rx), math.cos(ry), math.sin(ry), math.cos(rz), math.sin(rz)
    Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return Rz @ Ry @ Rx


class Lens:
    """True camera: OpenCV Brown-Conrady (the contract's brown_conrady). Camera frame of the contract: y up."""

    def __init__(self, fx, fy, cx, cy, k1, k2, p1, p2, k3):
        self.K = np.array([[fx, 0, cx], [0, fy, cy], [0, 0, 1.0]])
        self.D = np.array([k1, k2, p1, p2, k3])

    def project_up(self, v):           # (n,3) camera y-up directions -> (n,2) pixels
        v = np.atleast_2d(v)
        cv = np.column_stack([v[:, 0], -v[:, 1], v[:, 2]])
        px, _ = cv2.projectPoints(cv.reshape(-1, 1, 3), np.zeros(3), np.zeros(3), self.K, self.D)
        return px.reshape(-1, 2)

    def ray_up(self, px):              # (n,2) pixels -> (n,3) unit camera y-up directions
        n = cv2.undistortPointsIter(np.asarray(px, float).reshape(-1, 1, 2), self.K, self.D, None, None,
                                    (cv2.TERM_CRITERIA_COUNT | cv2.TERM_CRITERIA_EPS, 60, 1e-12)).reshape(-1, 2)
        v = np.column_stack([n[:, 0], -n[:, 1], np.ones(len(n))])
        return v / np.linalg.norm(v, axis=1, keepdims=True)


RIGS = {
    "a": dict(rig_id="syn_tetra_flac", name="Synthetic cam A", tags={"make": "SynthMaker", "model": "SM-4K"}, ext=".mkv",
              lens=Lens(1050, 1040, 645, 355, -0.11, 0.035, 0.0008, -0.0006, 0.0), R=rot(0.04, -0.06, 0.03), c=1480.0, medium="water",
              fs=96000, sensors=[[0.12, 0.12, 0.12], [0.12, -0.12, -0.12], [-0.12, 0.12, -0.12], [-0.12, -0.12, 0.12]],
              reference=0, front_hint=None, n_channels=5, audio_ext=".flac", codec=["-c:a", "flac", "-sample_fmt", "s16"],
              sync={"method": "sync_tone", "recorder_channel": 5, "mode": "per_recording", "drift_ppm": 0.0, "drift_ppm_bound": 2.0}, pairs=2, pair_s=165.0, click_f=20000.0),
    "b": dict(rig_id="syn_mics_air", name="Synthetic cam B", tags={}, ext=".mp4",
              lens=Lens(980, 980, 640, 360, -0.05, 0.01, 0.0, 0.0, 0.0), R=rot(-0.03, 0.05, -0.02), c=343.0, medium="air",
              fs=48000, sensors=[[0.1, 0.0, 0.0], [-0.05, 0.0866, 0.0], [-0.05, -0.0866, 0.0]],
              reference=2, front_hint=None, n_channels=3, audio_ext=".aiff", codec=["-c:a", "pcm_s16be"],
              sync={"method": "offset", "offset_s": 0.25}, pairs=1,
              # the person's sync answer (Campaign.set_sync), with the drift the synthetic clocks have: a typed offset with the
              # unknown-device prior (0 +- 100 ppm) leaves most clicks of a 5-min take "ambiguous" at 10 fps
              session_sync={"method": "offset", "offset_s": 0.25, "drift_ppm": 0.0, "drift_ppm_bound": 2.0}, pair_s=310.0, click_f=7000.0),
    "c": dict(rig_id="syn_xz_triangle", name="Synthetic cam C", tags={"make": "SynthMaker", "model": "SM-HD", "serial": "SYN-C-0042"},
              ext=".mp4", lens=Lens(1000, 1000, 640, 360, -0.08, 0.02, 0.0, 0.0, 0.0), R=rot(-0.45, 0.02, 0.01), c=1500.0, medium="water",
              fs=96000, sensors=[[0.2, 0.0, 0.0], [-0.1, 0.0, 0.17], [-0.1, 0.0, -0.17]],
              reference=2, front_hint=[0.0, -1.0, 0.0], n_channels=3, audio_ext=".wav", codec=["-c:a", "pcm_s16le"],
              sync={"method": "camera_audio"}, pairs=1, pair_s=310.0, click_f=20000.0),
}


def rig_json(k):
    s = RIGS[k]
    arr = {"array_id": s["rig_id"] + "_array",
           "sensors": [{"id": f"s{i + 1}", "position_m": p, "recorder_channel": i + 1} for i, p in enumerate(s["sensors"])],
           "reference": f"s{s['reference'] + 1}", "position_uncertainty_m": 0.001,
           "recorder": {"name": "synthetic recorder", "n_channels": s["n_channels"], "sample_rate_hz": s["fs"]}}
    if s["front_hint"]:
        arr["front_hint"] = s["front_hint"]
    rig = {"schema_version": "calibrate_rig/rig/1", "rig_id": s["rig_id"], "label": f"T29 synthetic rig ({k})",
           "camera": {"name": s["name"], "match": {kk: v for kk, v in s["tags"].items()},
                      "settings": [{"id": "hd", "label": "1280x720", "match": {"width": W, "height": H}}]},
           "array": arr, "source": {"kind": "clicker", "band_hz": None, "threshold": None, "min_spacing_s": None},
           "sync": s["sync"], "sound_speed_m_s": s["c"], "medium": s["medium"],
           "mount": {"mounted_on": "2026-06-01", "remount_declared": False},
           "frames": {"array": "x_right_y_up_z_forward", "camera": "x_right_y_up_z_forward"}}
    return rig


def meta_args(tags, creation):
    # an explicit Z keeps ffmpeg from converting the local time to UTC (the driver reads camera times as naive)
    out = ["-metadata", f"creation_time={creation}Z"]
    for kk, v in tags.items():
        out += ["-metadata", f"{kk}={v}"]
    return out


# ---------------------------------------------------------------- checkerboard clips

def board_poses(lens, rng, n, sq=0.04, cols=10, rows=7):
    """Board poses (R_b, t_b) in the OpenCV camera frame whose 9x6 inner corners are all in the picture, spread over it."""
    inner = np.array([[(i + 1) * sq, (j + 1) * sq, 0.0] for j in range(rows - 1) for i in range(cols - 1)])
    centre = np.array([cols * sq / 2, rows * sq / 2, 0.0])
    poses, tries = [], 0
    corners = [(0.1, 0.12), (0.9, 0.12), (0.1, 0.88), (0.9, 0.88)]
    edges = [(0.08, 0.5), (0.92, 0.5), (0.5, 0.1), (0.5, 0.9)]
    targets = corners + edges + [(x, y) for y in (0.18, 0.5, 0.82) for x in (0.16, 0.38, 0.62, 0.84)] + corners + edges
    while len(poses) < n and tries < 50000:
        tries += 1
        tx, ty = targets[len(poses) % len(targets)]
        px = np.array([[tx * W + rng.normal(0, 40), ty * H + rng.normal(0, 30)]])
        d = lens.ray_up(px)[0]; d = np.array([d[0], -d[1], d[2]])           # OpenCV frame
        z = rng.uniform(0.9, 1.5)
        Rb = rot(rng.uniform(-0.6, 0.6), rng.uniform(-0.6, 0.6), rng.uniform(-0.35, 0.35))
        tb = d / d[2] * z - Rb @ centre
        rv, _ = cv2.Rodrigues(Rb)
        pts, _ = cv2.projectPoints(inner.reshape(-1, 1, 3), rv, tb, lens.K, lens.D)
        pts = pts.reshape(-1, 2)
        if np.all(np.isfinite(pts)) and pts[:, 0].min() > 6 and pts[:, 0].max() < W - 6 and pts[:, 1].min() > 6 and pts[:, 1].max() < H - 6:
            poses.append((Rb, tb))
    return poses


def render_board(rays_cv, Rb, tb, sq=0.04, cols=10, rows=7):
    nb = Rb[:, 2]
    s = (nb @ tb) / (rays_cv @ nb)
    X = rays_cv * s[:, None] - tb
    a, b = X @ Rb[:, 0], X @ Rb[:, 1]
    img = np.full(len(a), 110, np.uint8)
    paper = (s > 0) & (a > -sq) & (a < (cols + 1) * sq) & (b > -sq) & (b < (rows + 1) * sq)
    img[paper] = 235
    board = (s > 0) & (a >= 0) & (a < cols * sq) & (b >= 0) & (b < rows * sq)
    dark = board & (((np.floor(a / sq) + np.floor(b / sq)) % 2) == 0)
    img[dark] = 25
    img = img.reshape(2 * H, 2 * W).astype(np.float32)
    img = cv2.resize(img, (W, H), interpolation=cv2.INTER_AREA)             # 2x supersampling
    return np.clip(cv2.GaussianBlur(img, (3, 3), 0.7), 0, 255).astype(np.uint8)


def make_boards(k, root, rng, n_clips=4, per_clip=15):
    s = RIGS[k]
    folder = root / k / "checkerboard"
    folder.mkdir(parents=True, exist_ok=True)
    yy, xx = np.mgrid[0:2 * H, 0:2 * W]
    px = np.column_stack([(xx.ravel() + 0.5) / 2 - 0.5, (yy.ravel() + 0.5) / 2 - 0.5])
    up = s["lens"].ray_up(px)
    rays_cv = np.column_stack([up[:, 0], -up[:, 1], up[:, 2]])
    rays_cv /= rays_cv[:, 2:3]
    poses = board_poses(s["lens"], rng, n_clips * per_clip)
    for c in range(n_clips):
        out = folder / f"board{c + 1}{s['ext']}"
        frames = b"".join(render_board(rays_cv, *p).tobytes() for p in poses[c::n_clips])
        aud = ["-f", "lavfi", "-i", f"anullsrc=r=48000:cl=mono", "-shortest", "-c:a", "aac"] if k == "c" else ["-an"]
        ff("-f", "rawvideo", "-pix_fmt", "gray", "-s", f"{W}x{H}", "-r", "3", "-i", "pipe:", *aud,
           "-c:v", "libx264", "-preset", "veryfast", "-crf", "12", "-pix_fmt", "yuv420p",
           *meta_args(s["tags"], f"2026-06-01T09:{10 + c:02d}:00"), *(["-movflags", "use_metadata_tags"] if s["ext"] == ".mp4" else []),
           out, inp=frames)


# ---------------------------------------------------------------- clicker sessions

def ricker(x, f, fs):
    a = math.pi * f / fs
    return (1 - 2 * (a * x) ** 2) * np.exp(-(a * x) ** 2)


def make_clicker(k, root, rng):
    """Clicker video(s) + recorder file(s). Returns the truth: per click (pair, t_rec_global, t_video_global, pixel, u_array)."""
    s = RIGS[k]
    folder = root / k / "clicker"
    folder.mkdir(parents=True, exist_ok=True)
    P = np.array(s["sensors"]); ref = s["reference"]; R = s["R"]; lens = s["lens"]; fs = s["fs"]; c = s["c"]
    hint = np.array(s["front_hint"]) if s["front_hint"] else None
    planar = np.linalg.svd(P - P.mean(0))[1][2] < 1e-6
    normal = None
    if planar:
        normal = np.linalg.svd(P - P.mean(0))[2][2]
        if hint is not None and normal @ hint < 0:
            normal = -normal
        if hint is None and normal[2] < 0:
            normal = -normal
    truth, rec_start = [], 0.0
    vid_bases = 0.0
    for pair in range(s["pairs"]):
        dur = s["pair_s"]
        # time relation (t_video_local = t_rec_local + off)
        off = {"a": [-0.5, -0.8][pair], "b": 0.25, "c": 0.6}[k]
        n_rec = int(round(dur * fs))
        x = 0.002 * rng.standard_normal((n_rec, s["n_channels"])).astype(np.float64)
        t_clicks = np.arange(3.0, dur - 3.0, 1.0) + rng.uniform(-0.2, 0.2, int(np.arange(3.0, dur - 3.0, 1.0).size))
        pix_by_click = []
        for tc in t_clicks:
            while True:
                px = np.array([[rng.uniform(40, W - 40), rng.uniform(40, H - 40)]])
                u = R.T @ lens.ray_up(px)[0]
                if normal is None or u @ normal > 0.12:
                    break
            delays = -(P @ u) / c                       # far field: arrival time offset of each sensor (s)
            for i in range(P.shape[0]):
                t0 = (tc + delays[i]) * fs
                lo, hi = int(t0) - 200, int(t0) + 200
                idx = np.arange(max(lo, 0), min(hi, n_rec))
                x[idx, i] += 0.35 * ricker(idx - t0, s["click_f"], fs)
            pix_by_click.append(px[0])
            truth.append({"pair": pair, "t_rec": rec_start + tc, "t_video_local": tc + off, "t_video_global": vid_bases + tc + off,
                          "px": px[0].tolist(), "u_array": u.tolist(),
                          "delays_rel_s": (delays - delays[ref]).tolist()})
        cam_sr = 8000 if k == "a" else 48000
        vdur = dur - 1.0
        cam = 0.001 * rng.standard_normal(int(vdur * cam_sr))
        if k == "a":   # sync tone: camera sound at 1.0 s; recorder channel 5 at 1.0 - off
            for arr_, sr_, t_ in ((cam, cam_sr, 1.0), (x[:, 4], fs, 1.0 - off)):
                i0, i1 = int(t_ * sr_), int((t_ + 0.25) * sr_)
                arr_[i0:i1] += 0.5 * np.sin(2 * np.pi * 3000 * np.arange(i1 - i0) / sr_)
        if k == "c":   # shared 200-800 Hz noise on the camera sound and recorder channel 1
            from scipy.signal import butter, sosfiltfilt
            sos = butter(4, [200, 800], btype="band", fs=8000, output="sos")
            base = sosfiltfilt(sos, rng.standard_normal(int((dur + 2) * 8000)))
            base /= np.abs(base).max()
            tb = np.arange(len(base)) / 8000
            cam += 0.3 * np.interp(np.arange(len(cam)) / cam_sr + 0.0, tb, base)              # video local time
            x[:, 0] += 0.05 * np.interp(np.arange(n_rec) / fs + off, tb, base)               # same signal at t_video = t_rec + off
        # recorder file
        start_rec = f"2026-06-01T10:{3 * pair:02d}:00"
        rec_path = folder / f"rec{pair + 1}{s['audio_ext']}"
        ff("-f", "f32le", "-ar", fs, "-ac", s["n_channels"], "-i", "pipe:", *s["codec"],
           "-metadata", f"creation_time={start_rec}Z", rec_path, inp=np.clip(x, -1, 1).astype("<f4").tobytes())
        # video: grey picture, a white dot at the clicker while it clicks; camera sound (none for b)
        n_frames = int(vdur * FPS)
        tv = np.arange(n_frames) / FPS
        cam_wav = folder / f"_cam{pair + 1}.wav"
        if k != "b":
            ff("-f", "f32le", "-ar", cam_sr, "-ac", 1, "-i", "pipe:", "-c:a", "pcm_s16le", cam_wav,
               inp=np.clip(cam, -1, 1).astype("<f4").tobytes())
        frames = bytearray()
        local = [(tr["t_video_local"], tr["px"]) for tr in truth if tr["pair"] == pair]
        times = np.array([t for t, _ in local])
        for t in tv:
            img = np.full((H, W), 90, np.uint8)
            j = int(np.argmin(np.abs(times - t))) if len(times) else -1
            if j >= 0 and abs(times[j] - t) < 0.45:
                cv2.circle(img, (int(round(local[j][1][0])), int(round(local[j][1][1]))), 7, 250, -1)
            frames += img.tobytes()
        vid_path = folder / f"cam{pair + 1}{s['ext']}"
        aud = ["-i", cam_wav, "-c:a", "pcm_mulaw" if k == "a" else "aac"] if k != "b" else ["-an"]
        ff("-f", "rawvideo", "-pix_fmt", "gray", "-s", f"{W}x{H}", "-r", FPS, "-i", "pipe:", *aud, "-shortest",
           "-c:v", "libx264", "-preset", "veryfast", "-crf", "20", "-pix_fmt", "yuv420p",
           *meta_args(s["tags"], f"2026-06-01T10:{3 * pair:02d}:00"),
           *(["-movflags", "use_metadata_tags"] if s["ext"] == ".mp4" else []), vid_path, inp=bytes(frames))
        cam_wav.unlink(missing_ok=True)
        rec_start += dur
        vid_bases += vdur
    return truth


# ---------------------------------------------------------------- simulated review

def simulate_review(session_dir, truth):
    """Mark every frame of frames.csv with the true clicker pixel of the click shown in it (the review UI's state file)."""
    import csv
    d = Path(session_dir)
    frames = list(csv.DictReader(open(d / "frames.csv", encoding="utf-8")))
    events = list(csv.DictReader(open(d / "events.csv", encoding="utf-8")))
    by_frame = {}
    for e in events:
        if e.get("frame_id"):
            by_frame.setdefault(e["frame_id"], []).append(float(e["recording_time_s"]))
    t_true = np.array([t["t_rec"] for t in truth])
    dec = {}
    for f in frames:
        ts = by_frame.get(f["frame_id"]) or []
        if not ts:
            dec[f["frame_id"]] = {"vis": "absent", "x": 0.0, "y": 0.0, "r": 0.0}
            continue
        j = int(np.argmin(np.abs(t_true - ts[0])))
        if abs(t_true[j] - ts[0]) > 0.05:
            dec[f["frame_id"]] = {"vis": "absent", "x": 0.0, "y": 0.0, "r": 0.0}
            continue
        x, y = truth[j]["px"]
        dec[f["frame_id"]] = {"vis": "visible", "x": float(x), "y": float(y), "r": 6.0}
    sha = cr.sha_file(d / "frames.csv")
    (d / "review_work").mkdir(exist_ok=True)
    (d / "review_work" / "review_state.json").write_text(json.dumps(
        {"schema": "clicker-review-state-v1", "frames_sha256": sha, "decisions": dec}), encoding="utf-8")
    return sum(v["vis"] == "visible" for v in dec.values()), len(dec)


RUNTIME_CHECK = r'''
# runtime check (T29 e2e): select each rig's installed profile from its clicker recording, project the true delays
cd(joinpath(ARGS[1], "src")); include(joinpath(ARGS[1], "src", "run_example.jl")); cd(ARGS[1])
using JSON, Statistics
cfg = JSON.parsefile(ARGS[2]); out = Dict{String,Any}()
for (k, r) in cfg
    clear_rig_calibration!()
    st = set_rig_calibration!(r["rig_path"]; recording=r["folder"], registry_location=r["registry"], quiet=true)
    cal = st.cal; prof = st.profile
    D = reduce(vcat, [permutedims(Float64.(t["delays_rel_s"])) for t in r["truth"]])
    pr = ClickerCalibration.project_tdoas_2_1(cal.projector, D; units="seconds")
    err = [hypot(pr.x[i] - t["px"][1], pr.y[i] - t["px"][2]) for (i, t) in enumerate(r["truth"]) if pr.valid[i]]
    out[k] = Dict("profile" => st.calibration_path, "setting_id" => prof["setting_id"], "camera_key" => ClickerCalibration.camera_key_2_1(prof["camera_identity"]),
        "n" => length(r["truth"]), "n_valid" => length(err), "median_px" => median(err), "p90_px" => quantile(err, 0.9), "max_px" => maximum(err),
        "sound_speed_m_s" => prof["sound_speed_m_s"], "fit_status" => get(prof, "fit_status", nothing), "lens_family" => prof["lens"]["family"])
    clear_rig_calibration!()
end
ClickerCalibration.write_json(ARGS[3], out)
'''


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--rigs", default="a,b,c")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--seed", type=int, default=29)
    a = ap.parse_args(argv)
    out = Path(a.out).resolve()
    data = out / "data"; work = out / "work"; reg = out / "registry"
    keys = a.rigs.split(",")
    rng = np.random.default_rng(a.seed)
    truths = {}
    for k in keys:
        if not (data / k / "done.json").is_file():
            print(f"[{k}] making media", flush=True)
            make_boards(k, data, rng)
            truths[k] = make_clicker(k, data, rng)
            (data / k / "truth.json").write_text(json.dumps(truths[k]))
            (data / k / "done.json").write_text("{}")
        truths[k] = json.loads((data / k / "truth.json").read_text())
    reg.mkdir(parents=True, exist_ok=True)
    rigs = [rig_json(k) for k in keys]
    opts = {"prelabel": "off", "smoke": False, "registry": str(reg)}
    if a.workers:
        opts["workers"] = a.workers
    c = cr.open_campaign(work, paths=[data / k for k in keys], rig=rigs, options=opts)
    c.advance(until="S0_discover")
    for cl in c.resolve()["clickers"]:
        k = next(k for k in keys if RIGS[k]["rig_id"] == cl["rig_id"])
        if RIGS[k].get("session_sync") and c.state["overrides"]["sync"].get(cl["session_id"]) != RIGS[k]["session_sync"]:
            c.state["overrides"]["sync"][cl["session_id"]] = dict(RIGS[k]["session_sync"])
            c.save()
    c.precheck(on_progress=lambda p: print("  ", p.get("stage"), p.get("message"), flush=True))
    st = c.advance(on_progress=lambda p: print("  ", p.get("stage"), p.get("message"), flush=True))
    report = {"stages_before_review": {s["id"]: s["status"] for s in st["stages"]}, "reviews": {}}
    by_rig = {RIGS[k]["rig_id"]: k for k in keys}
    for t in c.review_targets():
        k = by_rig[t["rig_id"]]
        vis, n = simulate_review(t["session_dir"], truths[k])
        res = c.finish_review(t["session_dir"], "synthetic truth (T29 e2e)")
        report["reviews"][t["session_id"]] = {"rig": t["rig_id"], "marked": vis, "frames": n, "ok": res.get("ok"), "message": res.get("message")}
    st = c.advance(on_progress=lambda p: print("  ", p.get("stage"), p.get("message"), flush=True))
    report["stages"] = {s["id"]: {"status": s["status"], "message": s.get("message")} for s in st["stages"]}
    report["checklist"] = [{k_: i.get(k_) for k_ in ("id", "level", "title", "detail")} for i in c.checklist()]
    fits = (c.stage("S6_fit").get("outputs") or {}).get("fits") or {}
    report["fits"] = {}
    for key, f in fits.items():
        d = Path(f["out_dir"])
        acc = cr.read_json(d / "acceptance.json") or {}
        rep = cr.read_json(d / "fit" / "report.json") or {}
        inst = cr.read_json(d / "install.json") or {}
        m = rep.get("metrics") or {}
        report["fits"][key] = {"acceptance": acc.get("status"), "reasons": acc.get("reasons"),
                               "criteria": {x["id"]: x["result"] for x in acc.get("criteria", [])},
                               "selected": rep.get("selected"), "gate": rep.get("event_gate"),
                               "heldout_median_deg": (m.get("heldout_reused_training_only") or {}).get("median_deg"),
                               "baseline_median_deg": (m.get("heldout_uncalibrated_baseline") or {}).get("median_deg"),
                               "install": inst.get("action"), "profile": inst.get("profile_path"), "install_status": inst.get("status")}
    # lens family chosen by S2 (the preregistered rule)
    runs = (c.stage("S2_intrinsics").get("outputs") or {}).get("runs") or {}
    report["lens"] = {key: (cr.read_json(r["intrinsics_json"]) or {}).get("selection", {}).get("lens_family_choice") for key, r in runs.items()}
    # runtime: the installed profile selected from the recording, the true delays projected
    cfg = {RIGS[k]["rig_id"]: {"rig_path": c.state["rigs"][RIGS[k]["rig_id"]]["path"], "folder": str(data / k / "clicker"),
                               "registry": str(reg), "truth": truths[k]} for k in keys}
    cfg_path = out / "runtime_check_config.json"; cfg_path.write_text(json.dumps(cfg))
    script = out / "runtime_check.jl"; script.write_text(RUNTIME_CHECK)
    res_path = out / "runtime_check.json"
    r = subprocess.run(cr.julia_cmd(script, REPO, cfg_path, res_path), capture_output=True, text=True, cwd=REPO)
    report["runtime"] = cr.read_json(res_path) if res_path.is_file() else {"error": r.stderr[-3000:]}
    (out / "e2e_report.json").write_text(json.dumps(report, indent=1, default=str))
    print(json.dumps({k: v for k, v in report.items() if k in ("stages", "fits", "runtime")}, indent=1, default=str))
    return report


if __name__ == "__main__":
    main()
