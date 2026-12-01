#!/usr/bin/env python3
"""Dolphin spot check: do the calibrated dots land on the animal? (calibrate_rig, multitdoa spot-check plan §3)

Input: the results folder of `run_contiguous_folders_multitdoa_2` (src/run_multitdoa_2.jl). It picks about 30
good detections spread over the recording, shows the one video frame of each with its dot and uncertainty
circle, and lets a person tick "on a dolphin? yes / no / can't tell". Nothing is decided automatically.

    spotcheck(res_dir, method="Impulse6_srpPhat", n=30, bins=15, out=None) -> dict (also spotcheck.json)
    save_answer(out_dir, pick_id, answer)       load_answers(out_dir)       hit_rate(out_dir)

CLI:
    .venv/bin/python -I tools/calibrate_rig_spotcheck.py make RES_DIR [--method M] [--n 30] [--bins 15]
                                                          [--from S] [--to S] [--out DIR]
    .venv/bin/python -I tools/calibrate_rig_spotcheck.py serve OUT_DIR      (to tick in a browser and save)

Picks use ACOUSTIC quality only, never where the dot lands: see RULE.
"""
import argparse
import base64
import csv
import hashlib
import html
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SCHEMA = "calibrate_rig/spotcheck/1"
ANSWERS_SCHEMA = "calibrate_rig/spotcheck_answers/1"
DEFAULT_METHOD = "Impulse6_srpPhat"
ANSWERS = {"yes": "On a dolphin", "no": "Not on a dolphin", "unsure": "Can't tell"}
NO_DIRECTION = ("impossible_tdoa", "invalid_reference", "no_direction")
MIN_SPACING_S = 1.0
RULE = ("Pictures are chosen by how good the SOUND is, never by where the dot lands. A sound is used when the "
        "camera was filming, it is part of a click train, its direction is possible, and (three hydrophones) the three delays agree with each "
        "other (closure within the limit). The recording is cut into {bins} equal time parts; each part gives its "
        "best {per_bin} sound(s): the loudest with the best agreement, at least {spacing:g} s apart.")


def _float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _read_json(path, default=None):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def _write_json(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + f".tmp-{os.getpid()}")
    tmp.write_text(json.dumps(value, indent=1), encoding="utf-8")
    os.replace(tmp, path)


def find_results(res_dir, method=DEFAULT_METHOD):
    """The folder that holds <method>_status.csv: `res_dir` itself or one folder below it."""
    res_dir = Path(res_dir)
    name = f"{method}_status.csv"
    if (res_dir / name).is_file():
        return res_dir
    found = sorted(p.parent for p in res_dir.glob(f"*/{name}"))
    if len(found) == 1:
        return found[0]
    raise ValueError(f"No {name} was found in {res_dir}. What to do: run run_contiguous_folders_multitdoa_2 on the "
                     "recording first (with this method), and give its results folder.")


def video_time(row):
    """Seconds into the (joined) video, what a person sees; the recorder time when that is not known."""
    t = _float(row.get("t_video_s"))
    return t if t is not None else _float(row.get("time_s"))


# ---------------------------------------------------------------------------
# Selection (pure; acoustic quality only)
# ---------------------------------------------------------------------------

def good_detections(rows):
    """Click rows that are acoustically usable. The landing point is NOT looked at: rows whose direction is
    outside the picture, behind the camera or outside the lens stay."""
    good = []
    for r in rows:
        status = (r.get("status") or "").strip()
        if (r.get("kind") or "impulsive") != "impulsive":
            continue
        if status in NO_DIRECTION or status.startswith("nonfinite"):
            continue
        if str(r.get("in_video", "")).strip().lower() in ("false", "0"):
            continue                      # the camera was not filming then: there is no picture to judge
        if str(r.get("closure_ok", "")).strip().lower() in ("false", "0"):
            continue
        train = _float(r.get("train_size"))
        if train is not None and train <= 0:
            continue
        if video_time(r) is None:
            continue
        good.append(r)
    return good


def _ranks(values, higher_is_better):
    """Rank 0..1 of each value (1 = best); missing values get 0.5."""
    known = sorted((v for v in values if v is not None), reverse=not higher_is_better)
    if len(known) < 2:
        return [0.5 for _ in values]
    place = {}
    for i, v in enumerate(known):
        place.setdefault(v, i / (len(known) - 1))
    return [0.5 if v is None else place[v] for v in values]


def quality_scores(rows):
    """Higher is better: received level (above the background) plus low closure and low delay residual."""
    def column(name, fallback=None):
        out = [_float(r.get(name)) for r in rows]
        if fallback and all(v is None for v in out):
            out = [_float(r.get(fallback)) for r in rows]
        return out
    level = _ranks(column("snr_db", "level_db"), True)
    closure = _ranks(column("closure_samples"), False)
    residual = _ranks(column("residual_samples"), False)
    return [lv + 0.5 * cl + 0.5 * rs for lv, cl, rs in zip(level, closure, residual)]


def select_picks(rows, n=30, bins=15, t_from=None, t_to=None):
    """About `n` of the best detections, evenly over time: (picks sorted by time, {"candidates", ...}).
    The time parts divide the span from t_from to t_to (video seconds; default: first to last usable detection)."""
    good = good_detections(rows)
    times = [video_time(r) for r in good]
    lo = t_from if t_from is not None else (min(times) if times else 0.0)
    hi = t_to if t_to is not None else (max(times) if times else 0.0)
    pool = [(r, t) for r, t in zip(good, times) if lo <= t <= hi]
    info = {"candidates": len(pool), "from_s": lo, "to_s": hi, "bins": bins, "per_bin": max(1, math.ceil(n / bins))}
    if not pool:
        return [], info
    score = quality_scores([r for r, _ in pool])
    width = max(hi - lo, 1e-9) / bins
    parts = {}
    for (r, t), s in zip(pool, score):
        parts.setdefault(min(bins - 1, int((t - lo) / width)), []).append((s, t, r))
    chosen = []
    for key in sorted(parts):
        taken = []
        for s, t, r in sorted(parts[key], key=lambda x: (-x[0], x[1])):
            if len(taken) >= info["per_bin"]:
                break
            if all(abs(t - u) >= MIN_SPACING_S for _, u, _ in chosen + taken):
                taken.append((s, t, r))
        chosen += taken
    # more than n (rounding of ceil(n/bins)): drop the weakest, the others keep their spread
    if len(chosen) > n:
        chosen = sorted(chosen, key=lambda x: -x[0])[:n]
    info["bins_with_sounds"] = len(parts)
    return [r for _, _, r in sorted(chosen, key=lambda x: x[1])], info


def in_picture(row, width, height):
    x, y = _float(row.get("px")), _float(row.get("py"))
    return x is not None and y is not None and 0 <= x < width and 0 <= y < height


def off_picture_reason(row, width, height):
    status = (row.get("status") or "").strip()
    words = {"behind_camera": "behind the camera", "outside_image_circle": "outside the lens circle",
             "invalid_distortion": "too far to the side for the lens model", "outside_image": "outside the picture"}
    if status in words:
        return words[status]
    return "outside the picture" if _float(row.get("px")) is not None else status.replace("_", " ")


# ---------------------------------------------------------------------------
# Frames
# ---------------------------------------------------------------------------

def _tool(name):
    path = os.environ.get(name.upper()) or shutil.which(name)
    if not path:
        raise ValueError(f"{name} was not found. What to do: install FFmpeg, or set {name.upper()} to its path.")
    return path


def _probe(path):
    """(width, height, container start time) of a video."""
    out = subprocess.run([_tool("ffprobe"), "-v", "error", "-select_streams", "v:0", "-show_entries",
                          "stream=width,height:format=start_time", "-of", "json", str(path)],
                         capture_output=True, text=True, encoding="utf-8", errors="replace", check=True).stdout
    info = json.loads(out)
    stream = info["streams"][0]
    return int(stream["width"]), int(stream["height"]), _float((info.get("format") or {}).get("start_time")) or 0.0


def locate_frame(frame_map, frame):
    """(chapter dict, 0-based frame inside it) of a frame number counted over all chapters."""
    chapters = frame_map["chapters"]
    for c in reversed(chapters):
        if frame >= c["cum_frames_before"]:
            return c, frame - c["cum_frames_before"]
    return chapters[0], frame


def frame_of_row(frame_map, row):
    """(chapter dict, 0-based index, exact PTS or None) of a status row. Rows of the runner since T28 (I10) carry
    `chapter` (1-based) and `frame_pts_s` (the frame's exact chapter-local time); older rows only the frame number."""
    frame = int(float(row["frame"]))
    k, pts = _float(row.get("chapter")), _float(row.get("frame_pts_s"))
    chapters = frame_map["chapters"]
    if k is not None and pts is not None and 1 <= int(k) <= len(chapters):
        c = chapters[int(k) - 1]
        return c, frame - c["cum_frames_before"], pts
    c, index = locate_frame(frame_map, frame)
    return c, index, None


def seek_time_pts(pts_s, start_time_s, fps):
    """ffmpeg -ss for the frame shown at exactly `pts_s`: a quarter frame early (the first frame at or after it)."""
    return max(0.0, pts_s - start_time_s - 0.25 / fps)


def seek_time(first_pts_s, start_time_s, index, fps):
    """ffmpeg -ss for exactly frame `index`: half a frame early, so the first frame at or after it is that one."""
    return max(0.0, first_pts_s - start_time_s + (index - 0.5) / fps)


def extract_frame(video, index, fps, first_pts_s, start_time_s, target, pts_s=None):
    target = Path(target)
    target.unlink(missing_ok=True)
    ss = seek_time_pts(pts_s, start_time_s, fps) if pts_s is not None else seek_time(first_pts_s, start_time_s, index, fps)
    subprocess.run([_tool("ffmpeg"), "-nostdin", "-loglevel", "error", "-y", "-ss",
                    f"{ss:.6f}", "-i", str(video), "-frames:v", "1",
                    "-q:v", "2", str(target)], check=False)
    return target.is_file()


def _draw(image_path, x, y, radius_px, width=960):
    """JPEG bytes of the frame with a dot at (x, y) (original pixels) and the uncertainty circle."""
    import cv2
    img = cv2.imread(str(image_path))
    if img is None:
        return None
    k = width / img.shape[1]
    img = cv2.resize(img, (width, round(img.shape[0] * k)), interpolation=cv2.INTER_AREA)
    c = (int(round(x * k)), int(round(y * k)))
    if radius_px is not None:
        r = int(round(max(radius_px * k, 8)))
        cv2.circle(img, c, r, (0, 0, 0), 3, cv2.LINE_AA)
        cv2.circle(img, c, r, (0, 255, 255), 1, cv2.LINE_AA)
    cv2.circle(img, c, 5, (0, 0, 0), -1, cv2.LINE_AA)
    cv2.circle(img, c, 3, (0, 0, 255), -1, cv2.LINE_AA)
    ok, buf = cv2.imencode(".jpg", img, [cv2.IMWRITE_JPEG_QUALITY, 80])
    return buf.tobytes() if ok else None


# ---------------------------------------------------------------------------
# Answers
# ---------------------------------------------------------------------------

def pick_id(method, row, calibration):
    """T28/I19: the id an answer is stored under: the method, the row, and a short hash of what the person judges
    (recorder time, frame and its exact time, the dot, the calibration file). A rebuilt gallery whose row now shows
    another detection, frame, dot or calibration gets new ids, so an old answer is never applied to it."""
    ident = [method, row.get("time_s"), row.get("frame"), row.get("chapter"), row.get("frame_pts_s"),
             _float(row.get("px")) and round(_float(row.get("px")), 1), _float(row.get("py")) and round(_float(row.get("py")), 1),
             calibration.get("calibration_path"), calibration.get("profile_sha256")]
    return f"{method}:{row['row']}:" + hashlib.sha256(json.dumps(ident, default=str).encode()).hexdigest()[:10]


def archive_stale_answers(out_dir, keep_ids):
    """Move answers whose picture is no longer in the gallery to answers_archive.json (kept, never counted)."""
    out_dir = Path(out_dir)
    data = _read_json(out_dir / "answers.json", {}) or {}
    answers = data.get("answers") or {}
    stale = {k: v for k, v in answers.items() if k not in keep_ids}
    if not stale:
        return 0
    archive = _read_json(out_dir / "answers_archive.json", {}) or {"schema": ANSWERS_SCHEMA, "archived": []}
    archive.setdefault("archived", []).append({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "answers": stale,
                                               "why": "the gallery was rebuilt and these pictures changed or are gone"})
    _write_json(out_dir / "answers_archive.json", archive)
    _write_json(out_dir / "answers.json", {"schema": ANSWERS_SCHEMA, "updated": time.strftime("%Y-%m-%dT%H:%M:%S"),
                                           "answers": {k: v for k, v in answers.items() if k in keep_ids}})
    return len(stale)


def load_answers(out_dir):
    data = _read_json(Path(out_dir) / "answers.json", {}) or {}
    return {k: v for k, v in (data.get("answers") or {}).items() if v in ANSWERS}


def save_answer(out_dir, pick_id, answer):
    """Store one tick ("yes" | "no" | "unsure"; None or "" removes it). Returns all answers."""
    manifest = _read_json(Path(out_dir) / "spotcheck.json")
    if not manifest:
        raise ValueError(f"{out_dir} is not a spot check folder.")
    if pick_id not in {p["id"] for p in manifest["picks"]}:
        raise ValueError(f"There is no picture {pick_id} in this spot check. Reload the page.")
    if answer not in ANSWERS and answer not in (None, ""):
        raise ValueError("The answer must be yes, no or unsure.")
    answers = load_answers(out_dir)
    if answer:
        answers[pick_id] = answer
    else:
        answers.pop(pick_id, None)
    _write_json(Path(out_dir) / "answers.json", {"schema": ANSWERS_SCHEMA, "answers": answers,
                                                 "updated": time.strftime("%Y-%m-%dT%H:%M:%S")})
    return answers


def hit_rate(out_dir):
    """{pictures, answered, yes, no, unsure, text} of a spot check, or None."""
    manifest = _read_json(Path(out_dir) / "spotcheck.json")
    if not manifest:
        return None
    ids = {p["id"] for p in manifest["picks"] if p.get("in_picture")}
    answers = {k: v for k, v in load_answers(out_dir).items() if k in ids}
    count = {a: sum(v == a for v in answers.values()) for a in ANSWERS}
    if not ids:
        text = "No dot landed in the picture, so there is nothing to judge."
    elif not answers:
        text = f"Not judged yet ({len(ids)} pictures)."
    else:
        text = f"{count['yes']} of {len(answers)} judged pictures have the dot on a dolphin"
        if count["unsure"]:
            text += f" ({count['unsure']} can't tell)"
        if len(answers) < len(ids):
            text += f"; {len(ids) - len(answers)} of {len(ids)} not judged yet"
        text += "."
    return {"pictures": len(ids), "answered": len(answers), **count, "text": text}


# ---------------------------------------------------------------------------
# Gallery
# ---------------------------------------------------------------------------

_STYLE = """body{font-family:system-ui,sans-serif;margin:16px;max-width:1000px;color:#1b1f24;background:#fff}
figure{margin:0 0 22px;border:1px solid #d6d9de;border-radius:8px;padding:8px}img{width:100%;height:auto;display:block}
figcaption{margin-top:6px}label{margin-right:16px;cursor:pointer}.muted{color:#68707c}table{border-collapse:collapse}
td,th{border:1px solid #d6d9de;padding:4px 8px;text-align:left}#bar{position:sticky;top:0;background:#fff;padding:8px 0;
border-bottom:1px solid #d6d9de}
@media (prefers-color-scheme:dark){body,#bar{background:#15171a;color:#e6e8eb}figure,td,th,#bar{border-color:#3a3f46}}"""

_SCRIPT = """const answers = %(answers)s;
const files = location.pathname.startsWith("/files/");      // shown inside the calibration assistant
const live = location.protocol.startsWith("http");
function note(text) { document.getElementById("saved").textContent = text; }
function tally() {
  const n = document.querySelectorAll("figure").length, v = Object.values(answers);
  document.getElementById("tally").textContent = v.length
    ? v.filter(a => a === "yes").length + " of " + v.length + " judged pictures on a dolphin (" + n + " pictures)"
    : n + " pictures, none judged yet";
}
async function save(id, answer) {
  answers[id] = answer; tally();
  if (!live) { note("Press 'Download answers' when done and put the file in this folder."); return; }
  try {
    let res;
    if (files) {
      const [, , token, campaign, ...rest] = location.pathname.split("/");
      res = await fetch("/api/spotcheck/answer", {method: "POST", headers: {"Content-Type": "application/json", "X-CA-Token": token},
        body: JSON.stringify({id: decodeURIComponent(campaign), folder: decodeURIComponent(rest.slice(0, -1).join("/")), pick: id, answer})});
    } else {
      res = await fetch("answer", {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify({pick: id, answer})});
    }
    note(res.ok ? "Saved." : "Not saved: reload the page and try again.");
  } catch (e) { note("Not saved: reload the page and try again."); }
}
function download() {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([JSON.stringify({schema: "%(schema)s", answers}, null, 1)], {type: "application/json"}));
  a.download = "answers.json"; a.click();
}
async function start() {
  if (live) { try { const r = await fetch("answers.json", {cache: "no-store"}); if (r.ok) Object.assign(answers, (await r.json()).answers); } catch (e) {} }
  else { document.getElementById("download").hidden = false; }
  for (const input of document.querySelectorAll("input[type=radio]")) {
    input.checked = answers[input.name] === input.value;
    input.addEventListener("change", () => save(input.name, input.value));
  }
  tally();
}
start();"""


def _page(manifest, answers):
    esc = lambda s: html.escape(str(s))  # noqa: E731
    c = manifest["counts"]
    body = [f"<h1>Do the dots land on the dolphin?</h1><p>{esc(manifest['title'])}</p>",
            f"<p>{c['good_in_picture']} of {c['good']} good detections land in the picture. "
            f"{len(manifest['picks'])} were picked; {c['picks_in_picture']} of them are shown below.</p>",
            f"<p class='muted'>{esc(manifest['rule'])}</p>",
            "<p class='muted'>Red dot: where the calibration places the sound. Yellow circle: how far one sample of "
            "timing error would move it. Echoes (from the water surface or walls) can put single dots in the wrong place.</p>"]
    for w in manifest.get("warnings") or []:
        body.append(f"<p><b>Note:</b> {esc(w)}</p>")
    body.append("<div id='bar'><b id='tally'></b> <span id='saved' class='muted'></span> "
                "<button id='download' hidden onclick='download()'>Download answers</button></div>")
    for p in manifest["picks"]:
        if not p.get("image"):
            continue
        data = base64.b64encode((Path(manifest["out_dir"]) / p["image"]).read_bytes()).decode()
        ticks = "".join(f"<label><input type='radio' name='{esc(p['id'])}' value='{a}'> {esc(t)}</label>"
                        for a, t in ANSWERS.items())
        body.append(f"<figure><img src='data:image/jpeg;base64,{data}' alt='{esc(p['caption'])}' loading='lazy'>"
                    f"<figcaption>{esc(p['caption'])}<br>On a dolphin? {ticks}</figcaption></figure>")
    off = [p for p in manifest["picks"] if not p.get("image")]
    if off:
        body.append("<h2>Picked sounds that do not land in the picture</h2><table><tr><th>Video time</th>"
                    "<th>Why there is no dot</th></tr>" +
                    "".join(f"<tr><td>{esc(p['time_text'])}</td><td>{esc(p['reason'])}</td></tr>" for p in off) + "</table>")
    script = _SCRIPT % {"answers": json.dumps(answers).replace("</", "<\\/"), "schema": ANSWERS_SCHEMA}
    return ("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' "
            "content='width=device-width,initial-scale=1'><title>Dolphin spot check</title>"
            f"<style>{_STYLE}</style></head><body>{''.join(body)}<script>{script}</script></body></html>")


def _time_text(t):
    return f"{int(t // 60)}:{t % 60:04.1f}"


def spotcheck(res_dir, method=DEFAULT_METHOD, n=30, bins=15, out=None, t_from=None, t_to=None, on_progress=None):
    """Pick good detections and write out/index.html, out/spotcheck.json and the frame pictures.
    Returns the manifest (dict). Raises ValueError with a plain message when the results cannot be used."""
    t0 = time.time()
    res = find_results(res_dir, method)
    out = Path(out) if out else res / "spotcheck"
    out.mkdir(parents=True, exist_ok=True)
    with open(res / f"{method}_status.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    frame_map = _read_json(res / "frame_map.json")
    if not frame_map:
        raise ValueError(f"{res} has no frame_map.json. What to do: run run_contiguous_folders_multitdoa_2 again.")
    videos = {c["path"]: _probe(c["path"]) for c in frame_map["chapters"]}
    width, height, _ = next(iter(videos.values()))
    fps = frame_map["fps"]
    used = _read_json(res / "calibration_used.json", {}) or {}
    picks, info = select_picks(rows, n=n, bins=bins, t_from=t_from, t_to=t_to)
    good = [r for r in good_detections(rows) if info["from_s"] <= video_time(r) <= info["to_s"]]
    clicks = [r for r in rows if (r.get("kind") or "impulsive") == "impulsive"]

    entries = []
    for old in out.glob("pick_*.jpg"):
        old.unlink()
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        for k, r in enumerate(picks):
            if on_progress:
                try:
                    on_progress({"stage": "spotcheck", "message": f"Picture {k + 1} of {len(picks)}", "fraction": k / len(picks)})
                except Exception:  # noqa: BLE001 - a progress callback never stops the work
                    pass
            t = video_time(r)
            entry = {"id": pick_id(method, r, used), "row": int(r["row"]), "time_s": _float(r.get("time_s")), "video_s": t,
                     "time_text": _time_text(t),
                     "frame": int(float(r["frame"])), "in_picture": in_picture(r, width, height), "image": None,
                     "px": _float(r.get("px")), "py": _float(r.get("py")), "snr_db": _float(r.get("snr_db")),
                     "closure_samples": _float(r.get("closure_samples")), "uncertainty_px": _float(r.get("uncertainty_px"))}
            if not entry["in_picture"]:
                entry["reason"] = off_picture_reason(r, width, height)
            else:
                chapter, index, pts = frame_of_row(frame_map, r)
                _, _, start = videos[chapter["path"]]
                target = Path(tmp) / "frame.jpg"
                picture = None
                if extract_frame(chapter["path"], index, fps, chapter.get("first_pts_s") or 0.0, start, target, pts_s=pts):
                    picture = _draw(target, entry["px"], entry["py"], entry["uncertainty_px"])
                if picture is None:
                    entry["in_picture"], entry["reason"] = False, "the video frame could not be read"
                else:
                    entry["image"] = f"pick_{k:03d}.jpg"
                    (out / entry["image"]).write_bytes(picture)
            quality = [f"{entry['snr_db']:.0f} dB above the background"] if entry["snr_db"] is not None else []
            if entry["closure_samples"] is not None:
                quality.append(f"delay agreement {entry['closure_samples']:.2f} samples")
            if entry["uncertainty_px"] is None and entry["in_picture"]:
                quality.append("direction very uncertain")
            entry["caption"] = f"Video time {entry['time_text']} · {method} · " + ", ".join(quality)
            entries.append(entry)

    # T28/I20: a run that analysed only some recorder files covers only part of the recording
    failed = sorted((used.get("file_errors") or {}).keys())
    partial = used.get("status") == "completed_with_errors" or bool(failed)
    manifest = {
        "schema": SCHEMA, "method": method, "results_dir": str(res), "out_dir": str(out),
        "complete": not partial, "failed_files": failed,
        "title": f"Recording {res.name}, method {method}, between {_time_text(info['from_s'])} and {_time_text(info['to_s'])}. "
                 f"Calibration: {Path(used.get('calibration_path') or 'none').name}",
        "rule": RULE.format(bins=info["bins"], per_bin=info["per_bin"], spacing=MIN_SPACING_S),
        # what a person judging the dots should know; "installed choice": another calibration than usual for this date
        "warnings": list(dict.fromkeys(w for w in used.get("warnings") or []
                                       if w.startswith("FORCED") or any(k in w for k in ("UNCALIBRATED", "provisional", "installed choice")))),
        "selection": info,
        "counts": {"clicks": len(clicks), "good": len(good), "good_in_picture": sum(in_picture(r, width, height) for r in good),
                   "picks": len(entries), "picks_in_picture": sum(e["in_picture"] for e in entries)},
        "picks": entries, "elapsed_s": None,
    }
    if partial:
        manifest["warnings"].insert(0, "Only part of the recording was analysed: " + (
            f"{len(failed)} recorder file(s) failed ({', '.join(failed)})" if failed else "some recorder files failed") +
            ". The pictures and the hit rate cover the other files only. What to do: read the error in "
            "calibration_used.json, fix it, and run the spot check again.")
    if not entries:
        manifest["warnings"].append("No good detection was found, so there are no pictures. What to do: check that the "
                                    "dolphin was clicking during this recording, or try a longer recording.")
    archive_stale_answers(out, {e["id"] for e in entries})
    answers = load_answers(out)
    manifest["elapsed_s"] = round(time.time() - t0, 1)
    _write_json(out / "spotcheck.json", manifest)
    (out / "index.html").write_text(_page(manifest, answers), encoding="utf-8")
    return manifest


# ---------------------------------------------------------------------------
# Local server for the ticks (command line use; the calibration assistant serves them itself)
# ---------------------------------------------------------------------------

def make_server(out_dir, port=0):
    from functools import partial
    from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
    out_dir = Path(out_dir).resolve()
    if not (out_dir / "spotcheck.json").is_file():
        raise ValueError(f"{out_dir} is not a spot check folder.")

    class Handler(SimpleHTTPRequestHandler):
        def log_message(self, fmt, *args):
            pass

        def _local(self):
            p = self.server.server_address[1]
            return self.headers.get("Host") in (f"127.0.0.1:{p}", f"localhost:{p}")

        def do_GET(self):
            if self._local():
                super().do_GET()
            else:
                self.send_error(403)

        def do_POST(self):
            if not (self._local() and self.path.split("?")[0].endswith("/answer")
                    and (self.headers.get("Content-Type") or "").startswith("application/json")):
                return self.send_error(403)
            try:
                body = json.loads(self.rfile.read(min(int(self.headers.get("Content-Length") or 0), 10000)))
                save_answer(out_dir, body["pick"], body.get("answer"))
            except (ValueError, KeyError):
                return self.send_error(400)
            self.send_response(200)
            self.send_header("Content-Length", "0")
            self.end_headers()

    return ThreadingHTTPServer(("127.0.0.1", port), partial(Handler, directory=str(out_dir)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("res_dir")
    m.add_argument("--method", default=DEFAULT_METHOD)
    m.add_argument("--n", type=int, default=30)
    m.add_argument("--bins", type=int, default=15)
    m.add_argument("--out")
    m.add_argument("--from", dest="t_from", type=float, help="video seconds")
    m.add_argument("--to", dest="t_to", type=float, help="video seconds")
    s = sub.add_parser("serve")
    s.add_argument("out_dir")
    s.add_argument("--port", type=int, default=0)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "make":
            r = spotcheck(a.res_dir, method=a.method, n=a.n, bins=a.bins, out=a.out, t_from=a.t_from, t_to=a.t_to)
            print(json.dumps({"page": str(Path(r["out_dir"]) / "index.html"), "counts": r["counts"], "elapsed_s": r["elapsed_s"]}))
        else:
            server = make_server(a.out_dir, a.port)
            print(f"Open http://127.0.0.1:{server.server_address[1]}/index.html  (Ctrl-C to stop)", flush=True)
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                pass
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
