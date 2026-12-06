#!/usr/bin/env python3
"""Pre-check ("Check my data") and calibration reports for calibrate_rig (task T22).

Works with any camera; GoPro metadata is optional. Output is offline HTML + PNG/JPG (no external assets).
The plain functions below are what the driver calls; the command line is for testing only.

Python API
----------
run_precheck(out_dir, checkerboard=[{"rig_id", "setting_id", "setting_label", "videos": [...]}],
             sessions=[dirs], pattern=None, thresholds=None, workers=8, on_progress=None) -> verdict dict
    PC1 + PC2 + PC3. Writes out_dir/report.html, out_dir/verdict.json, plots and galleries.
    Nothing is fitted or installed. `on_progress` receives {"stage", "message", "fraction"}.
precheck_checkerboard(videos, out_dir, rig_id=None, setting_id=None, ...) -> [board group]   (PC1)
precheck_clicker(session_dirs, out_dir, ...) -> [clicker group]                              (PC2)
clicker_coverage_verdict(rows, width, height, thresholds=None) -> dict      (also for the S3 gate)
checkerboard_verdict(board_group, thresholds=None) -> dict
load_fit_dir / fit_summary / plot_error_cdf / plot_frame_arrows                       (fit figures)
draw_result_frame(results_dir, frame, out)             (a recording frame with the placed sounds drawn)
build_final_report(out_dir, spec) -> path of out_dir/index.html                                (S9)
adapt_prepare_v2_session(prepare_dir, out_dir, ...) / adapt_prepare_v2_sessions(...)
    Adapter: turns an existing prepare_v2 session into the PC2 input below.

PC2 input contract (a "prepared session dir")
---------------------------------------------
<session_dir>/precheck_events.csv, one row per detected click:
    event_id      unique text
    video         video file (name or path) the click falls in; empty = camera not recording (ignored)
    frame         0-based frame number in that video
    t_s           time of that moment in the video, seconds
    rough_x       rough clicker position in ORIGINAL video pixels (x right, y down); empty if none
    rough_y
    rough_status  ok | outside_image | impossible_tdoa | behind_camera | outside_image_circle | other text
    gate_pass     true/false: the click passed the acoustic quality check
    screening     visible_candidate | absent_candidate | unknown (is something moving in the picture?)
  optional columns:
    image         the frame picture (absolute, or relative to the session dir; may be downscaled)
    level_db      received click level, 20*log10(peak); needed for the "two distances" check
    width,height  original video size (if precheck_session.json is absent)
    marked_x,marked_y  the position a person marked in the review (empty = not marked). When every session
                  of a setting has these columns, coverage counts only good AND marked clicks, at the marked
                  positions (the S3 / acceptance counting rule).
<session_dir>/precheck_session.json (recommended):
    {"rig_id": "gopro_d3_A", "setting_id": "off", "setting_label": "Stabilisation off",
     "camera_name": "GoPro A", "session": "name", "width": 2704, "height": 1520,
     "rough_source": "how rough_x/y were computed", "gate_rule": "what gate_pass means"}
rig_id and setting_id are those of rig.json (docs/calibrate_rig_contract.md).
Rough positions are NOT calibrated, and echoes (often from the water surface) can put a click far from
where it really was: a region that looks covered before the review may not be.

verdict.json
------------
{"schema": "calibrate_rig/precheck_verdict/1", "overall": ..., "thresholds": {...},
 "settings": {"<rig_id>/<setting_id>": {"rig_id", "camera_name", "setting_id", "setting_label",
   "verdict": sufficient|marginal|insufficient, "missing": [text], "instructions": [text], "notes": [text],
   "checkerboard": {...}, "clicker": {...}}},
 "inputs": {"checkerboard_videos": [...], "clicker_sessions": [...], "skipped": [...]}}

CLI (testing):
    .venv/bin/python -I tools/calibrate_rig_reports.py adapt OUT PREPARE_DIR...
    .venv/bin/python -I tools/calibrate_rig_reports.py precheck OUT --checkerboard gopro_d3_A off DIR --session DIR ...
    .venv/bin/python -I tools/calibrate_rig_reports.py report OUT SPEC.json
    .venv/bin/python -I tools/calibrate_rig_reports.py figures OUT FIT_DIR... --label L...
    .venv/bin/python -I tools/calibrate_rig_reports.py result-frame RESULTS_DIR FRAME OUT.png --width 1352
"""
import argparse
import base64
import csv
import datetime as dt
import hashlib
import html
import json
import math
import os
import shutil
import subprocess
import sys
import urllib.parse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import checkerboard_coverage_check as ccc  # noqa: E402
import checkerboard_coverage_report as ccr  # noqa: E402
import checkerboard_intrinsics as ci  # noqa: E402
import image_circle as imc  # noqa: E402

VERDICT_SCHEMA = "calibrate_rig/precheck_verdict/1"

DEFAULT_THRESHOLDS = {
    # checkerboard: the 9-region rule of tools/checkerboard_coverage_check.py
    "board_min_cell": 5,
    "board_min_region_corners": 150,
    "board_min_cell_fraction": 0.6,
    "board_cell_visible_fraction": 0.5,
    "board_min_views": 20,
    "board_marginal_max_low_regions": 3,
    # clicker
    "clicker_min_regions": 6,
    "clicker_min_events_per_region": 3,
    "clicker_min_gated": 50,
    "clicker_min_distances": 2,
    "clicker_level_spread_db": 6.0,
    "clicker_marginal_min_regions": 4,
    "clicker_marginal_min_gated": 20,
}

THRESHOLD_TEXT = {
    "board_min_cell": "corner points for a small grid cell to count as covered",
    "board_min_region_corners": "corner points needed in each of the 9 picture regions",
    "board_min_cell_fraction": "fraction of a region's grid cells that must be covered",
    "board_cell_visible_fraction": "lenses with dark corners: part of a grid cell the lens must see for it to count",
    "board_min_views": "usable board pictures needed per camera setting",
    "board_marginal_max_low_regions": "more weak board regions than this means: record again first",
    "clicker_min_regions": "picture regions (of 9) that must contain good clicks",
    "clicker_min_events_per_region": "good clicks for a region to count",
    "clicker_min_gated": "good clicks needed per camera setting (good = passed the sound check)",
    "clicker_min_distances": "different clicker distances needed",
    "clicker_level_spread_db": "loudness spread (dB) taken as a sign of two distances (6 dB is about twice as far)",
    "clicker_marginal_min_regions": "fewer regions than this means: record again first",
    "clicker_marginal_min_gated": "fewer good clicks than this means: record again first",
}

# GoPro stabilisation mode -> setting id (docs/calibrate_rig_contract.md section 2.3) and the preset labels
EIS_SETTING_ID = {"Off": "off", "N/A": "off", "HS EIS": "hs_eis", "HS Boost": "hs_boost"}
SETTING_LABELS = {"off": "Stabilisation off", "hs_eis": "HyperSmooth On", "hs_boost": "HyperSmooth Boost"}


def gopro_rig_id(device):
    return f"gopro_d3_{device}" if device in ("A", "B") else str(device)


def camera_name_of(rig_id):
    return f"GoPro {rig_id[-1]}" if rig_id in ("gopro_d3_A", "gopro_d3_B") else str(rig_id)


def identity(rig_id, setting_id, setting_label=None, camera_name=None):
    """The four naming fields carried by groups and verdict entries."""
    return {"rig_id": rig_id, "camera_name": camera_name or camera_name_of(rig_id), "setting_id": setting_id,
            "setting_label": setting_label or SETTING_LABELS.get(setting_id, setting_id)}


def title_of(entry):
    return f"{entry['camera_name']}, {entry['setting_label']}"


REGION_WORDS = {
    "top_left": "top-left", "top_centre": "top-centre", "top_right": "top-right",
    "mid_left": "middle-left", "centre": "centre", "mid_right": "middle-right",
    "bottom_left": "bottom-left", "bottom_centre": "bottom-centre", "bottom_right": "bottom-right",
}

BOARD_STATUS_TEXT = {
    "used": "used",
    "near_duplicate": "same board position as another picture",
    "clip_cap": "enough pictures from this video already",
    "blurred": "blurred",
    "not_found": "no board found",
    "irregular_grid": "board not read reliably",
    "inconsistent_size": "board not read reliably",
    "count_mismatch": "board not read reliably",
    "too_few_corners": "too little of the board visible",
    "not_checked": "not checked",
}

CHECK_AGAIN = ("Press Check my data again. If it stops again, send the file docs/error.log to the person who "
               "looks after the program.")

VERDICT_WORDS = {
    "sufficient": ("Enough data: you can go ahead", "#1b7f3b"),
    "marginal": ("Usable, but the result may be provisional", "#a86400"),
    "insufficient": ("Not enough data: record more first", "#b3261e"),
}


def thresholds_with(overrides=None):
    unknown = set(overrides or {}) - set(DEFAULT_THRESHOLDS)
    if unknown:
        raise ValueError(f"unknown threshold name(s): {', '.join(sorted(unknown))}")
    return {**DEFAULT_THRESHOLDS, **(overrides or {})}


def _progress(on_progress, stage, message, fraction=None):
    if on_progress:
        on_progress({"stage": stage, "message": message, "fraction": fraction})
    else:
        print(f"[{stage}] {message}", flush=True)


def _now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def _slug(s):
    return ci.slug(s)


def _esc(s):
    return html.escape(str(s))


def _rel(path, start):
    """Relative path with "/" separators (it goes into HTML links and JSON, also on Windows)."""
    return os.path.relpath(path, start).replace(os.sep, "/")


def _url(path, start):
    """Relative URL of `path` as seen from the directory `start` (a file: URL when on another drive)."""
    try:
        return urllib.parse.quote(_rel(path, start))
    except ValueError:
        return Path(path).resolve().as_uri()


def _json_safe(x):
    if isinstance(x, dict):
        return {str(k): _json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_json_safe(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if math.isfinite(x) else None
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(_json_safe(obj), indent=1), encoding="utf-8")
    os.replace(tmp, path)


def _read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _truthy(x):
    return str(x).strip().lower() in ("1", "true", "yes", "pass")


# ---------------------------------------------------------------------------
# Picture regions (the same 3x3 split as tools/checkerboard_coverage_check.py)
# ---------------------------------------------------------------------------

def region_of(x, y, width, height):
    """Name of the region holding pixel (x, y), or None when it is outside the picture."""
    if x is None or y is None or not (0 <= x < width and 0 <= y < height):
        return None
    col, row = int(x / width * 16), int(y / height * 9)
    for name, ((r0, r1), (c0, c1)) in ccc.REGIONS.items():
        if r0 <= row < r1 and c0 <= col < c1:
            return name
    return None


def describe_regions(names):
    """Plain-language description of a set of regions, e.g. 'the whole bottom third and the top-left part'."""
    names = [n for n in ccc.REGIONS if n in set(names)]
    parts = []
    for word, row in (("top", ("top_left", "top_centre", "top_right")),
                      ("middle", ("mid_left", "centre", "mid_right")),
                      ("bottom", ("bottom_left", "bottom_centre", "bottom_right"))):
        if all(n in names for n in row):
            parts.append(f"the whole {word} third")
            names = [n for n in names if n not in row]
    if names:
        words = [REGION_WORDS[n] for n in names]
        joined = words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1]
        parts.append(f"the {joined} part{'s' if len(words) > 1 else ''}")
    return " and ".join(parts) + " of the picture" if parts else ""


# ---------------------------------------------------------------------------
# Galleries (shared)
# ---------------------------------------------------------------------------

STYLE = """
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:0 auto;padding:16px;max-width:1150px;color:#191919;background:#fff;line-height:1.45}
h1{font-size:1.6rem}h2{font-size:1.25rem;margin-top:2rem;border-bottom:1px solid #ddd;padding-bottom:4px}h3{font-size:1.05rem}
table{border-collapse:collapse;margin:8px 0;display:block;overflow-x:auto}th,td{border:1px solid #ddd;padding:4px 8px;text-align:left;font-size:.9rem;vertical-align:top}
th{background:#f4f4f4}img{max-width:100%;height:auto}.card{border:1px solid #ddd;border-left:8px solid #999;border-radius:6px;padding:10px 14px;margin:10px 0}
.badge{display:inline-block;color:#fff;border-radius:4px;padding:2px 8px;font-weight:600;font-size:.9rem}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:10px}figure{margin:0}figcaption{font-size:.78rem;color:#555}
.muted{color:#666;font-size:.88rem}.low{color:#b3261e;font-weight:600}.ok{color:#1b7f3b}
.pair{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:12px}
@media(max-width:520px){.pair{grid-template-columns:1fr}}
@media print{body{max-width:none;padding:0}figure,.card,table,img{break-inside:avoid}a{color:inherit;text-decoration:none}}
"""


def _page(title, body):
    return (f"<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' "
            f"content='width=device-width,initial-scale=1'><title>{_esc(title)}</title><style>{STYLE}</style></head>"
            f"<body>{body}</body></html>")


def write_gallery(gallery_dir, name, title, items, back_href, per_page=60):
    """items: [{"thumb": Path, "caption": str}]. Paginated pages with lazy-loaded pictures.
    Returns the path of the first page."""
    gallery_dir = Path(gallery_dir)
    gallery_dir.mkdir(parents=True, exist_ok=True)
    pages = max(1, math.ceil(len(items) / per_page))
    files = [gallery_dir / f"{name}_p{i + 1}.html" for i in range(pages)]
    for i, path in enumerate(files):
        nav = [f"<a href='{back_href}'>back to the report</a>"]
        if i > 0:
            nav.append(f"<a href='{_url(files[i - 1], gallery_dir)}'>previous page</a>")
        nav.append(f"page {i + 1} of {pages}")
        if i < pages - 1:
            nav.append(f"<a href='{_url(files[i + 1], gallery_dir)}'>next page</a>")
        nav = "<p>" + " &middot; ".join(nav) + "</p>"
        figs = []
        for it in items[i * per_page:(i + 1) * per_page]:
            src = _url(it["thumb"], gallery_dir)
            figs.append(f"<figure><a href='{src}'><img loading='lazy' src='{src}' alt='{_esc(it['caption'])}'></a>"
                        f"<figcaption>{_esc(it['caption'])}</figcaption></figure>")
        path.write_text(_page(title, f"<h1>{_esc(title)}</h1>{nav}<div class='grid'>{''.join(figs)}</div>{nav}"),
                        encoding="utf-8")
    return files[0]


def _banner(img, lines, colour=(255, 255, 255)):
    """Text lines on a dark strip at the top of a thumbnail (in place)."""
    h = 8 + 18 * len(lines)
    img[:h] = (img[:h] * 0.25).astype(np.uint8)
    for i, text in enumerate(lines):
        cv2.putText(img, text, (6, 18 + 18 * i), cv2.FONT_HERSHEY_SIMPLEX, 0.45, colour, 1, cv2.LINE_AA)


# ---------------------------------------------------------------------------
# PC1: checkerboard
# ---------------------------------------------------------------------------

def _board_thumb(task):
    frame, record, out, width = task
    img = cv2.imread(str(frame), cv2.IMREAD_COLOR)
    if img is None:
        return None
    k = width / img.shape[1]
    img = cv2.resize(img, (width, max(1, round(img.shape[0] * k))), interpolation=cv2.INTER_AREA)
    status = record.get("final", "not_checked")
    corners = record.get("corners_sb")
    if status == "used":
        pts = (np.asarray(corners, np.float32) * k).reshape(-1, 1, 2)
        cv2.drawChessboardCorners(img, (record["cols"], record["rows"]), pts, True)
        _banner(img, ["used"], (120, 255, 120))
    else:
        img = (cv2.cvtColor(cv2.cvtColor(img, cv2.COLOR_BGR2GRAY), cv2.COLOR_GRAY2BGR) * 0.55).astype(np.uint8)
        for x, y in np.asarray(corners or [], float).reshape(-1, 2) * k:
            cv2.circle(img, (int(x), int(y)), 2, (190, 190, 190), -1, cv2.LINE_AA)
        _banner(img, ["not used: " + BOARD_STATUS_TEXT.get(status, status)], (190, 220, 255))
    cv2.imwrite(str(out), img, [cv2.IMWRITE_JPEG_QUALITY, 82])
    return out


def _final_statuses(run_dir, frame_root):
    """Detection records of one engine run, with `final` set exactly as the quick check selects views.
    When detection did not finish (no board anywhere), every sampled frame is returned as 'not_found'."""
    det = run_dir / "detections.json" if run_dir else None
    if det and det.exists():
        D = json.load(open(det, encoding="utf-8"))
        recs = D["records"]
        ns = SimpleNamespace(run_dir=run_dir, clips=[{"clip": c} for c in sorted({r["clip"] for r in recs})],
                             scan_step=(D["summary"].get("scan") or {}).get("step"), max_views=None)
        used = {v["frame_file"] for v in ci.load_views(ns, max_per_clip=ci.max_per_clip(ns))[0]}
        for r in recs:
            r["final"] = "used" if r["frame_file"] in used else ("clip_cap" if r["status"] == "detected" else r["status"])
        return recs
    recs = []
    for done in sorted(Path(frame_root).glob("frames/*/*/done.json")):
        info = json.load(open(done, encoding="utf-8"))
        for f, t in zip(info["files"], info["times_s"]):
            recs.append({"clip": info["clip"], "frame_file": str((done.parent / f).relative_to(frame_root)),
                         "time_s": t, "final": "not_found"})
    return recs


def detect_image_circle(frame_root, frame_files, corners=None, max_frames=400):
    """The lens image circle (permanently dark corners) seen in sampled frames, or None. Detected with
    tools/image_circle.py, never assumed from the mode name. Rejected when board corners were found outside it."""
    try:
        stack = imc.load_frames(frame_root, frame_files, max_frames)
        estimate = imc.estimate_image_circle(imc.percentile_map(stack), len(stack))
    except (ValueError, OSError, cv2.error):
        return None
    if not estimate["found"]:
        return None
    circle = estimate["image_circle"]
    if corners is not None and len(corners):
        distance = np.hypot(corners[:, 0] - circle["cx"], corners[:, 1] - circle["cy"])
        if np.mean(distance > circle["r"]) > 0.005:      # the board was seen outside it: not the lens circle
            return None
    return circle


def _outside_circle(circle, width, height, scale=1.0):
    """Boolean picture (height x width, at `scale`) of the pixels the lens does not see (beyond r - margin)."""
    x = np.arange(round(width * scale)) / scale - circle["cx"]
    y = np.arange(round(height * scale))[:, None] / scale - circle["cy"]
    return x * x + y * y > (circle["r"] - circle.get("margin_px", 0.0)) ** 2


def cell_inside_fractions(circle, width, height, nx=16, ny=9):
    """(ny, nx) array: the part of each coverage grid cell that the lens sees."""
    inside = ~_outside_circle(circle, width, height)
    column, row = np.arange(width) * nx // width, np.arange(height) * ny // height
    return np.array([[inside[np.ix_(row == i, column == k)].mean() for k in range(nx)] for i in range(ny)])


def region_rows_with_circle(occupancy, fractions, thresholds=None):
    """The 9-region board rule judged on the visible area only: cells the lens mostly cannot see are left out,
    and the corner points a region needs shrink with the part of it the lens sees. With all fractions 1 this is
    exactly the rule of tools/checkerboard_coverage_check.py."""
    t = thresholds_with(thresholds)
    occ, fractions = np.asarray(occupancy), np.asarray(fractions, float)
    rows = []
    for name, ((r0, r1), (c0, c1)) in ccc.REGIONS.items():
        o, f = occ[r0:r1, c0:c1], fractions[r0:r1, c0:c1]
        usable = f >= t["board_cell_visible_fraction"]
        cells, covered = int(usable.sum()), int((o[usable] >= t["board_min_cell"]).sum())
        area = float(f.mean())
        needed = int(math.ceil(t["board_min_region_corners"] * area - 1e-9))
        ok = cells == 0 or (int(o.sum()) >= needed and covered / cells >= t["board_min_cell_fraction"])
        rows.append({"region": name, "corners": int(o.sum()), "cells_covered": covered, "cells": cells,
                     "needed_corners": needed if cells else 0, "inside_fraction": area, "ok": bool(ok)})
    return rows


def draw_regions_in_circle(out_path, frame_paths, width, height, occupancy, fractions, rows, circle,
                           thresholds=None, out_width=1352):
    """Region picture for a lens with dark corners (the engine's picture judges the whole frame)."""
    t = thresholds_with(thresholds)
    k = out_width / width
    base = (_median_background([str(p) for p in frame_paths], width, height, out_width=out_width) * 0.55).astype(np.uint8)
    h = base.shape[0]
    tint = base.copy()
    for row, ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        cv2.rectangle(tint, (int(c0 * out_width / 16), int(r0 * h / 9)), (int(c1 * out_width / 16) - 1, int(r1 * h / 9) - 1),
                      (40, 160, 40) if row["ok"] else (40, 40, 220), -1)
    img = cv2.addWeighted(tint, 0.28, base, 0.72, 0)
    cells = [(i, c, int(c * out_width / 16), int(i * h / 9), int((c + 1) * out_width / 16), int((i + 1) * h / 9))
             for i in range(9) for c in range(16)]
    thin = [(i, c, x0, y0, x1, y1) for i, c, x0, y0, x1, y1 in cells
            if fractions[i][c] >= t["board_cell_visible_fraction"] and occupancy[i][c] < t["board_min_cell"]]
    for _, _, x0, y0, x1, y1 in thin:                                  # hatching: more board positions needed
        for d in range(-(y1 - y0), x1 - x0, 14):
            cv2.line(img, (x0 + max(d, 0), y0 + max(-d, 0)),
                     (x0 + min(d + y1 - y0, x1 - x0), y0 + min(y1 - y0, x1 - x0 - d)), (60, 60, 255), 1)
    outside = _outside_circle(circle, width, height, k)[:h, :out_width]
    img[:outside.shape[0], :outside.shape[1]][outside] = (45, 45, 45)   # drawn over the hatching on purpose
    for _, _, x0, y0, x1, y1 in cells:
        cv2.rectangle(img, (x0, y0), (x1, y1), (120, 120, 120), 1)
    for i, c, x0, y0, _, _ in thin:
        cv2.putText(img, str(int(occupancy[i][c])), (x0 + 4, y0 + 16), cv2.FONT_HERSHEY_SIMPLEX, 0.45,
                    (255, 255, 255), 1, cv2.LINE_AA)
    cv2.circle(img, (int(circle["cx"] * k), int(circle["cy"] * k)), int((circle["r"] - circle.get("margin_px", 0)) * k),
               (255, 255, 255), 2, cv2.LINE_AA)
    for row, ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        x0, y1 = int(c0 * out_width / 16), int(r1 * h / 9)
        cv2.rectangle(img, (x0, int(r0 * h / 9)), (int(c1 * out_width / 16), y1), (255, 255, 255), 2)
        text = f"{'ok' if row['ok'] else 'LOW'} {row['corners']}/{row['needed_corners']} pts {row['cells_covered']}/{row['cells']}"
        for colour, thick in (((0, 0, 0), 4), ((120, 255, 120) if row["ok"] else (90, 90, 255), 1)):
            cv2.putText(img, text, (x0 + 8, y1 - 10), cv2.FONT_HERSHEY_SIMPLEX, 0.5, colour, thick, cv2.LINE_AA)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cv2.imwrite(str(out_path), img, [cv2.IMWRITE_JPEG_QUALITY, 88])
    return out_path


def board_region_counts(records, width, height, rows=None):
    """Per region: corner points and number of different used pictures with at least one corner there."""
    corners, views = Counter(), Counter()
    for r in records:
        if r.get("final") != "used":
            continue
        seen = set()
        for x, y in np.asarray(r["corners_sb"], float).reshape(-1, 2):
            name = region_of(min(max(x, 0), width - 1), min(max(y, 0), height - 1), width, height)
            corners[name] += 1
            seen.add(name)
        views.update(seen)
    table = {x["region"]: x for x in (rows or [])}
    return [{"region": n, "corners": int(table.get(n, {}).get("corners", corners[n])), "views": int(views[n]),
             "cells_covered": table.get(n, {}).get("cells_covered", 0), "cells": table.get(n, {}).get("cells", 0),
             "needed_corners": table.get(n, {}).get("needed_corners"),
             "inside_fraction": table.get(n, {}).get("inside_fraction", 1.0),
             "ok": bool(table.get(n, {}).get("ok", False))} for n in ccc.REGIONS]


def _link_or_copy(source, link):
    """Give `source` a second name `link`: a symbolic link, else a hard link, else a copy (Windows allows
    symbolic links only to administrators or in Developer Mode; hard links need the same drive)."""
    if link.is_symlink():
        link.unlink()
    elif link.exists():
        a, b = source.stat(), link.stat()
        if a.st_size == b.st_size and abs(a.st_mtime - b.st_mtime) < 2:     # an earlier hard link or copy
            return
        link.unlink()
    attempts = (lambda: link.symlink_to(source), lambda: os.link(source, link), lambda: shutil.copy2(source, link))
    for n, attempt in enumerate(attempts, 1):
        try:
            attempt()
            return
        except OSError:
            link.unlink(missing_ok=True)
            if n == len(attempts):
                raise


def _unique_video_list(videos, link_dir):
    """The quick engine names clips by file stem and only accepts the usual video extensions: files that share a
    stem, or have another extension, get a distinct name ending in a usual one.
    Returns [(path given to the engine, original path)]."""
    stems = Counter(Path(v).stem for v in videos)
    out = []
    for i, v in enumerate(videos):
        v = Path(v).resolve()
        usual = v.suffix.lower() in ccr.VIDEO_EXT
        if stems[v.stem] > 1 or not usual:
            link_dir.mkdir(parents=True, exist_ok=True)
            link = link_dir / f"{v.stem}__{i:02d}{v.suffix if usual else '.mp4'}"
            _link_or_copy(v, link)
            out.append((link, v))
        else:
            out.append((v, v))
    return out


def _drop_stale_frames(engine, session, pairs):
    """Remove cached frames whose source video changed since they were extracted."""
    for used, original in pairs:
        d = engine / "frames" / session / Path(used).stem
        st = Path(original).stat()
        signature = f"{original}:{st.st_size}:{st.st_mtime_ns}"
        mark = d / "source.txt"
        if d.exists() and (not mark.exists() or mark.read_text(encoding="utf-8") != signature):
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)
        mark.write_text(signature, encoding="utf-8")


def precheck_checkerboard(videos, out_dir, rig_id=None, setting_id=None, setting_label=None, camera_name=None,
                          pattern=None, workers=8, thresholds=None, on_progress=None, thumb_width=480,
                          per_page=60, scan_step=None):
    """PC1 for the checkerboard videos of one camera setting (any camera). Reuses the engine of
    `checkerboard_coverage_report.py quick`. Returns one group per (rig, setting, picture size) found.
    rig_id / setting_id are those of rig.json; without them they come from GoPro metadata when present.
    scan_step (T30): scan every scan_step-th frame and pick the views by coverage (checkerboard_intrinsics
    stage_scan_2); None = the 3 frames/s sampling. A group whose check stopped with an error gets check_failed=True."""
    t = thresholds_with(thresholds)
    out_dir = Path(out_dir).resolve()
    device = rig_id[-1] if rig_id in ("gopro_d3_A", "gopro_d3_B") else rig_id
    declared = identity(rig_id or "camera", setting_id or "unknown", setting_label, camera_name)
    name = _slug(f"{rig_id or 'camera'}_{setting_id or 'setting'}")
    engine = out_dir / "checkerboard" / name
    engine.mkdir(parents=True, exist_ok=True)
    videos = [Path(v) for v in videos]
    missing = [v for v in videos if not v.is_file()]
    videos = [v for v in videos if v.is_file()]
    if not videos:
        return [_empty_board_group(declared, "No checkerboard video was found.", missing)]
    try:
        pairs = _unique_video_list(videos, engine / "links")
    except OSError as e:
        return [_empty_board_group(declared, "Some checkerboard videos have the same name or an unusual ending, and a "
                                   "second copy of them could not be made. Free some disk space, or give each video "
                                   "its own name ending in .mp4 or .mov.", videos + missing, str(e))]
    _drop_stale_frames(engine, f"quick_{_slug(name)}", pairs)
    for old in engine.glob("*/*__quick_*"):
        shutil.rmtree(old)
    _progress(on_progress, "PC1", f"looking for the checkerboard in {len(videos)} video(s) ({name})", 0.0)
    # paths are handed over directly: a list file would be read with the system's default text encoding
    args = argparse.Namespace(inputs=[str(used) for used, _ in pairs], recursive=False, name=name, pattern=pattern, device=device,
                              workers=workers, out=str(engine), min_cell=t["board_min_cell"],
                              min_region=t["board_min_region_corners"], min_cell_fraction=t["board_min_cell_fraction"],
                              scan_step=scan_step)
    error = None
    try:
        ccr.quick(args)
    except (Exception, SystemExit) as e:  # noqa: BLE001 - report it in plain words, keep the other settings
        error = f"{type(e).__name__}: {e}"
        _progress(on_progress, "PC1", f"checkerboard check stopped for {name}: {error}")
    run_dirs = sorted(p for p in engine.glob("*/*__quick_*") if p.is_dir())
    if not run_dirs:
        if not list(engine.glob("frames/*/*/done.json")):
            g = _empty_board_group(declared, "The checkerboard videos could not be read.", videos + missing, error)
            return [{**g, "check_failed": bool(error)}]
        run_dirs = [None]
    originals = {Path(used).stem: orig for used, orig in pairs}
    groups = []
    for run_dir in run_dirs:
        quick = json.load(open(run_dir / "quick_coverage.json", encoding="utf-8")) if run_dir and (run_dir / "quick_coverage.json").exists() else None
        records = _final_statuses(run_dir, engine)
        if not records:
            continue
        first = cv2.imread(str(engine / records[0]["frame_file"]), cv2.IMREAD_GRAYSCALE)
        width, height = (quick["frame_size"] if quick else (first.shape[1], first.shape[0]))
        eis = quick["eis_mode"] if quick else None
        if eis is None and run_dir:
            eis = {"off": "Off", "n_a": "Off", "hs_eis": "HS EIS", "hs_boost": "HS Boost"}.get(run_dir.name.split("__")[0])
        group_rig = rig_id or gopro_rig_id((quick["device"] if quick else None) or
                                           (run_dir.parent.name if run_dir else "camera"))
        detected = EIS_SETTING_ID.get(eis)
        # GoPro metadata wins over the preset ids; user-defined ids are kept as declared.
        mismatch = bool(detected and setting_id in SETTING_LABELS and detected != setting_id)
        group_setting = detected if detected and (setting_id is None or mismatch) else (setting_id or "unknown")
        who = identity(group_rig, group_setting, None if mismatch else setting_label, camera_name)
        warning = (f"These videos were recorded with {who['setting_label']}, not {declared['setting_label']} as "
                   "selected.") if mismatch else None
        gallery_dir = out_dir / "galleries" / _slug(f"board_{group_rig}_{group_setting}_{width}x{height}")
        thumbs = out_dir / "thumbs" / gallery_dir.name
        thumbs.mkdir(parents=True, exist_ok=True)
        clips = sorted({r["clip"] for r in records})
        _progress(on_progress, "PC1", f"making the picture galleries ({title_of(who)})", 0.7)
        per_video = []
        with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
            for clip in clips:
                recs = sorted((r for r in records if r["clip"] == clip), key=lambda r: r.get("time_s", 0))
                tasks = [(engine / r["frame_file"], r, thumbs / f"{_slug(clip)}_{i:04d}.jpg", thumb_width)
                         for i, r in enumerate(recs)]
                done = list(ex.map(_board_thumb, tasks))
                video = originals.get(clip, Path(clip))
                items = [{"thumb": d, "caption": f"{video.name} at {r.get('time_s', 0):.1f} s: "
                          f"{BOARD_STATUS_TEXT.get(r['final'], r['final'])}"} for d, r in zip(done, recs) if d]
                first_page = write_gallery(gallery_dir, _slug(clip),
                                           f"Checkerboard pictures: {video.name} ({title_of(who)})", items,
                                           _url(out_dir / "report.html", gallery_dir), per_page)
                counts = Counter(r["final"] for r in recs)
                per_video.append({"video": str(video), "sampled": len(recs), "used": counts.get("used", 0),
                                  "status_counts": dict(counts), "gallery": _rel(first_page, out_dir)})
        images = {}
        if run_dir:
            for key, fname in (("regions", "coverage_regions.jpg"), ("overlay", "coverage_overlay.jpg"),
                               ("map", "coverage_map.png"), ("funnel", "selection_funnel.png")):
                if (run_dir / "qa" / fname).exists():
                    images[key] = _rel(run_dir / "qa" / fname, out_dir)
        region_rows = quick["regions"] if quick else None
        passed = bool(quick and quick["pass"])
        circle = None
        if quick:
            _progress(on_progress, "PC1", f"checking for dark lens corners ({title_of(who)})", 0.85)
            seen = [np.asarray(r["corners_sb"], float).reshape(-1, 2) for r in records if r.get("corners_sb")]
            circle = detect_image_circle(engine, [r["frame_file"] for r in records],
                                         np.concatenate(seen) if seen else None)
        if circle:
            fractions = cell_inside_fractions(circle, width, height)
            occupancy = quick["coverage"]["occupancy"]
            region_rows = region_rows_with_circle(occupancy, fractions, t)
            passed = all(r["ok"] for r in region_rows)
            picture = draw_regions_in_circle(
                out_dir / "plots" / f"{gallery_dir.name}_regions.jpg",
                [engine / r["frame_file"] for r in records if r["final"] == "used"] or
                [engine / r["frame_file"] for r in records], width, height, occupancy, fractions, region_rows, circle, t)
            images["regions"] = _rel(picture, out_dir)
        n_used = sum(r["final"] == "used" for r in records)
        winner = None
        if run_dir and (run_dir / "detections.json").exists():
            winner = json.load(open(run_dir / "detections.json", encoding="utf-8"))["summary"].get("pattern_winner_cols_rows")
        groups.append({**who, "warning": warning, "pattern": f"{winner[0]}x{winner[1]}" if winner else None, "zfov_deg": quick.get("zfov_deg") if quick else None,
                       "casn": quick.get("CASN") if quick else None, "frame_size": [int(width), int(height)],
                       "pass_9_regions": passed, "image_circle": circle, "n_views_used": n_used, "n_sampled": len(records),
                       "status_counts": dict(Counter(r["final"] for r in records)),
                       "regions": board_region_counts(records, width, height, region_rows),
                       "videos": per_video, "images": images, "error": error,
                       # T30: the engine stopped before this group's result (e.g. a worker process died): the pictures
                       # were not judged, which must never read as "0 usable pictures"
                       "check_failed": bool(error) and not quick,
                       # T30: frames the scan looked at (the records are only the picked frames)
                       "n_scanned": (_read_json_2(run_dir / "scan.json") or {}).get("frames_scanned") if run_dir else None,
                       "skipped": [{"file": str(v), "reason": "file not found"} for v in missing] +
                                  [{"file": str(v), "reason": "no frames could be read from this video"}
                                   for v in videos if v.resolve() not in {originals.get(c) for c in clips}]})
    return groups or [{**_empty_board_group(declared, "The checkerboard videos could not be read.", videos, error),
                       "check_failed": bool(error)}]


def _read_json_2(path):
    """A JSON file, or None when it is missing or unreadable."""
    try:
        return json.load(open(path, encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _empty_board_group(who, message, skipped, error=None):
    return {**who, "warning": None, "frame_size": None, "pass_9_regions": False, "check_failed": False,
            "n_views_used": 0, "n_sampled": 0, "status_counts": {}, "videos": [], "images": {}, "error": error,
            "message": message, "regions": [{"region": n, "corners": 0, "views": 0, "cells_covered": 0, "cells": 0,
                                             "ok": False} for n in ccc.REGIONS],
            "skipped": [{"file": str(v), "reason": message} for v in skipped]}


def checkerboard_verdict(group, thresholds=None):
    """{status: ok|marginal|insufficient|missing, low_regions, missing, instructions} for one board group or None."""
    t = thresholds_with(thresholds)
    if group is None:
        return {"status": "missing", "pass": False, "low_regions": list(ccc.REGIONS), "n_views_used": 0,
                "missing": ["Checkerboard: no checkerboard video for this camera and setting."],
                "instructions": ["Checkerboard: with this camera in this setting, in the same housing and underwater, "
                                 "film the board held still for 3 s in each corner and edge of the picture and in the "
                                 "centre (all board corners visible), then sweep it slowly across the whole picture, "
                                 "including the bottom third."]}
    if group.get("check_failed"):
        # T30: the check itself stopped (e.g. a worker process died): nothing was judged, so no "0 usable pictures"
        return {"status": "check_failed", "check_failed": True, "pass": False, "low_regions": [], "n_views_used": 0,
                "missing": ["Checkerboard: the check of these videos stopped with an error before it could count the "
                            "board pictures. This says nothing about the videos themselves."],
                "instructions": [CHECK_AGAIN]}
    low = [r["region"] for r in group["regions"] if not r["ok"]]
    views = group["n_views_used"]
    missing, instructions = [], []
    if group.get("message"):
        missing.append(f"Checkerboard: {group['message']}")
    for r in group["regions"]:
        if r["ok"]:
            continue
        where = f"Checkerboard: the {REGION_WORDS[r['region']]} region"
        needed = r.get("needed_corners") or t["board_min_region_corners"]
        if r["corners"] < needed:
            missing.append(f"{where} has too few board corners: {r['corners']} from {r['views']} picture(s), needs "
                           f"{needed}.")
        else:
            missing.append(f"{where} has board corners in only part of it: {r['cells_covered']} of {r['cells']} grid "
                           f"squares, needs {t['board_min_cell_fraction']:.0%}.")
    if views < t["board_min_views"]:
        missing.append(f"Checkerboard: only {views} usable board pictures (needs {t['board_min_views']}).")
        instructions.append("Checkerboard: film more board positions. Hold it still for 3 s at each one, tilt it "
                            "different ways, and keep all its corners visible.")
    if low:
        instructions.append(f"Checkerboard: hold the board still for 3 s in {describe_regions(low)}, with all corners "
                            "visible, at a few tilts and distances, then sweep it slowly across that area.")
    if views < t["board_min_views"] or len(low) > t["board_marginal_max_low_regions"]:
        status = "insufficient"
    else:
        status = "marginal" if low else "ok"
    return {"status": status, "pass": not low, "low_regions": low, "n_views_used": views, "missing": missing,
            "instructions": instructions}


# ---------------------------------------------------------------------------
# PC2: clicker
# ---------------------------------------------------------------------------

def read_precheck_session(session_dir):
    """Read <session_dir>/precheck_events.csv (+ precheck_session.json). See the module docstring."""
    d = Path(session_dir).resolve()
    csv_path = d / "precheck_events.csv"
    if not csv_path.is_file():
        raise FileNotFoundError(f"{d} has no precheck_events.csv: prepare this recording first")
    rows = _read_csv(csv_path)
    required = {"event_id", "video", "frame", "t_s", "rough_x", "rough_y", "rough_status", "gate_pass", "screening"}
    if rows and not required <= set(rows[0]):
        raise ValueError(f"{csv_path} lacks column(s): {', '.join(sorted(required - set(rows[0])))}")
    info = json.load(open(d / "precheck_session.json", encoding="utf-8")) if (d / "precheck_session.json").exists() else {}
    for r in rows:
        image = r.get("image") or ""
        if image:   # absolute, relative to the session, relative to the repository, or a preview of that name
            options = [Path(image)] if os.path.isabs(image) else [d / image, REPO / image]
            options.append(d / "review_work" / "previews" / Path(image).name)
            image = next((str(o) for o in options if o.is_file()), "")
        r["image"] = image
    width, height = info.get("width"), info.get("height")
    if not (width and height) and rows:
        width, height = _float(rows[0].get("width")), _float(rows[0].get("height"))
    if not (width and height):
        sample = next((r["image"] for r in rows if r["image"]), None)
        if sample:
            height, width = cv2.imread(sample).shape[:2]
    if not (width and height):
        raise ValueError(f"{d}: the video picture size is unknown (add width and height to precheck_session.json)")
    who = identity(str(info.get("rig_id") or info.get("camera") or "camera"),
                   str(info.get("setting_id") or info.get("setting") or "unknown"),
                   info.get("setting_label"),
                   info.get("camera_name") or (info.get("camera") if info.get("rig_id") else None))
    return {**who, "dir": str(d), "session": str(info.get("session") or d.name),
            "width": int(width), "height": int(height),
            "rough_source": info.get("rough_source", "not stated"), "gate_rule": info.get("gate_rule", "not stated"),
            "rows": rows}


def _event_position(row):
    x, y = _float(row.get("rough_x")), _float(row.get("rough_y"))
    return (x, y) if x is not None and y is not None else (None, None)


def _marked_position(row):
    x, y = _float(row.get("marked_x")), _float(row.get("marked_y"))
    return (x, y) if x is not None and y is not None else (None, None)


def position_source(rows):
    """"marked" when every row carries the review columns and something was marked, else "rough"."""
    reviewed = rows and all("marked_x" in r for r in rows) and any(_marked_position(r)[0] is not None for r in rows)
    return "marked" if reviewed else "rough"


def in_video(rows):
    """Clicks that fall inside a video (only those can be seen, reviewed and used)."""
    return [r for r in rows if r.get("video", "-") != ""]


def clicker_coverage_verdict(rows, width, height, thresholds=None, positions=None):
    """Coverage numbers and verdict for the click events of ONE camera setting (also usable as the S3 gate).

    rows: precheck_events.csv rows. "Good" clicks pass the acoustic gate. Regions count good clicks whose
    position is inside the picture. positions: "rough" (from sound), "marked" (from the review; only marked
    clicks are then good) or None = choose by `position_source`. status: ok | marginal | insufficient | missing."""
    t = thresholds_with(thresholds)
    n_all = len(rows)
    rows = in_video(rows)
    source = positions or position_source(rows)
    locate = _marked_position if source == "marked" else _event_position
    passed = [r for r in rows if _truthy(r.get("gate_pass"))]
    gated = [r for r in passed if source != "marked" or _marked_position(r)[0] is not None]
    regions = {n: {"all": 0, "good": 0, "good_visible": 0} for n in ccc.REGIONS}
    positioned = 0
    for r in rows:
        name = region_of(*locate(r), width, height)
        if name is None:
            continue
        regions[name]["all"] += 1
        if _truthy(r.get("gate_pass")):
            positioned += 1
            regions[name]["good"] += 1
            if source == "marked" or r.get("screening") != "absent_candidate":
                regions[name]["good_visible"] += 1
    need = t["clicker_min_events_per_region"]
    thin = [n for n, c in regions.items() if c["good"] < need]
    n_regions = 9 - len(thin)
    n_visible = len(gated) if source == "marked" else sum(r.get("screening") != "absent_candidate" for r in gated)
    levels = np.array([v for v in (_float(r.get("level_db")) for r in gated) if v is not None])
    spread = float(np.percentile(levels, 90) - np.percentile(levels, 10)) if levels.size >= 5 else None
    distances = None if spread is None else (2 if spread >= t["clicker_level_spread_db"] else 1)
    res = {"n_events": len(rows), "n_good": len(gated), "n_good_visible": n_visible, "n_good_in_picture": positioned,
           "gate_yield": len(passed) / len(rows) if rows else 0.0, "regions": regions, "n_regions_ok": n_regions,
           "n_passed_sound_check": len(passed), "position_source": source, "n_outside_video": n_all - len(rows),
           "events_per_region": {n: c["good"] for n, c in regions.items()},
           "thin_regions": thin, "level_spread_db": spread, "distance_groups": distances}
    missing, instructions, notes, failures = [], [], [], []
    if n_all > len(rows):
        notes.append(f"{n_all - len(rows)} click(s) happened while the camera was not recording and are not counted.")
    if source == "rough" and rows:
        notes.append("Clicker positions are estimated from sound only. Echoes (often from the water surface) can "
                     "place a click far from where it was, so check the clicker pictures: the clicker should be "
                     "inside the circle, especially for clicks near the top.")
    if not rows:
        res.update(status="missing", missing=["Clicker: no clicks were found for this camera and setting."], notes=notes,
                   instructions=["Clicker: record the clicker underwater in view of this camera, with the "
                                 "hydrophone recorder running, in this camera setting."])
        return res
    if thin:
        missing += [f"Clicker: the {REGION_WORDS[n]} region has {regions[n]['good']} good click(s) (needs {need})."
                    for n in thin]
        instructions.append(f"Clicker: hold the clicker still and click 5 to 10 times in {describe_regions(thin)}, "
                            "at about 1 m and again at 3 m. Keep it underwater, away from walls and the surface.")
    if n_regions < t["clicker_min_regions"]:
        failures.append("marginal" if n_regions >= t["clicker_marginal_min_regions"] else "insufficient")
    if len(gated) < t["clicker_min_gated"]:
        failures.append("marginal" if len(gated) >= t["clicker_marginal_min_gated"] else "insufficient")
        also = " and are marked in the review" if source == "marked" else ""
        missing.append(f"Clicker: only {len(gated)} clicks out of {len(rows)} pass the sound check{also} "
                       f"(needs {t['clicker_min_gated']}).")
        instructions.append("Clicker: record more clicks. Pause between positions, and click where the sound travels "
                            "straight to the hydrophones (away from walls, floor and surface).")
    elif n_visible < t["clicker_min_gated"]:
        failures.append("marginal")
        missing.append(f"Clicker: only {n_visible} of the good clicks show something in the picture "
                       f"(needs {t['clicker_min_gated']}).")
        instructions.append("Clicker: make sure the clicker is clearly visible to the camera when it clicks.")
    if t["clicker_min_distances"] >= 2:
        if distances is None:
            failures.append("marginal")
            notes.append("The number of clicker distances could not be checked (no click loudness available).")
        elif distances < t["clicker_min_distances"]:
            failures.append("marginal")
            missing.append(f"Clicker: the clicks all have a similar loudness (spread {spread:.1f} dB, needs "
                           f"{t['clicker_level_spread_db']:.0f} dB), so they seem to be from one distance.")
            instructions.append("Clicker: record at two clearly different distances, about 1 m and 3 to 4 m.")
    status = "insufficient" if "insufficient" in failures else ("marginal" if failures else "ok")
    res.update(status=status, missing=missing, instructions=instructions, notes=notes)
    return res


def _event_thumb(task):
    row, width, height, out, thumb_width = task
    img = cv2.imread(row["image"]) if row.get("image") else None
    if img is None:
        img = np.full((round(thumb_width * height / width), thumb_width, 3), 50, np.uint8)
    img = cv2.resize(img, (thumb_width, round(thumb_width * height / width)), interpolation=cv2.INTER_AREA)
    k = thumb_width / width
    good = _truthy(row.get("gate_pass"))
    colour = (80, 230, 80) if good else (0, 150, 255)
    x, y = _event_position(row)
    where = "no position from the sound"
    if x is not None:
        h, w = img.shape[:2]
        px, py = x * k, y * k
        radius = max(12, thumb_width // 18)
        if 0 <= px < w and 0 <= py < h:
            cv2.circle(img, (int(px), int(py)), radius, (0, 0, 0), 4, cv2.LINE_AA)
            cv2.circle(img, (int(px), int(py)), radius, colour, 2, cv2.LINE_AA)
            where = "circle = rough position"
        else:
            cx, cy = w / 2, h / 2
            dx, dy = px - cx, py - cy
            s = min((w / 2 - 8) / abs(dx) if dx else 1e9, (h / 2 - 8) / abs(dy) if dy else 1e9, 1.0)
            end = (int(cx + dx * s), int(cy + dy * s))
            start = (int(cx + dx * s * 0.75), int(cy + dy * s * 0.75))
            cv2.arrowedLine(img, start, end, colour, 3, cv2.LINE_AA, tipLength=0.3)
            where = "rough position is outside the picture (arrow)"
    elif row.get("rough_status") == "impossible_tdoa":
        where = "sound delays not physically possible"
    mx, my = _marked_position(row)
    if mx is not None:
        cv2.drawMarker(img, (int(mx * k), int(my * k)), (255, 255, 255), cv2.MARKER_CROSS, 18, 2, cv2.LINE_AA)
        where += ", cross = marked in review"
    seen = {"visible_candidate": "something moves in the picture", "absent_candidate": "nothing seen moving"}.get(
        row.get("screening"), "picture not screened")
    _banner(img, [f"{'good click' if good else 'failed sound check'} | {seen}", where], colour)
    cv2.imwrite(str(out), img, [cv2.IMWRITE_JPEG_QUALITY, 80])
    return out


def _median_background(paths, width, height, n=15, out_width=1352):
    picks = paths[:: max(1, len(paths) // n)][:n]
    size = (out_width, round(out_width * height / width))
    imgs = [cv2.imread(p) for p in picks]
    imgs = [cv2.resize(i, size) for i in imgs if i is not None]
    if not imgs:
        return np.full((size[1], size[0], 3), 60, np.uint8)
    return np.median(np.stack(imgs), axis=0).astype(np.uint8)


def plot_clicker_coverage(rows, width, height, verdict, out_png, title, images=None, thresholds=None):
    """Map of the rough click positions on the picture, with counts per region."""
    t = thresholds_with(thresholds)
    bg = _median_background(images or [], width, height)
    source = verdict.get("position_source", "rough")
    locate = _marked_position if source == "marked" else _event_position
    fig, ax = plt.subplots(figsize=(11, 11 * height / width + 0.9))
    ax.imshow(cv2.cvtColor((bg * 0.65).astype(np.uint8), cv2.COLOR_BGR2RGB), extent=[0, width, height, 0], aspect="equal")
    classes = {"failed sound check": [], "good, nothing seen moving": [], "good click": []}
    outside = 0
    for r in rows:
        x, y = locate(r)
        if x is None or region_of(x, y, width, height) is None:
            outside += 1
            continue
        key = "failed sound check" if not _truthy(r.get("gate_pass")) else (
            "good, nothing seen moving" if source == "rough" and r.get("screening") == "absent_candidate"
            else "good click")
        classes[key].append((x, y))
    styles = {"failed sound check": dict(marker="o", s=10, facecolors="none", edgecolors="#ffffff", linewidths=0.6),
              "good, nothing seen moving": dict(marker="x", s=24, color="#ffd23f", linewidths=1.1),
              "good click": dict(marker="o", s=22, color="#35e06a", edgecolors="#000000", linewidths=0.4)}
    for key, pts in classes.items():
        if pts:
            p = np.array(pts)
            ax.scatter(p[:, 0], p[:, 1], label=f"{key} ({len(pts)})", **styles[key])
    for name, ((r0, r1), (c0, c1)) in ccc.REGIONS.items():
        x0, x1, y0, y1 = c0 * width / 16, c1 * width / 16, r0 * height / 9, r1 * height / 9
        low = verdict["regions"][name]["good"] < t["clicker_min_events_per_region"]
        ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=low, fc=(1, 0.15, 0.1, 0.18) if low else "none",
                                   ec="#ffffff", lw=1))
        c = verdict["regions"][name]
        ax.text(x0 + width * 0.008, y0 + height * 0.02, f"{'LOW ' if low else ''}{c['good']} good / {c['all']} all",
                va="top", ha="left", fontsize=9, color="#ffffff", bbox=dict(fc="#b3261e" if low else "#1b5e20", ec="none", pad=2))
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.set_xticks([])
    ax.set_yticks([])
    what = "positions marked in the review" if source == "marked" else "rough positions from sound"
    ax.set_title(f"{title}: {what} ({outside} clicks without such a position in the picture)", loc="left",
                 fontsize=11)
    if any(classes.values()):
        legend = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False, fontsize=9)
        for handle, text in zip(legend.legend_handles, legend.get_texts()):
            if text.get_text().startswith("failed"):
                handle.set_edgecolor("#555555")      # white rings do not show on the white page
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)


def plot_click_levels(rows, out_png, title):
    """Histogram of received click level: a rough stand-in for the spread of clicker distances."""
    all_l = [v for v in (_float(r.get("level_db")) for r in rows) if v is not None]
    good = [v for v in (_float(r.get("level_db")) for r in rows if _truthy(r.get("gate_pass"))) if v is not None]
    if not all_l:
        return None
    bins = np.linspace(min(all_l), max(all_l) + 1e-6, 30)
    fig, ax = plt.subplots(figsize=(8, 2.8))
    ax.hist(all_l, bins=bins, color="#cccccc", label="all clicks")
    ax.hist(good, bins=bins, color="#2e9e57", label="good clicks")
    ax.set_xlabel("received loudness (dB, quieter = further away, roughly)")
    ax.set_ylabel("clicks")
    ax.set_title(title, loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    return out_png


def precheck_clicker(session_dirs, out_dir, thresholds=None, on_progress=None, workers=8,
                     thumb_width=640, per_page=60):
    """PC2: coverage map, loudness spread, gate yield and per-video galleries, one group per camera setting."""
    out_dir = Path(out_dir).resolve()
    sessions, skipped = [], []
    for d in session_dirs:
        try:
            sessions.append(read_precheck_session(d))
        except (OSError, ValueError, KeyError) as e:
            skipped.append({"file": str(d), "reason": str(e)})
    keyed = {}
    for s in sessions:
        keyed.setdefault((s["rig_id"], s["setting_id"], s["width"], s["height"]), []).append(s)
    groups = []
    for n, ((rig_id, setting_id, width, height), items) in enumerate(keyed.items()):
        who = identity(rig_id, setting_id, items[0]["setting_label"], items[0]["camera_name"])
        label = title_of(who)
        name = _slug(f"clicker_{rig_id}_{setting_id}_{width}x{height}")
        _progress(on_progress, "PC2", f"clicker pictures and coverage ({label})", n / max(1, len(keyed)))
        everything = [dict(r, session=s["session"]) for s in items for r in s["rows"]]
        verdict = clicker_coverage_verdict(everything, width, height, thresholds)
        rows = in_video(everything)
        (out_dir / "plots").mkdir(parents=True, exist_ok=True)
        images = sorted({r["image"] for r in rows if r["image"]})
        no_picture = sum(not r["image"] for r in rows)
        warning = (f"{no_picture} of {len(rows)} click pictures could not be found, so they show as grey squares. "
                   "Prepare the clicker recording again to check them.") if no_picture else None
        map_png = out_dir / "plots" / f"{name}_coverage.png"
        plot_clicker_coverage(rows, width, height, verdict, map_png, label, images, thresholds)
        level_png = plot_click_levels(rows, out_dir / "plots" / f"{name}_levels.png", f"{label}: click loudness")
        gallery_dir = out_dir / "galleries" / name
        thumbs = out_dir / "thumbs" / name
        thumbs.mkdir(parents=True, exist_ok=True)
        videos = []
        with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
            used_names = Counter()
            for key in dict.fromkeys((r["session"], r["video"]) for r in rows):
                session, path = key
                video = Path(path).name
                vr = sorted((r for r in rows if (r["session"], r["video"]) == key), key=lambda r: _float(r["t_s"]) or 0)
                slug = _slug(f"{session}_{video}")[:100]
                used_names[slug] += 1
                if used_names[slug] > 1:
                    slug = f"{slug}_{used_names[slug]}"
                tasks = [(r, width, height, thumbs / f"{slug}_{i:05d}.jpg", thumb_width) for i, r in enumerate(vr)]
                done = list(ex.map(_event_thumb, tasks))
                entries = [{"thumb": p, "caption": f"{video} at {_float(r['t_s']) or 0:.2f} s, frame {r['frame']}: "
                            f"{'good click' if _truthy(r['gate_pass']) else 'failed sound check'}"} for p, r in zip(done, vr)]
                page = write_gallery(gallery_dir, slug, f"Clicker pictures: {video} ({label})", entries,
                                     _url(out_dir / "report.html", gallery_dir), per_page)
                videos.append({"video": video, "session": session, "clicks": len(vr),
                               "good": sum(_truthy(r["gate_pass"]) for r in vr),
                               "gallery": _rel(page, out_dir)})
        groups.append({**who, "warning": warning, "frame_size": [width, height], "coverage": verdict,
                       "sessions": [s["dir"] for s in items], "videos": videos,
                       "rough_source": sorted({s["rough_source"] for s in items}),
                       "gate_rule": sorted({s["gate_rule"] for s in items}),
                       "images": {"coverage": _rel(map_png, out_dir),
                                  "levels": _rel(level_png, out_dir) if level_png else None},
                       "skipped": []})
    if skipped:
        for s in skipped:
            _progress(on_progress, "PC2", f"skipped {s['file']}: {s['reason']}")
        groups.append({"rig_id": None, "setting_id": None, "skipped": skipped})
    return groups


# ---------------------------------------------------------------------------
# PC3: recommendation and report
# ---------------------------------------------------------------------------

def combine_verdicts(who, board_group, clicker_group, thresholds=None):
    """One entry of verdict.json: the worse of the checkerboard and clicker results."""
    t = thresholds_with(thresholds)
    board = checkerboard_verdict(board_group, t)
    if clicker_group:
        clicker = clicker_group["coverage"]
    else:
        clicker = clicker_coverage_verdict([], 1, 1, t)
    missing = list(board["missing"]) + list(clicker["missing"])
    instructions = list(board["instructions"]) + list(clicker["instructions"])
    notes = list(clicker.get("notes", []))
    rank = {"ok": 0, "marginal": 1, "insufficient": 2, "missing": 2, "check_failed": 2}
    worst = max(rank[board["status"]], rank[clicker["status"]])
    if board_group and clicker_group and board_group.get("frame_size") and \
            list(board_group["frame_size"]) != list(clicker_group["frame_size"]):
        worst = 2
        missing.append("The checkerboard and the clicker videos have different picture sizes "
                       f"({board_group['frame_size']} and {clicker_group['frame_size']}).")
        instructions.append("Record the checkerboard and the clicker with the same camera settings.")
    verdict = ("sufficient", "marginal", "insufficient")[worst]
    if verdict == "sufficient" and missing:
        notes.append("The data is enough. The gaps listed below are optional improvements.")
    notes += [g["warning"] for g in (board_group, clicker_group) if g and g.get("warning")]
    if board_group and board_group.get("image_circle"):
        notes.append("This camera setting has dark corners (the lens sees a circle). The checkerboard was judged only "
                     "on the part of the picture the lens can see.")
    return {**who, "verdict": verdict, "missing": missing,
            "instructions": instructions, "notes": notes, "checkerboard": board,
            "clicker": clicker}


def _key(group):
    return (group["rig_id"], group["setting_id"])


def build_verdict(board_groups, clicker_groups, thresholds=None, expected=None):
    """verdict.json content. `expected`: identity dicts (rig_id, setting_id, ...) that must appear."""
    t = thresholds_with(thresholds)
    boards, clicks, names = {}, {}, {}
    skipped = []
    for g in expected or []:
        names[_key(g)] = identity(g["rig_id"], g["setting_id"], g.get("setting_label"), g.get("camera_name"))
    for g in board_groups:
        skipped += g.get("skipped", [])
        if _key(g) not in boards or g["n_views_used"] > boards[_key(g)]["n_views_used"]:
            boards[_key(g)] = g
    for g in clicker_groups:
        skipped += g.get("skipped", [])
        if g.get("coverage"):
            if _key(g) not in clicks or g["coverage"]["n_good"] > clicks[_key(g)]["coverage"]["n_good"]:
                clicks[_key(g)] = g
    for g in list(clicks.values()) + list(boards.values()):
        names.setdefault(_key(g), identity(g["rig_id"], g["setting_id"], g["setting_label"], g["camera_name"]))
    settings = {f"{r}/{s}": combine_verdicts(names[(r, s)], boards.get((r, s)), clicks.get((r, s)), t)
                for r, s in sorted(names)}
    order = ("sufficient", "marginal", "insufficient")
    overall = max((e["verdict"] for e in settings.values()), key=order.index, default="insufficient")
    return {"schema": VERDICT_SCHEMA, "created": _now(), "overall": overall, "thresholds": t, "settings": settings,
            "inputs": {"checkerboard_videos": sorted({v["video"] for g in board_groups for v in g.get("videos", [])}),
                       "clicker_sessions": sorted({d for g in clicker_groups for d in g.get("sessions", [])}),
                       "skipped": skipped}}


def _badge(verdict):
    text, colour = VERDICT_WORDS[verdict]
    return f"<span class='badge' style='background:{colour}'>{_esc(text)}</span>"


def _list(items):
    return "<ul>" + "".join(f"<li>{_esc(i)}</li>" for i in items) + "</ul>"


def _anchor(key):
    return _slug(key)


def write_precheck_report(out_dir, board_groups, clicker_groups, verdict):
    """out_dir/report.html and out_dir/verdict.json."""
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    t = verdict["thresholds"]
    body = ["<h1>Check my data</h1>",
            f"<p class='muted'>Made {_esc(verdict['created'])}. Nothing has been calibrated or installed. "
            "This page only checks whether the recordings are good enough.</p>",
            f"<p>Overall: {_badge(verdict['overall'])}</p>",
            "<table><tr><th>Camera and setting</th><th>Result</th><th>Checkerboard</th><th>Clicker</th></tr>"]
    words = {"ok": "enough", "marginal": "borderline", "insufficient": "not enough", "missing": "no data",
             "check_failed": "check failed: run it again"}
    for key, e in verdict["settings"].items():
        body.append(f"<tr><td><a href='#{_anchor(key)}'>{_esc(title_of(e))}</a></td><td>{_badge(e['verdict'])}</td>"
                    f"<td>{words[e['checkerboard']['status']]}</td><td>{words[e['clicker']['status']]}</td></tr>")
    body.append("</table>")
    for key, e in verdict["settings"].items():
        colour = VERDICT_WORDS[e["verdict"]][1]
        body.append(f"<h2 id='{_anchor(key)}'>{_esc(title_of(e))}</h2>")
        body.append(f"<div class='card' style='border-left-color:{colour}'>{_badge(e['verdict'])}")
        if e["instructions"]:
            body.append("<h3>What to record next</h3>" + _list(e["instructions"]))
        if e["missing"]:
            body.append("<h3>What is missing</h3>" + _list(e["missing"]))
        if not e["instructions"] and not e["missing"]:
            body.append("<p>Nothing is missing.</p>")
        body += [f"<p class='muted'>{_esc(n)}</p>" for n in e["notes"]]
        body.append("</div>")
        for g in board_groups:
            if _key(g) != _key(e):
                continue
            if g.get("check_failed"):
                body.append("<h3>Checkerboard: the check stopped with an error</h3><p class='low'>"
                            f"{_esc(CHECK_AGAIN)}</p><p class='muted'>Technical detail: {_esc(g.get('error'))}</p>")
                continue
            body.append(f"<h3>Checkerboard: {g['n_views_used']} usable pictures out of {g.get('n_scanned') or g['n_sampled']} checked</h3>")
            if g.get("message"):
                body.append(f"<p class='low'>{_esc(g['message'])}</p>")
            figs = []
            for k, caption in (("regions", "Green regions are covered. Red regions and hatched squares need more board "
                                           "positions."), ("overlay", "Every board corner that was used (one colour per picture).")):
                if k in g["images"]:
                    src = urllib.parse.quote(g["images"][k])
                    figs.append(f"<figure><a href='{src}'><img src='{src}' alt='{_esc(caption)}'></a>"
                                f"<figcaption>{_esc(caption)}</figcaption></figure>")
            body.append(f"<div class='pair'>{''.join(figs)}</div>")
            circle = g.get("image_circle")
            body.append("<table><tr><th>Region</th><th>Corner points (needed)</th><th>Different pictures</th><th>Grid "
                        "squares covered</th>" + ("<th>Part the lens sees</th>" if circle else "") + "<th>Enough?</th></tr>")
            for r in g["regions"]:
                body.append(f"<tr><td>{REGION_WORDS[r['region']]}</td><td>{r['corners']} "
                            f"({r.get('needed_corners') or t['board_min_region_corners']})</td><td>{r['views']}</td>"
                            f"<td>{r['cells_covered']}/{r['cells']}</td>"
                            + (f"<td>{r.get('inside_fraction', 1.0):.0%}</td>" if circle else "")
                            + f"<td class='{'ok' if r['ok'] else 'low'}'>{'yes' if r['ok'] else 'NO'}</td></tr>")
            body.append("</table><p>Check the pictures of every video:</p><ul>")
            body += [f"<li><a href='{urllib.parse.quote(v['gallery'])}'>{_esc(Path(v['video']).name)}</a>: "
                     f"{v['used']} used of {v['sampled']}</li>" for v in g["videos"]]
            body.append("</ul>")
            extra = [k for k in ("map", "funnel") if k in g["images"]]
            if extra:
                body.append("<p class='muted'>Details: " + " &middot; ".join(
                    f"<a href='{urllib.parse.quote(g['images'][k])}'>"
                    f"{'corner heat map' if k == 'map' else 'which pictures were kept'}</a>" for k in extra) + "</p>")
        for g in clicker_groups:
            if not g.get("coverage") or _key(g) != _key(e):
                continue
            c = g["coverage"]
            spread = "unknown" if c["level_spread_db"] is None else f"{c['level_spread_db']:.1f} dB"
            body.append(f"<h3>Clicker: {c['n_good']} good clicks out of {c['n_events']} "
                        f"({c['gate_yield']:.0%} passed the sound check)</h3>")
            body.append(f"<p>Good clicks with something moving in the picture: {c['n_good_visible']}. Regions with enough "
                        f"good clicks: {c['n_regions_ok']} of 9. Loudness spread: {spread}.</p>")
            where = ("Where the clicker was marked in the review (good clicks only count if marked)."
                     if c["position_source"] == "marked" else
                     "Where the clicks seem to come from. These positions are rough: estimated from sound, not yet "
                     "calibrated, and echoes can mislead.")
            for k, caption in (("coverage", where), ("levels", "Click loudness, a rough stand-in for distance.")):
                if g["images"].get(k):
                    src = urllib.parse.quote(g["images"][k])
                    body.append(f"<figure><a href='{src}'><img src='{src}' alt='{_esc(caption)}'></a>"
                                f"<figcaption>{_esc(caption)}</figcaption></figure>")
            body.append("<p>Check the pictures of every video. The circle should be near the clicker:</p><ul>")
            body += [f"<li><a href='{urllib.parse.quote(v['gallery'])}'>{_esc(v['video'])}</a> ({_esc(v['session'])}): "
                     f"{v['good']} good of {v['clicks']} clicks</li>" for v in g["videos"]]
            body.append("</ul>")
            body.append(f"<p class='muted'>Rough positions: {_esc('; '.join(g['rough_source']))}. Sound check: "
                        f"{_esc('; '.join(g['gate_rule']))}.</p>")
    skipped = verdict["inputs"]["skipped"]
    if skipped:
        body.append("<h2>Files that were skipped</h2>" + _list(f"{s['file']}: {s['reason']}" for s in skipped))
    body.append("<h2>Rules used for the results</h2><table><tr><th>Rule</th><th>Value</th><th>Name</th></tr>")
    body += [f"<tr><td>{_esc(THRESHOLD_TEXT[k])}</td><td>{t[k]}</td><td class='muted'>{k}</td></tr>" for k in t]
    body.append("</table><p class='muted'>These are starting values from the 2026 recordings and can be changed.</p>")
    (out_dir / "report.html").write_text(_page("Check my data", "".join(body)), encoding="utf-8")
    _write_json(out_dir / "verdict.json", verdict)
    return out_dir / "report.html"


def run_precheck(out_dir, checkerboard=None, sessions=None, pattern=None, thresholds=None, workers=8,
                 on_progress=None, expected=None, scan_step=None):
    """PC1 + PC2 + PC3. See the module docstring. Returns the verdict dict (also written to verdict.json).
    scan_step (T30): see precheck_checkerboard."""
    t = thresholds_with(thresholds)
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    board_groups, declared = [], list(expected or [])
    for item in checkerboard or []:
        groups = precheck_checkerboard(
            item["videos"], out_dir, rig_id=item.get("rig_id"), setting_id=item.get("setting_id"),
            setting_label=item.get("setting_label"), camera_name=item.get("camera_name"),
            pattern=item.get("pattern", pattern), workers=workers, thresholds=t, on_progress=on_progress,
            scan_step=scan_step)
        board_groups += groups
        # one board per calibration: the size found in the first setting is given to the others (no new probe)
        pattern = pattern or next((g["pattern"] for g in groups if g.get("pattern")), None)
        if item.get("rig_id") and item.get("setting_id"):
            declared.append(item)
    clicker_groups = precheck_clicker(sessions or [], out_dir, thresholds=t, on_progress=on_progress, workers=workers)
    verdict = build_verdict(board_groups, clicker_groups, t, declared)
    verdict["pattern"] = pattern          # checkerboard inner corners (cols x rows), for the lens measurement
    write_precheck_report(out_dir, board_groups, clicker_groups, verdict)
    _write_json(out_dir / "precheck_groups.json", {"checkerboard": board_groups, "clicker": clicker_groups})
    _progress(on_progress, "PC3", f"report written: {out_dir / 'report.html'}", 1.0)
    return verdict


# ---------------------------------------------------------------------------
# Adapter for existing prepare_v2 sessions
# ---------------------------------------------------------------------------

def _eis_key(mode):
    return "Off" if mode in ("N/A", "Off", None) else str(mode)


def default_registry_path():
    return Path(os.environ.get("CLICKER_REGISTRY_V2") or REPO / "src/clicker_calibration/calibrations/registry_v2.json")


def select_installed_profile(camera, setting, zfov=None, casn=None, registry=None):
    """Newest installed ("previous") profile of this camera and setting, as a path, or None."""
    registry = Path(registry or default_registry_path())
    if not registry.exists():
        return None
    matches = [e for e in json.load(open(registry, encoding="utf-8"))["profiles"]
               if e["device"] == camera and _eis_key(e["eis_mode"]) == _eis_key(setting)
               and (zfov is None or abs(e["zfov_deg"] - zfov) <= 0.01)
               and (casn is None or e.get("CASN") in (None, casn))]
    if not matches:
        return None
    return registry.parent / max(matches, key=lambda e: e.get("valid_from") or "")["file"]


def rough_positions_julia(rows, work_dir, julia="julia"):
    """rows: [{key, profile, d1, d2, d3, fs}] -> {key: (x, y, status)} through ClickerCalibration.project_tdoas."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    src, dst = work_dir / "rough_in.csv", work_dir / "rough_out.csv"
    with open(src, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["key", "profile", "d1", "d2", "d3", "fs"])
        w.writeheader()
        w.writerows(rows)
    subprocess.run([julia, f"--project={REPO}", "--startup-file=no", str(TOOLS / "calibrate_rig_reports_rough.jl"),
                    str(src), str(dst)], check=True, cwd=REPO)
    return {r["key"]: (_float(r["x"]), _float(r["y"]), r["status"]) for r in _read_csv(dst)}


def adapt_prepare_v2_sessions(pairs, matches_name="cross_device_matches.csv", closure_threshold=0.5,
                              registry=None, project=None, julia="julia", include_marks=False):
    """pairs: [(prepare_v2 session dir, output session dir)]. The source dirs are only read.

    gate_pass = the label-free gate of pre-registration v5: |GCC closure| < `closure_threshold` samples AND,
    when <session>/../cross_device_matches.csv exists, the click was also heard by the other rig.
    Rough positions = the newest installed profile of the same camera and setting (a "previous profile")
    applied with ClickerCalibration.project_tdoas to the stored srp delays (gcc when srp is not available).
    `project(rows) -> {key: (x, y, status)}` replaces the Julia call (used by tests).
    include_marks=True adds marked_x/marked_y from the sealed review (annotations.csv) of each session."""
    plans, projection_rows = [], []
    for n, (src, dst) in enumerate(pairs):
        src, dst = Path(src).resolve(), Path(dst).resolve()
        if src == dst:
            raise ValueError("the adapter must not write into the source session directory")
        events = _read_csv(src / "events.csv")
        session = json.load(open(src / "session.json", encoding="utf-8")) if (src / "session.json").exists() else {}
        camera = session.get("device") or events[0]["device"]
        setting = _eis_key(session.get("eis_mode") or events[0].get("session"))
        profile = select_installed_profile(camera, setting, session.get("zfov_deg"), session.get("CASN"), registry)
        if profile is None:
            raise ValueError(f"no installed profile for camera {camera}, setting {setting}: no rough positions possible")
        srp = {}
        if (src / "estimator_review.csv").exists():
            srp = {r["event_id"]: r for r in _read_csv(src / "estimator_review.csv")
                   if r["method"] == "srp" and _truthy(r["estimator_valid"])}
        for e in events:
            d = srp.get(e["event_id"])
            delays = (d["d1"], d["d2"], d["d3"]) if d else (e["gcc_d1"], e["gcc_d2"], e["gcc_d3"])
            projection_rows.append({"key": f"{n}:{e['event_id']}", "profile": str(profile), "d1": delays[0],
                                    "d2": delays[1], "d3": delays[2], "fs": e["fs"]})
        plans.append((n, src, dst, events, camera, setting, profile, srp))
    if project is None:
        rough = rough_positions_julia(projection_rows, Path(pairs[0][1]).resolve().parent / "_rough", julia)
    else:
        rough = project(projection_rows)
    written = []
    for n, src, dst, events, camera, setting, profile, srp in plans:
        screening = {}
        if (src / "review_work" / "screening.csv").exists():
            screening = {r["frame_id"]: r for r in _read_csv(src / "review_work" / "screening.csv")}
        matches = src.parent / matches_name
        matched = None
        if matches.exists():
            column = "event_id_a" if camera == "A" else "event_id_b"
            matched = {r[column] for r in _read_csv(matches)}
        dst.mkdir(parents=True, exist_ok=True)
        marks = None
        if include_marks:
            if not (src / "annotations.complete.json").exists():
                raise ValueError(f"{src} has no finished review, so there are no marked positions")
            marks = {a["frame_id"]: a for a in _read_csv(src / "annotations.csv")}
        out_rows = []
        for e in events:
            x, y, status = rough[f"{n}:{e['event_id']}"]
            closure = _float(e.get("gcc_closure_samples"))
            gate = closure is not None and abs(closure) < closure_threshold and (matched is None or e["event_id"] in matched)
            s = screening.get(e["frame_id"])
            seen = "unknown" if s is None else ("absent_candidate" if _truthy(s["auto_absent_candidate"]) else "visible_candidate")
            image = src / "review_work" / "previews" / f"{e['frame_id']}.jpg"
            if not image.exists():
                image = src / "frames" / f"{e['frame_id']}.png"
            peak = _float(e.get("peak_envelope"))
            out_rows.append({"event_id": e["event_id"], "video": Path(e["video_file"]).name, "frame": e["frame_index"],
                             "t_s": e["video_time_s"], "rough_x": "" if x is None else round(x, 1),
                             "rough_y": "" if y is None else round(y, 1), "rough_status": status,
                             "gate_pass": "true" if gate else "false", "screening": seen,
                             "image": str(image) if image.exists() else "",
                             "level_db": round(20 * math.log10(peak), 2) if peak and peak > 0 else "",
                             "width": e["width"], "height": e["height"]})
            if marks is not None:
                a = marks.get(e["frame_id"], {})
                out_rows[-1].update(marked_x=a.get("x", ""), marked_y=a.get("y", ""))
        with open(dst / "precheck_events.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(out_rows[0]))
            w.writeheader()
            w.writerows(out_rows)
        rule = (f"GCC closure below {closure_threshold} sample" +
                (" and also heard by the other rig" if matched is not None else " (single rig)"))
        _write_json(dst / "precheck_session.json", {
            **identity(gopro_rig_id(camera), EIS_SETTING_ID.get(setting, _slug(setting))),
            "session": f"{src.parent.name}_{src.name}",
            "width": int(events[0]["width"]), "height": int(events[0]["height"]), "gate_rule": rule,
            "rough_source": f"previously installed profile {profile.name} applied to the "
                            f"{'srp' if srp else 'gcc'} delays (project_tdoas)",
            "adapted_from": str(src), "profile": str(profile)})
        written.append(dst)
    return written


def adapt_prepare_v2_session(prepare_dir, out_dir, **kwargs):
    return adapt_prepare_v2_sessions([(prepare_dir, out_dir)], **kwargs)[0]


# ---------------------------------------------------------------------------
# Fit figures (generalised from calibration_records/fit_drivers/plot_gated_results_20261125.py)
# ---------------------------------------------------------------------------

BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
PLOT_RC = {"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
           "axes.spines.top": False, "axes.spines.right": False}


def load_fit_dir(fit_dir):
    """predictions.csv, calibration_v2.json (D3 fit) or calibration_v2_1.json (generic fit) and (optional)
    report.json / evaluation.json / acceptance.json / install.json. `fit_dir` may also be the driver's fit unit folder
    (fits/<rig>__<setting>__<hash>/, holding acceptance.json and install.json), whose fit products are in its fit/."""
    d = Path(fit_dir)
    unit = d
    if not (d / "predictions.csv").is_file() and (d / "fit" / "predictions.csv").is_file():
        d = d / "fit"
    out = {"dir": str(d.resolve()), "rows": _read_csv(d / "predictions.csv")}
    cal = d / "calibration_v2.json"
    out["cal"] = json.load(open(cal if cal.is_file() else d / "calibration_v2_1.json", encoding="utf-8"))
    for name in ("report", "evaluation", "acceptance", "install"):
        path = next((p for p in (d / f"{name}.json", unit / f"{name}.json") if p.is_file()), None)
        out[name] = json.load(open(path, encoding="utf-8")) if path else None
    return out


def _errors(rows, column):
    vals = [_float(r.get(column)) for r in rows]
    return np.sort([v for v in vals if v is not None]), len(vals)


def heldout_test(fit):
    """The honest test of a loaded fit: evaluation.json, i.e. the model fitted WITHOUT the held-out clicks, scored
    on them (a click without a prediction counts as an infinite error). predictions.csv cannot give this: its
    calibrated columns come from the final fit, which was refitted using the held-out clicks too."""
    evaluation = fit.get("evaluation") or {}
    out = []
    for key in ("v2_training_only", "d3_baseline"):
        block = evaluation.get(key) or ((evaluation.get("baseline") or evaluation.get("uncalibrated_baseline"))
                                        if key == "d3_baseline" else None) or {}
        n, valid = block.get("n_eligible"), block.get("n_valid")
        out.append({"n": n or 0, "n_without_prediction": (n - valid) if n is not None and valid is not None else 0,
                    "median_deg": _float(block.get("penalized_median_deg"))})
    return tuple(out)


def _baseline_column(rows):
    names = rows[0].keys() if rows else ()
    return next((c for c in ("d3_baseline_angle_deg", "baseline_angle_deg", "uncalibrated_angle_deg") if c in names),
                "d3_baseline_angle_deg")


def fit_summary(fit_dir):
    """Numbers of one fit: errors of the calibration and of the uncalibrated baseline, gate yield, model."""
    f = load_fit_dir(fit_dir) if not isinstance(fit_dir, dict) else fit_dir
    rows, cal = f["rows"], f["cal"]
    base_col = _baseline_column(rows)

    def stats(column):
        v, n = _errors(rows, column)
        return {"n": int(v.size), "n_without_prediction": int(n - v.size),
                "median_deg": float(np.median(v)) if v.size else None,
                "within_5_deg": float(np.mean(v <= 5)) if v.size else None,
                "over_15_deg": float(np.mean(v > 15)) if v.size else None}

    gate = cal.get("event_gate") or (cal.get("metrics") or {}).get("event_gate") or {}
    fit = cal.get("deployment_fit") or {}
    return {"camera": cal.get("device") or cal.get("camera_name"),
            "setting": cal.get("setting_id") or _eis_key(cal.get("eis_mode")), "fit_status": cal.get("fit_status"),
            "model": cal.get("model_ladder_choice"), "lens_family": (cal.get("lens") or {}).get("family"),
            "focal_scale": fit.get("focal_scale"), "gate_pass": gate.get("n_pass"), "gate_eligible": gate.get("n_eligible"),
            "v2_all": stats("v2_deploy_angle_deg"), "base_all": stats(base_col),
            "v2_heldout": heldout_test(f)[0], "base_heldout": heldout_test(f)[1]}


def _fit_identity(cal):
    rig = cal.get("rig_id") or gopro_rig_id(cal.get("device", "?"))
    mode = _eis_key(cal.get("eis_mode"))
    return identity(rig, cal.get("setting_id") or EIS_SETTING_ID.get(mode, _slug(mode)))


def _fit_label(f):
    return title_of(_fit_identity(f["cal"]))


def _panels(n, ncols, width, height):
    ncols = max(1, min(ncols, n))
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(width * ncols, height * nrows + 1.0), squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    return fig, list(axes.flat[:n])


CDF_FOOTNOTE = ("Curves and \"all clicks\": the final fit, which used these clicks (optimistic). \"Held-out test\": a fit "
                "made without\nthose clicks, scored on them: the honest number.")
ARROW_FOOTNOTE = ("Dot = marked clicker (open: from the held-out time blocks). Arrow = marked clicker to the final fit's "
                  "prediction\n(dashed: continues off the picture). Grid = the 9 regions; dashed circle = image circle.")


def plot_error_cdf(fits, out_png, ncols=2, xmax=15.0, title="Error of the calibration, click by click", footnote=None):
    """fits: [(label or None, fit dir)]. Cumulative error, calibrated vs uncalibrated, all and held-out numbers."""
    with plt.rc_context(PLOT_RC):
        fig, axes = _panels(len(fits), ncols, 4.8, 3.0)
        for ax, (label, d) in zip(axes, fits):
            f = load_fit_dir(d)
            base_col = _baseline_column(f["rows"])
            v, _ = _errors(f["rows"], "v2_deploy_angle_deg")
            b, _ = _errors(f["rows"], base_col)
            test, test_base = heldout_test(f)
            for data, colour, name in ((v, BLUE, "calibrated"), (b, ORANGE, "uncalibrated baseline")):
                if data.size:
                    ax.step(data, np.arange(1, data.size + 1) / data.size, where="post", color=colour, lw=2, label=name)
            ax.axvline(5, color=GRID, lw=1, zorder=0)
            ax.grid(color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_xlim(0, xmax)
            ax.set_ylim(0, 1.02)
            ax.set_title(f"{label or _fit_label(f)}", loc="left", color=INK, fontsize=10)
            med = lambda a: f"{np.median(a):.2f}°" if a.size else "none"  # noqa: E731
            held = (f"held-out test: calibrated {_deg(test['median_deg'])}, baseline "
                    f"{_deg(test_base['median_deg'])} (n={test['n']})") if test["n"] else "held-out test: not available"
            ax.text(xmax * 0.975, 0.04, f"all clicks: calibrated {med(v)}, baseline {med(b)} (n={v.size})\n{held}",
                    ha="right", va="bottom", fontsize=8, color=INK2)
            ax.set_xlabel("angular error to the marked clicker (degrees)")
            ax.set_ylabel("fraction of clicks below this error")
        if axes:
            axes[0].legend(loc="center right", frameon=False, fontsize=8)
        fig.suptitle(title, x=0.01, ha="left", color=INK, fontsize=11)
        fig.text(0.01, 0.008, CDF_FOOTNOTE if footnote is None else footnote, fontsize=8, color=INK2)
        fig.tight_layout(rect=(0, 0.05, 1, 0.95))
        fig.savefig(out_png, dpi=130)
        plt.close(fig)
    return out_png


def clip_segment(x0, y0, x1, y1, xmin, xmax, ymin, ymax):
    """End of the segment (x0,y0)->(x1,y1) clipped to the box; the third value is True when it was shortened."""
    t = 1.0
    for d, lo, hi, o in ((x1 - x0, xmin, xmax, x0), (y1 - y0, ymin, ymax, y0)):
        if d > 0:
            t = min(t, (hi - o) / d)
        elif d < 0:
            t = min(t, (lo - o) / d)
    t = max(t, 0.0)
    return x0 + t * (x1 - x0), y0 + t * (y1 - y0), t < 1.0


def plot_frame_arrows(fits, out_png, ncols=2, title="Where the clicks are, and which way the errors point",
                      footnote=None):
    """fits: [(label or None, fit dir)]. Arrow from the marked clicker to the calibrated prediction;
    dashed and cut short when it leaves the picture area. The image circle is drawn when the profile has one."""
    with plt.rc_context(PLOT_RC):
        fig, axes = _panels(len(fits), ncols, 5.0, 2.7)
        for ax, (label, d) in zip(axes, fits):
            f = load_fit_dir(d)
            cal, rows = f["cal"], f["rows"]
            W, H = cal["width"], cal["height"]
            m = 150 * W / 2704
            ax.add_patch(plt.Rectangle((0, 0), W, H, fill=False, ec=INK2, lw=1))
            circle = cal.get("image_circle")
            if circle:
                ax.add_patch(plt.Circle((circle["cx"], circle["cy"]), circle["r"], fill=False, ec="#bbbbbb", lw=1, ls="--"))
            for q in rows:
                ax0, ay0, px, py = (_float(q.get(k)) for k in ("annotation_x", "annotation_y", "v2_deploy_x", "v2_deploy_y"))
                if ax0 is None or ay0 is None:
                    continue
                held = q.get("split") == "heldout"
                if px is not None and py is not None:
                    ex, ey, cut = clip_segment(ax0, ay0, px, py, -m, W + m, -m, H + m)
                    ax.annotate("", xy=(ex, ey), xytext=(ax0, ay0), arrowprops=dict(
                        arrowstyle="-|>", color=BLUE, lw=1.1, mutation_scale=8, shrinkA=0, shrinkB=0,
                        linestyle="--" if cut else "-"))
                ax.plot(ax0, ay0, "o", ms=6 if held else 4.5, mfc="white" if held else INK, mec=INK, mew=1)
            for k in (1, 2):
                ax.axvline(W * (4 if k == 1 else 12) / 16, color=GRID, lw=0.6)
                ax.axhline(H * k / 3, color=GRID, lw=0.6)
            ax.set_xlim(-m, W + m)
            ax.set_ylim(H + m, -m)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            ax.set_title(f"{label or _fit_label(f)} ({W}x{H})", loc="left", color=INK, fontsize=10)
        fig.suptitle(title, x=0.01, ha="left", color=INK, fontsize=11)
        fig.text(0.01, 0.008, ARROW_FOOTNOTE if footnote is None else footnote, fontsize=8, color=INK2)
        fig.tight_layout(rect=(0, 0.06, 1, 0.95))
        fig.savefig(out_png, dpi=130)
        plt.close(fig)
    return out_png


# ---------------------------------------------------------------------------
# S9: final report
# ---------------------------------------------------------------------------

def _data_uri(path, max_width=1300):
    img = cv2.imread(str(path), cv2.IMREAD_COLOR)
    if img is None:
        return None
    if img.shape[1] > max_width:
        img = cv2.resize(img, (max_width, round(img.shape[0] * max_width / img.shape[1])), interpolation=cv2.INTER_AREA)
    png = Path(path).suffix.lower() == ".png"
    ok, buf = cv2.imencode(".png" if png else ".jpg", img, [] if png else [cv2.IMWRITE_JPEG_QUALITY, 85])
    return f"data:image/{'png' if png else 'jpeg'};base64,{base64.b64encode(buf).decode()}" if ok else None


def _figure(path, caption):
    uri = _data_uri(path) if path and Path(path).exists() else None
    if not uri:
        return f"<p class='muted'>Picture not available: {_esc(caption)}</p>"
    return f"<figure><img src='{uri}' alt='{_esc(caption)}'><figcaption>{_esc(caption)}</figcaption></figure>"


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _deg(x):
    return "-" if x is None else f"{x:.2f}°"


def _plain_status(fit_status):
    """The fitter's internal status names in two words a reader understands."""
    text = str(fit_status or "unknown")
    return "provisional" if text.startswith("provisional") else ("fitted" if text.startswith("fitted") else text)


def _pair(summary, which):
    return f"{_deg(summary['v2_' + which]['median_deg'])} / {_deg(summary['base_' + which]['median_deg'])}"


def _pct(x):
    return "-" if x is None else f"{x:.0%}"


def _lens_info(run_dir, rig_id=None, setting_id=None):
    run_dir = Path(run_dir)
    intr = json.load(open(run_dir / "intrinsics.json", encoding="utf-8"))
    model = intr.get("model") or {}
    variant = model.get("variant", "")
    qa = run_dir / "qa"
    residual = next((p for p in (qa / f"residual_vectors_{variant}.png", qa / f"residual_field_{variant}.png") if p.exists()), None)
    low, circle, fractions, circle_rows = [], intr.get("image_circle"), None, None
    try:
        size = intr.get("resolution") or {}
        if circle and size:
            fractions = cell_inside_fractions(circle, int(size["width"]), int(size["height"]))
            circle_rows = region_rows_with_circle(intr["coverage"]["occupancy"], fractions)
            low = [r["region"] for r in circle_rows if not r["ok"]]
        else:
            low = [r[0] for r in ccc.check_cov(intr["coverage"])[1] if not r[-1]]
        ok = not low
    except KeyError:
        ok = None
    mode = _eis_key(intr.get("eis_mode"))
    who = identity(rig_id or gopro_rig_id(intr.get("device")), setting_id or EIS_SETTING_ID.get(mode, _slug(mode)))
    return {**who, "dir": str(run_dir), "key": f"{who['rig_id']}/{who['setting_id']}",
            "family": model.get("family"), "heldout_px": model.get("heldout_rms_within_px"),
            "train_px": model.get("train_rms_px"), "views": intr.get("n_views_used"),
            "coverage_ok": ok, "low_regions": low, "residual": residual,
            "circle": circle if circle_rows else None, "circle_rows": circle_rows, "fractions": fractions,
            "regions_image": qa / "coverage_regions.jpg", "videos": [c.get("path") for c in intr.get("clips", [])]}


_RESULT_WORDS = {"pass": ("yes", "ok"), "fail": ("NO", "low"), "missing_input": ("could not be checked", "low"),
                 "not_applicable": ("not needed", "muted")}


def _render_acceptance(acc):
    """acceptance.json (src/clicker_calibration/acceptance_v2.jl; other layouts are shown as far as possible).
    Returns (html, status or None, [what to do next])."""
    if acc is None:
        return "<p class='muted'>Not checked yet.</p>", None, []
    verdict = next((acc[k] for k in ("status", "verdict", "result") if isinstance(acc.get(k), str)), None)
    criteria = acc.get("criteria") if isinstance(acc.get("criteria"), list) else []
    out = [f"<p>Result: <strong>{_esc(verdict or 'see below')}</strong></p>"]
    if acc.get("summary"):
        out.append(f"<p>{_esc(acc['summary'])}</p>")
    todo = [str(a) for a in acc.get("actions") or [] if a]
    if criteria:
        out.append("<table><tr><th>Check</th><th>Passed?</th><th>Explanation</th></tr>")
        for c in criteria:
            result = c.get("result") or {True: "pass", False: "fail"}.get(c.get("pass"), "missing_input")
            word, cls = _RESULT_WORDS.get(result, (str(result), "muted"))
            reason = c.get("reason") or c.get("detail") or ""
            action = c.get("action") or ""
            if result in ("fail", "missing_input") and action:
                todo.append(str(action))
            out.append(f"<tr><td>{_esc(c.get('title') or c.get('id'))}</td><td class='{cls}'>{_esc(word)}</td>"
                       f"<td>{_esc(reason)} {_esc(action)}</td></tr>")
        out.append("</table>")
    elif acc.get("reasons"):
        out.append(_list(acc["reasons"]))
    if acc.get("warnings"):
        out.append("<p class='muted'>Please note:</p>" + _list(acc["warnings"]))
    return "".join(out), verdict, list(dict.fromkeys(todo))


def installed_entries(fit_dir, registry=None):
    """Registry entries whose profile file (or fit source) is this fit's calibration_v2.json or calibration_v2_1.json
    (`fit_dir`: the fit products, or the driver's fit unit folder holding them in fit/)."""
    registry = Path(registry or default_registry_path())
    if registry.is_dir():
        files = [registry / "registry_v2.json", registry / "registry_v2_1.json"]
    else:
        files = [registry, registry.with_name("registry_v2_1.json")]
    d = Path(fit_dir)
    d = d / "fit" if not (d / "predictions.csv").is_file() and (d / "fit").is_dir() else d
    profile = d / "calibration_v2.json"
    digest = _sha256(profile if profile.is_file() else d / "calibration_v2_1.json")
    found = []
    for f in dict.fromkeys(files):
        if f.exists():
            found += [e for e in json.load(open(f, encoding="utf-8")).get("profiles", [])
                      if digest in (e.get("sha256"), e.get("source_sha256"))]
    return found


def _load_optional(value):
    """A dict/list as given, or the JSON file it names; None when absent or unreadable."""
    if isinstance(value, (dict, list)):
        return value
    try:
        return json.load(open(value, encoding="utf-8")) if value and Path(value).exists() else None
    except (OSError, ValueError):
        return None


def parse_frame_rate(text):
    """Frames per second from ffprobe's avg_frame_rate output, or None. ffprobe can repeat the line (programs
    and streams) or add a trailing comma, so only the first non-empty line is read."""
    first = next((line.strip().strip(",") for line in text.splitlines() if line.strip()), "")
    num, slash, den = first.partition("/")
    n, d = _float(num), (_float(den) if slash else 1.0)
    return n / d if n and d else None


def _video_stream(video):
    """(width, height, frames per second) of a video, or None."""
    values = {}
    for key in ("width", "height", "avg_frame_rate"):
        probe = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries", f"stream={key}",
                                "-of", "default=nw=1:nk=1", str(video)], capture_output=True, text=True, encoding="utf-8",
                               errors="replace")
        values[key] = probe.stdout
    fps = parse_frame_rate(values["avg_frame_rate"])
    size = [_float(next((x.strip() for x in values[k].splitlines() if x.strip()), None)) for k in ("width", "height")]
    return (int(size[0]), int(size[1]), fps) if fps and all(size) else None


def _dots_by_frame(res, width, height):
    """{frame: [(x, y, radius, (b, g, r))]} of the placed sounds inside the picture, from the runner's pixel CSV."""
    table = next(iter(sorted(res.rglob("detection_pixels_valid.csv")) or sorted(res.rglob("detection_pixels.csv"))), None)
    dots = {}
    for r in _read_csv(table) if table else []:
        frame, x, y = _float(r.get("frame")), _float(r.get("px")), _float(r.get("py"))
        if frame is None or frame < 0 or x is None or y is None or not (0 <= x < width and 0 <= y < height):
            continue
        colour = tuple(int(255 * min(1.0, max(0.0, _float(r.get(k)) or 0.0))) for k in ("b", "g", "r"))
        dots.setdefault(int(frame), []).append((x, y, _float(r.get("radius")) or 20.0, colour))
    return dots


def _draw_dots(path, dots):
    img = cv2.imread(str(path))
    k = max(1.0, img.shape[1] / 1352)
    for x, y, radius, colour in dots:
        centre, size = (int(x), int(y)), int(max(radius, 10 * k))
        cv2.circle(img, centre, size, colour, -1, cv2.LINE_AA)
        cv2.circle(img, centre, size + int(2 * k), (0, 0, 0), max(1, int(2 * k)), cv2.LINE_AA)
        cv2.circle(img, centre, size + int(5 * k), (255, 255, 255), max(1, int(2 * k)), cv2.LINE_AA)
    cv2.imwrite(str(path), img, [cv2.IMWRITE_JPEG_QUALITY, 90])


def _lens_circle_picture(lens, figures):
    """Region picture of a finished lens run with dark corners, on its own sampled frames when still there."""
    run = Path(lens["dir"])
    detections = _load_optional(run / "detections.json") or {}
    files = [run.parent.parent / r["frame_file"] for r in detections.get("records", []) if "frame_file" in r]
    intr = json.load(open(run / "intrinsics.json", encoding="utf-8"))
    size = intr["resolution"]
    return draw_regions_in_circle(figures / f"lens_{_slug(lens['key'])}_regions.jpg", [f for f in files if f.is_file()],
                                  int(size["width"]), int(size["height"]), intr["coverage"]["occupancy"],
                                  lens["fractions"], lens["circle_rows"], lens["circle"])


def draw_result_frame(results_dir, frame, out_path, width=None):
    """Frame `frame` (0-based, joined source video of a runner results folder) with the placed sounds of
    detection_pixels_valid.csv drawn on it. Returns the number of sounds drawn."""
    res = Path(results_dir)
    video = _source_video(res)
    stream = _video_stream(video) if video else None
    if not stream:
        raise FileNotFoundError(f"no readable combined__*.mp4 in {res}")
    dots = _dots_by_frame(res, stream[0], stream[1]).get(int(frame), [])
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = out_path.with_name(out_path.stem + ".tmp.jpg")
    _extract_frame(video, frame, stream[2], temporary)
    if dots:
        _draw_dots(temporary, dots)
    img = cv2.imread(str(temporary))
    temporary.unlink()
    if width and img.shape[1] != width:
        img = cv2.resize(img, (width, round(img.shape[0] * width / img.shape[1])), interpolation=cv2.INTER_AREA)
    if not cv2.imwrite(str(out_path), img, [cv2.IMWRITE_PNG_COMPRESSION, 9] if out_path.suffix.lower() == ".png" else []):
        raise OSError(f"could not write {out_path}")
    return len(dots)


def _source_video(res):
    return next((v for v in sorted(Path(res).rglob("combined__*.mp4"))
                 if "overlaid" not in v.name and "spectro" not in v.name), None)


def _extract_frame(video, frame, fps, target):
    # seek half a frame early: ffmpeg returns the first frame at or after the time, i.e. exactly `frame`
    target.unlink(missing_ok=True)
    subprocess.run(["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-ss", f"{max(0.0, int(frame) - 0.5) / fps:.5f}",
                    "-i", str(video), "-frames:v", "1", "-q:v", "2", str(target)], check=False)
    return target.exists()


def _smoke_section(item, figures, max_frames=3):
    """One test run: how many sounds could be placed, and frames of the recording with them drawn.

    The frames come from the runner's joined source video and the circles are drawn here from its pixel CSV,
    so they show the results even when no overlay video was kept."""
    res = Path(item["res_dir"])
    name = item.get("rig_id") or res.name
    out = [f"<h3>{_esc(camera_name_of(name))}</h3>"]
    if not res.is_dir():
        return out[0] + "<p class='muted'>The test run folder was not found.</p>"
    if item.get("spotcheck"):
        return out[0] + _spotcheck_section(item["spotcheck"])
    status = next(iter(sorted(res.rglob("detection_pixels_status.csv"))), None)
    if status:
        counts = Counter(r["status"] for r in _read_csv(status))
        out.append("<table><tr><th>Sounds</th><th>Count</th></tr>" + "".join(
            f"<tr><td>{_esc({'ok': 'placed in the picture'}.get(k, k.replace('_', ' ')))}</td><td>{v}</td></tr>"
            for k, v in counts.most_common()) + "</table>")
    video = _source_video(res)
    stream = _video_stream(video) if video else None
    pictures = []
    if stream:
        width, height, fps = stream
        dots = _dots_by_frame(res, width, height)
        frames = sorted(dots)
        for frame in dict.fromkeys(frames[len(frames) * i // (max_frames + 1)] for i in range(1, max_frames + 1)
                                   if frames):
            target = figures / f"smoke_{_slug(name)}_{frame}.jpg"
            if _extract_frame(video, frame, fps, target):
                _draw_dots(target, dots[frame])
                pictures.append((target, f"{video.name}, frame {frame}: {len(dots[frame])} sound(s) drawn"))
    pictures += [(p, p.name) for p in sorted(res.rglob("validity_summary*.png"))[:2]]
    if pictures:
        out.append("<div class='pair'>" + "".join(_figure(p, caption) for p, caption in pictures) + "</div>")
    else:
        out.append("<p class='muted'>No picture could be made from this test run.</p>")
    return "".join(out)


def _spotcheck_section(folder, columns_width=480):
    """The dolphin spot check of one rig: the hit rate a person's ticks give, and the pictures."""
    import calibrate_rig_spotcheck as sc
    folder = Path(folder)
    manifest = _load_optional(folder / "spotcheck.json")
    if not manifest:
        return "<p class='muted'>The spot check pictures were not found.</p>"
    answers = sc.load_answers(folder)
    rate = sc.hit_rate(folder)
    counts = manifest.get("counts") or {}
    out = [f"<p><b>Spot check on a dolphin recording</b> (method {_esc(manifest.get('method'))}): {_esc(rate['text'])}</p>",
           f"<p>{counts.get('good_in_picture')} of {counts.get('good')} good detections land in the picture. "
           f"{_esc(manifest.get('rule', ''))}</p>"]
    out += [f"<p><b>Note:</b> {_esc(w)}</p>" for w in manifest.get("warnings") or []]
    figures = []
    for p in manifest.get("picks") or []:
        if not p.get("image"):
            continue
        uri = _data_uri(folder / p["image"], max_width=columns_width) if (folder / p["image"]).exists() else None
        tick = sc.ANSWERS.get(answers.get(p["id"]), "not judged")
        if uri:
            figures.append(f"<figure><img src='{uri}' alt='{_esc(p['caption'])}'><figcaption>{_esc(p['caption'])}"
                           f"<br><b>{_esc(tick)}</b></figcaption></figure>")
    if figures:
        out.append("<div class='pair'>" + "".join(figures) + "</div>")
    return "".join(out)


def build_final_report(out_dir, spec):
    """S9. out_dir/index.html, one self-contained file (pictures inside), built from whatever exists.

    spec keys (all optional):
      title, campaign, created, work_dir
      rigs             {rig_id: rig.json path or dict}          (or rig: one dict/path)
      inventory_path   inventory.json {"used", "skipped"}       (or inventory: the dict)
      precheck_dir     directory holding verdict.json (+ report.html, plots)
      precheck_verdict verdict.json path or dict (default: precheck_dir/verdict.json)
      intrinsics       [{rig_id, setting_id, run_dir, image_circle}] or run dirs
      sessions         [{rig_id, setting_id, session_dir}]
      fits             [{rig_id, setting_id, fit_dir, acceptance_json, install_json, label}] or fit dirs
      smoke            [{rig_id, res_dir}]
      smoke_frames     [overlay frame images]
      checklist_path   checklist.json (items {level, title, detail, action})
      registry         registry file or directory (default: CLICKER_REGISTRY_V2 or the installed one)
      notes            [text]"""
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    figures = out_dir / "figures"
    figures.mkdir(exist_ok=True)
    title = spec.get("title") or (f"Calibration report: {spec['campaign']}" if spec.get("campaign") else "Calibration report")
    registry = spec.get("registry")
    problems, fits, lenses = [], [], []
    for item in spec.get("fits") or []:
        item = item if isinstance(item, dict) else {"fit_dir": item}
        fit_dir = item.get("fit_dir") or item.get("dir") or item.get("out_dir")   # out_dir: the driver's S6 output
        try:
            f = load_fit_dir(fit_dir)
            who = _fit_identity(f["cal"])
            who = identity(item.get("rig_id") or who["rig_id"], item.get("setting_id") or who["setting_id"])
            acc = _load_optional(item.get("acceptance_json")) or f["acceptance"]
            fits.append({"label": item.get("label") or title_of(who), "key": f"{who['rig_id']}/{who['setting_id']}",
                         "summary": fit_summary(f), "dir": fit_dir, "acceptance": _render_acceptance(acc),
                         "install": _load_optional(item.get("install_json")) or f["install"],
                         "entries": installed_entries(fit_dir, registry)})
        except (OSError, KeyError, ValueError, TypeError) as e:
            problems.append(f"The calibration results in {fit_dir} could not be read ({type(e).__name__}).")
    for item in spec.get("intrinsics") or []:
        item = item if isinstance(item, dict) else {"run_dir": item}
        try:
            lenses.append(_lens_info(item["run_dir"], item.get("rig_id"), item.get("setting_id")))
        except (OSError, KeyError, ValueError) as e:
            problems.append(f"The lens results in {item.get('run_dir')} could not be read ({type(e).__name__}).")
    pre_dir = Path(spec["precheck_dir"]).resolve() if spec.get("precheck_dir") else None
    verdict = _load_optional(spec.get("precheck_verdict")) or (_load_optional(pre_dir / "verdict.json") if pre_dir else None)
    groups = _load_optional(pre_dir / "precheck_groups.json") if pre_dir else None
    settings = (verdict or {}).get("settings", {})

    lens_by = {l["key"]: l for l in lenses}
    fit_by = {f["key"]: f for f in fits}
    keys = sorted(set(lens_by) | set(fit_by) | set(settings))

    body = [f"<h1>{_esc(title)}</h1><p class='muted'>Made {_esc(spec.get('created') or _now())}. An error in degrees "
            "is the angle between where the clicker was marked and where the calibration points. Smaller is "
            "better.</p>"]
    body.append("<h2>At a glance</h2><table><tr><th>Camera and setting</th><th>Data check</th><th>Lens error</th>"
                "<th>Held-out test: calibrated / uncalibrated</th><th>All clicks: calibrated / uncalibrated</th>"
                "<th>Acceptance</th><th>Installed profile</th></tr>")
    for key in keys:
        v, lens, fit = settings.get(key), lens_by.get(key), fit_by.get(key)
        entry = v or fit or lens
        name = title_of(v) if v else (fit["label"] if fit else title_of(lens))
        px = "-" if not lens or lens["heldout_px"] is None else f"{lens['heldout_px']:.1f} px"
        profiles = ", ".join(f"{e['file']} ({e['status']})" for e in fit["entries"]) if fit else ""
        body.append(f"<tr><td>{_esc(name)}</td><td>{_badge(v['verdict']) if v else 'not run'}</td><td>{px}</td>"
                    f"<td>{_pair(fit['summary'], 'heldout') if fit else '-'}</td>"
                    f"<td>{_pair(fit['summary'], 'all') if fit else '-'}</td>"
                    f"<td>{_esc((fit['acceptance'][1] or 'not checked yet') if fit else '-')}</td>"
                    f"<td>{_esc(profiles or 'none')}</td></tr>")
    body.append("</table>")
    body += [f"<p class='low'>{_esc(p)}</p>" for p in problems]

    body.append("<h2>1. Rig and data</h2>")
    rigs = dict(spec.get("rigs") or {})
    if spec.get("rig"):
        rigs.setdefault("rig", spec["rig"])
    shown = 0
    for rig_id, value in rigs.items():
        rig = _load_optional(value)
        if rig:
            body.append(f"<details><summary>Rig description: {_esc(rig.get('label') or rig.get('rig_id') or rig_id)}"
                        f"</summary><pre style='white-space:pre-wrap'>{_esc(json.dumps(rig, indent=1))}</pre></details>")
            shown += 1
    if not shown:
        body.append("<p class='muted'>No rig description was supplied.</p>")
    inventory = spec.get("inventory") or _load_optional(spec.get("inventory_path"))
    if not inventory:
        inputs = (verdict or {}).get("inputs", {})
        used = list(inputs.get("checkerboard_videos", [])) + list(inputs.get("clicker_sessions", []))
        used += [v for lens in lenses for v in lens["videos"] if v]
        inventory = {"used": sorted(set(used)), "skipped": inputs.get("skipped", [])}
    text_of = lambda x: x if isinstance(x, str) else x.get("path") or x.get("file") or json.dumps(x)  # noqa: E731
    used = [text_of(x) for x in inventory.get("used") or inventory.get("files") or []]
    used += [x["session_dir"] for x in spec.get("sessions") or [] if x.get("session_dir") not in used]
    skipped = inventory.get("skipped") or []
    body.append(f"<details><summary>Files used ({len(used)})</summary>{_list(used)}</details>")
    body.append(f"<p>Files skipped: {len(skipped)}</p>" + (_list(
        s if isinstance(s, str) else f"{text_of(s)}: {s.get('reason', '')}" for s in skipped) if skipped else ""))

    body.append("<h2>2. Data check before calibration</h2>")
    if settings:
        if pre_dir and (pre_dir / "report.html").exists():
            body.append(f"<p><a href='{_url(pre_dir / 'report.html', out_dir)}'>Open the full data check with all "
                        "pictures</a></p>")
        for e in settings.values():
            body.append(f"<div class='card' style='border-left-color:{VERDICT_WORDS[e['verdict']][1]}'>"
                        f"<strong>{_esc(title_of(e))}</strong> {_badge(e['verdict'])}"
                        f"{_list(e['missing']) if e['missing'] else ''}</div>")
    else:
        body.append("<p class='muted'>The data check has not been run.</p>")

    body.append("<h2>3. Lens (camera picture) results</h2>")
    if not lenses:
        body.append("<p class='muted'>No lens results yet.</p>")
    for lens in lenses:
        low = describe_regions(lens["low_regions"])
        cover = "all 9 regions covered" if not lens["low_regions"] else f"not enough board data in {low}"
        px = "unknown" if lens["heldout_px"] is None else f"{lens['heldout_px']:.2f} pixels"
        body.append(f"<h3>{_esc(title_of(lens))}</h3><p>Lens model {_esc(lens['family'])}, {_esc(lens['views'])} board "
                    f"pictures; typical error on pictures not used for fitting: <strong>{px}</strong>; {_esc(cover)}.</p>"
                    "<div class='pair'>")
        body.append(_figure(lens["residual"], "Remaining error of the lens model across the picture"))
        regions_image = lens["regions_image"]
        if lens["circle"]:                       # redraw: the stored picture judges the whole frame
            regions_image = _lens_circle_picture(lens, figures)
            cover_note = "Checkerboard coverage inside the part the lens sees (red = too little data)"
        else:
            cover_note = "Checkerboard coverage (red = too little data)"
        body.append(_figure(regions_image, cover_note))
        body.append("</div>")

    body.append("<h2>4. Clicker coverage</h2>")
    shown = 0
    for g in (groups or {}).get("clicker", []):
        if g.get("coverage") and g["images"].get("coverage"):
            marked = g["coverage"].get("position_source") == "marked"
            body.append(_figure(pre_dir / g["images"]["coverage"], f"{title_of(g)}: " + (
                "positions marked in the review" if marked else "rough positions from sound (echoes can mislead)")))
            shown += 1
    if not shown:
        body.append("<p class='muted'>No clicker coverage maps are available.</p>")

    body.append("<h2>5. Calibration results</h2>")
    if fits:
        pairs = [(f["label"], f["dir"]) for f in fits]
        cdf = plot_error_cdf(pairs, figures / "error_cdf.png")
        arrows = plot_frame_arrows(pairs, figures / "frame_arrows.png")
        body.append("<table><tr><th>Camera and setting</th><th>Result (model)</th><th>All clicks: calibrated / uncalibrated (n)"
                    "</th><th>Held-out: calibrated / uncalibrated (n)</th><th>Within 5°</th><th>Over 15° (outliers)</th>"
                    "<th>Clicks passing the sound check</th><th>Clicks without a prediction</th></tr>")
        for f in fits:
            s = f["summary"]
            gate = "-" if s["gate_pass"] is None else f"{s['gate_pass']} of {s['gate_eligible']}"
            body.append(f"<tr><td>{_esc(f['label'])}</td><td>{_esc(_plain_status(s['fit_status']))} "
                        f"({_esc(s['model'])})</td>"
                        f"<td>{_deg(s['v2_all']['median_deg'])} / {_deg(s['base_all']['median_deg'])} ({s['v2_all']['n']})</td>"
                        f"<td>{_deg(s['v2_heldout']['median_deg'])} / {_deg(s['base_heldout']['median_deg'])} "
                        f"({s['v2_heldout']['n']})</td><td>{_pct(s['v2_all']['within_5_deg'])}</td>"
                        f"<td>{_pct(s['v2_all']['over_15_deg'])}</td><td>{gate}</td>"
                        f"<td>{s['v2_all']['n_without_prediction']}</td></tr>")
        body.append("</table><p class='muted'>Typical values are medians. <strong>Held-out</strong> is the honest "
                    "test: the calibration was made without those clicks and then checked on them (a click it cannot "
                    "place counts as a miss). <strong>All clicks</strong> uses the final calibration, which was fitted "
                    "to many of them, so it looks better than reality. Single clicks can be far off because of "
                    "echoes.</p>")
        body.append(_figure(cdf, "How many clicks fall below each error"))
        body.append(_figure(arrows, "Marked clicker positions and error directions"))
    else:
        body.append("<p class='muted'>No calibration fit yet.</p>")

    body.append("<h2>6. Acceptance</h2>")
    todo = []
    for f in fits:
        text, _, actions = f["acceptance"]
        todo += [f"{f['label']}: {a}" for a in actions]
        body.append(f"<h3>{_esc(f['label'])}</h3>{text}")
    if not fits:
        body.append("<p class='muted'>Nothing to check yet.</p>")

    body.append("<h2>7. Installed profile</h2><table><tr><th>Camera and setting</th><th>Profile file</th><th>Status</th>"
                "<th>Valid</th><th>Note</th></tr>")
    for f in fits:
        for e in f["entries"]:
            body.append(f"<tr><td>{_esc(f['label'])}</td><td>{_esc(e['file'])}</td><td>{_esc(e['status'])}</td>"
                        f"<td>{_esc(e.get('valid_from'))} to {_esc(e.get('valid_until') or 'open')}</td>"
                        f"<td>{_esc('; '.join(e.get('reasons') or []) or e.get('note', ''))}</td></tr>")
        if not f["entries"]:
            inst = f["install"]
            text = "not installed" if not inst else json.dumps(inst)[:600]
            body.append(f"<tr><td>{_esc(f['label'])}</td><td colspan='4'>{_esc(text)}</td></tr>")
    body.append("</table>")

    body.append("<h2>8. Test run on a recording</h2>")
    smoke = spec.get("smoke_frames") or []
    runs = spec.get("smoke") or []
    if smoke:
        body.append("<div class='pair'>" + "".join(_figure(p, Path(p).name) for p in smoke) + "</div>")
    body += [_smoke_section(item, figures) for item in runs]
    if smoke or runs:
        body.append("<p class='muted'>Circles show where the calibration places the sounds. Check that they sit on "
                    "the animal or object that made them. Echoes can put single circles in the wrong place.</p>")
    else:
        body.append("<p class='muted'>No test run has been done.</p>")

    body.append("<h2>9. What to record next</h2>")
    checklist = _load_optional(spec.get("checklist_path"))
    items = checklist.get("items", []) if isinstance(checklist, dict) else (checklist or [])
    todo += [f"{i.get('title', '')}: {i.get('action')}" for i in items if i.get("level") != "PASS" and i.get("action")]
    for e in settings.values():
        todo += [f"{title_of(e)}: {i}" for i in e["instructions"]]
    todo += spec.get("notes") or []
    body.append(_list(dict.fromkeys(todo)) if todo else "<p>Nothing specific.</p>")
    index = out_dir / "index.html"
    index.write_text(_page(title, "".join(body)), encoding="utf-8")
    _write_json(out_dir / "summary.json", {"created": _now(), "fits": {f["key"]: f["summary"] for f in fits},
                                           "lenses": [{k: v for k, v in l.items() if k not in ("videos", "fractions")}
                                                      for l in lenses]})
    return index


# ---------------------------------------------------------------------------
# CLI (testing)
# ---------------------------------------------------------------------------

def _videos_in(path):
    p = Path(path)
    if p.is_file():
        return [p]
    return sorted(q for q in p.iterdir() if q.suffix.lower() in ccr.VIDEO_EXT and not q.name.startswith("._"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("adapt", help="make PC2 inputs from prepare_v2 session dirs")
    a.add_argument("out")
    a.add_argument("prepare_dirs", nargs="+")
    a.add_argument("--include-marks", action="store_true", help="add the positions marked in the finished review")
    p = sub.add_parser("precheck")
    p.add_argument("out")
    p.add_argument("--checkerboard", nargs=3, action="append", default=[], metavar=("RIG_ID", "SETTING_ID", "PATH"))
    p.add_argument("--session", action="append", default=[])
    p.add_argument("--pattern", default=None)
    p.add_argument("--workers", type=int, default=8)
    f = sub.add_parser("figures", help="error and arrow figures from fit dirs (results_error_cdf/frame_coverage.png)")
    f.add_argument("out")
    f.add_argument("fit_dirs", nargs="+")
    f.add_argument("--label", action="append", default=[], help="one per fit dir, in order")
    f.add_argument("--title", default=None, help="title of the error figure")
    f.add_argument("--footnote", default=None, help="footnote of the error figure (\\n for a new line)")
    f.add_argument("--arrow-title", default=None)
    f.add_argument("--arrow-footnote", default=None)
    d = sub.add_parser("result-frame", help="one frame of a runner results folder with the placed sounds drawn")
    d.add_argument("results_dir")
    d.add_argument("frame", type=int)
    d.add_argument("out")
    d.add_argument("--width", type=int, default=None)
    r = sub.add_parser("report")
    r.add_argument("out")
    r.add_argument("spec", help="JSON file with the keys of build_final_report")
    args = ap.parse_args(argv)
    if args.cmd == "adapt":
        pairs = [(d, Path(args.out) / f"{Path(d).resolve().parent.name}_{Path(d).resolve().name}") for d in args.prepare_dirs]
        for d in adapt_prepare_v2_sessions(pairs, include_marks=args.include_marks):
            print(d)
    elif args.cmd == "precheck":
        boards = [{"rig_id": r_, "setting_id": s_, "videos": _videos_in(path)} for r_, s_, path in args.checkerboard]
        verdict = run_precheck(args.out, boards, args.session, pattern=args.pattern, workers=args.workers)
        for key, e in verdict["settings"].items():
            print(f"{key}: {e['verdict']}")
            for m in e["missing"]:
                print(f"    {m}")
    elif args.cmd == "figures":
        if args.label and len(args.label) != len(args.fit_dirs):
            ap.error("give one --label per fit directory, or none")
        pairs = list(zip(args.label or [None] * len(args.fit_dirs), args.fit_dirs))
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        lines = lambda text: None if text is None else text.replace("\\n", "\n")  # noqa: E731
        optional = lambda **kw: {k: v for k, v in kw.items() if v is not None}  # noqa: E731
        print(plot_error_cdf(pairs, out / "results_error_cdf.png",
                             **optional(title=lines(args.title), footnote=lines(args.footnote))))
        print(plot_frame_arrows(pairs, out / "results_frame_coverage.png",
                                **optional(title=lines(args.arrow_title), footnote=lines(args.arrow_footnote))))
    elif args.cmd == "result-frame":
        print(f"{draw_result_frame(args.results_dir, args.frame, args.out, args.width)} sound(s) drawn on {args.out}")
    else:
        print(build_final_report(args.out, json.load(open(args.spec, encoding="utf-8"))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
