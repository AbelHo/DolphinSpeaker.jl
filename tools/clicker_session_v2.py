#!/usr/bin/env python3
"""Clicker session helper for prepare v2 (T12). Imports perform no work.

Subcommands (repo env: .venv/bin/python -I tools/clicker_session_v2.py ...):
  lens FILE.MP4... --out lens_chapters.json --orientation-dir DIR
      Per chapter: VFOV, ZFOV, EISA, EISE, CASN, LINF, PIMN/PIMX, creation time (GPMF udta via
      tools/gpmf_lens_info.py), and the full CORI/IORI series as DIR/<stem>_orientation.csv
      (the format constrained_fit.jl:_cf_event_iori reads).
  iori --events events.csv --orientation-dir DIR --out event_iori.csv
      IORI/CORI at each event frame (chapter-local frame_pts_s), slerp of the bracketing samples.
  previews SESSION_DIR [--workers N]
      Half-resolution JPEG previews (review_work/previews) and automatic clicker-absence
      screening against each chapter's median background (static rigs; review_work/
      screening.csv). Screening is advisory: frames flagged
      `auto_absent_candidate` are still shown to the human, grouped last.
  terra-prompt SESSION_DIR [--parent NAME]
      Writes contact sheets of the auto-absent candidates and review_work/terra_prelabel_prompt.txt:
      Terra writes prelabels.csv only (with medium), never annotations.csv.
  review SESSION_DIR [--port 5566] [--reviewer NAME (default <datetime>@<hostname>)]
      Mouse: click = place centre; press-drag-release = centre at press, radius to release point.
      Local keyboard-driven confirmation UI (stdlib HTTP server, 127.0.0.1 only). Decisions are
      autosaved to review_work/review_state.json after every key press.
  ingest SESSION_DIR --reviewer NAME
      Turns the confirmed decisions into annotations.csv and seals it with
      src/clicker_calibration/annotation_tools.py (coverage, identity, bounds, image sizes).

Coordinates are zero-origin original pixels, x right, y down.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import http.server
import json
import math
import os
import subprocess
import sys
import threading
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import parse_qs, urlparse

REPO = Path(__file__).resolve().parents[1]
FIELDS = ("frame_id", "x", "y", "visibility", "medium", "uncertainty_px", "note", "annotator")
# The reviewer only marks the clicker (valid) or leaves it unmarked (excluded). The calibration clicker is
# always underwater, so a marked frame is written as medium=underwater; review/prelabel media go to the note.
MEDIUM_POLICY = "marked_is_underwater: visible+marked -> eligible (medium underwater); unmarked -> excluded; reviewer does not judge medium"
VISIBILITY = ("visible", "uncertain", "occluded", "absent")
MEDIA = ("underwater", "air", "mixed", "unknown")
SCREEN_VERSION = "clicker-screen-v2-background"


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}.{threading.get_ident()}")
    with tmp.open("w", newline="") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


def atomic_json(path: Path, obj) -> None:
    atomic_write(path, json.dumps(obj, indent=2, allow_nan=False) + "\n")


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fields) -> None:
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(fields), lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in fields})
    atomic_write(path, buf.getvalue())


def number(value):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _gpmf():
    sys.path.insert(0, str(REPO / "tools"))
    import gpmf_lens_info  # noqa: E402
    return gpmf_lens_info


# ------------------------------------------------------------------ lens + orientation

def _first(values):
    if isinstance(values, list):
        return values[0] if values else None
    return values


def lens(files, out, orientation_dir):
    g = _gpmf()
    odir = Path(orientation_dir)
    odir.mkdir(parents=True, exist_ok=True)
    chapters = []
    for path in files:
        rec = g.info_for(path)
        udta = rec.get("udta_gpmf") or {}
        ch = {"path": os.path.abspath(path), "filename": os.path.basename(path),
              "VFOV": rec.get("VFOV"), "ZFOV": rec.get("ZFOV"), "CASN": rec.get("CASN"), "LINF": rec.get("LINF"),
              "EISA": _first(udta.get("EISA")), "EISE": _first(udta.get("EISE")),
              "PIMN": _first(udta.get("PIMN")), "PIMX": _first(udta.get("PIMX")),
              "creation_time": rec.get("creation_time"), "fps": rec.get("fps"),
              "width": rec.get("width"), "height": rec.get("height"), "errors": rec.get("errors")}
        try:
            rows, meta = g.orientation_series(path)
            csv_path = odir / (Path(path).stem + "_orientation.csv")
            tmp = csv_path.with_name(csv_path.name + f".tmp.{os.getpid()}")
            g.write_orientation_csv(rows, str(tmp))
            tmp.replace(csv_path)
            ch["orientation_csv"] = str(csv_path)
            ch["orientation_sha256"] = sha(csv_path)
            ch["orientation_meta"] = meta
            iori_dev = [2 * math.degrees(math.acos(min(1.0, abs(r[2][0])))) for r in rows]
            ch["iori_angle_from_identity_deg"] = {"median": sorted(iori_dev)[len(iori_dev) // 2] if iori_dev else None,
                                                  "max": max(iori_dev) if iori_dev else None}
        except (RuntimeError, OSError) as e:
            ch["orientation_error"] = str(e)
        chapters.append(ch)
    distinct = {k: sorted({str(c.get(k)) for c in chapters}) for k in ("VFOV", "ZFOV", "EISA", "EISE", "CASN")}
    result = {"schema": "clicker-lens-chapters-v1", "created_utc": now(), "chapters": chapters,
              "distinct": distinct, "consistent": all(len(v) == 1 for v in distinct.values())}
    atomic_json(Path(out), result)
    return {"chapters": len(chapters), "distinct": distinct, "consistent": result["consistent"]}


def _slerp(a, b, t):
    d = sum(x * y for x, y in zip(a, b))
    if d < 0:
        b = [-x for x in b]
        d = -d
    if d > 0.9995:
        q = [x + t * (y - x) for x, y in zip(a, b)]
    else:
        th = math.acos(d)
        s = math.sin(th)
        q = [(math.sin((1 - t) * th) * x + math.sin(t * th) * y) / s for x, y in zip(a, b)]
    n = math.sqrt(sum(x * x for x in q))
    return [x / n for x in q]


def load_orientation(path):
    t, cori, iori = [], [], []
    for r in read_csv(path):
        t.append(float(r["t_s"]))
        cori.append([float(r[k]) for k in ("cori_w", "cori_x", "cori_y", "cori_z")])
        iori.append([float(r[k]) for k in ("iori_w", "iori_x", "iori_y", "iori_z")])
    return t, cori, iori


def iori(events_csv, orientation_dir, out):
    cache, rows, counts = {}, [], {}
    for e in read_csv(Path(events_csv)):
        row = {"event_id": e["event_id"], "frame_id": e.get("frame_id", ""), "video_file": e.get("video_file", ""),
               "frame_pts_s": e.get("frame_pts_s", "")}
        t = number(e.get("frame_pts_s"))
        stem = Path(e.get("video_file") or "").stem
        path = Path(orientation_dir) / (stem + "_orientation.csv")
        status = "ok"
        if not stem or t is None:
            status = "no_frame"
        elif not path.is_file():
            status = "no_orientation_csv"
        else:
            if stem not in cache:
                cache[stem] = load_orientation(path)
            ts, cori, ior = cache[stem]
            k = bisect.bisect_right(ts, t) - 1
            if k < 0 or k + 1 >= len(ts):
                status = "outside_samples"
            else:
                a = (t - ts[k]) / (ts[k + 1] - ts[k])
                qi, qc = _slerp(ior[k], ior[k + 1], a), _slerp(cori[k], cori[k + 1], a)
                row.update({f"iori_{c}": f"{v:.9f}" for c, v in zip("wxyz", qi)})
                row.update({f"cori_{c}": f"{v:.9f}" for c, v in zip("wxyz", qc)})
                row["iori_angle_deg"] = f"{2 * math.degrees(math.acos(min(1.0, abs(qi[0])))):.6f}"
                row["sample_gap_s"] = f"{ts[k + 1] - ts[k]:.6f}"
        row["status"] = status
        counts[status] = counts.get(status, 0) + 1
        rows.append(row)
    fields = ["event_id", "frame_id", "video_file", "frame_pts_s"] + [f"iori_{c}" for c in "wxyz"] + \
             [f"cori_{c}" for c in "wxyz"] + ["iori_angle_deg", "sample_gap_s", "status"]
    write_csv(Path(out), rows, fields)
    return {"rows": len(rows), "status_counts": counts}


# ------------------------------------------------------------------ previews + screening

SCREEN_SCALE = 8          # screening resolution: 1/8 of the original (338x190 for 2704x1520)


def _preview_one(args):
    """Half-resolution JPEG preview plus a 1/8-resolution RGB thumbnail for screening."""
    frame_id, image_path, preview_path = args
    import numpy as np
    from PIL import Image
    with Image.open(image_path) as im:
        im = im.convert("RGB")
        w, h = im.size
        small = im.resize((w // 2, h // 2), Image.BILINEAR)
    small.save(preview_path, quality=85)
    thumb = np.asarray(small.resize((max(1, w // SCREEN_SCALE), max(1, h // SCREEN_SCALE)), Image.BILINEAR))
    return frame_id, thumb


def _largest_blob(mask):
    """Size and bounding box (x0, y0, x1, y1) of the largest 4-connected component."""
    mask = mask.copy()
    hh, ww = mask.shape
    best, box = 0, None
    import numpy as np
    for y0, x0 in zip(*np.nonzero(mask)):
        if not mask[y0, x0]:
            continue
        stack, n, xs, ys = [(y0, x0)], 0, [x0, x0], [y0, y0]
        mask[y0, x0] = False
        while stack:
            y, x = stack.pop()
            n += 1
            xs[0], xs[1], ys[0], ys[1] = min(xs[0], x), max(xs[1], x), min(ys[0], y), max(ys[1], y)
            for yy, xx in ((y + 1, x), (y - 1, x), (y, x + 1), (y, x - 1)):
                if 0 <= yy < hh and 0 <= xx < ww and mask[yy, xx]:
                    mask[yy, xx] = False
                    stack.append((yy, xx))
        if n > best:
            best, box = n, (xs[0], ys[0], xs[1] + 1, ys[1] + 1)
    return best, box


def screen_frames(thumbs, min_blob_px=300, abs_threshold=28.0, mad_factor=4.0, dark_level=14):
    """Foreground screening against the per-chapter median background.

    The rigs are static (tripod), so a frame whose largest foreground blob (pixels that
    differ from the chapter median by more than max(abs_threshold, mad_factor*1.4826*MAD)
    in any RGB channel, excluding the black port vignette) is smaller than `min_blob_px`
    at 1/8 resolution is an `auto_absent_candidate`. Default 300 px (~140x140 original px,
    i.e. a diver's arm/body; the hand-held clicker is never seen without them) was set on the
    A Off smoke excerpt: empty-pool frames had blobs <= 198 px (floor caustics), diver frames
    >= 1858 px.
    Failure mode: a clicker held at the SAME spot in most frames of a chapter becomes part
    of the median; the candidates are therefore advisory and always shown to the human."""
    import numpy as np
    stack = np.stack(thumbs).astype(np.int16)
    bg = np.median(stack, axis=0)
    mad = np.median(np.abs(stack - bg), axis=0)
    thr = np.maximum(abs_threshold, mad_factor * 1.4826 * mad).max(axis=2)
    valid = bg.max(axis=2) > dark_level
    out = []
    for t in stack:
        diff = np.abs(t - bg).max(axis=2)
        mask = (diff > thr) & valid
        n, box = _largest_blob(mask)
        out.append({"fg_px": int(mask.sum()), "fg_blob": n,
                    "fg_box": "" if box is None else ",".join(str(v * SCREEN_SCALE) for v in box),
                    "auto_absent_candidate": "true" if n < min_blob_px else "false"})
    return out


def previews(session_dir, workers=None, min_blob_px=300):
    d = Path(session_dir)
    frames = read_csv(d / "frames.csv")
    pdir = d / "review_work" / "previews"
    pdir.mkdir(parents=True, exist_ok=True)
    jobs = [(f["frame_id"], f["image_path"], str(pdir / (f["frame_id"] + ".jpg"))) for f in frames]
    with ProcessPoolExecutor(max_workers=workers or min(16, os.cpu_count() or 4)) as ex:
        thumbs = dict(ex.map(_preview_one, jobs, chunksize=4))
    rows = []
    for video in sorted({f["video_file"] for f in frames}):
        group = [f for f in frames if f["video_file"] == video]
        if len(group) < 5:     # too few frames for a background: never pre-reject
            res = [{"fg_px": "", "fg_blob": "", "fg_box": "", "auto_absent_candidate": "false"} for _ in group]
        else:
            res = screen_frames([thumbs[f["frame_id"]] for f in group], min_blob_px=min_blob_px)
        for f, r in zip(group, res):
            rows.append({"frame_id": f["frame_id"], "preview": str(pdir / (f["frame_id"] + ".jpg")),
                         "chapter_frames": len(group), **r, "screen_version": SCREEN_VERSION})
    order = {f["frame_id"]: i for i, f in enumerate(frames)}
    rows.sort(key=lambda r: order[r["frame_id"]])
    fields = ["frame_id", "preview", "chapter_frames", "fg_px", "fg_blob", "fg_box", "auto_absent_candidate", "screen_version"]
    write_csv(d / "review_work" / "screening.csv", rows, fields)
    n = sum(r["auto_absent_candidate"] == "true" for r in rows)
    return {"frames": len(rows), "auto_absent_candidates": n, "screening_csv": str(d / "review_work" / "screening.csv"),
            "rule": f"largest foreground blob vs per-chapter median background < {min_blob_px} px at 1/8 resolution; advisory only"}


# ------------------------------------------------------------------ Terra prompt

def contact_sheets(session_dir, per_sheet=20, cols=5):
    """Labelled 5x4 sheets of the auto-absent candidates (from the previews) so Terra can
    confirm clearly empty frames in bulk; review_work/contact_sheets/index.csv maps tiles."""
    from PIL import Image, ImageDraw
    d = Path(session_dir)
    scr = read_csv(d / "review_work" / "screening.csv")
    cand = [r for r in scr if r["auto_absent_candidate"] == "true"]
    out = d / "review_work" / "contact_sheets"
    out.mkdir(parents=True, exist_ok=True)
    tw, th = 338, 190
    index = []
    for k in range(0, len(cand), per_sheet):
        chunk = cand[k:k + per_sheet]
        rows = (len(chunk) + cols - 1) // cols
        sheet = Image.new("RGB", (cols * tw, rows * (th + 18)), (0, 0, 0))
        dr = ImageDraw.Draw(sheet)
        name = f"auto_absent_{k // per_sheet + 1:02d}.jpg"
        for i, r in enumerate(chunk):
            with Image.open(r["preview"]) as im:
                tile = im.convert("RGB").resize((tw, th))
            x, y = (i % cols) * tw, (i // cols) * (th + 18)
            sheet.paste(tile, (x, y + 18))
            dr.text((x + 4, y + 3), f"{i + 1:02d} {r['frame_id']}", fill=(255, 255, 0))
            index.append({"sheet": name, "tile": i + 1, "frame_id": r["frame_id"]})
        sheet.save(out / name, quality=85)
    write_csv(out / "index.csv", index, ["sheet", "tile", "frame_id"]) if index else None
    return {"sheets": (len(cand) + per_sheet - 1) // per_sheet, "candidates": len(cand), "dir": str(out)}


def terra_prompt(session_dir, parent="the parent", only=None, out_csv=None, sheets=None, write=True, model="gpt-6.1-terra", effort="high"):
    d = Path(session_dir).resolve()
    session = json.loads((d / "session.json").read_text()) if (d / "session.json").is_file() else {}
    eis = str(session.get("eis_mode"))
    if sheets is None:
        sheets = contact_sheets(d) if (d / "review_work" / "screening.csv").is_file() else {"sheets": 0, "candidates": 0}
    target = Path(out_csv) if out_csv else d / "prelabels.csv"
    scope = "" if only is None else f"""
CHUNK TASK: label ONLY the {sum(1 for _ in open(only)) - 1} frame_ids listed in {only} (one per line after
the header). Other frames are handled by other agents; do not label them. Contact-sheet tiles
outside your list are not yours.
"""
    off_rule = ""
    if eis in ("N/A", "None") or (isinstance(session.get("zfov_deg"), (int, float)) and session["zfov_deg"] > 145):
        off_rule = """
This is an EIS-OFF session (ZFOV 148): the black corners of every frame lie OUTSIDE the lens
image circle. NEVER place a point there; a clicker can only be inside the bright circle.
"""
    text = f"""User-authorized visual clicker PRE-LABEL task ({model}, {effort}). A human confirms
every row afterwards in a review UI, so consistency and speed matter more than prose.
Do not spawn other agents.

Allowed inputs ONLY: {d}/frames.csv, the previews {d}/review_work/previews/<frame_id>.jpg
(1352x760: multiply coordinates by 2), the original PNGs in the frames.csv image_path column
(2704x1520) or crops of them, {d}/review_work/screening.csv and the contact sheets in
{d}/review_work/contact_sheets/. Never open events.csv, estimates, sync, session, split,
predictions, fits or any calibration output: acoustic information must not reach the labels.

Target: the CENTER OF THE CLICKER HOUSING (small blue handheld clicker, red button, cord),
the same landmark in every frame, with an uncertainty radius (original pixels) covering where
the housing centre can be. Never substitute the hand, swimmer, hydrophone or cord alone.
Several candidates or a mostly hidden housing: visibility=uncertain with a radius covering the
plausible positions, or occluded/absent without coordinates.{off_rule}
visibility: visible (housing clearly identified), uncertain (best estimate with radius),
occluded (present but hidden; no coordinates), absent (not in view; no coordinates).
medium: underwater; air for deck/out-of-water scenes; mixed when the housing is at or across
the water surface; unknown otherwise.

Auto-absent candidates ({sheets['candidates']} frames, flagged by a background-difference screen,
NOT ground truth) are tiled in {sheets['sheets']} labelled contact sheets
(review_work/contact_sheets/*.jpg; index.csv maps sheet+tile to frame_id). Give them a quick
pass: where a tile clearly shows an empty pool (no person, no clicker), you may write
visibility=absent for it from the sheet with note "sheet NN tile TT". Open the preview or PNG
for any tile that shows a person, a hand or anything clicker-like, and label it normally.
All other frames: look at each preview, and open the PNG/crops when the clicker is small,
blurred or near an edge.

{scope}Write ONLY {target} (save progress atomically every ~20 rows; resume an existing
file), one row per frame_id {"of frames.csv" if only is None else "in your list"}, header:
frame_id,x,y,visibility,medium,uncertainty_px,note,annotator
x,y: zero-origin ORIGINAL 2704x1520 pixels (x right, y down); uncertainty_px: positive radius
when x,y are given; annotator: {model}; notes under 12 words.
Do NOT write annotations.csv and do not seal: the human confirmation step does that.
When every frame has a row, send {parent} a message beginning DONE: with the counts per
visibility and per medium, and the elapsed time.
"""
    if not write:
        return text
    out = d / "review_work" / "terra_prelabel_prompt.txt"
    atomic_write(out, text)
    return {"prompt": str(out), "frames": len(read_csv(d / "frames.csv")), "contact_sheets": sheets}


PRELABEL_FIELDS = ("frame_id", "x", "y", "visibility", "medium", "uncertainty_px", "note", "annotator")


def _prelabel_rows(path):
    """Complete, well-formed rows of a (possibly partial) prelabel file."""
    if not Path(path).is_file():
        return {}
    good = {}
    for r in read_csv(Path(path)):
        if r.get("visibility") in VISIBILITY and r.get("frame_id"):
            good[r["frame_id"]] = r
    return good


REVIEW_SCOPE_FILE_2 = "review_scope.json"
SCOPE_ANNOTATOR_2 = "scope:outside-review"


def review_scope_2(session_dir):
    """The frame_ids to pre-mark and review (calibrate_rig option review_scope, T29 phase 2), or None = every frame.
    <session>/review_scope.json binds frames.csv by its hash; frames outside it are sealed as `excluded` (no marks)."""
    p = Path(session_dir) / REVIEW_SCOPE_FILE_2
    if not p.is_file():
        return None
    sc = json.loads(p.read_text(encoding="utf-8"))
    if sc.get("frames_sha256") != sha(Path(session_dir) / "frames.csv"):
        raise SystemExit("review_scope.json belongs to a different frames.csv")
    return set(sc["frame_ids"])


PREVIOUS_ANNOTATOR_2 = "previous-review"


def previous_marks_2(session_dir, previous_dirs, max_gap_s=0.3):
    """T29 v4: pre-marks (prelabels.csv) from earlier FINISHED reviews of the same videos, e.g. when a session is prepared
    again with another sync or picture delay and other pictures are chosen. For every frame to review (the review scope):
    (1) the same picture (same video, same frame index) was marked before: that mark; (2) else the clicker was marked
    visible in the pictures just before and after it (same video, at most `max_gap_s` apart): the position in between;
    (3) else the earlier mark of the same click (its picture was taken at another time, so the clicker may have moved).
    Only human marks are used. The note says which, so the person checks each one. Never overwrites prelabels.csv.
    Returns {"n_frames", "same_picture", "between_pictures", "same_click", "none", "sources"} or None."""
    d = Path(session_dir)
    target = d / "prelabels.csv"
    if target.is_file() or not (d / "frames.csv").is_file():
        return None
    scope = review_scope_2(d)
    frames = [f for f in read_csv(d / "frames.csv") if scope is None or f["frame_id"] in scope]
    if any(not f.get("video_file") or f.get("frame_index") in (None, "") for f in frames):
        return None                       # not a frames.csv of preparation
    events = read_csv(d / "events.csv") if (d / "events.csv").is_file() else []
    by_key, by_video, by_event = {}, {}, {}
    sources = []
    for p in previous_dirs:
        p = Path(p)
        if not (p / "human_confirmation.json").is_file() or not (p / "annotations.csv").is_file():
            continue
        sources.append(str(p))
        pf = {f["frame_id"]: f for f in read_csv(p / "frames.csv") if f.get("video_file") and f.get("frame_index") not in (None, "")}
        for a in read_csv(p / "annotations.csv"):
            f = pf.get(a["frame_id"])
            if f is None or not str(a.get("annotator", "")).startswith("human:"):
                continue
            mark = {"x": a.get("x", ""), "y": a.get("y", ""), "visibility": a["visibility"], "medium": a.get("medium") or "underwater",
                    "uncertainty_px": a.get("uncertainty_px", ""), "t": float(f["frame_pts_s"]), "by": a["annotator"]}
            key = (str(Path(f["video_file"]).resolve()), int(f["frame_index"]))
            by_key.setdefault(key, mark)
            if a["visibility"] == "visible":
                by_video.setdefault(key[0], []).append(mark)
        for e in (read_csv(p / "events.csv") if (p / "events.csv").is_file() else []):
            f = pf.get(e.get("frame_id"))
            if f is not None:
                key = (str(Path(f["video_file"]).resolve()), int(f["frame_index"]))
                if key in by_key:
                    by_event.setdefault(e["event_id"], (by_key[key], float(f["frame_pts_s"])))
    if not sources:
        return None
    for v in by_video.values():
        v.sort(key=lambda m: m["t"])
    ev_of = {}
    for e in events:
        if e.get("frame_id"):
            ev_of.setdefault(e["frame_id"], []).append(e["event_id"])
    rows, counts = [], {"same_picture": 0, "between_pictures": 0, "same_click": 0, "none": 0}

    def row(fid, m, x, y, note, kind):
        counts[kind] += 1
        rows.append({"frame_id": fid, "x": x, "y": y, "visibility": m["visibility"], "medium": m["medium"],
                     "uncertainty_px": m.get("uncertainty_px") or "", "note": note, "annotator": f"{PREVIOUS_ANNOTATOR_2}:{m['by']}"})

    for f in frames:
        video, idx, t = str(Path(f["video_file"]).resolve()), int(f["frame_index"]), float(f["frame_pts_s"])
        m = by_key.get((video, idx))
        if m is not None:
            row(f["frame_id"], m, m["x"], m["y"], "your earlier mark of this same picture: check it", "same_picture")
            continue
        track = by_video.get(video, [])
        before = [q for q in track if q["t"] < t]
        after = [q for q in track if q["t"] > t]
        if before and after and after[0]["t"] - before[-1]["t"] <= max_gap_s:
            a, b = before[-1], after[0]
            w = (t - a["t"]) / (b["t"] - a["t"])
            x = (1 - w) * float(a["x"]) + w * float(b["x"])
            y = (1 - w) * float(a["y"]) + w * float(b["y"])
            row(f["frame_id"], a, round(x, 2), round(y, 2), f"between your earlier marks of the pictures {round(1000 * (t - a['t']))} ms "
                f"before and {round(1000 * (b['t'] - t))} ms after: check it", "between_pictures")
            continue
        hit = next((by_event[e] for e in ev_of.get(f["frame_id"], []) if e in by_event), None)
        if hit is not None:
            m, t0 = hit
            row(f["frame_id"], m, m["x"], m["y"], f"your earlier mark of this click, on a picture {round(1000 * (t - t0))} ms earlier "
                "(the clicker may have moved): check it", "same_click")
            continue
        counts["none"] += 1
    write_csv(target, rows, PRELABEL_FIELDS)
    return {"n_frames": len(frames), **counts, "sources": sources}


def _scoped_rows_2(frames, scope, state):
    """(frames to decide, annotation rows of the frames outside the scope: excluded, no coordinates)."""
    if scope is None:
        return frames, []
    rows = [{"frame_id": f["frame_id"], "x": "", "y": "", "visibility": "excluded", "medium": "unknown", "uncertainty_px": "",
             "note": "outside the review scope (its clicks fail the gate or have no single frame)", "annotator": SCOPE_ANNOTATOR_2}
            for f in frames if f["frame_id"] not in scope]
    return [f for f in frames if f["frame_id"] in scope], rows


def terra_chunks(session_dir, size=60, parent="the parent"):
    """Split the frames not yet in prelabels.csv into disjoint chunk lists with their own
    prompts and output files (review_work/terra_chunks/), for parallel Terra agents."""
    d = Path(session_dir).resolve()
    done = set(_prelabel_rows(d / "prelabels.csv"))
    cdir = d / "review_work" / "terra_chunks"
    cdir.mkdir(parents=True, exist_ok=True)
    for prior in cdir.glob("prelabels_chunk_*.csv"):
        done |= set(_prelabel_rows(prior))
    scope = review_scope_2(d)
    todo = [f["frame_id"] for f in read_csv(d / "frames.csv") if f["frame_id"] not in done and (scope is None or f["frame_id"] in scope)]
    sheets = {"sheets": len(list((d / "review_work" / "contact_sheets").glob("*.jpg"))),
              "candidates": sum(1 for r in read_csv(d / "review_work" / "screening.csv") if r["auto_absent_candidate"] == "true")}
    start = 1 + max([int(p.stem.split("_")[-1]) for p in cdir.glob("chunk_*.txt")] or [0])
    chunks = []
    for k in range(0, len(todo), size):
        n = start + k // size
        lst = cdir / f"chunk_{n:02d}.txt"
        atomic_write(lst, "frame_id\n" + "\n".join(todo[k:k + size]) + "\n")
        out = cdir / f"prelabels_chunk_{n:02d}.csv"
        text = terra_prompt(d, parent, only=lst, out_csv=out, sheets=sheets, write=False)
        prompt = cdir / f"prompt_chunk_{n:02d}.txt"
        atomic_write(prompt, text)
        chunks.append({"chunk": n, "frames": len(todo[k:k + size]), "list": str(lst), "out": str(out), "prompt": str(prompt)})
    return {"already_labelled": len(done), "remaining": len(todo), "chunks": chunks}


def merge_prelabels(session_dir):
    """Merge prelabels.csv and every chunk file into prelabels.csv. A frame labelled twice
    with different content is an error; the merge never invents rows."""
    d = Path(session_dir).resolve()
    sources = [d / "prelabels.csv"] + sorted((d / "review_work" / "terra_chunks").glob("prelabels_chunk_*.csv"))
    merged, conflicts = {}, []
    for src in sources:
        for fid, r in _prelabel_rows(src).items():
            row = {k: r.get(k, "") for k in PRELABEL_FIELDS}
            if fid in merged and merged[fid] != row:
                conflicts.append(fid)
            merged.setdefault(fid, row)
    if conflicts:
        raise SystemExit(f"conflicting prelabels for {len(conflicts)} frames, e.g. {conflicts[:3]}")
    frames = [f["frame_id"] for f in read_csv(d / "frames.csv")]
    extra = set(merged) - set(frames)
    if extra:
        raise SystemExit(f"prelabels for unknown frames: {sorted(extra)[:3]}")
    write_csv(d / "prelabels.csv", [merged[f] for f in frames if f in merged], PRELABEL_FIELDS)
    counts = {}
    for r in merged.values():
        counts[r["visibility"]] = counts.get(r["visibility"], 0) + 1
    return {"frames": len(frames), "labelled": len(merged), "missing": len(frames) - len(merged), "counts": counts,
            "sources": [str(s) for s in sources if s.is_file()]}


# ------------------------------------------------------------------ review UI

def _items(d: Path):
    scope = review_scope_2(d)
    frames = [f for f in read_csv(d / "frames.csv") if scope is None or f["frame_id"] in scope]
    events = read_csv(d / "events.csv") if (d / "events.csv").is_file() else []
    by_frame = {}
    for e in events:
        if e.get("frame_id"):
            by_frame.setdefault(e["frame_id"], []).append(e)
    pre = {r["frame_id"]: r for r in read_csv(d / "prelabels.csv")} if (d / "prelabels.csv").is_file() else {}
    scr = {r["frame_id"]: r for r in read_csv(d / "review_work" / "screening.csv")} \
        if (d / "review_work" / "screening.csv").is_file() else {}
    cross = {}
    parent = d.parent
    if (parent / "cross_device_matches.csv").is_file():
        for r in read_csv(parent / "cross_device_matches.csv"):
            cross[r["event_id_a"]] = r["event_id_b"]
            cross[r["event_id_b"]] = r["event_id_a"]
    items = []
    for f in frames:
        p = pre.get(f["frame_id"], {})
        s = scr.get(f["frame_id"], {})
        evs = by_frame.get(f["frame_id"], [])
        items.append({"frame_id": f["frame_id"], "width": int(f["width"]), "height": int(f["height"]),
                      "pts": f.get("frame_pts_s"), "video": Path(f["video_file"]).name,
                      "events": [e["event_id"] for e in evs],
                      "sync": sorted({e.get("sync_status", "") for e in evs}),
                      "other_rig": sorted({cross[e["event_id"]] for e in evs if e["event_id"] in cross}),
                      "pre": {"x": number(p.get("x")), "y": number(p.get("y")), "vis": p.get("visibility") or None,
                              "medium": p.get("medium") if p.get("medium") in MEDIA else None,
                              "r": number(p.get("uncertainty_px")), "note": p.get("note", ""),
                              "by": p.get("annotator", "")} if p else None,
                      "auto_absent": s.get("auto_absent_candidate") == "true",
                      "has_preview": bool(s.get("preview")) and Path(s.get("preview", "")).is_file()})
    # auto-absent candidates last, otherwise chronological (frames.csv order)
    items.sort(key=lambda it: it["auto_absent"])
    return items


def _state_path(d: Path) -> Path:
    return d / "review_work" / "review_state.json"


def _load_state(d: Path) -> dict:
    p = _state_path(d)
    if p.is_file():
        return json.loads(p.read_text())
    return {"schema": "clicker-review-state-v1", "frames_sha256": sha(d / "frames.csv"), "decisions": {}}


PAGE = r"""<!doctype html><html><head><meta charset="utf-8"><title>Clicker confirm</title>
<style>
:root{--bg:#111;--fg:#eee;--mut:#9aa;--acc:#3ddc84;--pre:#ffbf32;--bad:#ff5a5a}
body{margin:0;background:var(--bg);color:var(--fg);font:13px system-ui,sans-serif;display:flex;height:100vh}
#main{flex:1;position:relative;overflow:hidden}#side{width:380px;padding:8px;box-sizing:border-box;overflow:auto;border-left:1px solid #333}
canvas{display:block}#zoom{border:1px solid #444;margin-top:6px}
.k{display:inline-block;border:1px solid #555;border-radius:3px;padding:0 4px;margin:1px;font-family:monospace}
.row{margin:3px 0}.mut{color:var(--mut)}.big{font-size:18px;font-weight:600}
#bar{height:6px;background:#333;margin:6px 0}#bar>div{height:6px;background:var(--acc)}
.v-visible{color:var(--acc)}.v-uncertain{color:var(--pre)}.v-absent,.v-occluded{color:var(--bad)}
</style></head><body><div id="main"><canvas id="cv"></canvas></div><div id="side">
<div class="big" id="title"></div><div id="bar"><div id="prog"></div></div><div id="info"></div>
<canvas id="zoom" width="360" height="360"></canvas>
<div class="row mut" id="msg"></div>
<div class="row"><span class="k">Enter</span>/<span class="k">a</span> accept visible
<span class="k">u</span> uncertain <span class="k">x</span> absent <span class="k">o</span> occluded</div>
<div class="row"><span class="k">←↑→↓</span> nudge 1px (<span class="k">Shift</span> 10px) · click image/zoom to place · <b>drag</b>: press at centre, release at edge = radius</div>
<div class="row"><span class="k">[</span><span class="k">]</span> radius ∓ (Shift ×5) · <span class="k">m</span> medium <span class="mut">(optional: only a note, not used for fitting; marking the clicker is all that matters)</span></div>
<div class="row"><span class="k">n</span>/<span class="k">p</span> next/prev · <span class="k">g</span> first undecided · <span class="k">z</span> undo · <span class="k">f</span> filter</div>
<div class="row"><span class="k">B</span> twice: mark all auto-absent undecided frames absent</div>
<div class="row"><span class="k">+</span>/<span class="k">-</span> zoom factor</div>
</div><script>
const S={items:[],dec:{},i:0,pt:null,r:25,med:'underwater',filter:'all',zf:4,undo:[],bArm:0,img:null,full:null};
const cv=document.getElementById('cv'),cx=cv.getContext('2d'),zm=document.getElementById('zoom'),zx=zm.getContext('2d');
const cache=new Map();
function img(src){if(cache.has(src))return cache.get(src);const im=new Image();im.src=src;cache.set(src,im);if(cache.size>40){cache.delete(cache.keys().next().value)}return im}
async function load(){const r=await fetch('api/items');const j=await r.json();S.items=j.items;S.dec=j.state.decisions||{};S.reviewer=j.reviewer;goto(firstUndecided());}
function view(){if(S.filter==='all')return S.items.map((_,k)=>k);return S.items.map((it,k)=>[it,k]).filter(([it,k])=>S.filter==='undecided'?!S.dec[it.frame_id]:S.filter==='auto'?it.auto_absent:(S.dec[it.frame_id]&&it.pre&&S.dec[it.frame_id].vis!==it.pre.vis)).map(([_,k])=>k)}
function firstUndecided(){const k=S.items.findIndex(it=>!S.dec[it.frame_id]);return k<0?0:k}
function goto(k){if(!S.items.length)return;S.i=Math.max(0,Math.min(S.items.length-1,k));const it=S.items[S.i],d=S.dec[it.frame_id];
 if(d&&d.x!=null){S.pt=[d.x,d.y];S.r=d.r||S.r;S.med=d.medium||S.med}else if(it.pre&&it.pre.x!=null){S.pt=[it.pre.x,it.pre.y];S.r=it.pre.r||25}else{S.pt=null}
 if(d)S.med=d.medium||S.med;else if(it.pre&&it.pre.medium)S.med=it.pre.medium;
 S.img=img((it.has_preview?'preview/':'full/')+encodeURIComponent(it.frame_id));S.full=img('full/'+encodeURIComponent(it.frame_id));
 for(let q=1;q<=3;q++){const n=S.items[S.i+q];if(n){img((n.has_preview?'preview/':'full/')+encodeURIComponent(n.frame_id));img('full/'+encodeURIComponent(n.frame_id))}}
 S.img.onload=draw;S.full.onload=draw;draw()}
function geom(){const it=S.items[S.i];const W=cv.parentElement.clientWidth,H=cv.parentElement.clientHeight;if(cv.width!==W)cv.width=W;if(cv.height!==H)cv.height=H;const s=Math.min(W/it.width,H/it.height);return{s,ox:(W-it.width*s)/2,oy:(H-it.height*s)/2,it}}
function draw(fast){const g=geom(),it=g.it;cx.fillStyle='#000';cx.fillRect(0,0,cv.width,cv.height);
 if(S.img.complete&&S.img.naturalWidth)cx.drawImage(S.img,g.ox,g.oy,it.width*g.s,it.height*g.s);
 const P=(x,y)=>[g.ox+x*g.s,g.oy+y*g.s];
 if(it.pre&&it.pre.x!=null){const[a,b]=P(it.pre.x,it.pre.y);cx.strokeStyle='#ffbf32';cx.lineWidth=1.5;cx.beginPath();cx.arc(a,b,Math.max(3,(it.pre.r||10)*g.s),0,7);cx.stroke()}
 if(S.pt){const[a,b]=P(S.pt[0],S.pt[1]);cx.strokeStyle='#3ddc84';cx.lineWidth=2;cx.beginPath();cx.arc(a,b,Math.max(3,S.r*g.s),0,7);cx.moveTo(a-8,b);cx.lineTo(a+8,b);cx.moveTo(a,b-8);cx.lineTo(a,b+8);cx.stroke()}
 drawZoom();if(!fast)info()}
function drawZoom(){const it=S.items[S.i];zx.fillStyle='#000';zx.fillRect(0,0,360,360);const c=S.pt||(it.pre&&it.pre.x!=null?[it.pre.x,it.pre.y]:[it.width/2,it.height/2]);const half=180/S.zf;
 const src=(S.full.complete&&S.full.naturalWidth)?S.full:S.img;const k=src.naturalWidth?src.naturalWidth/it.width:1;
 if(src.naturalWidth){zx.imageSmoothingEnabled=false;zx.drawImage(src,(c[0]-half)*k,(c[1]-half)*k,2*half*k,2*half*k,0,0,360,360)}
 const Z=(x,y)=>[(x-c[0]+half)*S.zf,(y-c[1]+half)*S.zf];
 if(it.pre&&it.pre.x!=null){const[a,b]=Z(it.pre.x,it.pre.y);zx.strokeStyle='#ffbf32';zx.beginPath();zx.arc(a,b,(it.pre.r||10)*S.zf,0,7);zx.stroke()}
 if(S.pt){const[a,b]=Z(S.pt[0],S.pt[1]);zx.strokeStyle='#3ddc84';zx.lineWidth=1.5;zx.beginPath();zx.arc(a,b,S.r*S.zf,0,7);zx.moveTo(a-10,b);zx.lineTo(a+10,b);zx.moveTo(a,b-10);zx.lineTo(a,b+10);zx.stroke()}
 S.zc=c;S.zh=half}
function info(){const it=S.items[S.i],d=S.dec[it.frame_id];const n=Object.keys(S.dec).length;
 document.getElementById('title').textContent=`${S.i+1}/${S.items.length} · ${n} decided · filter ${S.filter}`;
 document.getElementById('prog').style.width=(100*n/S.items.length)+'%';
 const p=it.pre;document.getElementById('info').innerHTML=
 `<div class=row>${it.frame_id}</div><div class="row mut">${it.video} pts ${it.pts} · sync ${it.sync.join(',')}</div>
 <div class="row mut">events ${it.events.join(', ')}${it.other_rig.length?' · other rig: '+it.other_rig.join(', '):' · other rig: none'}</div>
 <div class=row>prelabel: ${p?`<span class="v-${p.vis}">${p.vis}</span> ${p.x!=null?Math.round(p.x)+','+Math.round(p.y)+' r'+p.r:''} <span class=mut>${p.note||''}</span>`:'<span class=mut>none</span>'}</div>
 <div class=row>${it.auto_absent?'<b style="color:#ff5a5a">auto-absent candidate</b>':''}</div>
 <div class=row>decision: ${d?`<span class="v-${d.vis}">${d.vis}</span> ${d.x!=null?Math.round(d.x)+','+Math.round(d.y)+' r'+d.r:''} <span class=mut>medium ${d.medium||'-'} (note only)</span>`:'<span class=mut>undecided</span>'}</div>
 <div class=row>current: ${S.pt?S.pt.map(v=>v.toFixed(1)).join(','):'no point'} r${S.r} · ${S.med} · zoom ${S.zf}×</div>`}
let saveTimer=null;function save(){clearTimeout(saveTimer);saveTimer=setTimeout(async()=>{try{const r=await fetch('api/save',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({decisions:S.dec})});document.getElementById('msg').textContent=r.ok?'saved '+new Date().toLocaleTimeString():'SAVE FAILED '+r.status}catch(e){document.getElementById('msg').textContent='SAVE FAILED '+e}},150);try{localStorage.setItem('clicker-review',JSON.stringify(S.dec))}catch(e){}}
function decide(vis){const it=S.items[S.i];const needPt=(vis==='visible'||vis==='uncertain');if(needPt&&!S.pt){msg('place the point first (click)');return}
 S.undo.push([it.frame_id,S.dec[it.frame_id]]);S.dec[it.frame_id]={vis,x:needPt?S.pt[0]:null,y:needPt?S.pt[1]:null,r:needPt?S.r:null,medium:S.med,t:new Date().toISOString(),pre:it.pre?it.pre.vis:null};save();next()}
function next(){const v=view();const k=v.find(k=>k>S.i);goto(k===undefined?S.i:k)}
function prev(){const v=view().filter(k=>k<S.i);goto(v.length?v[v.length-1]:S.i)}
function msg(t){document.getElementById('msg').textContent=t}
function place(e,isZoom){const it=S.items[S.i];if(isZoom){const b=zm.getBoundingClientRect();S.pt=[S.zc[0]-S.zh+(e.clientX-b.left)/S.zf,S.zc[1]-S.zh+(e.clientY-b.top)/S.zf]}else{const g=geom(),b=cv.getBoundingClientRect();S.pt=[(e.clientX-b.left-g.ox)/g.s,(e.clientY-b.top-g.oy)/g.s]}
 S.pt=[Math.max(0,Math.min(it.width-0.01,S.pt[0])),Math.max(0,Math.min(it.height-0.01,S.pt[1]))];draw()}
function imgXY(e,isZoom){if(isZoom){const b=zm.getBoundingClientRect();return[S.zc[0]-S.zh+(e.clientX-b.left)/S.zf,S.zc[1]-S.zh+(e.clientY-b.top)/S.zf]}const g=geom(),b=cv.getBoundingClientRect();return[(e.clientX-b.left-g.ox)/g.s,(e.clientY-b.top-g.oy)/g.s]}
function dragTo(e){if(!S.drag||!S.pt)return;const[x,y]=imgXY(e,S.drag.z);const d=Math.hypot(x-S.pt[0],y-S.pt[1]);const minpx=S.drag.z?2/S.zf:3/geom().s;if(d>=minpx||S.drag.moved){S.drag.moved=true;S.r=Math.max(2,Math.round(d*10)/10);if(!S.raf)S.raf=requestAnimationFrame(()=>{S.raf=0;draw(true)})}}
function startDrag(e,isZoom){if(e.button!==0)return;e.preventDefault();place(e,isZoom);if(isZoom)S.drag={z:true,zc:S.zc.slice(),zh:S.zh,moved:false,r0:S.r};else S.drag={z:false,moved:false,r0:S.r}}
cv.addEventListener('mousedown',e=>startDrag(e,false));zm.addEventListener('mousedown',e=>startDrag(e,true));
window.addEventListener('mousemove',e=>{if(S.drag){if(S.drag.z){S.zc=S.drag.zc;S.zh=S.drag.zh}dragTo(e)}});
window.addEventListener('mouseup',e=>{if(S.drag){if(S.drag.z){S.zc=S.drag.zc;S.zh=S.drag.zh}const[x,y]=imgXY(e,S.drag.z);const minpx=S.drag.z?2/S.zf:3/geom().s;
 if(S.pt&&Math.hypot(x-S.pt[0],y-S.pt[1])<minpx){S.r=S.drag.r0}else dragTo(e);S.drag=null;draw()}});
window.addEventListener('resize',()=>{if(!S.items.length)return;draw()});
window.addEventListener('keydown',e=>{const k=e.key,st=e.shiftKey?10:1;if(k!=='B')S.bArm=0;
 if(k==='Enter'||k==='a'||k===' '){e.preventDefault();const it=S.items[S.i];if(!S.pt&&it.pre&&(it.pre.vis==='absent'||it.pre.vis==='occluded'))decide(it.pre.vis);else decide('visible')}
 else if(k==='u')decide('uncertain');else if(k==='x')decide('absent');else if(k==='o')decide('occluded');
 else if(k.startsWith('Arrow')){e.preventDefault();if(!S.pt){const it=S.items[S.i];S.pt=[it.width/2,it.height/2]}const d={ArrowLeft:[-st,0],ArrowRight:[st,0],ArrowUp:[0,-st],ArrowDown:[0,st]}[k];S.pt=[S.pt[0]+d[0],S.pt[1]+d[1]];draw()}
 else if(k==='['||k==='{'){S.r=Math.max(2,S.r-(e.shiftKey?5:1));draw()}else if(k===']'||k==='}'){S.r=S.r+(e.shiftKey?5:1);draw()}
 else if(k==='m'){S.med=['underwater','air','mixed','unknown'][(['underwater','air','mixed','unknown'].indexOf(S.med)+1)%4];draw()}
 else if(k==='n')next();else if(k==='p')prev();else if(k==='g')goto(firstUndecided());
 else if(k==='z'){const u=S.undo.pop();if(u){if(u[1])S.dec[u[0]]=u[1];else delete S.dec[u[0]];save();goto(S.items.findIndex(it=>it.frame_id===u[0]))}}
 else if(k==='f'){S.filter={all:'undecided',undecided:'auto',auto:'changed',changed:'all'}[S.filter];msg('filter '+S.filter);draw()}
 else if(k==='+'||k==='='){S.zf=Math.min(12,S.zf+1);draw()}else if(k==='-'){S.zf=Math.max(1,S.zf-1);draw()}
 else if(k==='B'){S.bArm++;if(S.bArm===1)msg('press B again to mark every undecided auto-absent frame absent');else{let c=0;for(const it of S.items){if(it.auto_absent&&!S.dec[it.frame_id]){S.dec[it.frame_id]={vis:'absent',x:null,y:null,r:null,medium:S.med,t:new Date().toISOString(),pre:it.pre?it.pre.vis:null,bulk:true};c++}}S.bArm=0;save();msg(c+' auto-absent frames marked absent');draw()}}
});
load();
</script></body></html>"""


class ReviewHandler(http.server.BaseHTTPRequestHandler):
    session: Path = None
    reviewer: str = ""
    lock = threading.Lock()

    def log_message(self, fmt, *args):
        pass

    def _send(self, code, body: bytes, ctype: str):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store" if ctype.startswith("application/json") else "max-age=3600")
        self.end_headers()
        self.wfile.write(body)

    def _frame_path(self, frame_id: str, preview: bool) -> Path | None:
        frames = {f["frame_id"]: f for f in read_csv(self.session / "frames.csv")}
        f = frames.get(frame_id)
        if f is None:
            return None
        if preview:
            p = self.session / "review_work" / "previews" / (frame_id + ".jpg")
            return p if p.is_file() else None
        return Path(f["image_path"])

    def do_GET(self):
        url = urlparse(self.path)
        if url.path in ("/", "/index.html"):
            return self._send(200, PAGE.encode(), "text/html; charset=utf-8")
        if url.path == "/api/items":
            body = {"items": _items(self.session), "state": _load_state(self.session), "reviewer": self.reviewer}
            return self._send(200, json.dumps(body).encode(), "application/json")
        for prefix, preview in (("/preview/", True), ("/full/", False)):
            if url.path.startswith(prefix):
                from urllib.parse import unquote
                p = self._frame_path(unquote(url.path[len(prefix):]), preview)
                if p is None or not p.is_file():
                    return self._send(404, b"missing", "text/plain")
                return self._send(200, p.read_bytes(), "image/jpeg" if preview else "image/png")
        self._send(404, b"not found", "text/plain")

    def do_POST(self):
        if urlparse(self.path).path != "/api/save":
            return self._send(404, b"not found", "text/plain")
        n = int(self.headers.get("Content-Length", "0"))
        payload = json.loads(self.rfile.read(n))
        ids = {f["frame_id"] for f in read_csv(self.session / "frames.csv")}
        decisions = payload.get("decisions", {})
        if not set(decisions) <= ids:
            return self._send(400, b"unknown frame ids", "text/plain")
        for d in decisions.values():
            if d.get("vis") not in VISIBILITY or d.get("medium") not in MEDIA + (None,):
                return self._send(400, b"invalid decision", "text/plain")
        with self.lock:
            state = _load_state(self.session)
            state["decisions"] = decisions
            state["reviewer"] = self.reviewer
            state["updated_utc"] = now()
            atomic_json(_state_path(self.session), state)
            with open(self.session / "review_work" / "review_log.jsonl", "a") as log:
                log.write(json.dumps({"t": now(), "n": len(decisions)}) + "\n")
        self._send(200, b'{"ok":true}', "application/json")


def review(session_dir, port, reviewer):
    d = Path(session_dir).resolve()
    (d / "review_work").mkdir(exist_ok=True)
    state = _load_state(d)
    if state.get("frames_sha256") != sha(d / "frames.csv"):
        raise SystemExit("review_state.json belongs to a different frames.csv")
    if not _state_path(d).is_file():
        atomic_json(_state_path(d), state)
    ReviewHandler.session, ReviewHandler.reviewer = d, reviewer
    server = http.server.ThreadingHTTPServer(("127.0.0.1", port), ReviewHandler)
    print(json.dumps({"url": f"http://127.0.0.1:{port}/", "session": str(d)}), flush=True)
    server.serve_forever()


# ------------------------------------------------------------------ ingest + seal

def ingest(session_dir, reviewer, python=sys.executable):
    d = Path(session_dir).resolve()
    if not (d / "split.json").is_file():
        raise SystemExit("split.json must exist before sealing (prepare_session_v2 writes it)")
    split = json.loads((d / "split.json").read_text())
    if split.get("events_sha256") != sha(d / "events.csv"):
        raise SystemExit("split.json does not bind the current events.csv")
    state = _load_state(d)
    if state.get("frames_sha256") != sha(d / "frames.csv"):
        raise SystemExit("review_state.json belongs to a different frames.csv")
    all_frames = read_csv(d / "frames.csv")
    frames, outside = _scoped_rows_2(all_frames, review_scope_2(d), state)    # T29 phase 2: review scope
    pre = {r["frame_id"]: r for r in read_csv(d / "prelabels.csv")} if (d / "prelabels.csv").is_file() else {}
    missing = [f["frame_id"] for f in frames if f["frame_id"] not in state["decisions"]]
    if missing:
        raise SystemExit(f"{len(missing)} frames are still undecided, e.g. {missing[:3]}")
    rows, counts, changed = [], {}, 0
    for f in frames:
        dec = state["decisions"][f["frame_id"]]
        p = pre.get(f["frame_id"])
        coords = dec["vis"] in ("visible", "uncertain")
        moved = None
        if p and coords and number(p.get("x")) is not None:
            moved = math.hypot(dec["x"] - float(p["x"]), dec["y"] - float(p["y"]))
        if p and (p.get("visibility") != dec["vis"] or (moved is not None and moved > 0.5)):
            changed += 1
        note = f"prelabel {p.get('visibility')}" + (f", moved {moved:.1f}px" if moved is not None else "") if p else "no prelabel"
        if dec.get("bulk"):
            note += ", bulk auto-absent"
        if dec.get("medium"):
            note += f", reviewed medium {dec['medium']} (not used)"
        rows.append({"frame_id": f["frame_id"],
                     "x": f"{dec['x']:.2f}" if coords else "", "y": f"{dec['y']:.2f}" if coords else "",
                     "visibility": dec["vis"], "medium": "underwater" if coords else "unknown",
                     "uncertainty_px": f"{dec['r']:.2f}" if coords else "", "note": note,
                     "annotator": f"human:{reviewer}" + ("+prelabel:" + p.get("annotator", "") if p else "")})
        counts[dec["vis"]] = counts.get(dec["vis"], 0) + 1
    if outside:
        order = {f["frame_id"]: k for k, f in enumerate(all_frames)}
        rows = sorted(rows + outside, key=lambda r: order[r["frame_id"]])
        counts["excluded"] = counts.get("excluded", 0) + len(outside)
    write_csv(d / "annotations.csv", rows, FIELDS)
    res = subprocess.run([python, "-I", str(REPO / "src/clicker_calibration/annotation_tools.py"), "seal", str(d)],
                         capture_output=True, text=True)
    if res.returncode != 0:
        raise SystemExit("seal failed: " + res.stderr[-2000:])
    receipt = {"schema": "clicker-human-confirmation-v1", "reviewer": reviewer, "created_utc": now(),
               "counts": counts, "changed_from_prelabel": changed, "n_frames": len(all_frames),
               **({"n_frames_in_review_scope": len(frames)} if outside else {}),
               "review_state_sha256": sha(_state_path(d)), "annotations_sha256": sha(d / "annotations.csv"),
               "prelabels_sha256": sha(d / "prelabels.csv") if (d / "prelabels.csv").is_file() else None,
               "split_sha256": sha(d / "split.json"), "seal": json.loads(res.stdout),
               "medium_policy": MEDIUM_POLICY}
    atomic_json(d / "human_confirmation.json", receipt)
    return receipt


# ------------------------------------------------------------------ portable / size-aware versions (T23 follow-ups)

def _session_sizes_2(d):
    """(width, height) of the original frames (frames.csv) and of the review previews (first existing preview JPG;
    else half size, as _preview_one makes them)."""
    frames = read_csv(Path(d) / "frames.csv")
    W, H = (int(float(frames[0]["width"])), int(float(frames[0]["height"]))) if frames else (None, None)
    pw, ph = (W // 2, H // 2) if W else (None, None)
    for f in frames[:50]:
        pv = Path(d) / "review_work" / "previews" / (f["frame_id"] + ".jpg")
        if pv.is_file():
            from PIL import Image
            with Image.open(pv) as im:
                pw, ph = im.size
            break
    return W, H, pw, ph


def _prompt_with_sizes_2(text, d):
    """Replace terra_prompt's fixed 2704x1520 / 1352x760 wording with this session's real sizes."""
    W, H, pw, ph = _session_sizes_2(d)
    if not W:
        return text
    sx, sy = W / pw, H / ph
    scale = f"multiply coordinates by {sx:g}" if abs(sx - sy) < 1e-9 else f"multiply x by {sx:g} and y by {sy:g}"
    text = text.replace("(1352x760: multiply coordinates by 2)", f"({pw}x{ph}: {scale})")
    text = text.replace("(2704x1520) or crops of them", f"({W}x{H}) or crops of them")
    return text.replace("ORIGINAL 2704x1520 pixels", f"ORIGINAL {W}x{H} pixels")


HIDDEN_HOUSING_RULE_2 = """
HIDDEN HOUSING RULE (overrides the occluded wording above): give a best-estimate housing centre
for a hidden clicker ONLY when BOTH hold in that frame:
  (a) the clicker is being used in this scene: a diver holds it and is clicking it (judge from the
      hand and arm pose and from the neighbouring frames in frame_id order where it was visible), and
  (b) the clicker lies inside the field of view: the hand that holds it is in the frame (not cut off
      at the edge, not in the black corners outside the image circle).
Then write visibility=uncertain, x,y at the most likely housing centre (in or at the holding hand),
uncertainty_px sized for THAT frame to cover the plausible positions, and a note naming the likely
hand ("hidden in right hand", "behind torso, left hand likely"). Decide the hand from the cord, the
arm pose and the neighbouring frames where it was visible.
If (a) or (b) fails: occluded (no coordinates) when the clicker is in view but no defensible estimate
exists, absent (no coordinates) when it is out of view or not in use in this scene.
"""

LOOK_RULE_2 = """
STRICT: label by LOOKING at each image yourself (your image viewer, the previews, crops of the
PNGs). No colour/component detectors, no scripts that generate coordinates, no copied coordinates,
radii or notes between frames. Mark visible only when the blue housing with its red button is
actually seen. Every row is spot-checked against the original PNGs; templated or scripted output is
rejected and redone.
"""


def _prompt_with_rules_2(text):
    """Insert HIDDEN_HOUSING_RULE_2 and LOOK_RULE_2 before the auto-absent paragraph of a terra_prompt text."""
    if "HIDDEN HOUSING RULE" in text:
        return text
    key = "\nAuto-absent candidates ("
    return text.replace(key, HIDDEN_HOUSING_RULE_2 + LOOK_RULE_2 + key, 1) if key in text else text + HIDDEN_HOUSING_RULE_2 + LOOK_RULE_2


def terra_prompt_2(session_dir, parent="the parent", only=None, out_csv=None, sheets=None, write=True, model="gpt-6.1-terra", effort="high"):
    """terra_prompt with the frame and preview sizes read from the session (any camera resolution), plus the
    hidden-housing best-estimate rule and the look-at-every-image rule."""
    d = Path(session_dir).resolve()
    text = _prompt_with_rules_2(_prompt_with_sizes_2(terra_prompt(d, parent, only=only, out_csv=out_csv, sheets=sheets, write=False, model=model, effort=effort), d))
    if not write:
        return text
    out = d / "review_work" / "terra_prelabel_prompt.txt"
    atomic_write(out, text)
    return {"prompt": str(out), "frames": len(read_csv(d / "frames.csv")), "sizes": _session_sizes_2(d)}


def terra_chunks_2(session_dir, size=60, parent="the parent"):
    """terra_chunks with every chunk prompt rewritten for this session's real frame and preview sizes."""
    d = Path(session_dir).resolve()
    res = terra_chunks(d, size, parent)
    for c in res["chunks"]:
        atomic_write(Path(c["prompt"]), _prompt_with_rules_2(_prompt_with_sizes_2(Path(c["prompt"]).read_text(), d)))
    return res


def _seal_command_2(python, d):
    """The seal child process, UTF-8 on every OS: with -I, Python ignores PYTHONUTF8, so -X utf8 is passed."""
    return [python, "-X", "utf8", "-I", str(REPO / "src" / "clicker_calibration" / "annotation_tools.py"), "seal", str(d)]


def ingest_2(session_dir, reviewer, python=sys.executable):
    """ingest with a portable seal child (-X utf8, output decoded as UTF-8). Same checks, rows and receipt."""
    d = Path(session_dir).resolve()
    if not (d / "split.json").is_file():
        raise SystemExit("split.json must exist before sealing (prepare_session_v2 writes it)")
    split = json.loads((d / "split.json").read_text(encoding="utf-8"))
    if split.get("events_sha256") != sha(d / "events.csv"):
        raise SystemExit("split.json does not bind the current events.csv")
    state = _load_state(d)
    if state.get("frames_sha256") != sha(d / "frames.csv"):
        raise SystemExit("review_state.json belongs to a different frames.csv")
    all_frames = read_csv(d / "frames.csv")
    frames, outside = _scoped_rows_2(all_frames, review_scope_2(d), state)    # T29 phase 2: review scope
    pre = {r["frame_id"]: r for r in read_csv(d / "prelabels.csv")} if (d / "prelabels.csv").is_file() else {}
    missing = [f["frame_id"] for f in frames if f["frame_id"] not in state["decisions"]]
    if missing:
        raise SystemExit(f"{len(missing)} frames are still undecided, e.g. {missing[:3]}")
    rows, counts, changed = [], {}, 0
    for f in frames:
        dec = state["decisions"][f["frame_id"]]
        p = pre.get(f["frame_id"])
        coords = dec["vis"] in ("visible", "uncertain")
        moved = None
        if p and coords and number(p.get("x")) is not None:
            moved = math.hypot(dec["x"] - float(p["x"]), dec["y"] - float(p["y"]))
        if p and (p.get("visibility") != dec["vis"] or (moved is not None and moved > 0.5)):
            changed += 1
        note = f"prelabel {p.get('visibility')}" + (f", moved {moved:.1f}px" if moved is not None else "") if p else "no prelabel"
        if dec.get("bulk"):
            note += ", bulk auto-absent"
        if dec.get("medium"):
            note += f", reviewed medium {dec['medium']} (not used)"
        rows.append({"frame_id": f["frame_id"],
                     "x": f"{dec['x']:.2f}" if coords else "", "y": f"{dec['y']:.2f}" if coords else "",
                     "visibility": dec["vis"], "medium": "underwater" if coords else "unknown",
                     "uncertainty_px": f"{dec['r']:.2f}" if coords else "", "note": note,
                     "annotator": f"human:{reviewer}" + ("+prelabel:" + p.get("annotator", "") if p else "")})
        counts[dec["vis"]] = counts.get(dec["vis"], 0) + 1
    if outside:
        order = {f["frame_id"]: k for k, f in enumerate(all_frames)}
        rows = sorted(rows + outside, key=lambda r: order[r["frame_id"]])
        counts["excluded"] = counts.get("excluded", 0) + len(outside)
    write_csv(d / "annotations.csv", rows, FIELDS)
    res = subprocess.run(_seal_command_2(python, d), capture_output=True, text=True, encoding="utf-8", errors="replace")
    if res.returncode != 0:
        raise SystemExit("seal failed: " + res.stderr[-2000:])
    receipt = {"schema": "clicker-human-confirmation-v1", "reviewer": reviewer, "created_utc": now(),
               "counts": counts, "changed_from_prelabel": changed, "n_frames": len(all_frames),
               **({"n_frames_in_review_scope": len(frames)} if outside else {}),
               "review_state_sha256": sha(_state_path(d)), "annotations_sha256": sha(d / "annotations.csv"),
               "prelabels_sha256": sha(d / "prelabels.csv") if (d / "prelabels.csv").is_file() else None,
               "split_sha256": sha(d / "split.json"), "seal": json.loads(res.stdout),
               "medium_policy": MEDIUM_POLICY}
    atomic_json(d / "human_confirmation.json", receipt)
    return receipt


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("lens"); a.add_argument("files", nargs="+"); a.add_argument("--out", required=True)
    a.add_argument("--orientation-dir", required=True)
    a = sub.add_parser("iori"); a.add_argument("--events", required=True); a.add_argument("--orientation-dir", required=True)
    a.add_argument("--out", required=True)
    a = sub.add_parser("previews"); a.add_argument("session_dir"); a.add_argument("--workers", type=int)
    a.add_argument("--min-blob-px", type=int, default=300)
    a = sub.add_parser("terra-prompt"); a.add_argument("session_dir"); a.add_argument("--parent", default="the parent")
    a.add_argument("--model", default="gpt-6.1-terra"); a.add_argument("--effort", default="high")
    a = sub.add_parser("terra-chunks"); a.add_argument("session_dir"); a.add_argument("--size", type=int, default=60)
    a.add_argument("--parent", default="the parent")
    a = sub.add_parser("merge-prelabels"); a.add_argument("session_dir")
    a = sub.add_parser("review"); a.add_argument("session_dir"); a.add_argument("--port", type=int, default=5566)
    a.add_argument("--reviewer", default=None, help="default: <local datetime>@<hostname>")
    a = sub.add_parser("ingest"); a.add_argument("session_dir"); a.add_argument("--reviewer", required=True)
    args = ap.parse_args(argv)
    if args.cmd == "lens":
        out = lens(args.files, args.out, args.orientation_dir)
    elif args.cmd == "iori":
        out = iori(args.events, args.orientation_dir, args.out)
    elif args.cmd == "previews":
        out = previews(args.session_dir, args.workers, args.min_blob_px)
    elif args.cmd == "terra-prompt":
        out = terra_prompt_2(args.session_dir, args.parent, model=args.model, effort=args.effort)
    elif args.cmd == "terra-chunks":
        out = terra_chunks_2(args.session_dir, args.size, args.parent)
    elif args.cmd == "merge-prelabels":
        out = merge_prelabels(args.session_dir)
    elif args.cmd == "review":
        if not args.reviewer:
            import datetime, socket
            args.reviewer = f"{datetime.datetime.now().strftime('%Y%m%dT%H%M%S')}@{socket.gethostname()}"
        return review(args.session_dir, args.port, args.reviewer)
    else:
        out = ingest_2(args.session_dir, args.reviewer)
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
