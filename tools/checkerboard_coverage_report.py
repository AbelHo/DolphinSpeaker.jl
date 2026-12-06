#!/usr/bin/env python3
"""Checkerboard coverage report: STEP 1 before any lens calibration.

Run it directly on checkerboard videos (a folder, a list file, or single videos) to see, on the real
camera frame, which parts of the image the board covered and whether that is enough to calibrate or
whether more recordings are needed. No lens fitting is done in this step; it takes about a minute.

    # step 1: quick coverage check on videos (folder / .txt or .csv list / one or more videos)
    .venv/bin/python -I tools/checkerboard_coverage_report.py quick /path/to/checkerboard/folder
    .venv/bin/python -I tools/checkerboard_coverage_report.py quick clips.txt --pattern 9x6
    .venv/bin/python -I tools/checkerboard_coverage_report.py quick GH012101.MP4 GH012108.MP4 --name off_test

    # after calibrating with tools/checkerboard_intrinsics.py: report for finished runs
    .venv/bin/python -I tools/checkerboard_coverage_report.py runs calibration_runs/intrinsics/A/{off,hs_eis}

Works with any camera and any resolution. GoPro metadata (GPMF CASN, EISA, ZFOV) is read when present, and
videos are grouped by camera serial, stabilisation mode and frame size, because each mode needs its own
calibration. Other cameras (e.g. the old rig's 3840x2160 IP-camera .mkv) form a group 'camera / unknown'.
Unreadable files are skipped with a message. Per group the quick check writes, under
calibration_runs/intrinsics/<device>/<mode>__quick_<name>/:

  QUICK_COVERAGE.md          verdict (PASS / needs more recordings), images and the per-region table
  qa/coverage_overlay.jpg    every usable corner on the camera frame, one colour per selected board view;
                             grey = detected but not used (duplicate pose or per-clip cap)
  qa/coverage_regions.jpg    3x3 region verdict (green ok / red LOW with corner counts); hatched cells with their
                             corner count are where more board positions are needed
  qa/coverage_map.png        occupancy heat map and corner scatter with the 15% edge bands
  qa/selection_funnel.png    how many sampled frames survived each selection step
  quick_coverage.json        the numbers

Exit code 0 when every group passes, 1 otherwise. Thresholds: tools/checkerboard_coverage_check.py.
The frame sampling, sharpness, detection and duplicate/cap selection are exactly those of
tools/checkerboard_intrinsics.py, so a PASS here means the calibration run sees the same coverage.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import checkerboard_coverage_check as ccc  # noqa: E402

W, H, NX, NY = 2704, 1520, 16, 9
def set_frame_size(w, h):
    """All drawings use the current group's real frame size (any camera, not only the 2704x1520 GoPro)."""
    global W, H
    W, H = int(w), int(h)


def _video_size(path):
    import subprocess
    out = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries",
                          "stream=width,height", "-of", "csv=p=0", str(path)], check=True, capture_output=True, text=True)
    w, h = out.stdout.strip().split("\n")[0].split(",")[:2]
    return int(w), int(h)


def _frame_size(out, clip, info):
    """Size of the extracted frames themselves: the most reliable source for any camera."""
    first = Path(out) / "frames" / clip["session"] / clip["clip"] / info["files"][0]
    img = cv2.imread(str(first), cv2.IMREAD_GRAYSCALE)
    if img is None:
        raise SystemExit(f"could not read extracted frame {first}")
    return img.shape[1], img.shape[0]


VIDEO_EXT = {".mp4", ".mov", ".mkv", ".avi", ".m4v"}
FUNNEL = [("sampled", None), ("sharp (not blurred)", {"blurred"}),
          ("board found, regular grid", {"not_found", "irregular_grid", "inconsistent_size", "too_few_corners"}),
          ("distinct pose (not near-duplicate)", {"near_duplicate"}),
          ("clip balance (max views per clip)", {"clip_cap"}),
          ("not an outlier view (generic model)", {"outlier"})]

SELECTION_TEXT = [
    "## How frames and corners were selected", "",
    "Frames are sampled evenly from every clip (3 per second, 30 to 150 per clip), then filtered in this order:",
    "1. **Sharpness:** frames below 0.7 x the clip's median Laplacian variance are dropped (motion blur shifts corners).",
    "2. **Detection:** the largest regular sub-grid of the board is detected with `findChessboardCornersSB`; "
    "frames with no board, an irregular grid or under 12 corners are dropped.",
    "3. **Distinct poses:** within a clip, a frame whose board position, size and tilt nearly repeat an "
    "already kept, sharper frame is dropped as a near-duplicate.",
    "4. **Clip balance:** at most 40 views per clip, chosen by farthest-point sampling over pose, so one long "
    "sweep cannot outweigh the corner clips.",
    "5. **Outlier views** (calibration run only, not in the quick check): a model-free central camera is fitted to all "
    "remaining views; a view whose RMS exceeds max(4 x median, 3 px) is rejected (e.g. pose flips on small grids).",
    "",
    "**Every corner of every kept view is used.** Individual corners are not sub-selected, because "
    "a partial board breaks the board-plane geometry that ties a view's corners together. Thinning is done per "
    "view instead. Consecutive video frames are almost the same view: keeping them all would add hundreds of "
    "correlated copies of the same constraint, overweight the poses the board lingered in (usually the centre), "
    "and make the held-out score look better than it is. Dropping duplicates and capping per clip keeps one "
    "copy of each pose, so every part of the image is weighted by how many different poses covered it, not by how long "
    "the board stayed there.", ""]


# ---------------------------------------------------------------------------
# Drawing (shared by quick and runs)
# ---------------------------------------------------------------------------

def _palette(n):
    hsv = np.zeros((n, 1, 3), np.uint8)
    hsv[:, 0, 0] = (np.arange(n) * 180 // max(n, 1)).astype(np.uint8)
    hsv[:, 0, 1:] = 255
    return [tuple(int(c) for c in bgr) for bgr in cv2.cvtColor(hsv, cv2.COLOR_HSV2BGR)[:, 0]]


def _background(root, frame_files, n=15):
    """Median of frames from different poses: the moving board fades, the scene (and the port's image circle) stays."""
    picks = frame_files[:: max(1, len(frame_files) // n)][:n]
    imgs = [cv2.imread(str(root / f)) for f in picks]
    imgs = [cv2.resize(i, (W, H)) for i in imgs if i is not None]
    if not imgs:
        return np.full((H, W, 3), 40, np.uint8)
    bg = np.median(np.stack(imgs), axis=0).astype(np.uint8)
    return (bg * 0.55).astype(np.uint8)


def _corners(r):
    return np.asarray(r["corners_sb"], float).reshape(-1, 2)


def draw(qa, title, cov, recs, root, args, outlier_step_run=True):
    """recs: detection records with a `final` status (used / near_duplicate / clip_cap / outlier / blurred / ...)."""
    qa.mkdir(parents=True, exist_ok=True)
    k = W / 2704.0                            # scale markers and text to the frame size
    rb, rs, fs, lw = max(2, round(9 * k)), max(1, round(4 * k)), 1.5 * k, max(1, round(3 * k))
    used = [r for r in recs if r["final"] == "used"]
    unused_det = [r for r in recs if r["final"] in ("near_duplicate", "clip_cap", "outlier") and "corners_sb" in r]
    bg = _background(root, [r["frame_file"] for r in used] or [r["frame_file"] for r in recs])

    # 1. overlay: one colour per used view, grey for detected-but-unused
    img = bg.copy()
    for r in unused_det:
        for x, y in _corners(r):
            cv2.circle(img, (int(x), int(y)), rs, (110, 110, 110), -1, cv2.LINE_AA)
    for r, col in zip(used, _palette(len(used))):
        for x, y in _corners(r):
            cv2.circle(img, (int(x), int(y)), rb, col, -1, cv2.LINE_AA)
    n_pts = sum(len(_corners(r)) for r in used)
    cv2.putText(img, f"{title}: {len(used)} views used (colours), {n_pts} corners; grey = detected, not used",
                (round(30 * k), round(60 * k)), cv2.FONT_HERSHEY_SIMPLEX, fs, (255, 255, 255), lw, cv2.LINE_AA)
    cv2.imwrite(str(qa / "coverage_overlay.jpg"), cv2.resize(img, (W // 2, H // 2)), [cv2.IMWRITE_JPEG_QUALITY, 88])

    # 2. region verdict + thin cells
    ok_all, rows = ccc.check_cov(cov, args.min_cell, args.min_region, args.min_cell_fraction)
    occ = np.array(cov["occupancy"])
    overlay = bg.copy()
    cw, ch = W / NX, H / NY
    for (name, pts, covered, n, frac, rok), ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        cv2.rectangle(overlay, (int(c0 * cw), int(r0 * ch)), (int(c1 * cw) - 1, int(r1 * ch) - 1),
                      (40, 160, 40) if rok else (40, 40, 220), -1)
    img = cv2.addWeighted(overlay, 0.28, bg, 0.72, 0)
    for i in range(NY):
        for kk in range(NX):
            if occ[i][kk] < args.min_cell:
                x0, y0 = int(kk * cw), int(i * ch)
                for t in range(-int(ch), int(cw), 28):
                    cv2.line(img, (x0 + max(t, 0), y0 + max(-t, 0)),
                             (x0 + min(t + int(ch), int(cw)), y0 + min(int(ch), int(cw) - t)), (60, 60, 255), 2)
                cv2.putText(img, str(int(occ[i][kk])), (x0 + round(8 * k), y0 + round(40 * k)), cv2.FONT_HERSHEY_SIMPLEX, fs * 0.67,
                            (255, 255, 255), lw, cv2.LINE_AA)
    for kk in range(NX + 1):
        cv2.line(img, (int(kk * cw), 0), (int(kk * cw), H), (200, 200, 200), 1)
    for i in range(NY + 1):
        cv2.line(img, (0, int(i * ch)), (W, int(i * ch)), (200, 200, 200), 1)
    for (name, pts, covered, n, frac, rok), ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        cv2.rectangle(img, (int(c0 * cw), int(r0 * ch)), (int(c1 * cw) - 1, int(r1 * ch) - 1), (255, 255, 255), max(1, round(4 * k)))
        txt = f"{'ok' if rok else 'LOW'} {pts} pts {covered}/{n}"
        org = (int(c0 * cw) + round(14 * k), int(r1 * ch) - round(18 * k))
        cv2.putText(img, txt, org, cv2.FONT_HERSHEY_SIMPLEX, fs * 0.93, (0, 0, 0), lw * 2 + 1, cv2.LINE_AA)
        cv2.putText(img, txt, org, cv2.FONT_HERSHEY_SIMPLEX, fs * 0.93, (120, 255, 120) if rok else (90, 90, 255), lw, cv2.LINE_AA)
    cv2.imwrite(str(qa / "coverage_regions.jpg"), cv2.resize(img, (W // 2, H // 2)), [cv2.IMWRITE_JPEG_QUALITY, 88])

    # 3. heat map + scatter (the original coverage_map.png style), written only if missing
    if not (qa / "coverage_map.png").exists():
        pts = np.concatenate([_corners(r) for r in used]) if used else np.zeros((0, 2))
        fig, ax = plt.subplots(1, 2, figsize=(16, 5))
        im = ax[0].imshow(occ, extent=[0, W, H, 0], aspect="auto")
        fig.colorbar(im, ax=ax[0])
        ax[0].set_title(f"corner occupancy ({NX}x{NY} cells)")
        ax[1].scatter(pts[:, 0], pts[:, 1], s=1, alpha=0.4)
        ax[1].set_xlim(0, W)
        ax[1].set_ylim(H, 0)
        ax[1].set_title(f"all {len(pts)} corners used; red = 15% edge bands")
        for a in ax:
            for xv in (0.15 * W, 0.85 * W):
                a.axvline(xv, color="r", lw=1)
            for yv in (0.15 * H, 0.85 * H):
                a.axhline(yv, color="r", lw=1)
        fig.tight_layout()
        fig.savefig(qa / "coverage_map.png", dpi=100)
        plt.close(fig)

    # 4. selection funnel
    counts, remaining = [], len(recs)
    for step, dropped in FUNNEL:
        if dropped is not None:
            remaining -= sum(1 for r in recs if r["final"] in dropped)
        label = step if (outlier_step_run or dropped != {"outlier"}) else step + " (not run in quick check)"
        counts.append((label, remaining))
    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.barh([s for s, _ in counts][::-1], [c for _, c in counts][::-1], color="#4a7ab8")
    for y, (_, c) in enumerate(counts[::-1]):
        ax.text(c, y, f" {c}", va="center")
    ax.set_xlabel("frames remaining")
    ax.set_title(f"{title}: frame selection")
    fig.tight_layout()
    fig.savefig(qa / "selection_funnel.png", dpi=110)
    plt.close(fig)
    return ok_all, rows, counts


def _section(title, rel, ok, rows, counts, extra):
    low = [n for n, *_, rok in rows if not rok]
    md = [f"## {title}: {'PASS' if ok else 'needs more recordings'}", "",
          extra + (f" Under-covered regions: {', '.join(low)}." if low else " All 9 regions covered."), "",
          "| region | corners | cells covered | ok |", "|---|---|---|---|"]
    md += [f"| {n} | {p} | {c}/{k} ({f:.0%}) | {'ok' if r else '**LOW**'} |" for n, p, c, k, f, r in rows]
    md += ["", f"![coverage overlay]({rel}qa/coverage_overlay.jpg)", "",
           f"![coverage regions]({rel}qa/coverage_regions.jpg)", "",
           "Occupancy heat map and corner scatter (red lines = 15% edge bands):", "",
           f"![coverage map]({rel}qa/coverage_map.png)", "",
           f"![selection funnel]({rel}qa/selection_funnel.png)", "",
           "| step | frames remaining |", "|---|---|"] + [f"| {s} | {c} |" for s, c in counts] + [""]
    if low:
        md += ["**What to record next:** hold the board (all corners visible) in the LOW regions above, "
               "especially the hatched cells, at a few tilts and distances, plus one slow sweep across them.", ""]
    return md


def _header(args):
    return [f"A region passes with >= {args.min_region} corners and >= {args.min_cell_fraction:.0%} of its grid cells "
            f"holding >= {args.min_cell} corners (`tools/checkerboard_coverage_check.py`). Hatched cells (with their "
            "corner count) are where more board positions are needed.", ""]


# ---------------------------------------------------------------------------
# Mode 1: quick check on videos (step 1)
# ---------------------------------------------------------------------------

def gather_videos(inputs, recursive):
    vids = []
    for s in inputs:
        p = Path(s)
        if p.is_dir():
            it = p.rglob("*") if recursive else p.iterdir()
            vids += sorted(q for q in it if q.suffix.lower() in VIDEO_EXT and not q.name.startswith("._"))
        elif p.suffix.lower() == ".csv":
            vids += [Path(r["path"]) for r in csv.DictReader(open(p)) if r.get("path")]
        elif p.suffix.lower() == ".txt":
            vids += [Path(line.strip()) for line in open(p) if line.strip() and not line.startswith("#")]
        elif p.suffix.lower() in VIDEO_EXT:
            vids.append(p)
        else:
            raise SystemExit(f"not a folder, .csv/.txt list or video: {s}")
    missing = [v for v in vids if not v.exists()]
    if missing:
        raise SystemExit(f"missing videos: {', '.join(map(str, missing[:5]))}")
    return list(dict.fromkeys(vids))


def _probe(path):
    """Camera serial, stabilisation mode and ZFOV from GoPro metadata. Any other camera (or a file whose
    metadata cannot be read) gets empty GoPro fields and mode 'unknown'; this never raises."""
    import gpmf_lens_info as g
    try:
        rec = g.info_for(str(path))
    except Exception as e:  # noqa: BLE001 - metadata is optional; coverage works without it
        print(f"  note {Path(path).name}: no GoPro metadata ({type(e).__name__}: {e})")
        rec = {}
    ug = rec.get("udta_gpmf") or {}
    eisa = (ug.get("EISA") or [None])[0]
    eise = (ug.get("EISE") or [None])[0]
    if eisa in (None, "N/A") and eise == "N":
        eisa = "Off"
    return {"path": str(path), "duration_s": rec.get("duration_s"), "CASN": rec.get("CASN") or "",
            "LINF": rec.get("LINF") or "", "VFOV": rec.get("VFOV") or "", "ZFOV": rec.get("ZFOV"),
            "EISA": eisa or "unknown", "width": rec.get("width"), "height": rec.get("height")}


def quick(args):
    import checkerboard_intrinsics as ci
    vids = gather_videos(args.inputs, args.recursive)
    if not vids:
        raise SystemExit("no videos found")
    print(f"{len(vids)} videos; reading GoPro metadata ...", flush=True)
    infos = []
    for v in vids:
        i = _probe(v)
        if not i["duration_s"] or not i["width"]:
            try:
                i["duration_s"] = i["duration_s"] or ci._probe_duration(Path(v))
                if not i["width"]:
                    i["width"], i["height"] = _video_size(v)
            except Exception as e:  # noqa: BLE001
                print(f"  SKIPPED {Path(v).name}: not a readable video ({type(e).__name__})")
                continue
        infos.append(i)
    if not infos:
        print("no readable videos: FAIL")
        return 1
    groups = {}
    for i in infos:
        key = (i["CASN"], i["EISA"], round(i["ZFOV"], 3) if i["ZFOV"] else None, i["width"], i["height"])
        groups.setdefault(key, []).append(i)
    name = args.name or Path(args.inputs[0]).stem or "check"
    pattern = tuple(int(x) for x in args.pattern.lower().split("x")) if args.pattern else None
    out = Path(args.out)
    all_ok = True
    for (casn, eisa, zfov, _w, _h), items in groups.items():
        device = args.device or next((d for d, c in ci.CASN_BY_DEVICE.items() if c == casn), None) or (casn[-6:] if casn else "camera")
        clips = [{"device": device, "path": i["path"], "clip": Path(i["path"]).stem,
                  "session": f"quick_{ci.slug(name)}", "duration_s": i["duration_s"] or ci._probe_duration(Path(i["path"])),
                  "VFOV": i["VFOV"], "ZFOV": zfov, "CASN": casn, "LINF": i["LINF"], "EISA": eisa} for i in items]
        ctx = ci.RunContext(out, device, eisa, clips, tag=f"quick_{name}", zfov=zfov, casn=casn)
        ctx.run_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{device} / {eisa} / ZFOV {zfov}] {len(clips)} clips -> {ctx.run_dir}", flush=True)
        scan_step = getattr(args, "scan_step", None)
        if scan_step:
            # T30: scan every scan_step-th frame and pick views by coverage and pose over the whole setting
            ctx.scan_step = int(scan_step)
            w, h = int(_w), int(_h)
            set_frame_size(w, h)
            ci.W_DEFAULT, ci.H_DEFAULT = w, h
            print(f"  frame size {w}x{h}", flush=True)
            ci.stage_scan_2(ctx, args.workers, pattern)
            ci.stage_detect_2(ctx, args.workers, pattern)
        else:
            infos_f = ci.stage_frames(ctx, args.workers)
            w, h = _frame_size(out, clips[0], infos_f[0])
            set_frame_size(w, h)
            ci.W_DEFAULT, ci.H_DEFAULT = w, h          # used by the duplicate-pose descriptor in stage_detect
            print(f"  frame size {w}x{h}", flush=True)
            ci.stage_detect(ctx, args.workers, pattern)
        views, _ = ci.load_views(ctx, max_per_clip=ci.max_per_clip(ctx))
        if not views:
            print("  no usable board views: FAIL")
            all_ok = False
            continue
        cov = ci.coverage(views, W=w, H=h)
        used = {v["frame_file"] for v in views}
        recs = json.load(open(ctx.run_dir / "detections.json"))["records"]
        for r in recs:
            r["final"] = "used" if r["frame_file"] in used else ("clip_cap" if r["status"] == "detected" else r["status"])
        title = f"{device} / {eisa}"
        ok, rows, counts = draw(ctx.run_dir / "qa", title, cov, recs, out, args, outlier_step_run=False)
        all_ok &= ok
        json.dump({"device": device, "eis_mode": eisa, "zfov_deg": zfov, "CASN": casn, "pass": ok,
                   "frame_size": [w, h],
                   "regions": [{"region": n, "corners": p, "cells_covered": c, "cells": k, "ok": r}
                               for n, p, c, k, f, r in rows],
                   "funnel": counts, "coverage": cov, "clips": [c["path"] for c in clips],
                   "n_views_used": len(views)}, open(ctx.run_dir / "quick_coverage.json", "w"), indent=1)
        md = [f"# Quick checkerboard coverage: {title} ({w}x{h}, ZFOV {zfov}, camera {casn or 'unknown'})", "",
              f"Step 1 check of {len(clips)} video(s) before calibration: no lens fit, outlier step not run.", ""] + _header(args)
        md += _section(title, "", ok, rows, counts, f"Views usable: {len(views)}.")
        if scan_step:
            sc = json.load(open(ctx.run_dir / "scan.json"))
            md += [f"Scan (T30): every {sc['step']}. frame at {sc['scan_width']} px wide, {sc['frames_scanned']} frames; "
                   f"outcomes {sc['counts']}; {len(sc['picks'])} views picked (cap {sc['max_views']}) by coverage and "
                   "pose over the whole setting; the funnel above starts from the picked frames.", ""]
        md += ["Videos:", ""] + [f"- `{c['path']}`" for c in clips] + [""] + SELECTION_TEXT
        (ctx.run_dir / "QUICK_COVERAGE.md").write_text("\n".join(md))
        print(f"  {'PASS' if ok else 'NEEDS MORE RECORDINGS'}: {ctx.run_dir / 'QUICK_COVERAGE.md'}")
        for n, p, c, k, f, r in rows:
            if not r:
                print(f"    LOW {n}: {p} corners, {c}/{k} cells")
    if len(groups) > 1:
        print(f"NOTE: {len(groups)} camera/stabilisation groups found; each mode needs its own calibration.")
    return 0 if all_ok else 1


# ---------------------------------------------------------------------------
# Mode 2: report for finished calibration runs
# ---------------------------------------------------------------------------

def load_run(run_dir):
    run_dir = Path(run_dir)
    intr = json.load(open(run_dir / "intrinsics.json"))
    fits = json.load(open(run_dir / "fits.json"))
    det = json.load(open(run_dir / "detections.json"))
    root = run_dir.parents[1]                       # calibration_runs/intrinsics (frame paths are relative to it)
    used = {v["frame_file"] for v in fits["views"]}
    rejected = {r["frame_file"] for r in fits.get("rejected_views", [])}
    run_clips = {c["clip"] for c in intr["clips"]}
    recs = [r for r in det["records"] if r["clip"] in run_clips]
    for r in recs:
        if r["frame_file"] in rejected:
            r["final"] = "outlier"
        elif r["frame_file"] in used:
            r["final"] = "used"
        elif r["status"] == "detected":
            r["final"] = "clip_cap"
        else:
            r["final"] = r["status"]
    return run_dir, intr, recs, root


def runs(args):
    by_device, all_ok = {}, True
    for rd in args.runs:
        run_dir, intr, recs, root = load_run(rd)
        res = intr.get("resolution") or {}
        set_frame_size(int(res.get("width", 2704)), int(res.get("height", 1520)))
        title = f"{run_dir.parent.name}/{run_dir.name}"
        ok, rows, counts = draw(run_dir / "qa", title, intr["coverage"], recs, root, args)
        all_ok &= ok
        by_device.setdefault(run_dir.parent, []).append((run_dir, intr, ok, rows, counts))
        print(f"{'PASS' if ok else 'FAIL'}  {run_dir}")
    for dev_dir, items in by_device.items():
        md = [f"# Checkerboard coverage: device {dev_dir.name}", "",
              "Generated by `tools/checkerboard_coverage_report.py runs` from the runs of `tools/checkerboard_intrinsics.py`."] + _header(args)
        for run_dir, intr, ok, rows, counts in items:
            md += _section(f"{run_dir.name} ({intr.get('eis_mode')}, ZFOV {intr.get('zfov_deg')})", f"{run_dir.name}/",
                           ok, rows, counts,
                           f"Views used: {intr.get('n_views_used')}, outlier views rejected: {intr.get('n_views_rejected_outlier')}.")
        md += SELECTION_TEXT
        (dev_dir / "COVERAGE.md").write_text("\n".join(md))
        print(f"wrote {dev_dir / 'COVERAGE.md'}")
    return 0 if all_ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("quick", help="step 1: coverage check directly on videos (no lens fit)")
    q.add_argument("inputs", nargs="+", help="folder(s), .txt/.csv video lists (csv needs a `path` column) or videos")
    q.add_argument("--name", default=None, help="label for this check (default: first input's name)")
    q.add_argument("--pattern", default=None, help="inner-corner count, e.g. 9x6 (default: auto-detect)")
    q.add_argument("--device", default=None, help="device label (default: from the GoPro serial, A or B)")
    q.add_argument("--recursive", action="store_true", help="search folders recursively")
    q.add_argument("--workers", type=int, default=None)
    q.add_argument("--out", default=None, help="output root (default calibration_runs/intrinsics)")
    q.add_argument("--scan-step", type=int, default=None,
                   help="T30: scan every k-th frame and pick views by coverage (default: 3 frames per second)")
    r = sub.add_parser("runs", help="report for finished calibration runs (run directories)")
    r.add_argument("runs", nargs="+")
    for p in (q, r):
        p.add_argument("--min-cell", type=int, default=5)
        p.add_argument("--min-region", type=int, default=150)
        p.add_argument("--min-cell-fraction", type=float, default=0.6)
    args = ap.parse_args(argv)
    if args.cmd == "quick":
        import os
        import checkerboard_intrinsics as ci
        args.workers = args.workers or max(1, (os.cpu_count() or 4) - 2)
        args.out = args.out or str(ci.DEFAULT_OUT)
        return quick(args)
    return runs(args)


if __name__ == "__main__":
    sys.exit(main())
