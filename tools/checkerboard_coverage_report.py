#!/usr/bin/env python3
"""Visual checkerboard coverage report, in the style of CameraCalibration.jl's docs/src/example.md.

For each run directory written by tools/checkerboard_intrinsics.py (e.g. calibration_runs/intrinsics/A/off/)
this draws, on the real camera frame:

  qa/coverage_overlay.jpg   every corner used for the fit, one colour per selected board view
                            (like the reference image), plus the detected-but-not-used corners in grey
  qa/coverage_regions.jpg   the 3x3 region verdict (green ok / red LOW, with corner counts) and every
                            16x9 grid cell with too few corners hatched, i.e. where more board positions are needed
  qa/selection_funnel.png   how many sampled frames survived each selection step

and writes <device dir>/COVERAGE.md that collects all runs with the verdicts and the
selection explanation. Thresholds come from tools/checkerboard_coverage_check.py.

    .venv/bin/python -I tools/checkerboard_coverage_report.py calibration_runs/intrinsics/A/{off,hs_eis,hs_boost,hs_boost__2025-09}
"""
import argparse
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
FUNNEL = [("sampled", None), ("sharp (not blurred)", {"blurred"}),
          ("board found, regular grid", {"not_found", "irregular_grid", "inconsistent_size", "too_few_corners"}),
          ("distinct pose (not near-duplicate)", {"near_duplicate"}),
          ("clip balance (max views per clip)", {"clip_cap"}),
          ("not an outlier view (generic model)", {"outlier"})]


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
    for r in recs:                                   # final status of every sampled frame
        if r["frame_file"] in rejected:
            r["final"] = "outlier"
        elif r["frame_file"] in used:
            r["final"] = "used"
        elif r["status"] == "detected":
            r["final"] = "clip_cap"
        else:
            r["final"] = r["status"]
    return run_dir, intr, recs, root


def draw(run_dir, intr, recs, root, args):
    qa = run_dir / "qa"
    qa.mkdir(exist_ok=True)
    used = [r for r in recs if r["final"] == "used"]
    unused_det = [r for r in recs if r["final"] in ("near_duplicate", "clip_cap", "outlier") and "corners_sb" in r]
    bg = _background(root, [r["frame_file"] for r in used])

    # 1. overlay: one colour per used view, grey for detected-but-unused
    img = bg.copy()
    for r in unused_det:
        for x, y in np.asarray(r["corners_sb"]).reshape(-1, 2):
            cv2.circle(img, (int(x), int(y)), 4, (110, 110, 110), -1, cv2.LINE_AA)
    for r, col in zip(used, _palette(len(used))):
        for x, y in np.asarray(r["corners_sb"]).reshape(-1, 2):
            cv2.circle(img, (int(x), int(y)), 9, col, -1, cv2.LINE_AA)
    label = (f"{run_dir.parent.name}/{run_dir.name}: {len(used)} views used (colours), "
             f"{sum(len(np.asarray(r['corners_sb']).reshape(-1, 2)) for r in used)} corners; grey = detected, not used")
    cv2.putText(img, label, (30, 60), cv2.FONT_HERSHEY_SIMPLEX, 1.5, (255, 255, 255), 3, cv2.LINE_AA)
    cv2.imwrite(str(qa / "coverage_overlay.jpg"), cv2.resize(img, (W // 2, H // 2)), [cv2.IMWRITE_JPEG_QUALITY, 88])

    # 2. region verdict + thin cells
    ok_all, rows = ccc.check(run_dir / "intrinsics.json", args.min_cell, args.min_region, args.min_cell_fraction)
    occ = np.array(intr["coverage"]["occupancy"])
    img = bg.copy()
    overlay = img.copy()
    cw, ch = W / NX, H / NY
    for (name, pts, covered, n, frac, rok), ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        p0, p1 = (int(c0 * cw), int(r0 * ch)), (int(c1 * cw) - 1, int(r1 * ch) - 1)
        cv2.rectangle(overlay, p0, p1, (40, 160, 40) if rok else (40, 40, 220), -1)
    img = cv2.addWeighted(overlay, 0.28, img, 0.72, 0)
    for i in range(NY):                      # hatch thin cells
        for k in range(NX):
            if occ[i][k] < args.min_cell:
                x0, y0, x1, y1 = int(k * cw), int(i * ch), int((k + 1) * cw), int((i + 1) * ch)
                for t in range(-int(ch), int(cw), 28):
                    cv2.line(img, (x0 + max(t, 0), y0 + max(-t, 0)),
                             (x0 + min(t + int(ch), int(cw)), y0 + min(int(ch), int(cw) - t)), (60, 60, 255), 2)
                cv2.putText(img, str(int(occ[i][k])), (x0 + 8, y0 + 40), cv2.FONT_HERSHEY_SIMPLEX, 1.0,
                            (255, 255, 255), 2, cv2.LINE_AA)
    for k in range(NX + 1):
        cv2.line(img, (int(k * cw), 0), (int(k * cw), H), (200, 200, 200), 1)
    for i in range(NY + 1):
        cv2.line(img, (0, int(i * ch)), (W, int(i * ch)), (200, 200, 200), 1)
    for (name, pts, covered, n, frac, rok), ((r0, r1), (c0, c1)) in zip(rows, ccc.REGIONS.values()):
        cv2.rectangle(img, (int(c0 * cw), int(r0 * ch)), (int(c1 * cw) - 1, int(r1 * ch) - 1), (255, 255, 255), 4)
        txt = f"{'ok' if rok else 'LOW'} {pts} pts {covered}/{n}"
        org = (int(c0 * cw) + 14, int(r1 * ch) - 18)
        cv2.putText(img, txt, org, cv2.FONT_HERSHEY_SIMPLEX, 1.4, (0, 0, 0), 7, cv2.LINE_AA)
        cv2.putText(img, txt, org, cv2.FONT_HERSHEY_SIMPLEX, 1.4, (120, 255, 120) if rok else (90, 90, 255), 3, cv2.LINE_AA)
    cv2.imwrite(str(qa / "coverage_regions.jpg"), cv2.resize(img, (W // 2, H // 2)), [cv2.IMWRITE_JPEG_QUALITY, 88])

    # 3. selection funnel
    counts, remaining = [], len(recs)
    for step, dropped in FUNNEL:
        if dropped is not None:
            remaining -= sum(1 for r in recs if r["final"] in dropped)
        counts.append((step, remaining))
    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.barh([s for s, _ in counts][::-1], [c for _, c in counts][::-1], color="#4a7ab8")
    for y, (_, c) in enumerate(counts[::-1]):
        ax.text(c, y, f" {c}", va="center")
    ax.set_xlabel("frames remaining")
    ax.set_title(f"{run_dir.parent.name}/{run_dir.name}: frame selection")
    fig.tight_layout()
    fig.savefig(qa / "selection_funnel.png", dpi=110)
    plt.close(fig)
    return ok_all, rows, counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("runs", nargs="+", help="run directories containing intrinsics.json, fits.json, detections.json")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--min-region", type=int, default=150)
    ap.add_argument("--min-cell-fraction", type=float, default=0.6)
    args = ap.parse_args(argv)
    by_device = {}
    for rd in args.runs:
        run_dir, intr, recs, root = load_run(rd)
        ok, rows, counts = draw(run_dir, intr, recs, root, args)
        by_device.setdefault(run_dir.parent, []).append((run_dir, intr, ok, rows, counts))
        print(f"{'PASS' if ok else 'FAIL'}  {run_dir}")
    for dev_dir, runs in by_device.items():
        md = [f"# Checkerboard coverage: device {dev_dir.name}", "",
              "Generated by `tools/checkerboard_coverage_report.py` from the runs of `tools/checkerboard_intrinsics.py`.",
              f"A region passes with >= {args.min_region} corners and >= {args.min_cell_fraction:.0%} of its grid cells "
              f"holding >= {args.min_cell} corners (`tools/checkerboard_coverage_check.py`). Hatched cells (with their corner "
              "count) are where more board positions are needed.", ""]
        for run_dir, intr, ok, rows, counts in runs:
            sel = intr["model"]["family"] if isinstance(intr.get("model"), dict) and "family" in intr["model"] else intr.get("model", {}).get("variant", "")
            low = [n for n, *_, rok in rows if not rok]
            md += [f"## {run_dir.name} ({intr.get('eis_mode')}, ZFOV {intr.get('zfov_deg')}): {'PASS' if ok else 'needs more recordings'}", "",
                   f"Views used: {intr.get('n_views_used')}, outlier views rejected: {intr.get('n_views_rejected_outlier')}. "
                   + (f"Under-covered regions: {', '.join(low)}." if low else "All 9 regions covered."), "",
                   f"![coverage overlay]({run_dir.name}/qa/coverage_overlay.jpg)", "",
                   f"![coverage regions]({run_dir.name}/qa/coverage_regions.jpg)", "",
                   f"Occupancy heat map and corner scatter (written by checkerboard_intrinsics.py; red lines = 15% edge bands):", "",
                   f"![coverage map]({run_dir.name}/qa/coverage_map.png)", "",
                   f"![selection funnel]({run_dir.name}/qa/selection_funnel.png)", "",
                   "| step | frames remaining |", "|---|---|"] + [f"| {s} | {c} |" for s, c in counts] + [""]
        md += ["## How frames and corners were selected", "",
               "Frames are sampled evenly from every clip, then filtered in this order:",
               "1. **Sharpness:** frames below 0.7 x the clip's median Laplacian variance are dropped (motion blur shifts corners).",
               "2. **Detection:** the largest regular sub-grid of the 9x6 board is detected with `findChessboardCornersSB`; "
               "frames with no board, an irregular grid or under 12 corners are dropped.",
               "3. **Distinct poses:** within a clip, a frame whose board position, size and tilt nearly repeat an "
               "already kept, sharper frame is dropped as a near-duplicate.",
               "4. **Clip balance:** at most 40 views per clip, chosen by farthest-point sampling over pose, so one long "
               "sweep cannot outweigh the corner clips.",
               "5. **Outlier views:** a model-free central camera is fitted to all remaining views; a view whose RMS exceeds "
               "max(4 x median, 3 px) is rejected (e.g. pose flips on small grids).",
               "",
               "**Every corner of every kept view is used.** Individual corners are not sub-selected, because "
               "a partial board breaks the board-plane geometry that ties a view's corners together. Thinning is done per "
               "view instead. Consecutive video frames are almost the same view: keeping them all would add hundreds of "
               "correlated copies of the same constraint, overweight the poses the board lingered in (usually the centre), "
               "and make the held-out score look better than it is. Dropping duplicates and capping per clip keeps one "
               "copy of each pose, so every part of the image is weighted by how many different poses covered it, not by how long "
               "the board stayed there. Blur and outlier rejection remove corners that would bias the lens model.", ""]
        (dev_dir / "COVERAGE.md").write_text("\n".join(md))
        print(f"wrote {dev_dir / 'COVERAGE.md'}")


if __name__ == "__main__":
    main()
