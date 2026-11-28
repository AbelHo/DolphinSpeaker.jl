#!/usr/bin/env python3
"""Estimate the visible image circle of an underwater housing port (stabilisation Off mode).

Usage (from the repo root):
    .venv/bin/python -I tools/image_circle.py calibration_runs/intrinsics/A/off [--dry-run]

Method
  1. Per-pixel high percentile (default 99th) of grey level over the run's sampled frames
     (``detections.json`` records; paths relative to the intrinsics root, i.e. ``<run>/../..``).
     A pixel that stays dark there never sees the scene.
  2. Coarse dark mask (< ``dark_ratio`` x median), components touching the frame border;
     RANSAC circle on the contour.
  3. Sub-pixel boundary along radial rays: outermost half-level crossing between the local
     inside and outside levels; RANSAC plus geometric least squares. An ellipse is also fitted
     and reported; the mask is always the circle (contract section "image_circle").

For a run with eis_mode "Off" the result is added to ``intrinsics.json`` as the new top-level key
``image_circle`` (backup: ``intrinsics.before_image_circle.json``) and ``qa/image_circle.jpg`` is
drawn. For other modes it only reports whether a dark boundary exists and writes nothing.

A pixel (x, y) is valid only if hypot(x - cx, y - cy) <= r - margin_px; zero-origin pixel
coordinates, x right, y down. Nothing is ever clamped.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import cv2
import numpy as np

MIN_BOUNDARY_POINTS = 200
MIN_INLIER_FRACTION = 0.6
MIN_DARK_FRACTION = 0.003


# ---------------------------------------------------------------------------
# brightness map

def load_frames(root, frame_files, max_frames=400):
    """Stack up to ``max_frames`` evenly spaced frames as uint8 grey (n, h, w)."""
    n = len(frame_files)
    if max_frames and n > max_frames:
        frame_files = [frame_files[i] for i in np.linspace(0, n - 1, max_frames).round().astype(int)]
    stack, k = None, 0
    for f in frame_files:
        img = cv2.imread(str(Path(root) / f), cv2.IMREAD_GRAYSCALE)
        if img is None:
            print(f"warning: unreadable frame {f}", file=sys.stderr)
            continue
        if stack is None:
            stack = np.empty((len(frame_files),) + img.shape, np.uint8)
        if img.shape != stack.shape[1:]:
            raise ValueError(f"frame {f} has size {img.shape[::-1]}, expected {stack.shape[:0:-1]}")
        stack[k] = img
        k += 1
    if k == 0:
        raise ValueError("no readable frames")
    return stack[:k]


def percentile_map(stack, q=99.0, band=190):
    """Per-pixel percentile, computed in row bands to bound memory."""
    out = np.empty(stack.shape[1:], np.float32)
    for r in range(0, stack.shape[1], band):
        out[r:r + band] = np.percentile(stack[:, r:r + band], q, axis=0)
    return out


# ---------------------------------------------------------------------------
# circle / ellipse fitting

def _circle3(p):
    """Circles through point triples p (m, 3, 2) -> (cx, cy, r), NaN when collinear."""
    a, b, c = p[:, 0], p[:, 1], p[:, 2]
    d = 2 * (a[:, 0] * (b[:, 1] - c[:, 1]) + b[:, 0] * (c[:, 1] - a[:, 1]) + c[:, 0] * (a[:, 1] - b[:, 1]))
    d = np.where(np.abs(d) < 1e-9, np.nan, d)
    sa, sb, sc = (a ** 2).sum(1), (b ** 2).sum(1), (c ** 2).sum(1)
    ux = (sa * (b[:, 1] - c[:, 1]) + sb * (c[:, 1] - a[:, 1]) + sc * (a[:, 1] - b[:, 1])) / d
    uy = (sa * (c[:, 0] - b[:, 0]) + sb * (a[:, 0] - c[:, 0]) + sc * (b[:, 0] - a[:, 0])) / d
    return np.stack([ux, uy, np.hypot(a[:, 0] - ux, a[:, 1] - uy)], axis=1)


def circle_residuals(pts, circle):
    cx, cy, r = circle
    return np.hypot(pts[:, 0] - cx, pts[:, 1] - cy) - r


def circle_lsq(pts, init, iters=50):
    """Geometric least squares (Gauss-Newton) circle fit."""
    p = np.array(init, float)
    for _ in range(iters):
        dx, dy = pts[:, 0] - p[0], pts[:, 1] - p[1]
        d = np.maximum(np.hypot(dx, dy), 1e-9)
        J = np.stack([-dx / d, -dy / d, -np.ones_like(d)], axis=1)
        step = np.linalg.lstsq(J, -(d - p[2]), rcond=None)[0]
        p += step
        if np.abs(step).max() < 1e-9:
            break
    return p


def ransac_circle(pts, thr=3.0, iters=3000, r_range=(0.0, np.inf), seed=0):
    """RANSAC (3-point samples) then least squares on the inliers. Returns (circle, inlier mask) or (None, None)."""
    if len(pts) < 3:
        return None, None
    rng = np.random.default_rng(seed)
    cand = _circle3(pts[rng.integers(0, len(pts), (iters, 3))])
    cand = cand[np.isfinite(cand).all(1) & (cand[:, 2] >= r_range[0]) & (cand[:, 2] <= r_range[1])]
    if len(cand) == 0:
        return None, None
    score_pts = pts if len(pts) <= 4000 else pts[rng.choice(len(pts), 4000, replace=False)]
    best, best_score = None, -1
    for chunk in range(0, len(cand), 256):
        c = cand[chunk:chunk + 256]
        res = np.hypot(score_pts[None, :, 0] - c[:, None, 0], score_pts[None, :, 1] - c[:, None, 1]) - c[:, None, 2]
        score = (np.abs(res) <= thr).sum(1)
        i = int(score.argmax())
        if score[i] > best_score:
            best, best_score = c[i], score[i]
    inl = np.abs(circle_residuals(pts, best)) <= thr
    for _ in range(5):
        if inl.sum() < 3:
            return None, None
        best = circle_lsq(pts[inl], best)
        inl = np.abs(circle_residuals(pts, best)) <= thr
    return best, inl


def ellipse_fit(pts):
    """General ellipse (direct fit) with RMS Sampson distance in px; None when it fails."""
    if len(pts) < 6:
        return None
    (ex, ey), (w, h), angle = cv2.fitEllipseDirect(pts.astype(np.float32))
    a, b = w / 2.0, h / 2.0
    if not (np.isfinite([ex, ey, a, b, angle]).all() and a > 0 and b > 0):
        return None
    t = math.radians(angle)
    ct, st = math.cos(t), math.sin(t)
    dx, dy = pts[:, 0] - ex, pts[:, 1] - ey
    u, v = ct * dx + st * dy, -st * dx + ct * dy
    f = (u / a) ** 2 + (v / b) ** 2 - 1
    grad = 2 * np.hypot(u / a ** 2, v / b ** 2)
    res = f / np.maximum(grad, 1e-12)
    return {"cx": float(ex), "cy": float(ey), "semi_axis_a": float(a), "semi_axis_b": float(b),
            "angle_deg": float(angle), "rms_px": float(np.sqrt(np.mean(res ** 2)))}


# ---------------------------------------------------------------------------
# boundary extraction

def coarse_boundary(pmap, dark_ratio=0.35):
    """Contour points of the dark region(s) touching the frame border. Returns (pts, dark_mask, threshold)."""
    h, w = pmap.shape
    thr = dark_ratio * float(np.median(pmap))
    dark = (cv2.GaussianBlur(pmap, (0, 0), 2) < thr).astype(np.uint8)
    n, lab = cv2.connectedComponents(dark, connectivity=8)
    border = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    keep = np.isin(lab, border[border > 0]).astype(np.uint8)
    contours, _ = cv2.findContours(keep, cv2.RETR_LIST, cv2.CHAIN_APPROX_NONE)
    pts = np.concatenate([c[:, 0] for c in contours]) if contours else np.empty((0, 2))
    pts = pts.astype(float)
    inner = (pts[:, 0] > 2) & (pts[:, 0] < w - 3) & (pts[:, 1] > 2) & (pts[:, 1] < h - 3)
    return pts[inner], keep, thr


def radial_edges(pmap, circle, dark_threshold, n_angles=7200, half=150, min_contrast=60.0):
    """Sub-pixel edge along rays from the circle centre.

    On each ray over [r-half, r+half] (in-frame samples only) the inside level is the median of the
    innermost 2/5 of ``half`` samples and the outside level the median of the outermost 1/10; the ray
    is used only if it ends dark (< ``dark_threshold``). The edge is the outermost crossing of the
    half level. Returns (points (k,2), 10-90 % transition widths (k,))."""
    cx, cy, r = circle
    h, w = pmap.shape
    ang = np.linspace(0, 2 * np.pi, n_angles, endpoint=False)
    off = np.arange(-half, half + 1, dtype=np.float64)
    rad = r + off
    mx = (cx + rad[None, :] * np.cos(ang)[:, None]).astype(np.float32)
    my = (cy + rad[None, :] * np.sin(ang)[:, None]).astype(np.float32)
    prof = cv2.remap(pmap.astype(np.float32), mx, my, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
    inframe = (mx >= 0) & (mx <= w - 1) & (my >= 0) & (my <= h - 1)
    prof = cv2.GaussianBlur(prof, (9, 1), 2.0)          # smooth along the ray only
    n_in, n_out = max(10, (2 * half) // 5), max(5, half // 10)
    pts, widths = [], []
    for i in range(n_angles):
        j_ok = np.nonzero(inframe[i])[0]
        if len(j_ok) < n_in + 2 * n_out:
            continue
        p, d = prof[i][j_ok], off[j_ok]
        hi, lo = float(np.median(p[:n_in])), float(np.median(p[-n_out:]))
        if lo >= dark_threshold or hi - lo < min_contrast:
            continue
        crossing = {}
        for level in (0.1, 0.5, 0.9):
            t = lo + level * (hi - lo)
            above = np.nonzero(p >= t)[0]
            if len(above) == 0 or above[-1] + 1 >= len(p):
                continue
            j = above[-1]
            crossing[level] = d[j] + (p[j] - t) / max(p[j] - p[j + 1], 1e-9)
        if 0.5 not in crossing:
            continue
        rr = r + crossing[0.5]
        pts.append((cx + rr * math.cos(ang[i]), cy + rr * math.sin(ang[i])))
        widths.append(crossing[0.1] - crossing[0.9] if (0.1 in crossing and 0.9 in crossing) else np.nan)
    return np.array(pts, float).reshape(-1, 2), np.array(widths, float)


def fraction_inside(width, height, cx, cy, radius):
    """Fraction of pixel centres (x = 0..width-1, y = 0..height-1) within ``radius`` of (cx, cy)."""
    y = np.arange(height, dtype=float) - cy
    dx = np.sqrt(np.maximum(radius ** 2 - y ** 2, 0.0))
    lo = np.maximum(np.ceil(cx - dx), 0)
    hi = np.minimum(np.floor(cx + dx), width - 1)
    count = np.where(np.abs(y) <= radius, np.maximum(hi - lo + 1, 0), 0)
    return float(count.sum() / (width * height))


def estimate_image_circle(pmap, n_frames, percentile=99.0, margin_fraction=0.01, dark_ratio=0.35,
                          ransac_thr=None, seed=0):
    """Estimate the image circle from a brightness map. Returns a dict with ``found`` and diagnostics."""
    h, w = pmap.shape
    if ransac_thr is None:      # the port outline is only approximately circular: ~16 px at 2704 wide
        ransac_thr = max(3.0, 0.006 * w)
    coarse, dark, thr = coarse_boundary(pmap, dark_ratio)
    dark_fraction = float(dark.mean())
    out = {"found": False, "dark_fraction": dark_fraction, "dark_threshold": thr,
           "n_coarse_points": int(len(coarse))}
    if dark_fraction < MIN_DARK_FRACTION or len(coarse) < MIN_BOUNDARY_POINTS:
        out["reason"] = "no dark region connected to the frame border"
        return out
    r_range = (0.3 * w, 1.2 * w)
    circle, inl = ransac_circle(coarse, thr=ransac_thr, r_range=r_range, seed=seed)
    if circle is None:
        out["reason"] = "no circle in the dark-region boundary"
        return out
    scale = w / 2704.0
    half = max(40, round(150 * scale))
    for _ in range(3):
        pts, widths = radial_edges(pmap, circle, thr, half=half)
        if len(pts) < MIN_BOUNDARY_POINTS:
            out["reason"] = f"only {len(pts)} sharp radial edges"
            return out
        circle, inl = ransac_circle(pts, thr=ransac_thr, r_range=r_range, seed=seed)
        if circle is None:
            out["reason"] = "RANSAC failed on radial edges"
            return out
    inlier_fraction = float(inl.mean())
    out.update(n_edge_points=int(len(pts)), n_inliers=int(inl.sum()), inlier_fraction=inlier_fraction)
    if inlier_fraction < MIN_INLIER_FRACTION or inl.sum() < MIN_BOUNDARY_POINTS:
        out["reason"] = "dark boundary is not circular enough to be an image circle"
        return out
    cx, cy, r = (float(v) for v in circle)
    res = circle_residuals(pts, circle)
    rms = float(np.sqrt(np.mean(res[inl] ** 2)))
    # Circle vs ellipse on one common, loosely trimmed point set (not biased towards the circle's inliers).
    c2 = circle_lsq(pts, circle)
    circle_loose_rms = float(np.sqrt(np.mean(circle_residuals(pts, c2) ** 2)))
    ell = ellipse_fit(pts)
    better = bool(ell and ell["rms_px"] < 0.7 * circle_loose_rms and circle_loose_rms - ell["rms_px"] > 1.0)
    margin = float(margin_fraction * r)
    # how far inside the fitted circle the measured edge reaches (negative residual = dark inside the circle)
    inward = np.maximum(-res, 0.0)
    yy, xx = np.nonzero(dark)
    dark_inside = int((np.hypot(xx - cx, yy - cy) <= r - margin).sum())
    ang = np.degrees(np.arctan2(pts[inl, 1] - cy, pts[inl, 0] - cx)) % 360
    arc = np.unique((ang // 5).astype(int))
    out.update(
        found=True,
        image_circle={
            "cx": cx, "cy": cy, "r": r, "margin_px": margin,
            "method": (f"per-pixel p{percentile:g} brightness; radial half-level edge; "
                       f"RANSAC ({ransac_thr:.1f} px) + geometric least-squares circle"),
            "n_frames": int(n_frames), "fit_rms_px": rms,
            "fraction_of_frame_inside": fraction_inside(w, h, cx, cy, r - margin),
        },
        circle_rms_common_px=circle_loose_rms, ellipse=ell, ellipse_clearly_better=better,
        edge_width_10_90_px_median=float(np.nanmedian(widths)),
        inward_deviation_px_p99=float(np.percentile(inward, 99)),
        inward_deviation_px_max=float(inward.max()),
        outward_deviation_px_p99=float(np.percentile(np.maximum(res, 0.0), 99)),
        dark_pixels_inside_valid=dark_inside,
        dark_pixels_inside_valid_fraction_of_frame=dark_inside / (w * h),
        fraction_edges_inside_margin=float(np.mean(res < -margin)),
        arc_coverage_deg=int(5 * len(arc)),
        points=pts, inliers=inl,
    )
    return out


# ---------------------------------------------------------------------------
# run directory handling

def draw_overlay(background, est, path):
    img = np.clip(background.astype(np.float32) * 1.3 + 12, 0, 255).astype(np.uint8)
    if img.ndim == 2:
        img = cv2.cvtColor(img, cv2.COLOR_GRAY2BGR)
    h, w = img.shape[:2]
    pad = round(0.04 * w)
    img = cv2.copyMakeBorder(img, pad, pad, pad, pad, cv2.BORDER_CONSTANT, value=(40, 25, 25))
    cv2.rectangle(img, (pad, pad), (pad + w - 1, pad + h - 1), (160, 160, 160), 1)
    c = est["image_circle"]
    shift = 4
    fix = lambda v: int(round(v * (1 << shift)))
    centre = (fix(c["cx"] + pad), fix(c["cy"] + pad))
    for (x, y), ok in zip(est["points"], est["inliers"]):
        cv2.circle(img, (int(x + pad), int(y + pad)), 2, (255, 200, 0) if ok else (0, 0, 255), -1)
    cv2.circle(img, centre, fix(c["r"]), (0, 255, 255), 2, cv2.LINE_AA, shift)
    cv2.circle(img, centre, fix(c["r"] - c["margin_px"]), (0, 255, 0), 2, cv2.LINE_AA, shift)
    cv2.drawMarker(img, (int(c["cx"] + pad), int(c["cy"] + pad)), (0, 255, 255), cv2.MARKER_CROSS, 30, 2)
    lines = [f"circle cx={c['cx']:.1f} cy={c['cy']:.1f} r={c['r']:.1f} rms={c['fit_rms_px']:.2f} px",
             f"yellow: fit; green: valid limit r-{c['margin_px']:.1f}; blue/red: edge inliers/outliers",
             f"valid fraction of frame {c['fraction_of_frame_inside']:.4f}; {c['n_frames']} frames"]
    for i, t in enumerate(lines):
        for colour, thick in (((0, 0, 0), max(4, w // 300)), ((255, 255, 255), max(1, w // 1300))):
            cv2.putText(img, t, (pad + round(0.2 * w), pad + round(0.05 * h) * (i + 1)), cv2.FONT_HERSHEY_SIMPLEX,
                        w / 2200.0, colour, thick, cv2.LINE_AA)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not cv2.imwrite(str(path), cv2.resize(img, None, fx=0.5, fy=0.5, interpolation=cv2.INTER_AREA),
                       [cv2.IMWRITE_JPEG_QUALITY, 90]):
        raise OSError(f"could not write {path}")


def write_image_circle(run_dir, circle):
    """Add/replace the top-level ``image_circle`` key of intrinsics.json; every other value is unchanged."""
    path = Path(run_dir) / "intrinsics.json"
    backup = Path(run_dir) / "intrinsics.before_image_circle.json"
    raw = path.read_bytes()
    data = json.loads(raw)
    if "image_circle" not in data:          # the current file is the true "before" state
        backup.write_bytes(raw)
    data["image_circle"] = circle
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=1))   # same format as checkerboard_intrinsics.py
    os.replace(tmp, path)


def process_run(run_dir, frames_root=None, max_frames=400, percentile=99.0, margin_fraction=0.01,
                dry_run=False):
    """Estimate for one intrinsics run dir; write only for eis_mode "Off". Returns a JSON-able summary."""
    run_dir = Path(run_dir).resolve()
    det = json.loads((run_dir / "detections.json").read_text())
    intr_path = run_dir / "intrinsics.json"
    intr = json.loads(intr_path.read_text()) if intr_path.is_file() else None
    run = det.get("summary", {}).get("run", {})
    eis = (intr or {}).get("eis_mode", run.get("eis_mode"))
    root = Path(frames_root) if frames_root else run_dir.parent.parent
    files = [r["frame_file"] for r in det["records"] if "frame_file" in r]
    stack = load_frames(root, files, max_frames)
    n, h, w = stack.shape
    res = (intr or {}).get("resolution")
    if res and (res["width"], res["height"]) != (w, h):
        raise ValueError(f"frames are {w}x{h} but intrinsics.json says {res['width']}x{res['height']}")
    pmap = percentile_map(stack, percentile)
    est = estimate_image_circle(pmap, n, percentile, margin_fraction)
    summary = {k: v for k, v in est.items() if k not in ("points", "inliers")}
    summary.update(run_dir=str(run_dir), eis_mode=eis, n_frames=n, written=False)
    if not est["found"]:
        return summary
    # sanity: every detected checkerboard corner was seen by the camera
    corners = [r["corners_sb"] for r in det["records"] if r.get("corners_sb")]
    if corners:
        pts = np.concatenate([np.asarray(c, float).reshape(-1, 2) for c in corners])
        c = est["image_circle"]
        d = np.hypot(pts[:, 0] - c["cx"], pts[:, 1] - c["cy"])
        summary["checkerboard_corners"] = {
            "n": int(len(pts)), "outside_valid_limit": int((d > c["r"] - c["margin_px"]).sum()),
            "outside_circle": int((d > c["r"]).sum()), "max_distance_over_r": float(d.max() / c["r"])}
    if str(eis) != "Off" or dry_run:
        return summary
    if intr is None:
        raise FileNotFoundError(f"{intr_path} is missing; run checkerboard_intrinsics.py first")
    write_image_circle(run_dir, est["image_circle"])
    background = np.median(stack[:: max(1, n // 15)][:15], axis=0).astype(np.uint8)
    draw_overlay(background, est, run_dir / "qa" / "image_circle.jpg")
    summary["written"] = True
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dirs", nargs="+", help="intrinsics run dir(s), e.g. calibration_runs/intrinsics/A/off")
    ap.add_argument("--frames-root", help="directory the frame paths are relative to (default: <run>/../..)")
    ap.add_argument("--max-frames", type=int, default=400, help="evenly spaced frames to use; 0 = all")
    ap.add_argument("--percentile", type=float, default=99.0)
    ap.add_argument("--margin-fraction", type=float, default=0.01, help="inward safety margin as a fraction of r")
    ap.add_argument("--dry-run", action="store_true", help="report only; write nothing")
    args = ap.parse_args(argv)
    for run_dir in args.run_dirs:
        s = process_run(run_dir, args.frames_root, args.max_frames, args.percentile, args.margin_fraction,
                        args.dry_run)
        print(json.dumps(s, indent=1))
        if str(s["eis_mode"]) != "Off":
            print(f"{s['run_dir']}: eis_mode {s['eis_mode']!r}: "
                  + ("a circular dark boundary EXISTS (not expected)" if s["found"] else "no image circle found")
                  + f"; dark border fraction {s['dark_fraction']:.4f}; nothing written")
        elif not s["found"]:
            print(f"{s['run_dir']}: Off mode but no image circle found ({s['reason']}); nothing written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
