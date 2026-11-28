#!/usr/bin/env python3
"""Pass/fail coverage check for a checkerboard intrinsics run.

Reads the `coverage` block that tools/checkerboard_intrinsics.py writes into intrinsics.json
(16x9 occupancy grid of detected corners) and reports, per image region, whether enough
corners were observed for the lens model to be trusted there rather than extrapolated.

    .venv/bin/python -I tools/checkerboard_coverage_check.py calibration_runs/intrinsics/A/*/intrinsics.json

Exit code 0 if every run passes, 1 otherwise. Thresholds are conservative defaults (override
with --min-cell, --min-region); they are guidance for planning new recordings, not a proof of
accuracy, which comes from the held-out reprojection error.
"""
import argparse
import json
import sys

# Region -> (row range, col range) on the 16x9 grid, rows top->bottom.
REGIONS = {
    "top_left": ((0, 3), (0, 4)), "top_centre": ((0, 3), (4, 12)), "top_right": ((0, 3), (12, 16)),
    "mid_left": ((3, 6), (0, 4)), "centre": ((3, 6), (4, 12)), "mid_right": ((3, 6), (12, 16)),
    "bottom_left": ((6, 9), (0, 4)), "bottom_centre": ((6, 9), (4, 12)), "bottom_right": ((6, 9), (12, 16)),
}


def check(path, min_cell, min_region, min_cell_fraction):
    with open(path) as f:
        cov = json.load(f)["coverage"]
    return check_cov(cov, min_cell, min_region, min_cell_fraction)


def check_cov(cov, min_cell=5, min_region=150, min_cell_fraction=0.6):
    """Same verdict from a coverage dict (the `coverage` block of intrinsics.json or a quick check)."""
    occ = cov["occupancy"]
    rows = []
    ok_all = True
    for name, ((r0, r1), (c0, c1)) in REGIONS.items():
        cells = [occ[i][k] for i in range(r0, r1) for k in range(c0, c1)]
        pts = sum(cells)
        covered = sum(1 for v in cells if v >= min_cell)
        frac = covered / len(cells)
        ok = pts >= min_region and frac >= min_cell_fraction
        ok_all &= ok
        rows.append((name, pts, covered, len(cells), frac, ok))
    return ok_all, rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("intrinsics", nargs="+", help="intrinsics.json files")
    ap.add_argument("--min-cell", type=int, default=5, help="corners for a grid cell to count as covered (default 5)")
    ap.add_argument("--min-region", type=int, default=150, help="corners required per region (default 150)")
    ap.add_argument("--min-cell-fraction", type=float, default=0.6, help="fraction of a region's cells covered (default 0.6)")
    a = ap.parse_args(argv)
    all_ok = True
    for p in a.intrinsics:
        ok, rows = check(p, a.min_cell, a.min_region, a.min_cell_fraction)
        all_ok &= ok
        print(f"{'PASS' if ok else 'FAIL'}  {p}")
        for name, pts, covered, n, frac, rok in rows:
            print(f"    {'ok ' if rok else 'LOW'} {name:14s} {pts:6d} corners  {covered:2d}/{n} cells ({frac:.0%})")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
