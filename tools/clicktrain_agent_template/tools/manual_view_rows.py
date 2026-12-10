#!/usr/bin/env python3
"""Print rows of the feature table as compact text (viewing only: no statistics, no selection, no filtering).

usage: python3 -I tools/manual_view_rows.py START [COUNT]      rows idx START .. START+COUNT-1 (default COUNT 400)

Columns: idx | t = detection time (s) | ici = ms since the previous detection | pp = peak-to-peak level (dB re full
scale) | cen = spectral centroid (kHz) | td3, td4 = delay of ch3, ch4 relative to ch5 (samples; 29 = failed estimate)
| xc3, xc4 = their correlation (percent; delays are reliable only when high, roughly > 60). '-' = no value.
"""
import csv, json, os, sys

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cfg = json.load(open(os.path.join(W, "config.json")))
start = int(sys.argv[1]) if len(sys.argv) > 1 else cfg["idx_from"]
count = int(sys.argv[2]) if len(sys.argv) > 2 else 400
stop = min(start + count - 1, cfg["idx_to"])
if start < cfg["idx_from"] or start > cfg["idx_to"]:
    sys.exit(f"START must be within your range {cfg['idx_from']}..{cfg['idx_to']}")


def num(x, nd=0, scale=1.0):
    try:
        v = float(x) * scale
    except ValueError:
        return "-"
    if v != v:
        return "-"
    return f"{v:.{nd}f}"


print("idx t ici pp cen td3 xc3 td4 xc4")
with open(cfg["features"], newline="") as fh:
    r = csv.DictReader(fh)
    for row in r:
        i = int(row["idx"])
        if i < start:
            continue
        if i > stop:
            break
        ici = float(row["ici_prev_ms"]) if row["ici_prev_ms"] not in ("", "NaN") else float("nan")
        print(i, num(row["t_start"], 4), "-" if ici != ici else (f"{ici:.2f}" if ici < 10 else f"{ici:.1f}" if ici < 100 else f"{ici:.0f}"),
              num(row["pp_db"]), num(row["centroid_khz"]), num(row["tdoa_ch3_smp"]), num(row["xcorr_ch3"], 0, 100),
              num(row["tdoa_ch4_smp"]), num(row["xcorr_ch4"], 0, 100))
if stop < cfg["idx_to"]:
    print(f"# next: python3 -I tools/manual_view_rows.py {stop + 1}")
else:
    print("# end of your range")
