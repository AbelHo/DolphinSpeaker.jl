"""Figures for calibration_records/fit_reports/outlier_study_20261129.md (T17).

    .venv/bin/python -I calibration_records/fit_drivers/plot_outlier_study_20261129.py

Reads calibration_runs/t17/outlier_study/events.csv (written by outlier_study_20261129.jl); writes
calibration_records/fit_reports/figures/outlier_study_direction.png and outlier_study_features.png.
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
EVENTS = os.path.join(REPO, "calibration_runs", "t17", "outlier_study", "events.csv")
FIG = os.path.join(REPO, "calibration_records", "fit_reports", "figures")
ROW = {"top": "#1f77b4", "middle": "#7f7f7f", "bottom": "#d62728"}
FEATURES = [("level", "received level log10(peak envelope)", "lower"), ("disk", "|uv|² (grazing ray)", "higher"),
            ("estimator_disagreement_deg", "GCC vs SRP direction (deg)", "higher"), ("closure_abs", "|GCC closure| (samples)", "higher")]


def row_of(y):
    return "top" if y < 1520 / 3 else "middle" if y < 2 * 1520 / 3 else "bottom"


def roc(scores, labels):
    pts = sorted(zip(scores, labels), key=lambda t: -t[0])
    p = sum(labels) or 1
    n = (len(labels) - sum(labels)) or 1
    tp = fp = 0
    xs, ys = [0.0], [0.0]
    for _, lab in pts:
        tp += lab
        fp += 1 - lab
        xs.append(fp / n)
        ys.append(tp / p)
    return xs, ys


def main():
    with open(EVENTS, newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in ("v2_deg", "d_el", "d_az", "ann_y", "ann_x", "pred_x", "pred_y", "level", "disk", "estimator_disagreement_deg", "closure_abs"):
            r[k] = float(r[k]) if r[k] not in ("", "NaN") else math.nan
        r["out"] = r["outlier"] == "true"
        r["row"] = row_of(r["ann_y"])

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.6))
    for r in rows:
        if r["out"]:
            ax[0].scatter(r["d_az"], r["d_el"], s=18, color=ROW[r["row"]], alpha=0.8)
        ax[1].annotate("", xy=(r["pred_x"], r["pred_y"]), xytext=(r["ann_x"], r["ann_y"]),
                       arrowprops=dict(arrowstyle="->", color=ROW[r["row"]] if r["out"] else "#cccccc", lw=0.8 if r["out"] else 0.4))
    ax[0].axhline(0, color="k", lw=0.6)
    ax[0].axvline(0, color="k", lw=0.6)
    ax[0].set_xlabel("azimuth error (deg, + = prediction right of the clicker)")
    ax[0].set_ylabel("elevation error (deg, + = prediction above the clicker)")
    ax[0].set_title("Outliers (> 15°), coloured by where the clicker is in the picture")
    for k, c in ROW.items():
        ax[0].scatter([], [], color=c, label=f"clicker in the {k} third")
    ax[0].legend(fontsize=8, loc="lower right")
    ax[1].set_xlim(0, 2704)
    ax[1].set_ylim(1520, 0)
    ax[1].set_aspect("equal")
    ax[1].set_title("Marked clicker → v2 prediction (outliers coloured, inliers grey; all 6 fits)")
    for y in (1520 / 3, 2 * 1520 / 3):
        ax[1].axhline(y, color="k", lw=0.4, ls=":")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "outlier_study_direction.png"), dpi=110)

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    out = [r["level"] for r in rows if r["out"]]
    inl = [r["level"] for r in rows if not r["out"]]
    bins = [x / 10 for x in range(-50, -15)]
    ax[0].hist(inl, bins=bins, alpha=0.6, label=f"inliers (≤ 15°, n={len(inl)})", color="#2e7d32")
    ax[0].hist(out, bins=bins, alpha=0.6, label=f"outliers (> 15°, n={len(out)})", color="#c62828")
    ax[0].axvline(-3.71, color="k", ls="--", lw=1, label="threshold at 10% false rejects (−3.71)")
    ax[0].set_xlabel("received level, log10(peak envelope)")
    ax[0].set_ylabel("clicks")
    ax[0].legend(fontsize=8)
    for k, label, worse in FEATURES:
        sc = [(r[k] if worse == "higher" else -r[k]) for r in rows]
        sc = [s if not math.isnan(s) else -math.inf for s in sc]
        xs, ys = roc(sc, [int(r["out"]) for r in rows])
        ax[1].plot(xs, ys, label=label)
    ax[1].plot([0, 1], [0, 1], color="k", lw=0.5, ls=":")
    ax[1].axvline(0.10, color="k", lw=0.5, ls="--")
    ax[1].set_xlabel("false-reject rate (inliers flagged)")
    ax[1].set_ylabel("outliers flagged")
    ax[1].set_title("Single-rig features (pooled, 6 fits)")
    ax[1].legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "outlier_study_features.png"), dpi=110)


if __name__ == "__main__":
    main()
