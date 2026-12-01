"""Generate the April precision report and ranking curves from saved measurements."""
import argparse
import json
import os
from pathlib import Path

from audit import CATEGORY
from export_raven import ARTIFACTS
from data import HERE

ARM = {"cnn": "CNN confidence", "metadata": "Metadata ranker", "acoustic": "Metadata + acoustic"}
NAME = {
    "matched": "Matched Raven target",
    "timing_compatible_duplicate_with_band": "Timing-compatible extra, frequency-compatible",
    "timing_compatible_duplicate_time_only": "Timing-compatible extra, timing only",
    "timing_near_target": "Within 250 ms, temporal IoU below 0.30",
    "other_annotation_overlap": "Overlaps another annotated interval",
    "distant_in_target_file": "Distant in a file with target annotations",
    "file_without_targets": "File without chirp/trill annotations",
}


def line(name, r):
    a, b = (r["by_type"][t] for t in ("chirp", "trill"))
    precision = r["precision"] or 0
    return (f"| {name} | {a['hits']}/{a['total']} | {b['hits']}/{b['total']} | "
            f"{r['tp']:,} | {r['fp']:,} | {r['unmatched_per_hour']:,.2f} | "
            f"{r['detections_per_hour']:,.2f} | {precision:.3%} |")


HEADER = [
    "| Method or target | Chirps | Trills | TP | Unmatched | Unmatched/h | Reviewed/h | Precision |",
    "|---|---:|---:|---:|---:|---:|---:|---:|",
]


def audits(audit):
    counts = audit["counts"]
    fp = sum(counts.values()) - counts["matched"]
    lines = ["## Where the published April unmatched detections occur", "",
             f"The selected April CNN had {counts['matched']:,} matches and {fp:,} unmatched detections. "
             "The groups below are mutually exclusive. All unmatched detections count against Raven-relative precision. "
             "Unreviewed calls can be present in any group.", "",
             "| Unmatched category | Detections | Share |", "|---|---:|---:|"]
    for key in CATEGORY[1:]:
        n = counts.get(key, 0)
        lines.append(f"| {NAME[key]} | {n:,} | {n/fp:.2%} |")
    detail = ", ".join(f"{key} {n:,}" for key,n in sorted(audit["annotation_kind_counts"].items()))
    lines.extend(("", f"Overlaps with other annotations by kind were {detail}. A detection can overlap multiple kinds.",
                  "", "The stratified counts below use predicted box midpoint, duration, head, and CNN confidence.", "",
                  "| Dimension | Bin | Matched | Unmatched | Precision within bin |",
                  "|---|---|---:|---:|---:|"))
    for name, data in audit["strata"].items():
        edges = audit["intervals"][name]
        for i, (a,b) in enumerate(zip(edges,edges[1:])):
            label = f"{a:g} to {b:g}"
            n = data.get(f"{label} | matched",0)
            m = sum(data.get(f"{label} | {g}",0) for g in CATEGORY[1:])
            if n + m == 0:
                continue
            displayed = ("short" if i == 0 else "long") if name == "head" else label
            lines.append(f"| {name} | {displayed} | {n:,} | {m:,} | {n/(n+m):.3%} |")
    return lines


def scores(metrics):
    arms = metrics["arms"]
    lines = [
        "## Comparison on the same proposal pools", "",
        "Each base CNN generated the training and held proposals for its own outer split. "
        "All arms see identical post-suppression candidates at confidence 0.075 or greater. "
        "The training-date thresholds below come from that fold's own generator. Ranker scores on "
        "those dates come from cross-fitting within the outer training partitions.", "",
        *HEADER,
    ]
    for k, arm in arms.items():
        lines.append(line(ARM[k], arm["train_joint_recall"]))
    lines.extend(("", "Training cutoffs in outer fold order", "",
                  "| Method | Fold 1 | Fold 2 | Fold 3 | Fold 4 |", "|---|---:|---:|---:|---:|"))
    for k, arm in arms.items():
        lines.append("| " + ARM[k] + " | " + " | ".join(f"{arm['train_cutoffs'][str(i)]:.6f}" for i in range(4)) + " |")
    lines.extend(("", "### Same held review budgets", "",
                  "A pooled, label-free score cutoff spends up to the listed number of detections per hour. "
                  "Tied scores stay together. Actual review rates are shown.", "", *HEADER))
    for rate in ("2","10","50","200","1000"):
        for k, arm in arms.items():
            lines.append(line(f"{ARM[k]} ≤{rate}/h", arm["held_matched_budget"][rate]))
    lines.extend(("", "### Pooled held-label threshold search", "",
                  "These retrospective operating points use held labels. They describe ranking potential at a "
                  "common recall requirement. The training-calibrated results above measure transfer.", "", *HEADER))
    for recall in ("0.5","0.8","0.9"):
        for k, arm in arms.items():
            result = arm["oracle_joint_recall"][recall]
            name = f"{ARM[k]}, both >{float(recall):.0%}"
            lines.append(line(name, result) if result else f"| {name} | — | — | — | — | — | — | unavailable |")
    lines.extend(("", "The equal proposal pool's recall ceiling at floor 0.075", "", *HEADER,
                  line("All proposals", arms["cnn"]["full_pool"]), "",
                  "### Isolated, high-band and faint targets", "",
                  "A target is isolated if it has no other annotated chirp/trill center within ±10 s in its file. "
                  "The high-band group uses a Raven midpoint of at least 8 kHz.", "",
                  "| Method and point | Isolated | High band | Faint |", "|---|---:|---:|---:|"))
    for k, arm in arms.items():
        for key, result in [("training cutoff", arm["train_joint_recall"]),
                            ("50/h review", arm["held_matched_budget"]["50"]),
                            ("pooled >90%", arm["oracle_joint_recall"]["0.9"])]:
            if result is None:
                continue
            groups = result["subgroups"]
            nums = [f"{groups[t]['hits']}/{groups[t]['total']}" for t in
                    ("isolated_10s","high_band_midpoint_ge8khz","faint")]
            lines.append(f"| {ARM[k]}, {key} | " + " | ".join(nums) + " |")
    return lines


def calibration(metrics):
    lines = ["## Generator score distributions", "",
             "Each matched candidate comes from the one-to-one temporal match within its own proposal pool. "
             "Columns list P10, median, P90 and P99 for each distribution. Training proposals are in-sample to "
             "the base CNN. The difference in distributions is part of the calibration problem.", "",
             "| Fold | Role | Matched scores | Unmatched scores |", "|---|---|---:|---:|"]
    for fold, values in metrics["generator_confidence_distribution"].items():
        for role, data in values.items():
            a,b = (", ".join(f"{x:.3f}" for x in data[k]) for k in ("matched", "unmatched"))
            lines.append(f"| {int(fold)+1} | {role} | {a} | {b} |")
    return lines


def plot(metrics, output):
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/dugong-rank-matplotlib")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(10,4.4), constrained_layout=True)
    for i, (key, arm) in enumerate(metrics["arms"].items()):
        hours = arm["full_pool"]["hours"]
        pts = [x for x in arm["oracle_curve"] if x["detections"] and x["precision"]]
        rate = [x["detections"]/hours for x in pts]
        ax[0].plot(rate, [min(x["recalls"]) for x in pts], color=f"C{i}", label=ARM[key])
        ax[1].plot(rate, [x["precision"] for x in pts], color=f"C{i}", label=ARM[key])
        train = arm["train_joint_recall"]
        ax[0].scatter([train["detections_per_hour"]], [min(x["recall"] for x in
                      (train["by_type"]["chirp"], train["by_type"]["trill"]))], marker="x", color=f"C{i}")
        ax[1].scatter([train["detections_per_hour"]], [train["precision"]], marker="x", color=f"C{i}")
    ax[0].set(ylabel="Lower of chirp and trill recall", ylim=(0,1.03))
    ax[0].axhline(.9, color="0.55", linestyle=":")
    ax[1].set(ylabel="Raven-relative precision", yscale="log")
    for panel in ax:
        panel.set(xscale="log", xlabel="Detections to review per hour")
    ax[0].legend(frameon=False, fontsize=8)
    fig.savefig(output, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-dir", type=Path, default=ARTIFACTS)
    p.add_argument("--report", type=Path, default=HERE/"RESULTS.md")
    args = p.parse_args()
    metrics = json.loads((args.run_dir/"ranker_metrics.json").read_text())
    audit = json.loads((args.run_dir/"audit.json").read_text())
    plot(metrics, args.run_dir/"ranking_curves.png")
    rel = os.path.relpath(args.run_dir.resolve(), args.report.resolve().parent)
    intro = ["# April precision follow-up", "",
             "The April assessment covers 150 files and 123.31889 analyzed hours. "
             "The methods use the same 834 chirps and 240 trills, with temporal IoU 0.30, and include files "
             "without target annotations. See [experiment design and commands](README.md).", ""]
    final = ["", "## Evidence and Raven inspection", "",
             f"- [Audit counts by file and stratum]({rel}/audit.json).",
             f"- [Fold thresholds, metrics, provenance and complete ranking curves]({rel}/ranker_metrics.json).",
             f"- [Ranking plot]({rel}/ranking_curves.png). The crosses show training-calibrated points.",
             f"- [Raven selection tables for the April ranking experiment]({rel}/raven/).",
             f"- [Published CNN Raven tables across all three recording folders]({rel}/published_raven/).", ""]
    lines = intro + audits(audit) + [""] + scores(metrics) + [""] + calibration(metrics) + final
    args.report.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
