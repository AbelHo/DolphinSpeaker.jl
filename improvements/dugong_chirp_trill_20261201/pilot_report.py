"""Score all independently held pilot audio and a separate full-file replay."""
import argparse
from collections import Counter
import os
from pathlib import Path

import numpy as np
from scipy import signal
import soundfile as sf

from corpus import HOP, KINDS, Region, SR, pilot
from detector import PROPOSAL_FLOOR, Spectrogram
from pilot_run import ARTIFACTS, configure
from scoring import (TABLE_HEADER, choose_cutoff, digest, dump, gate, load_blocks,
                     row_line, score, threshold_curve, write_raven)
from training import get_model, scan_saved

PREFIX = 29 * 60
HERE = Path(__file__).resolve().parent


def collect(records, regions, dest, phase, folds):
    return [block for f in folds for block in load_blocks(
        records, [r for r in regions if r.fold == f], dest / f"{phase}_fold{f+1}")]


def fit_name(folds):
    return "fit_" + "".join(str(f + 1) for f in sorted(folds))


def matched_curve_plot(output, stages):
    import matplotlib.pyplot as plt

    fig, panels = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey=True, constrained_layout=True)
    for panel, (phase, stage) in zip(panels.flat, (
        ("base", "held"), ("mined", "held"), ("base", "refit"), ("mined", "refit")
    )):
        report = stages[phase]
        curves = report["held_curves"] if stage == "held" else {"full refit": report["refit_curve"]}
        for j, (name, curve) in enumerate(curves.items()):
            p = [value["precision"] for value in curve]
            color = f"C{j}"
            panel.plot([v["recalls"][0] for v in curve], p, color=color, label=name)
            panel.plot([v["recalls"][1] for v in curve], p, "--", color=color, alpha=0.7)
        panel.axhline(0.8, ls=":", color="0.5")
        panel.axvline(0.9, ls=":", color="0.5")
        panel.set(title=f"{phase.capitalize()} • {'held bouts' if stage == 'held' else 'full-pilot replay'}",
                  xlim=(0, 1.02), ylim=(0, 1.02))
        panel.legend(frameon=False, fontsize=8)
    fig.supxlabel("Recall (chirp solid, trill dashed)")
    fig.supylabel("Pooled Raven-relative precision")
    fig.savefig(output, dpi=135)
    plt.close(fig)


def box_plot(output, record, held, refit):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    trills = [[x] for x in record.targets if x.kind == "trill"]
    pair = [x for x in record.targets if x.selection in ("633", "634")]
    groups = trills + [pair]
    held_map = {x["selection"]: x for x in held["dispositions"]}
    refit_map = {x["selection"]: x for x in refit["dispositions"]}
    fig, panels = plt.subplots(3, 3, figsize=(15, 9), constrained_layout=True)

    def rectangle(panel, box, color, origin, style):
        a, b, lo, hi = box[:4]
        panel.add_patch(Rectangle((a - origin, lo / 1000), b - a, (hi - lo) / 1000, fill=False,
                                  edgecolor=color, linewidth=1.1, ls=style))

    with sf.SoundFile(record.path) as stream:
        for group, panel in zip(groups, panels.flat):
            a = max(0, min(x.start for x in group) - 0.17)
            b = min(record.frames / SR, max(x.end for x in group) + 0.17)
            stream.seek(int(a * SR))
            pcm = stream.read(int((b - a) * SR), dtype="float32")
            f, t, power = signal.spectrogram(pcm, fs=SR, nperseg=1024, noverlap=832, scaling="spectrum")
            db = 10 * np.log10(np.maximum(power, 1e-12))
            top = np.quantile(db[(f >= 250) & (f < 16000)], 0.995)
            panel.pcolormesh(t, f / 1000, db, shading="auto", cmap="magma", vmin=top - 42, vmax=top)
            notes = []
            for label in group:
                rectangle(panel, [label.start, label.end, label.low, label.high], "white", a, "-")
                h, r = held_map[label.selection], refit_map[label.selection]
                for state, color in ((h, "#67ecff"), (r, "#b8fa66")):
                    if state["prediction"] is not None:
                        rectangle(panel, state["prediction"], color, a, "-")
                    elif state["nearest_proposal"] is not None:
                        rectangle(panel, state["nearest_proposal"]["prediction"], color, a, ":")
                notes.append(f"{label.selection}  {h['status']} / {r['status']}")
            panel.set(title="\n".join(notes), xlim=(0, b - a), ylim=(0.25, 16))
            panel.title.set_fontsize(8)
    fig.supxlabel("Seconds from each displayed interval start")
    fig.supylabel("Frequency (kHz)")
    fig.legend(handles=[Line2D([], [], color="0.3", label="Raven (white on plot)"),
                        Line2D([], [], color="#10abc2", label="held bout"),
                        Line2D([], [], color="#6ca91d", label="full-file replay"),
                        Line2D([], [], color="0.4", linestyle=":", label="nearest miss proposal")],
               loc="outside upper center", ncol=4, frameon=False)
    fig.savefig(output, dpi=125)
    plt.close(fig)


def details(held, refit):
    h, r = ({x["selection"]: x for x in s["dispositions"]} for s in (held, refit))
    ids = [x["selection"] for x in held["dispositions"] if x["type"] == "trill"] + ["633", "634"]
    lines = ["| Raven selection | Type | Time (s) | Frequency (kHz) | Held fit | Full replay |",
             "|---|---|---:|---:|---|---|"]
    for k in ids:
        row = h[k]
        a, b, low, high = row["truth"]
        name = lambda x: f"IoU {x['iou']:.3f}" if x["status"] == "matched" else x["status"]
        lines.append(f"| {k} | {row['type']} | {a:.4f}–{b:.4f} | {low/1000:.2f}–{high/1000:.2f} | "
                     f"{name(h[k])} | {name(r[k])} |")
    return lines


def report_text(stages, artifacts, first_call, receipt):
    base, mined = stages["base"], stages["mined"]
    lines = [
        "# Dugong chirp and trill pilot",
        "",
        "The detector was fitted from random initialization using just `D1_080426/20260411_020000.flac`.",
        f"The independent held-bout pool covers 3,000 seconds, with 313 chirps and eight trills. "
        f"The first target starts at {first_call:.4f} s. All predictions count against Raven, including "
        "background between bouts and the prefix with no target rows.",
        "",
        f"The mined held-bout result **{'passed' if gate(mined['held']) else 'missed'}** the three-part gate "
        "of both recalls above 90% and pooled precision above 80%. Each fold uses a cutoff shared by both subtypes. "
        "Full-pilot replay measures performance on audio used for fitting.",
        "",
        "## Full-duration scores",
        "",
        *TABLE_HEADER,
    ]
    for phase, summary in stages.items():
        for scope in ("held", "refit"):
            lines.append(row_line(f"{phase} {scope}, IoU 0.30", summary[scope]))
            lines.append(row_line(f"{phase} {scope}, IoU 0.50", summary[f"{scope}_50"]))
    lines.extend(("", "## Thresholds and independent held folds", "",
                  "Each cutoff came from the two complementary inner holdouts, using singleton fits "
                  "trained on the opposite fold. The pooled full-refit setting was picked on outer-fold "
                  "predictions, then applied to the continuous refit scan.",
                  "", *TABLE_HEADER))
    for phase, summary in stages.items():
        for f, s in summary["folds"].items():
            lines.append(row_line(f"{phase} fold {f} at {s['cutoff']:.8f}", s))
        lines.append(row_line(f"{phase} replay at {summary['refit']['cutoff']:.8f}", summary["refit"]))
    lines.extend(("", "| Setting | Unmatched in first 29 min | Unmatched before first target |",
                  "|---|---:|---:|"))
    for phase, s in stages.items():
        for scope in ("held", "refit"):
            lines.append(f"| {phase} {scope} | {s[scope]['prefix_false_alarms']} | {s[f'{scope}_precall']} |")
    lines.extend(("", "## Proposal and timing diagnostics", "", *TABLE_HEADER))
    for phase, s in stages.items():
        for name, summary in s["stages"].items():
            lines.append(row_line(f"{phase} held {name}", summary))
    for phase, s in stages.items():
        lines.append("")
        diagnoses = Counter(x["status"] for x in s["held"]["dispositions"] if x["status"] != "matched")
        lines.append(f"In the {phase} held fit, " + ", ".join(f"{v} {k}" for k, v in sorted(diagnoses.items())) + "."
                     if diagnoses else f"The {phase} held fit had no misses.")
    lines.extend(("", "## Trills and overlapping chirps", "", *details(mined["held"], mined["refit"]), "",
                  "The per-selection ledger covers every target. Miss categories use maximum-cardinality "
                  "one-to-one matching at each stage. A candidate centered inside a label that still loses "
                  "the pre-suppression match is classified under boundaries or competition.", "",
                  "## Reproduction and evidence", "",
                  "`python run_job.py runs/pilot.log python -u pilot_run.py` trains all seven roles. "
                  "`python pilot_report.py` runs whole-file replay, scores at both IoUs, and regenerates this report. "
                  "See the [execution notes](REPRODUCE.md) for the CUDA environment.", "",
                  "The seven fits and their held scans used `377a69d`. The whole-file replay used integer "
                  "sample-grid decoding. The earlier decoder's equivalent 16/32 s partition check differed "
                  "by at most 1.954 μs because the offset was added in float32 before conversion to absolute time.", "",
                  f"- [Sample ownership and annotation inventory]({artifacts}/coverage.json)",
                  f"- Artifact manifest SHA-256 `{receipt}`. [Model and prediction digests]({artifacts}/manifest.json).",
                  f"- [Counts, thresholds, precise timing errors, curves, and per-selection ledger]({artifacts}/metrics.json)",
                  f"- [Precision–recall curves]({artifacts}/precision_recall.png)",
                  f"- [Spectrograms with Raven and predicted boxes]({artifacts}/trills_and_overlap.png)",
                  f"- Raven prediction exports are in `{artifacts}/raven/`. Permissive pre- and post-suppression "
                  "arrays and both checkpoints are retained per training role.", ""))
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ARTIFACTS)
    parser.add_argument("--report", type=Path, default=HERE / "PILOT_REPORT.md")
    args = parser.parse_args()
    output = args.output.resolve()
    records, regions, _ = pilot()
    device = configure()
    spec = Spectrogram().to(device)
    record = next(iter(records.values()))
    first_call = min(x.start for x in record.targets)
    entire = [Region(record.key, 0, record.frames, 0)]
    all_folds = set(range(3))
    stages = {}
    for phase in ("base", "mined"):
        role = output / fit_name(all_folds)
        model = get_model(role / f"{phase}.pt", device)
        scan_saved(model, spec, records, entire, role / f"{phase}_whole")
        full_blocks = load_blocks(records, entire, role / f"{phase}_whole")
        held, cutoffs, folds, inner_curves, held_curves = [], {}, {}, {}, {}
        for f in sorted(all_folds):
            complement = all_folds - {f}
            inner = [block for train in sorted(complement) for block in collect(
                records, regions, output / fit_name({train}), phase, complement - {train})]
            curve = threshold_curve(inner)
            cutoff = choose_cutoff(curve)["cutoff"]
            cutoffs[f] = cutoff
            name = f"fold {f+1}"
            inner_curves[name] = curve
            blocks = collect(records, regions, output / fit_name(complement), phase, [f])
            folds[str(f+1)] = score(blocks, cutoff, prefix=PREFIX)
            held_curves[name] = threshold_curve(blocks)
            held.extend(blocks)
        assert sum(b.region.end - b.region.start for b in held) == record.frames
        assert len({b.region for b in held}) == len(held)
        assert Counter(x.kind for b in held for x in b.truth) == {"chirp": 313, "trill": 8}
        common = choose_cutoff(threshold_curve(held))["cutoff"]
        stages[phase] = dict(
            folds=folds, inner_curves=inner_curves, held_curves=held_curves, refit_curve=threshold_curve(full_blocks),
            held=score(held, cutoffs, prefix=PREFIX, audit=True), held_50=score(held, cutoffs, 0.50),
            refit=score(full_blocks, common, prefix=PREFIX, audit=True), refit_50=score(full_blocks, common, 0.50),
            held_precall=score(held, cutoffs, prefix=first_call)["prefix_false_alarms"],
            refit_precall=score(full_blocks, common, prefix=first_call)["prefix_false_alarms"],
            stages={"permissive before suppression": score(held, PROPOSAL_FLOOR, layer="candidates"),
                    "permissive after suppression": score(held, PROPOSAL_FLOOR)})
        role_sets = [("held", held, cutoffs), ("full_refit", full_blocks, {0: common})]
        for name, blocks, thresholds in role_sets:
            rows = np.concatenate([b.reduced[b.reduced[:, 4] >= thresholds[b.region.fold]] for b in blocks])
            write_raven(output / "raven" / phase / name / (record.path.stem + ".Table.1.selections.txt"), rows)
    dump(output / "metrics.json", stages)
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/dugong-matplotlib")
    import matplotlib
    matplotlib.use("Agg")
    matched_curve_plot(output / "precision_recall.png", stages)
    box_plot(output / "trills_and_overlap.png", record, stages["mined"]["held"], stages["mined"]["refit"])
    manifest = {str(path.relative_to(output)): digest(path) for path in sorted(output.rglob("*"))
                if path.is_file() and path.name != "manifest.json"}
    dump(output / "manifest.json", {"files": manifest, "pilot_audio_sha256": digest(record.path)})
    args.report.write_text(report_text(stages, os.path.relpath(output, args.report.resolve().parent),
                                       first_call, digest(output / "manifest.json")))
    for key, s in stages.items():
        print(row_line(f"{key} held", s["held"]))
        print(row_line(f"{key} refit", s["refit"]))


if __name__ == "__main__":
    main()
