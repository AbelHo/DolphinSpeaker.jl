"""Freeze-aware April evaluation, Raven round trips, and compact diagnostics."""
import json
from pathlib import Path
import resource
import time

import numpy as np

from common import CONFIG, FIT, GROUPS, HERE, KINDS, OLD, SR, digest, dump, verify_or_write
from engine import (BASE_ARMS, COMPLEXITY, analysis_root, calibrate_rotation, model_sources,
                    rotation, score_cohort)
from event import intervals, match
from generators import weight_root
from metrics import Scored, budget, calibrate, evaluate
from raven_io import read_table, reference_ledger, write_table


def masks_for(files, value):
    return {f.recording.key: f.scores >= value for f in files}


def write_predictions(files, mask, target, originals=None):
    counts, receipts = np.zeros(3, dtype=int), {}
    for f in files:
        key = f.recording.key
        path = target / "raven" / f"{key}.Table.1.selections.txt"
        base_boxes = f.boxes if originals is None else originals[key]
        source_indices = write_table(path, key, base_boxes, f.scores, mask[key], f.boxes[:, 5])
        box, indices, scores = read_table(path)
        if (not np.array_equal(box[:, :2], f.boxes[source_indices, :2])
                or not np.array_equal(indices, source_indices)
                or not np.array_equal(scores, f.scores[source_indices])):
            raise ValueError(f"Raven time/score round trip changed {key}")
        expected = match(intervals(f.recording.targets), f.boxes[mask[key], :2], .30)
        n_tp, n_fp, n_fn = reference_ledger(target / "selections" / f"{key}.json", f.recording, box, indices, scores)
        assert (n_tp, n_fp, n_fn) == (len(expected), int(mask[key].sum())-len(expected),
                                     len(f.recording.targets)-len(expected)), key
        counts += (n_tp, n_fp, n_fn)
        receipts[key] = dict(rows=len(indices), sha256=digest(path), frames=f.recording.frames)
    output = dict(tp=int(counts[0]), unmatched=int(counts[1]), fn=int(counts[2]), files=receipts)
    dump(target / "raven_manifest.json", output)
    return output


def compact(result):
    return {key: val for key, val in result.items() if key not in ("by_recording", "curves")}


def metrics_row(profile, arm, result):
    if result is None:
        return f"| {arm} | {profile} | Infeasible | — | — | — | — | — | — | — |"
    x = result["thresholds"]["0.3"]
    a, b = (x["by_type"][k] for k in KINDS)
    precision = f'{x["precision"]:.2%}' if x["precision"] is not None else "—"
    return (f'| {arm} | {profile} | {a["tp"]}/{a["total"]} | {b["tp"]}/{b["total"]}'
            f' | {x["tp"]:,} | {x["fp"]:,} | {x["fn"]:,} | {precision} | {x["f1"]:.4f}'
            f' | {x["f2"]:.4f} |')


def held(output, records, regions, inventory, floor, tag, device):
    start = time.monotonic()
    roles, by_arm, source = {}, {}, {}
    selected_files = []
    for group in GROUPS:
        split = rotation(group)
        root = analysis_root(output, split, floor, tag)
        frozen_file = root / "calibration.json"
        if not frozen_file.exists():
            raise FileNotFoundError(f"Freeze calibration before evaluation: {root}")
        frozen = json.loads(frozen_file.read_text())
        # The archives hash the original arm order in the model fit, even
        # though JSON output sorts keys.
        arms = tuple(json.loads((root / "fit.json").read_text())["arm_names"])
        files, sha = score_cohort(root, output, records, regions, inventory, split, group, floor, arms, device)
        if sha != frozen["proposal_generator_sha256"]:
            raise ValueError(f"Inference generator differs from calibrated generator for {group}")
        for arm, scored in files.items():
            by_arm.setdefault(arm, []).extend(scored)
        lead = frozen["selected"]
        selected_files.extend(files[lead])
        roles[group] = dict(chooser=lead, calibration=split.calibration, fit=split.fitting,
                            calibration_sha256=digest(frozen_file),
                            cutoffs={k: point["cutoffs"] for k, point in frozen["arms"].items()},
                            calibration_points={k: v["operating_points"] for k,v in frozen["arms"].items()})
        source.update({f.recording.key: group for f in files["cnn"]})

    by_arm["calibration_selected"] = selected_files
    directory = output / "evaluation" / tag / f"floor-{floor:g}"
    directory.mkdir(parents=True, exist_ok=True)
    result = {}
    for arm, scores in by_arm.items():
        is_selected = arm == "calibration_selected"
        def cutoff_for(f, profile):
            primary = roles[source[f.recording.key]]
            name = primary["chooser"] if is_selected else arm
            return primary["cutoffs"][name][profile]

        print(f"summarize held {floor:g}/{arm}: {len(scores)} files", flush=True)
        arm_results = {}
        for profile in CONFIG["evaluation"]["profiles"]:
            cuts = [cutoff_for(f, profile) for f in scores]
            role_feasible = {source[f.recording.key]: cut is not None for f, cut in zip(scores, cuts)}
            if any(cut is None for cut in cuts):
                arm_results[profile] = dict(feasible_by_rotation=role_feasible, metrics=None)
                continue
            selected = {f.recording.key: f.scores >= cut for f, cut in zip(scores, cuts)}
            detail = evaluate(scores, selected, directory / arm / profile, diagnostics=profile=="f2",
                              curves=profile=="f2")
            arm_results[profile] = dict(metrics=compact(detail), feasible_by_rotation=role_feasible)
            if is_selected:
                originals = {f.recording.key: f.boxes for f in by_arm["cnn"]}
                raven = write_predictions(scores, selected, directory / arm / profile, originals)
                x = detail["thresholds"]["0.3"]
                assert (raven["tp"], raven["unmatched"], raven["fn"]) == (x["tp"], x["fp"], x["fn"])
        for rate in CONFIG["evaluation"]["review_rates_per_hour"]:
            selected = budget(scores, rate)
            key = f"review_{rate}"
            metrics = evaluate(scores, selected, directory / arm / key, diagnostics=False)
            arm_results[key] = dict(metrics=compact(metrics), slots=sum(int(x.sum()) for x in selected.values()))
            if is_selected:
                originals = {f.recording.key: f.boxes for f in by_arm["cnn"]}
                write_predictions(scores, selected, directory / arm / key, originals)
        hindsight = calibrate(scores)
        result[arm] = dict(recordings=len(scores), profiles=arm_results,
                           hindsight=hindsight["operating_points"],
                           proposal_ceiling=hindsight["feasibility"]["proposal_ceiling"])
    differences = {}
    if "acoustic" in result:
        base = result["acoustic"]["profiles"]["f2"]["metrics"]["by_date"]
        for arm, status in result.items():
            days = status["profiles"]["f2"]["metrics"]["by_date"]
            differences[arm] = {key: {metric: (days[key]["0.3"][metric] - base[key]["0.3"][metric])
                                      for metric in ("tp", "fp", "fn", "f2")}
                                for key in days}
    summary = dict(floor=floor, results=result, split=roles, day_differences_from_acoustic=differences,
                   seconds=time.monotonic()-start, max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    dump(directory / "summary.json", summary)
    return summary


def final_freeze(output, root, calibration, floor, arm, selection_origin):
    assert calibration["target"] == "B" and arm == calibration["selected"]
    model_receipt = root / "models.json"
    weight = weight_root(output, "ACD") / "base.pt"
    sha = digest(weight)
    if sha != calibration["proposal_generator_sha256"]:
        raise ValueError("Final scoring weight differs from calibration generator")
    old_freeze = json.loads((OLD / "frozen_april.json").read_text())
    protocol = dict(schema="dugong-contour-frozen-v1", method=arm,
                    detector=dict(old_freeze["decoder"], columns=old_freeze["decoder"]["channels"],
                                  admission_floor=floor, sample_rate=SR, channels=1,
                                  coordinate_policy="decoded start/end/center rounded to sample grid before NMS"),
                    train_groups=list("ACD"), calibration_groups=["B"], calibration_scope="April development",
                    cutoffs=calibration["arms"][arm]["cutoffs"],
                    calibration_results=calibration["arms"][arm]["operating_points"],
                    proposal_ceiling=calibration["arms"][arm]["feasibility"]["proposal_ceiling"],
                    selection_origin=selection_origin, source_sha256=model_sources(),
                    generator=dict(path=str(weight.relative_to(output)), sha256=sha),
                    model_manifest=dict(path=str(model_receipt.relative_to(output)), sha256=digest(model_receipt)),
                    calibration=dict(path=str((root / "calibration.json").relative_to(output)),
                                     sha256=digest(root / "calibration.json")),
                    independent_confirmation="pending", julia_promotion="pending independent fixed-cutoff pass")
    out = output / ("frozen.json" if floor == .075 else "frozen-recall.json")
    verify_or_write(out, protocol)
    return protocol


def report(output, floor, tag, summary, packaged=None):
    folder = output / "evaluation" / tag / f"floor-{floor:g}"
    report_path = folder / "APRIL_RESULTS.md"
    rel = lambda path: Path(path).relative_to(HERE).as_posix()
    lines = [
        "# April contour verifier results", "",
        f"The mutually exclusive fit, calibration and evaluation pairs cover 150 files and 123.31889 hours "
        f"at admission floor {floor:g}. The detector scanned from 0.05 before frequency-aware suppression. "
        f"The official denominator is 834 Raven chirps and 240 Raven trills. Unmatched detections can include "
        f"previously unannotated calls. All results are April development evidence.", "",
        "The second-seed, synthetic-contour and audio-only ablations use evaluation group B. "
        "Their rows use that group's denominators and should be compared with the same dates in the main arms.", "",
        "| Method | Frozen profile | Chirps | Trills | TP | Unmatched | FN | Precision | F1 | F2 |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name, arm in summary["results"].items():
        for profile in CONFIG["evaluation"]["profiles"]:
            lines.append(metrics_row(profile, name, arm["profiles"][profile]["metrics"]))
    lines.extend(("", "| Method | Reviews/h | Slots | Matches | Precision |",
                  "|---|---:|---:|---:|---:|"))
    for name, arm in summary["results"].items():
        for rate in CONFIG["evaluation"]["review_rates_per_hour"]:
            profile = arm["profiles"][f"review_{rate}"]
            x = profile["metrics"]["thresholds"]["0.3"]
            precision = f'{x["precision"]:.2%}' if x["precision"] is not None else "—"
            lines.append(f"| {name} | {rate} | {profile['slots']:,} | {x['tp']:,} | {precision} |")
    lines.extend(("", "The fixed-cutoff results above use one common class-agnostic threshold per fit and profile. "
                  "Budget rows rank the held candidates across the pooled recordings. Hindsight curves use held labels.",
                  "", "## Curves and evidence", ""))
    for arm in summary["results"]:
        target = folder / arm / "f2" / "metrics_curves.png"
        if target.exists():
            lines.append(f"- [Event PR, event FROC and candidate ROC for {arm}]({rel(target)}).")
    lines.append(f"- [Exact cutoffs, strata, date results and comparison deltas]({rel(folder / 'summary.json')}).")
    lines.append(f"- [Per-record selection tables and reference ledger]({rel(folder / 'calibration_selected')}/).")
    if packaged is not None:
        lines.extend(("", f"The new-audio freeze uses {packaged['method']} fit on A+C+D and calibrated on B. "
                      "The final recipe was chosen using data within those fitting groups. Independent review on "
                      "fresh, continuously annotated recordings is pending. Julia promotion remains pending."))
    lines.append("")
    report_path.write_text("\n".join(lines), encoding="utf-8")
    return report_path
