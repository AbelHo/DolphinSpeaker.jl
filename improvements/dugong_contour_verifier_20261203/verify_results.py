"""Recount held event results and verify the exact final scanner pair."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import torch

from common import ARTIFACTS, GROUPS, KINDS, SR, april, digest, dump
from engine import analysis_root, rotation
from event import intervals, match
from generators import proposal_path
from metrics import Scored, budget
from raven_io import read_table
from scan import load_frozen


def read(path):
    return json.loads(path.read_text())


def verify_ledger(directory, manifest, records, masks):
    files = manifest["files"]
    totals = Counter()
    assert set(files) == set(masks)
    for key, selected in masks.items():
        record = records[key]
        table = directory / "raven" / f"{key}.Table.1.selections.txt"
        entry = files[key]
        assert digest(table) == entry["sha256"] and record.frames == entry["frames"]
        rows, indices, _ = read_table(table)
        assert len(rows) == entry["rows"]
        np.testing.assert_array_equal(np.sort(indices), np.flatnonzero(selected))
        n = len(match(intervals(record.targets), rows[:, :2], .30))
        totals.update(tp=n, unmatched=len(rows)-n, fn=len(record.targets)-n)
    assert totals == {key: manifest[key] for key in ("tp","unmatched","fn")}
    return dict(totals)


def verify_held(output, floor, tag, records, regions):
    directory = output / "evaluation" / tag / f"floor-{floor:g}"
    path = directory / "summary.json"
    summary = read(path)
    scores = {}
    for group in GROUPS:
        split = rotation(group)
        entries = summary["split"][group]
        root = analysis_root(output, split, floor, tag)
        sealed = root / "calibration.json"
        calibration = read(sealed)
        assert digest(sealed) == entries["calibration_sha256"]
        assert calibration["selected"] == entries["chooser"]
        assert {k: v["cutoffs"] for k,v in calibration["arms"].items()} == entries["cutoffs"]
        for r in regions[group]:
            p = proposal_path(output, split.fitting, group, r.key)
            archive = root / "scores" / group / f"{r.key}.npz"
            inputs = read(archive.with_suffix(".receipt.json"))
            assert digest(p) == inputs["proposal_sha256"]
            assert digest(root / "models.json") == inputs["model_manifest_sha256"]
            with np.load(p, allow_pickle=False) as source:
                reduced = source["reduced"]
            boxes = reduced[reduced[:, 4] >= floor]
            with np.load(archive, allow_pickle=False) as scored:
                values = {arm: scored[arm] for arm in calibration["arms"]}
                types = {arm: scored[f"type_{arm}"] for arm in values if f"type_{arm}" in scored}
            scores[r.key] = (group, boxes, values, types)
    results = {}
    for arm, status in summary["results"].items():
        files = []
        local_arms = {}
        for key, (group, boxes, values, types) in scores.items():
            named = summary["split"][group]["chooser"] if arm == "calibration_selected" else arm
            if named not in values:
                continue
            local = boxes
            if named in types:
                local = boxes.copy()
                local[:, 5] = types[named]
            files.append(Scored(records[key], boxes[:0], boxes, local, values[named]))
            local_arms[key] = named
        assert len(files) == status["recordings"]
        results[arm] = {}
        for profile, result in status["profiles"].items():
            if profile.startswith("review_"):
                rate = int(profile.split("_")[-1])
                masks = budget(files, rate)
                assert sum(int(x.sum()) for x in masks.values()) == result["slots"]
            else:
                cuts = {f.recording.key: summary["split"][scores[f.recording.key][0]]["cutoffs"]
                        [local_arms[f.recording.key]][profile] for f in files}
                if None in cuts.values():
                    assert result["metrics"] is None
                    continue
                masks = {f.recording.key: f.scores >= cuts[f.recording.key] for f in files}
            actual = result["metrics"]["thresholds"]
            for threshold in (.30, .50):
                totals, hits = Counter(), Counter()
                for f in files:
                    selection = f.boxes[masks[f.recording.key]]
                    truth = f.recording.targets
                    pairs = match(intervals(truth), selection[:, :2], threshold)
                    totals.update(tp=len(pairs), fp=len(selection)-len(pairs), fn=len(truth)-len(pairs))
                    hits.update(truth[i].kind for i, _, _ in pairs)
                recorded = actual[str(threshold)]
                assert all(recorded[k] == totals[k] for k in ("tp","fp","fn")), (arm,profile,threshold)
                assert all(recorded["by_type"][kind]["tp"] == hits[kind] for kind in KINDS)
            if arm == "calibration_selected":
                target = directory / arm / profile
                verify_ledger(target, read(target / "raven_manifest.json"), records, masks)
            results[arm][profile] = {k: actual["0.3"][k] for k in ("tp","fp","fn","f2")}
    return dict(summary_sha256=digest(path), unique_recordings=len(scores), counts=results)


def verify_final(output, floor, tag, records, regions):
    path = output / ("frozen.json" if floor == .075 else "frozen-recall.json")
    frozen, model, networks, trees = load_frozen(path, torch.device("cpu"))
    origin = frozen["selection_origin"]
    selection = analysis_root(output, rotation("B"), floor, tag) / "calibration.json"
    assert origin["calibration_sha256"] == digest(selection) and frozen["method"] == read(selection)["selected"]
    assert frozen["train_groups"] == list("ACD") and frozen["calibration_groups"] == ["B"]
    assert frozen["detector"]["admission_floor"] == floor and frozen["detector"]["sample_rate"] == SR
    final = rotation("final")
    root = analysis_root(output, final, floor, tag)
    chosen = frozen["method"]
    calibration = read(root / "calibration.json")
    assert digest(root / "calibration.json") == frozen["calibration"]["sha256"]
    assert calibration["proposal_generator_sha256"] == frozen["generator"]["sha256"]
    assert calibration["model_manifest_sha256"] == frozen["model_manifest"]["sha256"]
    assert frozen["cutoffs"] == calibration["arms"][chosen]["cutoffs"]
    results = {}
    for profile, cut in frozen["cutoffs"].items():
        if cut is None:
            continue
        counts = Counter()
        for r in regions["B"]:
            p = proposal_path(output, "ACD", "B", r.key)
            with np.load(p, allow_pickle=False) as source:
                reduced = source["reduced"]
            boxes = reduced[reduced[:,4] >= floor]
            with np.load(root / "scores/B" / f"{r.key}.npz", allow_pickle=False) as stored:
                rank = stored[chosen].astype(np.float64)
            rows = boxes[rank >= cut]
            truth = records[r.key].targets
            pairs = match(intervals(truth), rows[:,:2], .30)
            counts["detections"] += len(rows)
            counts.update(truth[i].kind for i, _, _ in pairs)
        reported = frozen["calibration_results"][profile]
        assert reported["detections"] == counts["detections"]
        assert reported["hits"] == [counts[k] for k in KINDS]
        results[profile] = dict(counts)
    del model, networks, trees
    return dict(frozen_sha256=digest(path), arm=chosen, cuts=frozen["cutoffs"], calibration=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--floor", type=float, default=.075, choices=(.075,.05))
    parser.add_argument("--tag", default="box-only")
    parser.add_argument("--held-only", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    records, regions, _ = april(args.artifacts)
    result = verify_held(args.artifacts, args.floor, args.tag, records, regions)
    if not args.held_only:
        result["final"] = verify_final(args.artifacts, args.floor, args.tag, records, regions)
    dest = args.output or args.artifacts / f"verified_floor_{args.floor:g}.json"
    dump(dest, result)
    print(f"Verified {result['unique_recordings']} held recordings and {len(result['counts'])} arms at {args.floor:g}")


if __name__ == "__main__":
    main()
