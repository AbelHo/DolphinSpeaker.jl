"""Freeze disjoint calibration and measure the complete paired April replay."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

from qualification import CONFIG, GROUPS, HERE, KINDS, OUT, SPEEDS, digest, prepare, verify_or_write
from common import atomic_npz, dump
from controls import archived_exposure, budget_prior, fixed_prior
from decoder import probabilities
from drasdic_metrics import (IOUS, RATES, FrameInput, ceilings, cutoff_snapshot, decoder_output, f2_order,
                             lightweight, minimum_duration, outcome, rank_and_grid, recall_match, select_budget)
sys.path.insert(0, str(HERE))
from scan import inference_key, path_for, read, read_score
from run_job import log_error

PROFILES = ("f2", "recall_match", "recall_first")


def input_checks(out, role):
    manifest = read(out / f"{role}_manifest.json")
    if manifest["role"] != role or manifest["inference_sha256"] != digest(out / "INFERENCE_FREEZE.json"):
        raise ValueError(f"Invalid {role} input manifest")
    if role == "held" and manifest["calibration_sha256"] != digest(out / "BASE_CALIBRATION.json"):
        raise ValueError("Held input was not scored with frozen calibration")
    return set(manifest["keys"])


def framesets(out, role, rotation, group, stretch, keys, records, inventory):
    trace = inference_key(out, role, rotation, group, stretch)
    output, sources = [], {}
    for key in keys:
        arrays, receipt = read_score(path_for(out, role, rotation, stretch, key), inventory["recordings"][key], trace)
        logits = arrays["logits"]
        expected_frames = (records[key].frames * stretch + 959) // 960
        if logits.shape != (len(KINDS), expected_frames) or not np.isfinite(logits).all():
            raise ValueError(f"Score cadence differs from complete source coverage: {key}")
        output.append(FrameInput(records[key], stretch, probabilities(logits)))
        sources[key] = receipt["archive_sha256"]
    return output, sources


def threshold_contract():
    names = ("qualify.py", "decoder.py", "drasdic_metrics.py", "controls.py")
    return {name: digest(HERE / name) for name in names}


def save_maps(path, maps):
    cols = dict(zip(KINDS, maps, strict=True))
    if path.exists():
        with np.load(path, allow_pickle=False) as store:
            if any(not np.array_equal(store[name], values) for name, values in cols.items()):
                raise ValueError(f"Calibration rank map changed at {path}")
    else:
        atomic_npz(path, **cols)
    return digest(path)


def read_maps(path, digest_expected):
    if digest(path) != digest_expected:
        raise ValueError(f"Frozen calibration rank map changed: {path}")
    with np.load(path, allow_pickle=False) as stored:
        return [stored[kind] for kind in KINDS]


def choose_speed(by_speed):
    return max(SPEEDS, key=lambda speed: (*f2_order(by_speed[str(speed)]["f2"]), -speed))


def freeze(out):
    records, groups, inventory, support = prepare(out)
    common_keys = input_checks(out, "calibration")
    report = {}
    for rotation in GROUPS:
        group = CONFIG["rotations"][rotation]["calibration"]
        keys = [x.key for x in groups[group] if x.key in common_keys]
        before = fixed_prior(archived_exposure([records[key] for key in keys], rotation, ("archive_extent",))["archive_extent"])
        reference = lightweight([(item.recording, item.boxes) for item in before], .30)
        minimum = minimum_duration(support[rotation])
        arms = {}
        for stretch in SPEEDS:
            items, lineage = framesets(out, "calibration", rotation, group, stretch, keys, records, inventory)
            _, maps, grid = rank_and_grid(items, minimum)
            relative = Path("calibration") / rotation / f"speed-{stretch}.npz"
            sha = save_maps(out / relative, maps)
            arms[str(stretch)] = {**cutoff_snapshot(grid, reference["hits"]), "maps": str(relative),
                                  "map_sha256": sha, "score_sha256": lineage}
        choice = choose_speed(arms)
        report[rotation] = dict(group=group, supports=CONFIG["rotations"][rotation]["fit"],
                                chosen=choice, minimum_seconds=minimum, comparator=reference, arms=arms)
        print(f"April rotation {rotation}, calibration {group}: selected {choice}, "
              f"F2={arms[str(choice)]['f2']['metrics']['0.3']['f2']:.3f}", flush=True)
    payload = dict(schema="dugong-drasdic-calibration-v1", rotations=report, code=threshold_contract(),
                   inference_sha256=digest(out / "INFERENCE_FREEZE.json"),
                   inputs_sha256=digest(out / "calibration_manifest.json"))
    verify_or_write(out / "BASE_CALIBRATION.json", payload)


def aggreg_grid(arms, exposure_seconds):
    merged_grid = []
    for group_points in zip(*arms, strict=True):
        cut = group_points[0]["cut"]
        if any(arm["cut"] != cut for arm in group_points):
            raise ValueError("Different grids cannot be pooled")
        metrics = {}
        for iou in IOUS:
            rows = [arm["metrics"][str(iou)] for arm in group_points]
            reviews = sum(x["reviews"] for x in rows)
            totals = np.sum([row["totals"] for row in rows], axis=0).tolist()
            hits = np.sum([row["hits"] for row in rows], axis=0).tolist()
            tp = sum(hits)
            metrics[str(iou)] = dict(hits=hits, totals=totals, reviews=reviews, tp=tp, unmatched=reviews - tp,
                                     precision=tp / reviews if reviews else None,
                                     f2=5 * tp / (reviews + 4 * sum(totals)) if reviews + sum(totals) else 0.,
                                     recalls=[n / d if d else None for n, d in zip(hits, totals, strict=True)],
                                     unmatched_per_hour=(reviews - tp) * 3600 / exposure_seconds if exposure_seconds else None)
        merged_grid.append(dict(cut=cut, metrics=metrics))
    return merged_grid


def changes(new, old):
    result = {}
    for iou in map(str, IOUS):
        detections = new["matched"][iou]
        legacy = old["matched"][iou]
        keys = sorted(detections.keys() | legacy.keys())
        gained, lost = [], []
        for key in keys:
            a, b = detections.get(key, {}), legacy.get(key, {})
            gained.extend(dict(recording=key, selection=x, kind=a[x]["kind"]) for x in sorted(a.keys() - b.keys()))
            lost.extend(dict(recording=key, selection=x, kind=b[x]["kind"]) for x in sorted(b.keys() - a.keys()))
        result[iou] = dict(gained=gained, lost=lost)
    return result


def retrospective(merged, previous):
    report = {}
    for iou in IOUS:
        key = str(iou)
        reference = previous["metrics"][key]["by_type"]
        target = [reference[kind]["tp"] for kind in KINDS]
        paired = recall_match(merged, target, iou)
        tail = [p for p in merged if min((x or 0.) for x in p["metrics"][key]["recalls"]) > .90]
        report[key] = dict(reference_hits=target, equal_or_better_per_type=paired,
                           recall_above_90=max(tail, key=lambda p: p["metrics"][key]["precision"], default=None))
    return report


def legacy_profiles(prior):
    result = {}
    for name, collection in prior.items():
        profiles = {"f2": outcome(fixed_prior(collection), timing_only=False)}
        for rate in RATES:
            selected, budget = budget_prior(collection, rate)
            profiles[f"review_{rate}"] = {**outcome(selected, timing_only=False), "budget": budget}
        result[name] = profiles
    return result


def evaluate_arm(out, role_name, data_by_rotation, legacy, selected):
    population, types, profiles, all_grids = [], {}, defaultdict(list), []
    suppressed, infeasible = defaultdict(int), defaultdict(list)
    for rotation, (items, maps, minimum, arm) in data_by_rotation.items():
        rank, _, grid = rank_and_grid(items, minimum, maps)
        population.extend(rank)
        all_grids.append(grid)
        types.update({x.record.key: x.stretch for x in items})
        for profile in PROFILES:
            point = arm[profile]
            if point is None:
                infeasible[profile].append(rotation)
                continue
            rows, n = decoder_output(items, point["cut"], minimum, maps)
            profiles[profile].extend(rows)
            suppressed[profile] += n
        rows, n = decoder_output(items, arm["f2"]["cut"], minimum, maps, heuristic=False)
        profiles["f2_no_duration"].extend(rows)
        suppressed["f2_no_duration"] += n
        rows, n = decoder_output(items, .5, minimum, maps)
        profiles["release_0.5_corrected_edges"].extend(rows)
        suppressed["release_0.5_corrected_edges"] += n
    raven = out / "raven" / role_name
    result = {name: {**outcome(values, raven / name if selected else None), "cross_stream_suppressed": suppressed[name]}
              for name, values in profiles.items() if name not in infeasible}
    for rate in RATES:
        rows, budget = select_budget(population, rate)
        name = f"review_{rate}"
        result[name] = {**outcome(rows, raven / name if selected else None), "budget": budget}
    hours = result["f2"]["exposure"]["seconds"]
    full_grid = aggreg_grid(all_grids, hours)
    paired = {name: {prior: changes(v, controls["f2" if not name.startswith("review_") else name])
                     for prior, controls in legacy.items()} for name, v in result.items() if name in ("f2", "review_10")}
    return dict(points=result, calibration_infeasibility=dict(infeasible), ceilings=ceilings(population, types),
                grid=full_grid, retrospective=retrospective(full_grid, legacy["archive_extent"]["f2"]),
                target_changes=paired, speed_by_file=types)


def held(out):
    records, groups, inventory, _ = prepare(out)
    keys = input_checks(out, "held")
    frozen = read(out / "BASE_CALIBRATION.json")
    if frozen["code"] != threshold_contract():
        raise ValueError("Threshold implementation changed after April calibration froze")
    source = {}
    all_data = defaultdict(dict)
    prior = legacy_profiles(archived_exposure([records[key] for key in sorted(keys)]))
    if len(keys) == 150:
        expected = {"archive_extent": 330, "selected_geometry": 384}
        for name, want in expected.items():
            if prior[name]["review_10"]["metrics"]["0.3"]["tp"] != want:
                raise ValueError(f"Archived control no longer reproduces the expected target count for {name}")
    for rotation in GROUPS:
        block = frozen["rotations"][rotation]
        subset = [x.key for x in groups[rotation] if x.key in keys]
        source[rotation] = {}
        for stretch in SPEEDS:
            arm = block["arms"][str(stretch)]
            maps = read_maps(out / arm["maps"], arm["map_sha256"])
            items, source[rotation][str(stretch)] = framesets(out, "held", rotation, rotation, stretch, subset,
                                                            records, inventory)
            item = (items, maps, block["minimum_seconds"], arm)
            all_data[f"speed_{stretch}"][rotation] = item
            if stretch == block["chosen"]:
                all_data["selected"][rotation] = item
    arms = {}
    for name, data in all_data.items():
        print(f"evaluating held {name} on {len(keys)} whole recordings", flush=True)
        arms[name] = evaluate_arm(out, name, data, prior, name == "selected")
    dump(out / "APRIL_RESULTS.json", dict(recordings=sorted(keys), calibration_sha256=digest(out / "BASE_CALIBRATION.json"),
                                         arms=arms, archived_controls=prior, score_sha256=source))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("role", choices=("calibrate", "held"))
    parser.add_argument("--out", default=OUT, type=Path)
    args = parser.parse_args()
    try:
        (freeze if args.role == "calibrate" else held)(args.out)
    except Exception as error:
        log_error("DRASDIC April evaluation", error, role=args.role, output=str(args.out))
        raise


if __name__ == "__main__":
    main()
