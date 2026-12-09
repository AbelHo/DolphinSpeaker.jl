"""Calibrate, freeze and evaluate all pre-budget event variants on the saved April inputs."""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path
import time

import numpy as np

from cache import (ARTIFACTS, CONFIG, FLOOR, GROUPS, HERE, OUT, SR, TAGS, Saved, april,
                   assembly_freeze, cached_path, digest, pool, read, verify_or_write)
from assemble import METHODS, variants
from common import KINDS, dump
from event import intervals, iou_matrix, match
from metrics import Scored, _blocks, _curve_row, _strata, calibrate, top_mask
from raven_io import read_table, write_table
from run_job import log_error
from scoring import threshold_curve

SLOTS = {2: 247, 10: 1233, 50: 6166}
IOUS = (.30, .50)
PROFILE_NAMES = ("saved_f2", "calibrated_f2", "calibration_recall_match", "review_2", "review_10", "review_50")


@dataclass
class Events:
    ordering: Scored
    rows: np.ndarray
    original: np.ndarray
    representatives: np.ndarray
    ids: np.ndarray
    scores: np.ndarray

    @property
    def record(self):
        return self.ordering.recording


@dataclass
class Inputs:
    boxes: np.ndarray
    scores: np.ndarray
    paths: np.ndarray
    features: np.ndarray
    tracks: np.ndarray
    source: dict


def load_inputs(saved, tag, identity, out, inference_sha):
    data = read(saved.calibration(tag))
    arm = data["selected"]
    score_path = saved.score(tag)
    score_receipt = read(score_path.with_suffix(".receipt.json"))
    prop_sha = digest(saved.proposal)
    if (score_receipt["proposal_sha256"] != prop_sha or score_receipt["recording"] != identity
            or score_receipt["model_manifest_sha256"] != data["model_manifest_sha256"]
            or score_receipt["admission_floor"] != FLOOR or arm not in score_receipt["arms"]):
        raise ValueError(f"Saved score receipt differs for {saved} {tag}")
    boxes = pool(saved, identity)
    with np.load(score_path, allow_pickle=False) as archive:
        scores = archive[arm].astype(np.float64)
        boxes[:, 5] = archive[f"type_{arm}"]
    feature_cache = cached_path(out, saved)
    features_sha = digest(feature_cache)
    feature_receipt = read(feature_cache.with_suffix(".json"))
    if (feature_receipt["proposal_sha256"] != prop_sha or feature_receipt["recording"] != identity
            or feature_receipt["inference_sha256"] != inference_sha
            or feature_receipt["arrays_sha256"] != features_sha):
        raise ValueError(f"Acoustic cache receipt differs for {saved}")
    with np.load(feature_cache, allow_pickle=False) as data:
        tracks, features, paths = data["summary"], data["features"], data["tracks"]
    if not len(boxes) == len(scores) == len(features) == len(paths):
        raise ValueError(f"Proposal, score or feature dimension differs for {saved}")
    source = dict(proposals=prop_sha, scores=digest(score_path), acoustic_features=features_sha)
    return Inputs(boxes, scores, paths, features, tracks, source)


def make_events(record, item):
    results = {}
    for name, (rows, representatives) in zip(METHODS, variants(item.boxes, item.scores, item.paths,
                                                          item.tracks, record.frames), strict=True):
        ids = np.flatnonzero(representatives == np.arange(len(rows)))
        if not np.array_equal(representatives[representatives], representatives):
            raise ValueError(f"Chained event representatives in {record.key}")
        ordering = Scored(record, rows[:0], rows[:0], item.boxes[ids], item.scores[ids])
        results[name] = Events(ordering, rows, item.boxes, representatives, ids, item.scores)
    return results


def group_events(records, regions, inventory, artifacts, out, tag, rotation, group, inference_sha):
    files = {name: [] for name in METHODS}
    sources = {}
    for region in regions[group]:
        key = region.key
        spec = Saved(artifacts, rotation, group, key)
        item = load_inputs(spec, tag, inventory["recordings"][key], out, inference_sha)
        for name, events in make_events(records[key], item).items():
            files[name].append(events)
        sources[key] = item.source
    return files, sources


def scored(files):
    return [Scored(x.record, x.rows[:0], x.rows[:0], x.rows[x.ids], x.scores[x.ids]) for x in files]


def matched_recall(curve, hits, exact=False):
    def satisfies(row):
        return row["hits"] == hits if exact else all(a >= b for a, b in zip(row["hits"], hits))
    eligible = [row for row in curve if satisfies(row)]
    return min(eligible, key=lambda row: (row["fp"], row["detections"], -row["cutoff"]), default=None)


def calibrate_all(records, regions, inventory, artifacts, out, inference_sha, prior=None):
    calibration = {}
    for tag in TAGS:
        calibration[tag] = {}
        for rotation in GROUPS:
            group = CONFIG["rotations"][rotation]["calibration"]
            inputs, sources = group_events(records, regions, inventory, artifacts, out, tag, rotation, group,
                                           inference_sha)
            evaluations = {name: calibrate(scored(files)) for name, files in inputs.items()}
            saved = read(Saved(artifacts, rotation, group, "").calibration(tag))
            original_point = saved["arms"][saved["selected"]]["cutoffs"]["f2"]
            original = evaluations["baseline"]["operating_points"]["f2"]
            if original["cutoff"] != original_point:
                raise ValueError(f"Baseline calibration cut changed for {tag}/{rotation}")
            methods = {}
            for name, result in evaluations.items():
                methods[name] = dict(f2=result["operating_points"]["f2"],
                                     matched_recall=matched_recall(result["curve"], original["hits"]),
                                     recall_first=result["operating_points"]["recall_first"])
            calibration[tag][rotation] = dict(group=group, fit=CONFIG["rotations"][rotation]["fit"],
                                               selected=saved["selected"], original_f2=original_point,
                                               methods=methods, inputs=sources)
            print(f"calibrated {tag}/{rotation} on {group}", flush=True)
    frozen = dict(schema="dugong-assembly-calibration-v1", inference_sha256=inference_sha, cuts=calibration,
                  replay_sha256=digest(HERE/"replay.py"))
    if prior is not None:
        original = read(prior)
        if original["inference_sha256"] != inference_sha or original["cuts"] != frozen["cuts"]:
            raise ValueError("Recovery did not reproduce all original calibration results")
        frozen["prior_calibration_sha256"] = digest(prior)
    verify_or_write(out/"CALIBRATION_FREEZE.json", frozen)
    return frozen


def slots_for(files, profile, calibration, method):
    if profile.startswith("review_"):
        rate = int(profile.split("_")[-1])
        masks = top_mask([x.ordering for x in files], SLOTS[rate])
        if sum(int(m.sum()) for m in masks.values()) != SLOTS[rate]:
            raise ValueError(f"Not enough distinct event representatives for {rate} reviews/h")
        return masks
    cuts = {}
    for group, data in calibration.items():
        if profile == "saved_f2":
            cuts[group] = data["original_f2"]
            continue
        point = "f2" if profile == "calibrated_f2" else "matched_recall"
        row = data["methods"][method][point]
        if row is None:
            return None
        cuts[group] = row["cutoff"]
    group_by_day = {day: group for group, days in CONFIG["groups"].items() for day in days}
    return {x.record.key: x.ordering.scores >= cuts[group_by_day[int(x.record.path.name[6:8])]]
            for x in files}


def basic(tp, selections, n, hours):
    fp, fn = selections - tp, n - tp
    return dict(tp=tp, unmatched=fp, missed=fn, selections=selections,
                precision=tp/selections if selections else None, f2=5*tp/(5*tp+fp+4*fn) if n or selections else 0.,
                unmatched_per_hour=fp/hours if hours else None)


def timing_stats(data):
    if not data:
        return None
    x = np.asarray(data)
    return dict(median_iou=float(np.median(x[:, 2])),
                median_signed_start_ms=float(np.median(x[:, 0])),
                median_signed_end_ms=float(np.median(x[:, 1])),
                median_abs_start_ms=float(np.median(abs(x[:, 0]))),
                median_abs_end_ms=float(np.median(abs(x[:, 1]))))


def neighborhood(truth, rows, iou):
    shape = (len(truth),len(rows))
    if not len(truth) or not len(rows):
        return np.zeros(shape, bool), np.zeros(shape, bool)
    f = np.array([(x.low, x.high) for x in truth])
    t = intervals(truth)
    time_overlap = np.maximum(0, np.minimum(t[:,1,None], rows[None,:,1]) - np.maximum(t[:,0,None], rows[None,:,0]))
    short = np.minimum((t[:,1]-t[:,0])[:,None], (rows[:,1]-rows[:,0])[None,:])
    band = iou_matrix(f, rows[:,2:4]) >= .10
    return (iou_matrix(t, rows[:,:2]) >= iou) & band, (time_overlap >= .50*short) & band


def summarize(files, masks, threshold):
    hits, subtype_total, truth_db, days = {}, Counter(), {}, defaultdict(Counter)
    totals, flags, timing, diagnoses, target_hits = Counter(), Counter(), defaultdict(list), Counter(), Counter()
    total_frames = 0
    for x in files:
        record = x.record
        total_frames += record.frames
        selected = masks[record.key]
        ids = x.ids[selected]
        rows = x.rows[ids]
        truth = record.targets
        labels = _strata(truth)
        distinct_day = record.path.name[:8]
        subtype_total.update(t.kind for t in truth)
        for name, indices in labels.items():
            totals[name] += len(indices)
        pairs = match(intervals(truth), rows[:,:2], threshold)
        right = {j for _,j,_ in pairs}
        targets = {int(i):int(j) for i,j,_ in pairs}
        for i, label in enumerate(truth):
            key = (record.key, label.selection)
            active = [name for name, indices in labels.items() if i in indices]
            truth_db[key] = (label.kind, distinct_day, active)
            if i not in targets:
                continue
            j = targets[i]
            predicted = KINDS[int(rows[j, 5])]
            hits[key] = int(ids[j]) + 1
            target_hits[label.kind] += 1
            flags.update(active)
            diagnoses[f"predicted_{label.kind}_as_{predicted}"] += 1
        for i,j,value in pairs:
            t = truth[i]
            error = ((rows[j,0]-t.start)*1000, (rows[j,1]-t.end)*1000, value)
            timing["all"].append(error)
            timing[t.kind].append(error)
        eligible, related = neighborhood(truth, rows, threshold)
        counts = eligible.sum(axis=0)
        diagnoses["unused_time_band_eligible"] += sum(1 for j,n in enumerate(counts) if n > 0 and j not in right)
        diagnoses["references_with_multiple_time_band_eligible_outputs"] += int((eligible.sum(axis=1) > 1).sum())
        diagnoses["references_with_multiple_partial_or_whole_outputs"] += int((related.sum(axis=1) > 1).sum())
        diagnoses["outputs_covering_at_least_half_of_shorter_interval_on_multiple_references"] += int(
            (related.sum(axis=0) > 1).sum())
        member_count = np.bincount(x.representatives, minlength=len(x.rows))
        diagnoses["selected_assembled_groups"] += int((member_count[ids] > 1).sum())
        diagnoses["member_proposals_in_selected_groups"] += int(member_count[ids].sum())
        diagnoses["selected_extents_changed"] += int(np.any(x.rows[ids,:4] != x.original[ids,:4], axis=1).sum())
        days[distinct_day].update(dict(tp=len(pairs), selections=len(ids), n=len(truth), frames=record.frames))
        days[distinct_day].update(Counter(truth[i].kind for i,_,_ in pairs))
    hour = total_frames/SR/3600
    by_day = {date:dict(basic(d["tp"], d["selections"], d["n"], d["frames"]/SR/3600),
                        hits={k:d[k] for k in KINDS}) for date,d in days.items()}
    result = basic(len(hits), sum(d["selections"] for d in days.values()), sum(subtype_total.values()), hour)
    result.update(hits={kind:target_hits[kind] for kind in KINDS}, targets=dict(subtype_total),
                  strata={name:dict(hits=flags[name], total=totals[name]) for name in totals},
                  days=by_day, timing={k:timing_stats(v) for k,v in timing.items()}, diagnostics=dict(diagnoses))
    return result, hits, truth_db


def write_raven(files, masks, directory):
    manifest = {}
    directory.mkdir(parents=True, exist_ok=True)
    members_path = directory/"group_members.tsv.gz"
    with gzip.open(members_path, "wt", newline="") as raw:
        writer = csv.writer(raw, delimiter="\t")
        writer.writerow(("recording", "representative", "member"))
        for x in files:
            key = x.record.key
            mask = np.zeros(len(x.rows), bool)
            mask[x.ids[masks[key]]] = True
            table = directory/"raven"/f"{key}.Table.1.selections.txt"
            source = write_table(table, key, x.rows, x.scores, mask)
            rows, ids, scores = read_table(table)
            if (not np.array_equal(source, ids) or not np.array_equal(rows[:, :2], x.rows[ids, :2])
                    or not np.array_equal(scores, x.scores[ids])):
                raise ValueError(f"Raven round trip changed {table}")
            manifest[key] = dict(sha256=digest(table), rows=len(ids))
            for member in np.flatnonzero(mask[x.representatives]):
                writer.writerow((key, int(x.representatives[member])+1, int(member)+1))
    dump(directory/"raven_manifest.json", manifest)


def fill_pairs(results, stored, writer, tag, method, profile, label_map, before, after, iou):
    a, b = set(before), set(after)
    paired = {}
    for name, keys, values in (("gained", b-a, after), ("lost", a-b, before)):
        counts = Counter()
        for key in sorted(keys):
            kind, day, strata = label_map[key]
            writer.writerow((tag, method, profile, iou, name, key[0], key[1], kind, day, ",".join(strata), values[key]))
            counts[kind] += 1
            counts.update(strata)
        paired[name] = dict(counts)
    results["paired"] = paired
    results["deltas_by_day"] = {
        day: {k:entry[k]-stored["days"][day][k] for k in ("tp", "unmatched", "f2")}
        for day, entry in results["days"].items()
    }


def hindsight(files, reference, iou, hours):
    curve = [_curve_row(x) for x in threshold_curve(_blocks(scored(files)), iou=iou)]
    targets = list(reference["targets"][k] for k in KINDS)
    goal = [int(n*.9)+1 for n in targets]
    first = list(reference["hits"][k] for k in KINDS)
    best_min = max(curve, key=lambda row: (min(row["recalls"]), row["precision"], -row["detections"]))
    rows = dict(at_least_baseline=matched_recall(curve, first), exactly_baseline=matched_recall(curve, first, True),
                both_over_90=matched_recall(curve, goal), best_min_recall=best_min)
    for row in rows.values():
        if row is not None:
            row["unmatched_per_hour"] = row["fp"] / hours
    return dict(target=first, strict_target=goal, **rows)


def verify_baseline(outcome, artifacts, tag, profile, iou):
    key = "f2" if profile in ("saved_f2", "calibrated_f2") else profile
    if key not in ("f2", "review_2", "review_10", "review_50"):
        return
    directory = artifacts/"evaluation"/tag/f"floor-{FLOOR:g}"
    original = read(directory/"summary.json")["results"]["calibration_selected"]["profiles"][key]["metrics"]
    expected = original["thresholds"][str(iou)]
    actual = outcome["tp"], outcome["unmatched"], outcome["missed"]
    if actual != (expected["tp"], expected["fp"], expected["fn"]) or any(
            outcome["hits"][k] != expected["by_type"][k]["tp"] for k in KINDS):
        raise ValueError(f"Unchanged April baseline differs for {tag}/{key}/{iou}: {actual}")


def held_all(records, regions, inventory, artifacts, out, frozen):
    completed, inputs = {}, {}
    hours = sum(x.frames for x in records.values())/SR/3600
    effect_path = out/"target_changes.tsv.gz"
    temp = effect_path.with_suffix(".partial.gz")
    with gzip.open(temp, "wt", newline="") as raw:
        writer = csv.writer(raw, delimiter="\t")
        writer.writerow(("fit", "method", "profile", "iou", "change", "recording", "reference_selection",
                         "type", "date", "strata", "candidate_id"))
        for tag in TAGS:
            files = defaultdict(list)
            inputs[tag] = {}
            for group in GROUPS:
                result, sources = group_events(records, regions, inventory, artifacts, out, tag, group, group,
                                              frozen["inference_sha256"])
                inputs[tag][group] = sources
                for method, cases in result.items():
                    files[method].extend(cases)
            outcomes, histories, baseline = {}, {}, {}
            for method in METHODS:
                by_profile = {}
                for profile in PROFILE_NAMES:
                    masks = slots_for(files[method], profile, frozen["cuts"][tag], method)
                    if masks is None:
                        by_profile[profile] = None
                        continue
                    if profile != "calibration_recall_match":
                        write_raven(files[method], masks, out/"predictions"/tag/method/profile)
                    thresholds = {}
                    for iou in IOUS:
                        data, hits, labels = summarize(files[method], masks, iou)
                        if method == "baseline":
                            verify_baseline(data, artifacts, tag, profile, iou)
                            baseline[profile, iou] = (data, hits)
                        else:
                            earlier, prior = baseline[profile, iou]
                            fill_pairs(data, earlier, writer, tag, method, profile, labels, prior, hits, iou)
                        thresholds[str(iou)] = data
                    by_profile[profile] = thresholds
                outcomes[method] = by_profile
                histories[method] = {str(iou):hindsight(files[method], baseline["saved_f2", iou][0], iou, hours)
                                     for iou in IOUS}
                print(f"held {tag}/{method} on {len(files[method])} recordings", flush=True)
            completed[tag] = dict(profiles=outcomes, hindsight=histories)
    temp.replace(effect_path)
    return dict(exposure_hours=hours, recordings=len(records), calibration_sha256=digest(out/"CALIBRATION_FREEZE.json"),
                inference_sha256=frozen["inference_sha256"], fits=completed, source_records=inputs,
                target_changes_sha256=digest(effect_path))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("calibrate", "held", "both"))
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--output", type=Path, default=OUT)
    p.add_argument("--verify-calibration-against", type=Path)
    args = p.parse_args()
    try:
        records, regions, inventory = april(args.artifacts)
        start = time.monotonic()
        inference_sha = assembly_freeze(args.artifacts, args.output, inventory)
        if args.stage in ("calibrate", "both"):
            calibrate_all(records, regions, inventory, args.artifacts, args.output, inference_sha,
                          args.verify_calibration_against)
        if args.stage in ("held", "both"):
            frozen = read(args.output/"CALIBRATION_FREEZE.json")
            if frozen["inference_sha256"] != inference_sha or frozen["replay_sha256"] != digest(HERE/"replay.py"):
                raise ValueError("Assembly input or replay code changed after calibration freeze")
            result = held_all(records, regions, inventory, args.artifacts, args.output, frozen)
            dump(args.output/"metrics.json", result)
        print(f"{args.stage} stage finished in {time.monotonic()-start:.2f}s", flush=True)
    except Exception as error:
        log_error("dugong assembly calibration or replay", error, stage=args.stage, output=str(args.output))
        raise


if __name__ == "__main__":
    main()
