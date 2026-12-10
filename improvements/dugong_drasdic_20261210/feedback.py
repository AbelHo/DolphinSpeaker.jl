"""Prespecified 0/3/5 local decisions with real and phase-sham nuisance retrieval."""
import argparse
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.special import expit
import torch

from qualification import (HERE, KINDS, OUT, SEED, SPEEDS, SR, Prompt, clean, digest,
                           diverse, prepare, verify_or_write)
from common import dump
from controls import archived_exposure, group_for
from decoder import clock, probabilities
from drasdic_metrics import (FrameInput, RATES, ceilings, cutoff_snapshot, decoder_output, minimum_duration,
                             outcome, rank_and_grid, select_budget)
from inference import encode_support, model_from_release, support_audio
from qualify import changes, choose_speed, legacy_profiles, read_maps, save_maps, threshold_contract
from scan import read, read_score, save_scored, specification, validate
from run_job import log_error

PANEL_PATH = HERE / "lead" / "correction_panel.json"
PANEL_SHA = "cacddca46e7ac3dcfb9fbf10408c739c872f60caae1abe945ceed70c048e84f1"
BUDGETS = (3, 5)


def setup(out):
    records, _, inventory, _ = prepare(out)
    spec = specification(out)
    if digest(PANEL_PATH) != PANEL_SHA:
        raise ValueError("Owner-reviewed correction panel changed")
    panel = read(PANEL_PATH)
    source, cal, query = [set(panel[f"{name}_files"]) for name in ("source", "calibration", "query")]
    local = {item["file"] for item in panel["decisions_in_budget_order"]}
    groups = [source, cal, query, local]
    if any(a & b for i, a in enumerate(groups) for b in groups[i+1:]):
        raise ValueError("Source, calibration, local feedback and query recordings must be disjoint")
    if not {check["file"] for check in panel["held_owner_checks"]} <= query:
        raise ValueError("Held owner checks are outside their reserved query files")
    for keyset, name in zip((source, cal, query), ("source", "calibration", "query"), strict=True):
        exposure = panel["exposure"][name]
        labels = Counter(label.kind for key in keyset for label in records[key].targets)
        if (len(keyset), sum(records[key].frames for key in keyset), dict(labels)) != (
                exposure["files"], exposure["frames"], exposure["targets"]):
            raise ValueError(f"Feedback panel {name} no longer matches April recording and annotation receipts")
    options = defaultdict(list)
    for key in sorted(source):
        record = records[key]
        for target in record.targets:
            if clean(record, target):
                a, b = round(target.start * SR), round(target.end * SR)
                if b > a:
                    options[target.kind].append(Prompt(key, group_for(record), target.kind, str(target.selection), a, b,
                                                       target.low, target.high, target.faint))
    source_prompts = {kind: diverse(options[kind]) for kind in KINDS}
    additions = []
    for case in panel["decisions_in_budget_order"]:
        a, b = case["event_start_sample"], case["event_end_sample"]
        key = case["file"]
        if not case["audio_start_sample"] <= a < b <= case["audio_end_sample"] <= records[key].frames:
            raise ValueError(f"Owner correction coordinates outside recording for {case['case_id']}")
        prompt = Prompt(key, group_for(records[key]), case["observation"], case["case_id"], a, b,
                        *case["detector_band_hz"], False)
        additions.append((case["display"], prompt))
    work = out / "local"
    fixed = dict(panel_sha256=PANEL_SHA, contract_sha256=digest(HERE / "LOCAL_PROTOCOL.md"),
                 code_sha256=digest(HERE / "feedback.py"), base_inference_sha256=digest(out / "INFERENCE_FREEZE.json"),
                 thresholds=threshold_contract(), seeds=dict(phase=SEED), profile_penalty=2.,
                 calibration_keys=sorted(cal), query_keys=sorted(query), source_keys=sorted(source),
                 support={name: [asdict(p) for p in pp] for name, pp in source_prompts.items()},
                 additions=[(display, asdict(p)) for display, p in additions])
    fixed["additions"] = [[display, p] for display, p in fixed["additions"]]
    verify_or_write(work / "FEEDBACK_FREEZE.json", fixed)
    return work, spec, records, inventory, panel, source_prompts, additions


def bank(source, additions=()):
    clips, lineage = [], []
    for kind, prompts in source.items():
        for prompt in prompts:
            clips.append((prompt, None))
            lineage.append(("source", kind, None))
    for index, (display, prompt) in enumerate(additions, start=1):
        genuine = prompt.kind in KINDS
        clips.append((prompt, None))
        lineage.append(("call" if genuine else "nuisance", prompt.kind, index))
        if not genuine:
            clips.append((prompt, SEED))
            lineage.append(("sham", prompt.kind, index))
    return clips, lineage


def mean_sources(raw, lineage, decisions=0):
    return np.stack([raw[[i for i, (mode, label, position) in enumerate(lineage)
                          if label == kind and (mode == "source" or mode == "call" and position <= decisions)]]
                     .mean(axis=0) for kind in KINDS])


def arms_for(raw, lineage):
    result = {"0": mean_sources(raw, lineage)}
    for count in BUDGETS:
        pos = mean_sources(raw, lineage, count)
        result[f"{count}_positives"] = pos
        for variant in ("nuisance", "sham"):
            extra = [i for i, (mode, _, position) in enumerate(lineage) if mode == variant and position <= count]
            if not extra:
                raise ValueError(f"No {variant} exemplar set for {count} decisions")
            result[f"{count}_{variant}"] = pos - 2. * expit(raw[extra]).max(axis=0)[None]
    return result


def score_local(work, role, stretch, records, inventory, spec, bank_data, chosen=None):
    frozen = work / "FEEDBACK_FREEZE.json"
    ids = read(frozen)[f"{role}_keys"]
    clips, lineage = bank_data
    trace = dict(freeze_sha256=digest(frozen), role=role, stretch=stretch, lineage=[list(x) for x in lineage],
                 calibration_sha256=digest(work / "LOCAL_CALIBRATION.json") if chosen is not None else None)
    encoded = None
    elapsed = 0.
    wrote = 0
    for i, key in enumerate(ids, 1):
        record = records[key]
        path = work / "scores" / role / f"speed-{stretch}" / f"{key}.npz"
        identity = inventory["recordings"][key]
        saved = validate(path, identity, trace)
        if saved is None:
            if encoded is None:
                official = model_from_release(spec["device"])
                encoded = torch.stack([encode_support(official.model, wave, labels, spec["device"], spec["precision"][str(stretch)])
                                       for prompt, seed in clips
                                       for wave, labels, _ in [support_audio(records[prompt.key], prompt, stretch, seed)]])
            if role == "calibration":
                transform = lambda raw: dict(logits=mean_sources(raw, lineage))
            else:
                transform = lambda raw: dict(per_prompt=raw)
            try:
                saved = save_scored(work, path, record, identity, trace, official, encoded, spec, stretch, transform)
            except Exception as error:
                log_error("DRASDIC local episode recording", error, recording=key, phase=role, stretch=stretch)
                raise
            wrote += 1
        elapsed += saved["elapsed_seconds"]
        print(f"local {role} {i}/{len(ids)} speed={stretch} {key} {saved['elapsed_seconds']:.2f}s, "
              f"new={wrote}, cumulative scan={elapsed:.0f}s", flush=True)
    output, sources = {}, {}
    for key in ids:
        path = work / "scores" / role / f"speed-{stretch}" / f"{key}.npz"
        output[key], receipt = read_score(path, inventory["recordings"][key], trace)
        raw = output[key]["logits" if role == "calibration" else "per_prompt"]
        expected_streams = len(KINDS) if role == "calibration" else len(clips)
        expected_shape = (expected_streams, (records[key].frames * stretch + 959) // 960)
        if raw.shape != expected_shape or not np.isfinite(raw).all():
            raise ValueError(f"Invalid local {role} stream coverage at {key}")
        sources[key] = receipt["archive_sha256"]
    return output, sources


def calibrate(work, spec, records, inventory, support):
    arms = {}
    minimum = minimum_duration(support)
    for speed in SPEEDS:
        frames, lineage = score_local(work, "calibration", speed, records, inventory, spec, bank(support))
        items = [FrameInput(records[key], speed, probabilities(values["logits"])) for key, values in frames.items()]
        _, maps, grid = rank_and_grid(items, minimum)
        relative = Path("calibration") / f"speed-{speed}.npz"
        sha = save_maps(work / relative, maps)
        arms[str(speed)] = {**cutoff_snapshot(grid), "maps": str(relative), "map_sha256": sha, "score_sha256": lineage}
    chosen = choose_speed(arms)
    payload = dict(arms=arms, chosen=chosen, minimum_seconds=minimum,
                   feedback_sha256=digest(work / "FEEDBACK_FREEZE.json"))
    verify_or_write(work / "LOCAL_CALIBRATION.json", payload)
    print(f"local episode froze source calibration, speed {chosen}, cut {arms[str(chosen)]['f2']['cut']}", flush=True)
    return payload


def observed_windows(checks, frames, arm_frames, profiles, stretch, lineage):
    cases = {}
    for case in checks:
        key = case["file"]
        model_dt = clock(stretch)
        begin, end = (case[f"event_{bound}_sample"] / SR for bound in ("start", "end"))
        lo, hi = int(np.floor(begin / model_dt)), int(np.ceil(end / model_dt))
        raw = frames[key]["per_prompt"]
        evidence = {f"{channel}:{label}:decision-{index}": float(expit(raw[i, lo:hi]).max())
                    for i, (channel, label, index) in enumerate(lineage) if channel in ("nuisance", "sham")}
        disposition = {}
        for name, probs in arm_frames[key].items():
            selected = profiles[name]
            fixed = next(item.boxes for item in selected["files"]["f2"] if item.recording.key == key)
            review = next(item.boxes for item in selected["files"]["review_10"] if item.recording.key == key)
            pool = next(item for item in selected["population"] if item.recording.key == key)
            all_score = selected["rank_scores"]
            overlap = (pool.boxes[:, 0] < end) & (pool.boxes[:, 1] > begin)
            best = max(pool.scores[overlap], default=None)
            span = lambda rows: int(((rows[:, 0] < end) & (rows[:, 1] > begin)).sum())
            disposition[name] = dict(peak_frame_probabilities=probs[:, lo:hi].max(axis=1).tolist(),
                                     overlapping_at_cut=span(fixed), overlapping_at_review10=span(review),
                                     best_overlap_rank=int((all_score > best).sum()) + 1 if best is not None else None,
                                     best_overlap_rank_score=float(best) if best is not None else None)
        cases[str(case["display"])] = dict(case=case, peak_nuisance_probabilities=evidence, feedback=disposition,
                                           geometry="time overlap; detector frequency is unavailable")
    return cases


def compare(work, spec, records, inventory, panel, support, additions, frozen):
    stretch = frozen["chosen"]
    arm = frozen["arms"][str(stretch)]
    maps = read_maps(work / arm["maps"], arm["map_sha256"])
    clips, lineage = bank(support, additions)
    frames, sources = score_local(work, "query", stretch, records, inventory, spec, (clips, lineage), frozen)
    across = {key: {name: probabilities(estimated) for name, estimated in arms_for(values["per_prompt"], lineage).items()}
              for key, values in frames.items()}
    by_arm = defaultdict(list)
    for key, arms in across.items():
        for name, prob in arms.items():
            by_arm[name].append(FrameInput(records[key], stretch, prob))
    prior = legacy_profiles(archived_exposure([records[key] for key in frames]))
    profiles, details = {}, {}
    minimum = frozen["minimum_seconds"]
    for name, items in by_arm.items():
        population, _, _ = rank_and_grid(items, minimum, maps, with_grid=False)
        fixed, released = decoder_output(items, arm["f2"]["cut"], minimum, maps)
        selections = {"f2": fixed}
        metrics = {"f2": {**outcome(fixed, work / "raven" / name / "f2"), "cross_stream_suppressed": released}}
        for rate in RATES:
            profile = f"review_{rate}"
            selections[profile], budget = select_budget(population, rate)
            metrics[profile] = {**outcome(selections[profile], work / "raven" / name / profile), "budget": budget}
        profiles[name] = dict(points=metrics, ceilings=ceilings(population, {key: stretch for key in frames}))
        details[name] = dict(files=selections, population=population, rank_scores=np.concatenate([x.scores for x in population]))
    deltas = {name: {point: changes(data["points"][point], profiles["0"]["points"][point])
                     for point in ("f2", "review_10")} for name, data in profiles.items() if name != "0"}
    cases = observed_windows(panel["held_owner_checks"], frames, across, details, stretch, lineage)
    dump(work / "LOCAL_RESULTS.json", dict(profiles=profiles, query_coverage=panel["exposure"]["query"],
                                           archived_controls=prior, target_changes_vs_zero=deltas, owner_cases=cases,
                                           query_sha256=sources, calibration_sha256=digest(work / "LOCAL_CALIBRATION.json"),
                                           model_query_files=len(sources), chosen_speed=stretch, feedback_budgets=[0, 3, 5]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "calibrate", "query", "both"))
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    t0 = monotonic()
    try:
        work, spec, records, inventory, panel, support, additions = setup(args.out)
        if args.stage in ("calibrate", "both"):
            frozen = calibrate(work, spec, records, inventory, support)
        if args.stage in ("query", "both"):
            if args.stage == "query":
                frozen = read(work / "LOCAL_CALIBRATION.json")
                if frozen["feedback_sha256"] != digest(work / "FEEDBACK_FREEZE.json"):
                    raise ValueError("Local calibration does not match the current feedback prescription")
            compare(work, spec, records, inventory, panel, support, additions, frozen)
        print(f"local {args.stage} complete in {monotonic() - t0:.1f}s", flush=True)
    except Exception as error:
        log_error("DRASDIC fixed local feedback", error, stage=args.stage, output=str(args.out))
        raise


if __name__ == "__main__":
    main()
