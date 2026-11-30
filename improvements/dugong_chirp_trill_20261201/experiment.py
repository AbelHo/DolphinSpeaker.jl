"""April development, a committed freeze, and the full independent June benchmark."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

from corpus import APRIL, APRIL_FOLDS, HERE, JUNE, KINDS, RIDGE, ROOT, SR, TABLES, full, training_regions
from detector import BANDS, COLUMNS, CORE, HIGH, LOW, PROPOSAL_FLOOR, Spectrogram
from pilot_run import RECIPE, configure
from scoring import (TABLE_HEADER, Block, choose_cutoff, digest, dump, gate, load_blocks, row_line,
                     score, threshold_curve, write_raven)
from training import BASE_EPOCHS, MINED_EPOCHS, SEED, fit, get_model, scan_saved

CHECKOUT = HERE.parents[1]
FREEZE = HERE / "frozen_april.json"
APRIL_ROOT = HERE / "artifacts/april"
JUNE_ROOT = HERE / "artifacts/june"
APRIL_RECIPE = dict(RECIPE, clean_donor=True)
EXPECTED = {"chirp": 834, "trill": 240}
JUNE_EXPECTED = {"chirp": 123, "trill": 63}
APRIL_REPORT = HERE / "APRIL_DEVELOPMENT.md"
JUNE_REPORT = HERE / "JUNE_BENCHMARK.md"
SOURCE_NAMES = ("corpus.py", "detector.py", "training.py", "scoring.py", "pilot_run.py", "experiment.py", "run_job.py")
REFERENCE_NAMES = ("event.py", "labels.py", "batch.py", "audio_compat.py")


def committed(path):
    relative = path.relative_to(CHECKOUT)
    stored = subprocess.run(["git", "show", f"HEAD:{relative}"], cwd=CHECKOUT, check=True,
                            capture_output=True).stdout
    if stored != path.read_bytes():
        raise RuntimeError(f"Commit the current {relative} before entering this stage.")


def campaign_inventory(folders, output, expected):
    records, regions, coverage = full(folders)
    events = Counter(label.kind for record in records.values() for label in record.targets)
    if events != expected:
        raise ValueError(f"Target inventory {events} differs from the protocol {expected}")
    dump(output / "coverage.json", coverage)
    return records, regions


def all_scores(blocks, cutoff):
    reduced = score(blocks, PROPOSAL_FLOOR)
    raw = score(blocks, PROPOSAL_FLOOR, layer="candidates")
    return {
        "selected": score(blocks, cutoff, audit=True),
        "selected_50": score(blocks, cutoff, 0.50),
        "raw": raw, "reduced": reduced,
    }


def evaluate_april(records, regions, found, destination):
    blocks = []
    for fold in range(len(APRIL_FOLDS)):
        held = [r for r in regions if r.fold == fold]
        blocks.extend(load_blocks(records, held, found(fold)))
    assert sorted(b.region.key for b in blocks) == sorted(records)
    assert Counter(x.kind for b in blocks for x in b.truth) == EXPECTED
    curve = threshold_curve(blocks)
    choice = choose_cutoff(curve)
    cut = choice["cutoff"]
    measured = all_scores(blocks, cut)
    measured.update(
        curve=curve, choice=choice,
        by_folder={folder: all_scores([b for b in blocks if b.region.key.startswith(folder + "/")], cut)
                   for folder in APRIL},
        by_fold={str(i + 1): all_scores([b for b in blocks if b.region.fold == i], cut)
                 for i in range(len(APRIL_FOLDS))})
    dump(destination, measured)
    return measured


def develop(records, regions, dest, recipe, device, workers):
    if all((dest / f"{phase}_metrics.json").exists() for phase in ("base", "mined")):
        return {phase: json.loads((dest / f"{phase}_metrics.json").read_text()) for phase in ("base", "mined")}
    spec = Spectrogram().to(device)
    for fold in range(len(APRIL_FOLDS)):
        fit_parts = set(range(len(APRIL_FOLDS))) - {fold}
        training = training_regions(regions, fit_parts)
        held = [r for r in regions if r.fold == fold]
        assert {r.key for r in training}.isdisjoint(r.key for r in held)
        role = dest / f"fold{fold + 1}"
        print(f"{dest.name} fold {fold+1}: hold April {APRIL_FOLDS[fold]}; "
              f"training {len(training)} decodable files, held {len(held)} files", flush=True)
        fit(records, training, role, SEED + 100 + fold, recipe, device, workers)
        for phase in ("base", "mined"):
            model = get_model(role / f"{phase}.pt", device)
            scan_saved(model, spec, records, held, role / f"{phase}_held")
    scores = {}
    for phase in ("base", "mined"):
        scores[phase] = evaluate_april(
            records, regions, lambda fold: dest / f"fold{fold+1}" / f"{phase}_held", dest / f"{phase}_metrics.json")
        print(row_line(f"{dest.name}/{phase}", scores[phase]["selected"]), flush=True)
    return scores


def select_revision(measured):
    groups = {name: measured[name]["by_type"] for name in ("raw", "reduced", "selected")}
    bad_proposals = {k: groups["raw"][k]["recall"] for k in KINDS}
    lost_nms = {k: groups["raw"][k]["hits"] - groups["reduced"][k]["hits"] for k in KINDS}
    misses = Counter(x["status"] for x in measured["selected"]["dispositions"] if x["status"] != "matched")
    detail = dict(raw_recall=bad_proposals, suppression_loss=lost_nms, cutoff_miss_categories=dict(misses))
    if min(bad_proposals.values()) <= 0.9:
        if misses["misplaced boundaries or competing match"] > misses["no proposal"] and sum(lost_nms.values()) < 12:
            return "timing", dict(APRIL_RECIPE, iou_weight=2.5), detail
        return "resolution", dict(APRIL_RECIPE, finer_frequency=True, long_extra=True), detail
    if sum(lost_nms.values()) >= max(12, misses["below threshold"]):
        return "resolution", dict(APRIL_RECIPE, finer_frequency=True, long_extra=True), detail
    return "mining", dict(APRIL_RECIPE, mine_bin=3, mine_floor=0.075, mine_weight=0.90), detail


def priority(info):
    value = info["choice"]
    recall = min(value["recalls"])
    if recall > 0.9:
        return 1, value["precision"], recall
    return 0, recall, value["precision"]


def source_hashes():
    files = [HERE / name for name in SOURCE_NAMES] + [RIDGE / name for name in REFERENCE_NAMES]
    return {str(p.relative_to(CHECKOUT)): digest(p) for p in files}


def freeze_model(records, regions, output, recipes, scores, device, workers):
    corpus_roles = [(name, phase, info) for name, fits in scores.items() for phase, info in fits.items()]
    name, phase, measured = max(corpus_roles, key=lambda arm: priority(arm[2]))
    refit = output / "refit" / name
    fit(records, training_regions(regions, set(range(len(APRIL_FOLDS)))), refit, SEED + 200,
        recipes[name], device, workers, through=phase)
    model = refit / f"{phase}.pt"
    manifest = dict(
        protocol_commit="c4b223d", selected_revision=name, selected_phase=phase,
        cutoff=measured["choice"]["cutoff"], training_recipe=recipes[name],
        selection_rule="strict joint recall then precision; otherwise minimum recall then precision",
        refit_seed=SEED + 200, fold_seeds=[SEED + 100 + f for f in range(len(APRIL_FOLDS))],
        ages={"base_epochs": BASE_EPOCHS, "mined_epochs": MINED_EPOCHS},
        accepted_folders=list(APRIL), held_dates=APRIL_FOLDS, targets=EXPECTED,
        audio_policy={"sample_rate": SR, "channels": 1, "zero_frame_policy": "FFmpeg-verified empty FLAC retained"},
        preprocessing={"hops_samples": 192, "hanns_samples": [512, 2048], "bands": BANDS,
                       "bounds_hz": [LOW, HIGH], "prior_mean_frames": 500, "power_floor": 1e-12},
        decoder={"core_samples": CORE, "context_samples": 8 * SR, "peak_floor": PROPOSAL_FLOOR,
                 "temporal_nms_iou": 0.50, "frequency_nms_iou": 0.30, "channels": COLUMNS},
        runtime={"torch": str(torch.__version__), "cuda": torch.version.cuda, "network_autocast": "bfloat16"},
        sources=source_hashes(),
        april_table_sha256={d: digest(ROOT / d / TABLES[d]) for d in APRIL},
        april_inventory_sha256=digest(output / "coverage.json"),
        april_metrics_sha256={f"{group}/{p}": digest(output / group / f"{p}_metrics.json")
                              for group, profiles in scores.items() for p in profiles},
        weights_path=str(model.relative_to(HERE)), weights_sha256=digest(model))
    dump(FREEZE, manifest)
    return manifest


def april_report(output, records, regions, scores, revision, reason, frozen):
    hours = sum(r.end - r.start for r in regions) / SR / 3600
    zeroes = [r.key for r in regions if not r.end]
    lines = [
        "# Joint April chirp and trill development", "",
        f"Both April folders contributed {len(records)} files, {hours:.5f} analyzed hours, 834 chirps, and 240 trills. "
        "All continuous audio was scored on held dates, including files with no Raven selections. "
        "The four held sets paired April 8+15, 9+14, 10+13 and 11+12. "
        "Training, augmentation and hard-negative mining used the remaining dates of each fit.", "",
        "Verified zero-frame inventory entries " + ", ".join(f"`{x}`" for x in zeroes) + ".", "",
        "## Matched held-date results", "", *TABLE_HEADER,
    ]
    for arm, fits in scores.items():
        for phase, metrics in fits.items():
            for role, name in (("raw", "before suppression"), ("reduced", "after suppression"),
                               ("selected", "selected IoU 0.30"), ("selected_50", "selected IoU 0.50")):
                lines.append(row_line(f"{arm}/{phase} {name}", metrics[role]))
    lines.extend(("", "## Evidence-driven revision", "",
                  f"The baseline mined model's permissive unsuppressed recall was "
                  f"{reason['raw_recall']['chirp']:.2%} for chirps and {reason['raw_recall']['trill']:.2%} for trills. "
                  f"Suppression changed matches by −{reason['suppression_loss']['chirp']} chirps and "
                  f"−{reason['suppression_loss']['trill']} trills.",
                  f"The `{revision}` revision used the same four held-date inventories and matched seeds.",
                  f"Miss-stage counts for the baseline mined fit were `{reason['cutoff_miss_categories']}`.", "",
                  "## Folder, faint-call, and held-date breakdown", "", *TABLE_HEADER))
    for arm, fits in scores.items():
        for phase, metrics in fits.items():
            for folder, by_folder in metrics["by_folder"].items():
                lines.append(row_line(f"{arm}/{phase} {folder}", by_folder["selected"]))
            for fold, by_fold in metrics["by_fold"].items():
                lines.append(row_line(f"{arm}/{phase} fold {fold}", by_fold["selected"]))
    lines.extend(("", "| Model and folder | Faint chirps | Faint trills | All faint |",
                  "|---|---:|---:|---:|"))
    for arm, fits in scores.items():
        for phase, metrics in fits.items():
            for folder, value in {"both": metrics, **metrics["by_folder"]}.items():
                groups = value["selected"]["by_type"]
                faint = [f"{groups[k]['hits']}/{groups[k]['total']}" for k in ("chirp/faint", "trill/faint", "faint")]
                lines.append(f"| {arm}/{phase} {folder} | " + " | ".join(faint) + " |")
    name, phase = frozen["selected_revision"], frozen["selected_phase"]
    best = scores[name][phase]["selected"]
    rel = output.relative_to(HERE)
    lines.extend(("", "## Frozen detector", "",
                  f"The choice was **{name}/{phase}** at **{frozen['cutoff']:.8f}**. Its held-date result "
                  f"**{'passed' if gate(best) else 'missed'}** the strict three-part gate. A fresh fit on "
                  "all April recordings supplied the June weights. The same cutoff applies to both subtypes.", "",
                  "[Freeze manifest](frozen_april.json) records sources, recipe, preprocessing, decoder "
                  "and exact checkpoint digest.", "",
                  f"- Weights `{frozen['weights_path']}` with SHA-256 `{frozen['weights_sha256']}`.",
                  f"- [Audio coverage and Raven dispositions]({rel}/coverage.json).",
                  f"- Held batteries, model digests, scope and results are under `{rel}/` in per-recipe folders.",
                  "- Execute `python run_job.py runs/april.log python -u experiment.py april`.", ""))
    APRIL_REPORT.write_text("\n".join(lines))


def april(output, device, workers):
    committed(HERE / "PILOT_REPORT.md")
    if FREEZE.exists():
        frozen = json.loads(FREEZE.read_text())
        if frozen["sources"] != source_hashes() or frozen["weights_sha256"] != digest(HERE / frozen["weights_path"]):
            raise RuntimeError(f"{FREEZE} no longer matches its sources or weight file.")
        if APRIL_REPORT.exists():
            print(f"April development already completed. See {APRIL_REPORT}.", flush=True)
            return
    else:
        frozen = None
    records, regions = campaign_inventory(APRIL, output, EXPECTED)
    empty = {r.key for r in regions if not r.end}
    assert empty == {"D1_120426/20260415_120000.flac"}, empty
    total_hours = sum(r.end - r.start for r in regions) / SR / 3600
    print(f"April inventory: {len(regions)} files, {total_hours:.5f} h, {EXPECTED}, empty {sorted(empty)}",
          flush=True)
    assert abs(total_hours - 123.32) < 0.01, total_hours
    scores = {"baseline": develop(records, regions, output / "baseline", APRIL_RECIPE, device, workers)}
    name, update, reason = select_revision(scores["baseline"]["mined"])
    recipes = {"baseline": APRIL_RECIPE, name: update}
    dump(output / "revision.json", dict(name=name, recipe=update, evidence=reason))
    scores[name] = develop(records, regions, output / name, update, device, workers)
    if frozen is None:
        frozen = freeze_model(records, regions, output, recipes, scores, device, workers)
    april_report(output, records, regions, scores, name, reason, frozen)


def ridge_blocks(blocks, name):
    base = RIDGE / "final_d180626" / name / "predictions"
    paths, output = {}, []
    for b in blocks:
        path = base / (b.region.key + ".csv")
        with path.open(newline="") as stream:
            rows = [tuple(float(x[k]) for k in ("start", "end", "low", "high", "score")) +
                    (0.0, float(x["center"]), 0.0) for x in csv.DictReader(stream)]
        data = np.asarray(rows).reshape(-1, len(COLUMNS))
        paths[b.region.key] = digest(path)
        output.append(Block(b.region, b.truth, data, data))
    return output, paths


def june_report(output, records, scores, no_rows, frozen):
    hours = scores["frozen"]["0.30"]["hours"]
    lines = [
        "# Independent June benchmark", "",
        f"The April freeze was committed before June input access. The frozen detector scanned all "
        f"{len(records)} files for {hours:.5f} hours. That includes {len(no_rows)} files with no Raven rows. "
        "Only the 123 chirps and 63 trills are scored as targets. Every unmatched detection counts "
        "against Raven-relative precision. The two ridge settings use their original predictions.", "",
        f"The CNN used confidence **{frozen['cutoff']:.8f}** across the full benchmark. "
        f"It **{'passed all' if gate(scores['frozen']['0.30']) else 'missed one or more of'}** the fixed "
        "gates of over 90% recall for each type and over 80% pooled precision at temporal IoU 0.30.", "",
        *TABLE_HEADER,
    ]
    for key, value in scores.items():
        for iou, item in value.items():
            lines.append(row_line(f"{key}, IoU {iou}", item))
    lines.extend(("", "## Matched timing errors (milliseconds)", "",
                  "| Model and IoU | Median signed onset | Median signed offset | Median absolute onset | "
                  "Median absolute offset | Median temporal IoU |",
                  "|---|---:|---:|---:|---:|---:|"))
    for key, value in scores.items():
        for iou, item in value.items():
            t = item.get("timing")
            if t:
                lines.append(f"| {key}, {iou} | {t['median_signed_start_ms']:.2f} | {t['median_signed_end_ms']:.2f} | "
                             f"{t['median_abs_start_ms']:.2f} | {t['median_abs_end_ms']:.2f} | {t['median_iou']:.3f} |")
    rel = output.relative_to(HERE)
    lines.extend(("", "## Frozen evidence", "",
                  f"- [April freeze and model digest](frozen_april.json).",
                  f"- [Corpus coverage and Raven dispositions]({rel}/coverage.json).",
                  f"- [Metrics and per-selection audit]({rel}/metrics.json).",
                  f"- [Input, output and ridge digests]({rel}/manifest.json).",
                  f"- Local per-file Raven exports are in `{rel}/raven/{JUNE}/`, "
                  f"with permissive peak arrays in `{rel}/scan/`.",
                  "- Execute `python run_job.py runs/june.log python -u experiment.py june`.", ""))
    JUNE_REPORT.write_text("\n".join(lines))


def june(output, device):
    committed(FREEZE)
    frozen = json.loads(FREEZE.read_text())
    if source_hashes() != frozen["sources"]:
        raise RuntimeError("June requires the identical frozen sources.")
    checkpoint = HERE / frozen["weights_path"]
    if digest(checkpoint) != frozen["weights_sha256"]:
        raise RuntimeError("June requires the identical frozen weights.")
    records, regions = campaign_inventory((JUNE,), output, JUNE_EXPECTED)
    assert len(records) == 99 and all(r.path.suffix.lower() == ".flac" for r in records.values())
    model = get_model(checkpoint, device)
    scan_saved(model, Spectrogram().to(device), records, regions, output / "scan", frozen["decoder"]["peak_floor"])
    blocks = load_blocks(records, regions, output / "scan")
    cutoff = frozen["cutoff"]
    scores = {"frozen": {f"{iou:.2f}": score(blocks, cutoff, iou, audit=True) for iou in (0.30, 0.50)}}
    ridge_sources = {}
    for name in ("primary", "review"):
        compared, ridge_sources[name] = ridge_blocks(blocks, name)
        scores["ridge " + name] = {f"{iou:.2f}": score(compared, -1000.0, iou) for iou in (0.30, 0.50)}
    for b in blocks:
        path = output / "raven" / (b.region.key + ".Table.1.selections.txt")
        write_raven(path, b.reduced[b.reduced[:, 4] >= cutoff])
    dump(output / "metrics.json", scores)
    coverage = json.loads((output / "coverage.json").read_text())[JUNE]
    manifest = dict(
        files=len(records), targets=JUNE_EXPECTED,
        june_hours=scores["frozen"]["0.30"]["hours"], freeze_sha256=digest(FREEZE),
        weights_sha256=frozen["weights_sha256"], ridge_prediction_sha256=ridge_sources,
        june_raven_sha256=digest(ROOT / JUNE / TABLES[JUNE]),
        output_sha256={str(p.relative_to(output)): digest(p) for p in output.rglob("*")
                       if p.is_file() and p.name != "manifest.json"})
    dump(output / "manifest.json", manifest)
    june_report(output, records, scores, coverage["files_without_rows"], frozen)
    for name, item in scores.items():
        print(row_line(name, item["0.30"]), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("april", "june"))
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    device = configure()
    if args.stage == "april":
        april(APRIL_ROOT, device, args.workers)
    else:
        june(JUNE_ROOT, device)


if __name__ == "__main__":
    main()
