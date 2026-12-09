"""Run the April-only dugong contour experiment and freeze research scanner weights."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import torch

from common import ARTIFACTS, CONFIG, GROUPS, HERE, PEAK, PROTOCOL, april, digest, dump, verify_or_write
from engine import (BASE_ARMS, MAIN_ARMS, analysis_root, calibrate_rotation, fit_rotation, rotation, score_cohort)
from evaluation import final_freeze, held, report
from features import archive_replay
from generators import generator_schedule, proposal_path, run as generator_run
from pilot_run import configure
from review_reference import adjudicated_records
from run_job import log_error
from smoke import smoke


def arm_schedule(split, floor, overlay):
    if floor == .05:
        return BASE_ARMS
    if split.name == "B":
        return (*MAIN_ARMS, "trace_second", "trace_synthetic", "event_audio_only")
    return MAIN_ARMS


def inputs_available(output, regions, generator, target):
    return all(proposal_path(output, generator, target, r.key).exists() for r in regions[target])


def prerequisites(output, regions, split, role, wait):
    pairs = list(split.cross.items()) if role == "fit" else [(split.calibration, split.fitting)]
    begin = time.monotonic()
    while True:
        missing = [(src, dest) for dest, src in pairs if not inputs_available(output, regions, src, dest)]
        if not missing:
            return
        if not wait:
            raise FileNotFoundError(f"{split.name} needs generator proposal roles {missing}")
        if time.monotonic() - begin > 8*60*60:
            raise TimeoutError(f"Generator roles still unavailable after eight hours: {missing}")
        print(f"waiting for {split.name} {role} generator roles {missing}", flush=True)
        time.sleep(30.)


def train(output, records, regions, inventory, name, floor, tag, overlay, device, workers,
          wait=False, fit_only=False, arms=None):
    split = rotation(name)
    expected = arms if arms else arm_schedule(split, floor, overlay)
    prerequisites(output, regions, split, "fit", wait)
    fitting_records = adjudicated_records(records, overlay, split.fitting)
    root = fit_rotation(output, fitting_records, regions, inventory, split, floor, expected, device, workers,
                        tag, overlay)
    if fit_only:
        return root, None
    prerequisites(output, regions, split, "calibration", wait)
    files, generator_sha = score_cohort(root, output, records, regions, inventory, split,
                                        split.calibration, floor, expected, device)
    return root, (files, generator_sha)


def predeclare(output, floor, tag, overlay):
    root = output / "verifiers" / tag / f"floor-{floor:g}"
    verify_or_write(root / "campaign.json", dict(
        protocol_sha256=digest(PROTOCOL), admission_floor=floor,
        overlay_sha256=digest(overlay) if overlay else None,
        armenumeration={g: list(arm_schedule(rotation(g), floor, overlay)) for g in GROUPS},
        final_recipe_from="rotation B calibration C after fitting only A+D; held B excluded from selection",
        paired_variants="base proposals unchanged, preassigned fit/calibration/evaluation roles",
        trained_without_owner_review=overlay is None))


def fit_command(args, data, device):
    records, regions, inventory = data
    predeclare(args.output, args.floor, args.tag, args.overlay)
    for name in args.rotations:
        train(args.output, records, regions, inventory, name, args.floor,
              args.tag, args.overlay, device, args.workers, args.wait, fit_only=True)
    if args.fit_only:
        return
    for name in args.rotations:
        split = rotation(name)
        root, calibration = train(args.output, records, regions, inventory, name, args.floor,
                                  args.tag, args.overlay, device, args.workers, args.wait)
        calibrate_rotation(root, calibration[0], split, calibration[1])


def freeze_command(args, data, device):
    records, regions, inventory = data
    fit_side = analysis_root(args.output, rotation("B"), args.floor, args.tag) / "calibration.json"
    training_only = json.loads(fit_side.read_text())
    selected = training_only["selected"]
    if training_only["target"] != "C" or rotation("B").fitting != "AD":
        raise ValueError("The final recipe selection must use only dates within A+C+D")
    components = ("cnn",) if selected == "cnn" else ("cnn", selected)
    if selected == "trace_mined":
        components = ("cnn", "trace", "trace_mined")
    root, calibrated = train(args.output, records, regions, inventory, "final", args.floor,
                             args.tag, args.overlay, device, args.workers, args.wait, False, components)
    cut = calibrate_rotation(root, calibrated[0], rotation("final"), calibrated[1], chosen=selected)
    return final_freeze(args.output, root, cut, args.floor, selected, dict(
        rotation="B", effective_weight_groups=["A", "D"], threshold_reference="C",
        chosen_within_final_fitting_groups=True, calibration_sha256=digest(fit_side),
        variants={name: x["operating_points"]["f2"] for name, x in training_only["arms"].items()}))


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    baseline = actions.add_parser("baseline")
    baseline.add_argument("--output", type=Path, default=ARTIFACTS)
    baseline.add_argument("--include-floor-replay", action="store_true")
    review = actions.add_parser("review-packet")
    review.add_argument("review_args", nargs=argparse.REMAINDER)
    local_smoke = actions.add_parser("smoke")
    local_smoke.add_argument("--output", type=Path, default=ARTIFACTS / "smoke")
    local_smoke.add_argument("--device", default="auto", choices=("auto", "cuda", "cpu"))
    generators = actions.add_parser("generators")
    generators.add_argument("--output", type=Path, default=ARTIFACTS)
    generators.add_argument("--device", default="auto", choices=("auto", "cuda", "cpu"))
    generators.add_argument("--workers", type=int, default=8)
    generators.add_argument("--source", choices=tuple(generator_schedule()))
    generators.add_argument("--phase", choices=("all", "weights", "proposals"), default="all")
    for name in ("fit", "evaluation", "freeze", "run"):
        stage = actions.add_parser(name)
        stage.add_argument("--output", type=Path, default=ARTIFACTS)
        stage.add_argument("--floor", type=float, default=.075, choices=(.075, .05))
        stage.add_argument("--tag", default="box-only")
        stage.add_argument("--overlay", type=Path)
        stage.add_argument("--device", default="auto", choices=("auto", "cuda", "cpu"))
        stage.add_argument("--workers", type=int, default=4)
        stage.add_argument("--wait", action="store_true", help="wait for required generator shards")
        stage.add_argument("--rotations", nargs="+", choices=GROUPS, default=list(GROUPS))
        stage.add_argument("--fit-only", action="store_true", help="fit weights without opening calibration scores")
        if name == "run":
            stage.add_argument("--no-freeze", action="store_true", help="finish after the held comparison")
            stage.add_argument("--cuda-retries", type=int, default=0,
                               help="restart this worker after a CUDA launch failure")
    return parser.parse_args()


def main():
    args = cli()
    try:
        run(args)
    except torch.AcceleratorError as error:
        attempt = int(os.environ.get("DUGONG_CONTOUR_CUDA_ATTEMPT", "0"))
        if (args.action != "run" or attempt >= args.cuda_retries
                or "CUDA error: unspecified launch failure" not in str(error)):
            raise
        log_error("dugong contour CUDA checkpoint recovery", error, command=sys.argv[1:], attempt=attempt+1)
        print(f"Restarting CUDA worker from saved recording checkpoints ({attempt+1}/{args.cuda_retries})",
              flush=True)
        os.environ["DUGONG_CONTOUR_CUDA_ATTEMPT"] = str(attempt+1)
        time.sleep(5)
        os.execv(sys.executable, [sys.executable, "-u", *sys.argv])


def run(args):
    os.environ.setdefault("MPLBACKEND", "Agg")
    if args.action == "review-packet":
        return subprocess.run([sys.executable, str(HERE / "packet.py"), *args.review_args], check=True)
    if args.action == "baseline":
        subprocess.run([sys.executable, str(HERE / "baseline.py"), "--out",
                        str(args.output / "baseline.json")], check=True)
        if args.include_floor_replay:
            path = args.output / "archive_floor"
            points, weights = archive_replay(path)
            dump(path / "metrics.json", {"floors": points, "weights_sha256": weights})
        return
    default = configure()
    device = default if args.device == "auto" else torch.device(args.device)
    if device.type == "cpu":
        # Grouped-convolution backward corrupted the oneDNN allocator during the CPU smoke.
        torch.backends.mkldnn.enabled = False
    if args.action == "smoke":
        return smoke(args.output, device)
    if args.action == "generators":
        return generator_run(args.output, device, args.workers, args.phase, args.source)
    if args.overlay and args.tag == "box-only":
        raise ValueError("Set a new --tag for a run with reviewed supervision")
    data = april(args.output)
    if args.action in ("fit", "run"):
        fit_command(args, data, device)
    if args.action == "fit" or args.fit_only:
        return
    metrics = None
    if args.action in ("evaluation", "run"):
        metrics = held(args.output, *data, args.floor, args.tag, device)
    frozen = None
    if args.action == "freeze" or (args.action == "run" and not args.no_freeze):
        frozen = freeze_command(args, data, device)
    if metrics is not None:
        print(report(args.output, args.floor, args.tag, metrics, frozen), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        log_error("dugong contour experiment", error, command=sys.argv[1:])
        raise
