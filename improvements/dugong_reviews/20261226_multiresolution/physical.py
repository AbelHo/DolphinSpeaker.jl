"""Remeasure new tracks for the frozen physical classifier. No tuning and no reference access."""

import argparse
import hashlib
import os
import time

import joblib
import numpy as np
import torch

from lab import OLD, OUT, STUDY, POOLS, CONDITIONS, arrays, read, save, sha, source_id, audio_root
from tracks import FILES, INV, GROUPS, scanned, file_path, Tracks
from runlog import incident
from scan import read_audio, seed
from ridge import waveform
import describe


ROLE = read(STUDY / "spec.json")["held_fit_cal"]


def model_paths(pool):
    return {h: STUDY / "artifacts" / "fits" / "rank" / pool / "S" / h / "model.joblib" for h in ROLE}


def models(pool):
    paths = model_paths(pool)
    records = read(OLD / "rank" / pool / "fits.json")["fits"]
    bank = {}
    for h, path in paths.items():
        log = records[h]["S"]
        assert sha(path) == log["model"] and (log["fit_groups"], log["calibration_group"]) == tuple(ROLE[h])
        bank[h] = joblib.load(path)
    return bank


def apply_models(ensemble, x):
    # Match the frozen local score without importing a second project called scan.
    probability = np.mean([m.predict_proba(x)[:, 1] for m in ensemble], axis=0).clip(1.0e-7, 1.0 - 1.0e-7)
    return np.log(probability / (1 - probability))


def readouts(info, bank):
    x = info["features"]
    use = info["view"] != 0
    groups = GROUPS[info["file"]]
    held = np.full(len(x), np.nan)
    cal = np.full(len(x), np.nan)
    for h, (_, c) in ROLE.items():
        for test, y in ((h, held), (c, cal)):
            allowed = (groups == test) & use
            if allowed.any():
                y[allowed] = apply_models(bank[h], x[allowed])
    assert (np.isfinite(held) == use).all() and (np.isfinite(cal) == use).all()
    return dict(held=held, cal=cal)


def build(i, root):
    key = FILES[i]
    x, pcm = read_audio(root, key, INV[key])
    assert read(file_path(i).with_suffix(".json"))["pcm"] == pcm
    all_rows = [(p, row) for p, pool in enumerate(POOLS) for row in scanned(i, pool)]
    # Average and peak dB, harmonic and decoy envelopes are measured anew, including on null audio.
    feats = np.empty((len(all_rows), 32), np.float32)
    ids = np.array([(p, *r.key) for p, r in all_rows], np.int32).reshape(-1, 5)
    for cond in CONDITIONS:
        selected = [j for j, (_, u) in enumerate(all_rows) if u.null == int(cond == "null")]
        if not selected:
            continue
        events = [all_rows[j][1].native() for j in selected]
        w, g = waveform(x, seed(key) if cond == "null" else None)
        del g
        env = describe.ride(w, events, batch_seconds=80.0)
        del w
        feats[selected] = np.stack([describe.features(e, y) for e, y in zip(events, env, strict=True)])
    assert np.isfinite(feats).all()
    return ids, feats


def merge():
    matrices = [[] for _ in POOLS]
    counts = [[] for _ in POOLS]
    for i, key in enumerate(FILES):
        path = OUT / "physical" / f"{i:03}.npz"
        with np.load(path) as d:
            ids = d["ids"]
            assert d["scan"].item() == sha(file_path(i))
            for index in range(len(POOLS)):
                only = ids[:, 0] == index
                matrices[index].append(d["features"][only])
                counts[index].append(ids[only, 1:])
    report = {}
    for p, values, ids in zip(POOLS, matrices, counts):
        t = Tracks(p)
        mask = ~t.old
        features = np.zeros((len(t), 32), np.float32)
        features[mask] = np.concatenate(values)
        assert np.array_equal(
            np.column_stack((t.file, t.view, t.null, t.source))[mask], np.concatenate(ids)
        )
        scores = readouts(dict(features=features, view=t.view, file=t.file), models(p))
        arrays(OUT / p / "frozen_scores.npz", **scores)
        report[p] = dict(
            n=int(mask.sum()),
            sha=sha(OUT / p / "frozen_scores.npz"),
            weights={h: sha(q) for h, q in model_paths(p).items()},
        )
    save(OUT / "physical.json", report)


def run(stop, follow):
    root = audio_root()
    spec = source_id(["physical.py", "tracks.py", "ridge.py", "scan.py", "links.py", "lab.py"])
    token = hashlib.sha256(str(spec).encode()).hexdigest()
    folder = OUT / "physical"
    folder.mkdir(exist_ok=True)
    for i in range(stop):
        src = file_path(i)
        dest = folder / src.name
        ready = src.with_suffix(".json")
        while not ready.exists():
            if not follow:
                print("Waiting for scan", i, flush=True)
                return
            state = read(OUT.parent / "artifacts/logs/scan.json")
            if state["status"] != "running" or not os.path.exists(f"/proc/{state['pid']}"):
                raise RuntimeError(f"Upstream scanner no longer active {state}")
            torch.cuda.empty_cache()
            time.sleep(20)
        if dest.exists():
            with np.load(dest) as z:
                assert z["method"].item() == token and z["scan"].item() == sha(src)
            continue
        try:
            start = time.monotonic()
            torch.cuda.reset_peak_memory_stats()
            ids, features = build(i, root)
            arrays(dest, features=features, ids=ids, scan=sha(src), method=token)
            print(
                f"{i + 1} {FILES[i]} tracks {len(features)} duration {time.monotonic() - start:.2f}s peak {torch.cuda.max_memory_allocated() / 1.0e9:.2f}GB",
                flush=True,
            )
        except BaseException as exc:
            incident(f"physical readout of {FILES[i]}", exc)
            raise
    if stop == len(FILES):
        save(
            OUT / "physical_scan.json",
            dict(
                sources=spec,
                token=token,
                inputs={key: sha(folder / f"{i:03}.npz") for i, key in enumerate(FILES)},
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stop", type=int, default=len(FILES))
    parser.add_argument("--merge", action="store_true")
    parser.add_argument("--follow", action="store_true")
    args = parser.parse_args()
    if args.merge:
        merge()
    else:
        run(args.stop, args.follow)
