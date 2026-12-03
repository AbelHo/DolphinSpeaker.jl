"""Inspect frozen detections. The listening/visual review sample uses April only."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from scipy.signal import spectrogram
import soundfile as sf

HERE = Path(__file__).resolve().parent
RUN = HERE.parent
APRIL = RUN / "artifacts/april"
OUT = RUN / "artifacts/precision_review"
SEED = 641203
SHIFTS = (0, 1.77, 19.13, -37.89, 211.71, 701.33)


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def april_rows():
    freeze = read_json(RUN / "frozen_april.json")
    stage = APRIL / freeze["selected_revision"]
    metrics = read_json(stage / (freeze["selected_phase"] + "_metrics.json"))["selected"]
    matches = defaultdict(dict)
    for item in metrics["dispositions"]:
        if item["status"] == "matched":
            matches[item["file"]][tuple(item["prediction"])] = item["type"]
    tables = read_json(APRIL / "coverage.json")
    all_rows, all_kinds, ids, files = [], [], [], []
    for i, path in enumerate(sorted(stage.glob("fold*/mined_held/*/*.npz"))):
        folder, file = path.parent.name[:9], path.parent.name[10:]
        key = folder + "/" + file
        assert file in tables[folder]["files"]
        with np.load(path) as data:
            rows = data["reduced"]
        rows = rows[rows[:, 4] >= freeze["cutoff"]]
        kinds = [matches[key].get(tuple(row), "") for row in rows]
        files.append((Path(tables[folder]["table"]).parent / file, key))
        ids.append(np.full(len(rows), i, dtype=np.int32))
        all_rows.append(rows)
        all_kinds.extend(kinds)
    assert len(files) == 150 and all_kinds.count("") == metrics["fp"]
    return files, np.concatenate(ids), np.concatenate(all_rows), np.asarray(all_kinds)


def panels():
    files, ids, rows, kinds = april_rows()
    rng = np.random.default_rng(SEED)
    unmatched = np.flatnonzero(kinds == "")
    high_cut = float(np.quantile(rows[unmatched, 4], 0.99))
    random_ids = rng.choice(unmatched, size=24, replace=False)
    pool = np.setdiff1d(unmatched[rows[unmatched, 4] >= high_cut], random_ids)
    hard_ids = rng.choice(pool, size=12, replace=False)
    items = [(i, "random unmatched") for i in random_ids]
    items += [(i, "high score unmatched") for i in hard_ids]
    for kind in ("chirp", "trill"):
        items.extend(
            (i, "matched " + kind)
            for i in rng.choice(np.flatnonzero(kinds == kind), 6, replace=False)
        )
    rng.shuffle(items)
    output = []
    for group_start in range(0, len(items), 6):
        fig, axes = plt.subplots(6, 2, figsize=(10.5, 11.3), constrained_layout=True)
        for pos, (idx, category) in enumerate(items[group_start : group_start + 6]):
            path, key = files[ids[idx]]
            a, b, low, high, score, estimate, center, head = rows[idx]
            case = f"{group_start + pos + 1:02d}"
            output.append(
                dict(
                    case=case,
                    stratum=category,
                    file=key,
                    start=a,
                    end=b,
                    low_hz=low,
                    high_hz=high,
                    score=score,
                    head=int(head),
                )
            )
            dur = b - a
            broad = max(3.2, dur * 2.4)
            close = max(0.33, dur * 2.6)
            left = max(0, center - broad / 2)
            with sf.SoundFile(path) as audio:
                rate = audio.samplerate
                first = int(left * rate)
                audio.seek(first)
                wave = audio.read(int((broad + 0.05) * rate), dtype="float32")
            f, t, spec = spectrogram(
                wave,
                fs=rate,
                window="hann",
                nperseg=1024,
                noverlap=928,
                detrend=False,
                scaling="spectrum",
                mode="psd",
            )
            times = t + first / rate - center
            logp = 10 * np.log10(np.maximum(1e-15, spec))
            maxf = min(16000.0, max(high + 1000, 12000.0))
            fmid = (low + high) / 2
            span = max(2800.0, 1.9 * (high - low))
            for view, (ax, xspan, ymin, ymax) in enumerate(
                (
                    (axes[pos, 0], broad, 250.0, maxf),
                    (axes[pos, 1], close, max(0, fmid - span / 2), min(17000.0, fmid + span / 2)),
                )
            ):
                fb = (f >= ymin) & (f <= ymax)
                tb = (times >= -xspan / 2) & (times <= xspan / 2)
                show = logp[fb][:, tb]
                if view:
                    show = show - np.median(logp[fb], axis=1, keepdims=True)
                    vmax = max(9.0, float(np.percentile(show, 99.8)))
                    vmin = min(-8.0, vmax - 25.0)
                else:
                    vmax = float(np.percentile(show, 99.8))
                    vmin = vmax - 48.0
                ax.pcolormesh(
                    times[tb],
                    f[fb] / 1000,
                    show,
                    shading="auto",
                    cmap="magma",
                    vmin=vmin,
                    vmax=vmax,
                    rasterized=True,
                )
                ax.add_patch(
                    Rectangle(
                        (a - center, low / 1000),
                        dur,
                        (high - low) / 1000,
                        fill=False,
                        edgecolor="#67f5fe",
                        linewidth=0.9,
                    )
                )
                ax.set_xlim(-xspan / 2, xspan / 2)
                ax.set_ylim(ymin / 1000, ymax / 1000)
                ax.tick_params(labelsize=7, pad=1)
                ax.set_ylabel(f"{case}   kHz" if not view else "kHz", fontsize=8)
                if pos == 0:
                    ax.set_title(
                        ("Level over surrounding audio", "Local contrast near the candidate")[view],
                        fontsize=10,
                    )
                if pos == 5:
                    ax.set_xlabel("Seconds from candidate center", fontsize=8)
        fig.savefig(
            OUT / f"blind_{group_start // 6 + 1:02d}.jpg", dpi=125, pil_kwargs={"quality": 85}
        )
        plt.close(fig)
    write_json(OUT / "key.json", dict(seed=SEED, high_score_floor=high_cut, items=output))


def fixed_shift_controls():
    import sys

    sys.path.insert(0, str(RUN.parent / "tonal_ridge_20261128"))
    from labels import Label, classify
    from pilot_audit import paired_audit

    root = RUN / "artifacts/june"
    cov = read_json(root / "coverage.json")["D1_180626"]
    labels = defaultdict(list)
    with Path(cov["table"]).open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            kind, faint = classify(row["Notes"])
            if kind not in ("chirp", "trill"):
                continue
            a = float(row["File Offset (s)"])
            b = a + (float(row["End Time (s)"]) - float(row["Begin Time (s)"]))
            k = row["Begin File"]
            labels[k].append(
                Label(
                    k,
                    row["Selection"],
                    a,
                    b,
                    float(row["Low Freq (Hz)"]),
                    float(row["High Freq (Hz)"]),
                    kind,
                    faint,
                    row["Notes"],
                )
            )
    controls = {s: Counter() for s in SHIFTS}
    for k, gold in labels.items():
        p = root / "raven/D1_180626" / (k + ".Table.1.selections.txt")
        with p.open(newline="") as stream:
            rows = np.asarray(
                [
                    [
                        float(r[x])
                        for x in (
                            "Begin Time (s)",
                            "End Time (s)",
                            "Low Freq (Hz)",
                            "High Freq (Hz)",
                        )
                    ]
                    for r in csv.DictReader(stream, delimiter="\t")
                ]
            )
        boxes = np.column_stack((rows, rows[:, 2:4].mean(axis=1)))
        for s in SHIFTS:
            d = paired_audit(gold, boxes, 0.30, s, cov["files"][k]["seconds"])
            for key in (
                "time",
                "time_plus_center_in_raven_band",
                "chosen_time_only_pairs_with_center_in_band",
            ):
                controls[s][key] += int(d[key])
    assert controls[0]["time"] == 168
    write_json(OUT / "frozen_shift_control.json", controls)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fixed_shift_controls()
    panels()
