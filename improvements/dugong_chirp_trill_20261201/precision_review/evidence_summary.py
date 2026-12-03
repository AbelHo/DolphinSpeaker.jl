"""Summarize the blinded April read and waveform trial and draw examples from actual recordings."""

from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.signal import spectrogram
import soundfile as sf

from audit import HERE, RUN, OUT, april_rows, read_json, write_json


def blind_counts(key):
    with (HERE / "blind_read.tsv").open() as stream:
        notes = {row["case"]: row for row in csv.DictReader(stream, delimiter="\t")}
    assert len(notes) == 48 and set(notes) == {case["case"] for case in key}
    output = {}
    for stratum in sorted({case["stratum"] for case in key}):
        group = [case for case in key if case["stratum"] == stratum]
        output[stratum] = {
            "files": len({case["file"] for case in group}),
            "n": len(group),
            **{
                field: dict(Counter(notes[case["case"]][field] for case in group))
                for field in ("isolated_tonal_shape", "dominant_pattern")
            },
        }
    return output


def pulse_counts(cutoff):
    with (OUT / "pulse_probe.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 256
    output = {}
    for kind in ("unmatched", "chirp", "trill"):
        group = [row for row in rows if row["kind"] == kind]
        scores = {
            k: np.asarray([float(r[k]) for r in group])
            for k in ("archived_score", "original", "attenuated", "sham")
        }
        actual, sham = scores["attenuated"] >= cutoff, scores["sham"] >= cutoff
        output[kind] = {
            "n": len(group),
            "files": len({row["file"] for row in group}),
            "survive": {k: int(np.sum(v >= cutoff)) for k, v in scores.items()},
            "median_score": {k: float(np.median(v)) for k, v in scores.items()},
            "original_exact_archive_score": int(
                np.sum(scores["original"] == scores["archived_score"])
            ),
            "both": int(np.sum(actual & sham)),
            "attenuated_only": int(np.sum(actual & ~sham)),
            "sham_only": int(np.sum(~actual & sham)),
            "neither": int(np.sum(~actual & ~sham)),
        }
        assert output[kind]["survive"]["original"] == len(group)
    return output


def original_april():
    # These review budgets are applied without any reference annotations.
    sys.path.insert(0, str(RUN.parent / "tonal_ridge_20261128"))
    from event import match

    files, ids, rows, _ = april_rows()
    data = read_json(RUN / "artifacts/april/mining/mined_metrics.json")
    gold = defaultdict(list)
    for item in data["selected"]["dispositions"]:
        gold[item["file"]].append(item)
    ranked = np.sort(rows[:, 4])

    def at_cutoff(threshold):
        take = rows[:, 4] >= threshold
        hits = {}
        for i, (_, name) in enumerate(files):
            annotations = gold[name]
            if annotations:
                times = np.array([g["truth"][:2] for g in annotations])
                local = rows[take & (ids == i)]
                for label, j, iou in match(times, local[:, :2], 0.30):
                    target = annotations[label]
                    hits[name, target["selection"]] = dict(
                        file=name,
                        selection=target["selection"],
                        kind=target["type"],
                        faint=target["faint"],
                        truth=target["truth"],
                        predicted=local[j, :5].tolist(),
                        temporal_iou=float(iou),
                    )
        return int(take.sum()), hits

    budgets = {}
    for rate in (2, 10, 50):
        limit = int(rate * data["selected"]["hours"])
        threshold = ranked[-limit]
        if (ranked >= threshold).sum() > limit:
            threshold = ranked[np.searchsorted(ranked, threshold, side="right")]
        total, hits = at_cutoff(threshold)
        budgets[rate] = dict(
            cutoff=float(threshold), detections=total, **Counter(g["kind"] for g in hits.values())
        )

    tail_points = {}
    tail_hits = {}
    for recall in (0.89, 0.90):
        point = max(
            (p for p in data["curve"] if min(p["recalls"]) > recall), key=lambda p: p["precision"]
        )
        total, hits = at_cutoff(point["cutoff"])
        assert total == point["detections"] and len(hits) == sum(point["hits"])
        tail_points[recall] = point
        tail_hits[recall] = hits
    before, after = tail_hits[0.89], tail_hits[0.90]
    return {
        "best_nonempty_precision": max(data["curve"], key=lambda p: p["precision"]),
        "best_both_recalls_at_least_half": max(
            (p for p in data["curve"] if min(p["recalls"]) >= 0.50), key=lambda p: p["precision"]
        ),
        "review_budgets": budgets,
        "cost_of_last_recall_point": {
            "pooled_points": tail_points,
            "new_matches": [after[k] for k in sorted(after.keys() - before.keys())],
            "displaced_matches": [before[k] for k in sorted(before.keys() - after.keys())],
        },
    }


def benchmark_counts():
    root = RUN / "artifacts/june"
    coverage = read_json(root / "coverage.json")["D1_180626"]
    result = read_json(root / "metrics.json")["frozen"]["0.30"]
    target_files = {row["file"].split("/")[-1] for row in result["dispositions"]}
    counts = Counter()
    for name in coverage["files"]:
        table = root / "raven/D1_180626" / (name + ".Table.1.selections.txt")
        with table.open() as stream:
            count = sum(1 for _ in csv.DictReader(stream, delimiter="\t"))
        counts["total"] += count
        if name in coverage["files_without_rows"]:
            counts["no_rows"] += count
        if name in target_files:
            counts["in_files_with_chirp_or_trill"] += count
    assert counts["total"] == result["tp"] + result["fp"]
    return dict(
        counts,
        unmatched_in_files_with_rows=result["fp"] - counts["no_rows"],
        files_with_chirp_or_trill=len(target_files),
        unmatched_in_files_with_chirp_or_trill=counts["in_files_with_chirp_or_trill"]
        - result["tp"],
        matched=result["tp"],
        hours=result["hours"],
        shifted=read_json(OUT / "frozen_shift_control.json"),
    )


def draw_examples(key):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    annotations = {row["case"]: row for row in key}
    examples = [
        ("27", "Raven-matched chirp", "Short arched contour"),
        ("17", "Raven-matched trill", "Repeated changes in frequency"),
        ("08", "Random unmatched", "Several broadband pulses"),
        ("20", "High-score unmatched", "A single broadband stroke"),
        ("37", "Random unmatched", "Persistent parallel tones"),
        ("12", "High-score unmatched", "Isolated tonal fragment, source unknown"),
    ]
    coverage = read_json(RUN / "artifacts/april/coverage.json")
    fig, axes = plt.subplots(3, 2, figsize=(10.6, 8.8), layout="constrained")
    for ax, (case, heading, caption) in zip(axes.flat, examples):
        row = annotations[case]
        start, end = row["start"], row["end"]
        low, high = row["low_hz"], row["high_hz"]
        middle = (start + end) / 2
        half = max(0.22, 1.4 * (end - start))
        band = max(3200, (high - low) * 1.7)
        ylo, yhi = max(0.0, (low + high - band) / 2), min(17000.0, (low + high + band) / 2)
        folder, name = row["file"].split("/")
        with sf.SoundFile(Path(coverage[folder]["table"]).parent / name) as f:
            rate = f.samplerate
            first = max(0, int((middle - max(2.0, half + 0.2)) * rate))
            last = min(f.frames, int((middle + max(2.0, half + 0.2)) * rate))
            f.seek(first)
            wave = f.read(last - first, dtype="float32")
        hz, t, power = spectrogram(
            wave,
            fs=rate,
            window="hann",
            nperseg=1024,
            noverlap=928,
            detrend=False,
            scaling="spectrum",
            mode="psd",
        )
        bandpass = (hz >= ylo) & (hz <= yhi)
        t = t + first / rate - middle
        period = abs(t) <= half
        logp = 10 * np.log10(np.maximum(1e-15, power[bandpass]))
        contrast = logp[:, period] - np.median(logp, axis=1, keepdims=True)
        mesh = ax.pcolormesh(
            t[period],
            hz[bandpass] / 1000,
            contrast,
            shading="auto",
            cmap="magma",
            vmin=-8,
            vmax=18,
            rasterized=True,
        )
        ax.add_patch(
            Rectangle(
                (start - middle, low / 1000),
                end - start,
                (high - low) / 1000,
                fill=False,
                edgecolor="#71f1ed",
                lw=1.2,
            )
        )
        ax.set_title(f"{heading}   ·   {case}\n{caption}", loc="left", fontsize=10)
        ax.set_ylabel("kHz")
        ax.set_xlabel("Seconds from predicted box midpoint")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label="dB above local median in each frequency bin")
    fig.savefig(OUT / "six_examples.png", dpi=135)
    fig.savefig(
        HERE / "examples.jpg",
        dpi=96,
        pil_kwargs={"quality": 56, "optimize": True, "progressive": True},
    )
    plt.close(fig)


if __name__ == "__main__":
    key = read_json(OUT / "key.json")["items"]
    cutoff = read_json(RUN / "frozen_april.json")["cutoff"]
    write_json(
        HERE / "summary.json",
        {
            "blinded_visual_review": blind_counts(key),
            "frozen_april_cutoff": cutoff,
            "pulse_intervention": pulse_counts(cutoff),
            "released_april_cnn": original_april(),
            "frozen_june": benchmark_counts(),
        },
    )
    draw_examples(key)
