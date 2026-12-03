"""Compare one fixed review-budget allocation on the archived April held scores."""
from collections import defaultdict
import math

import numpy as np

from data import HERE, SR, april_files
from export_raven import ARTIFACTS, ScoredFile, export, load_scores
from ranker import report_score
from scoring import digest, dump
from training import atomic_npz

ROOT = ARTIFACTS / "review_mix"
RATES = (2, 10, 50)
NAMES = {
    "acoustic": "Acoustic",
    "contextual": "Contextual",
    "mixed": "Half acoustic, half contextual",
}


def allocations(acoustic_order, context_order, size):
    alone = acoustic_order[:size]
    contextual = context_order[:size]
    reserved = alone[:size // 2]
    remainder = context_order[~np.isin(context_order, reserved, assume_unique=True)][:size - len(reserved)]
    return {"acoustic": alone, "contextual": contextual, "mixed": np.concatenate((reserved, remainder))}


def select(files, boundaries, indices):
    owners = np.searchsorted(boundaries[1:], indices, side="right")
    positions = defaultdict(list)
    for owner, index in zip(owners, indices):
        positions[int(owner)].append(index - boundaries[owner])
    selected = []
    for i, f in enumerate(files):
        keep = sorted(positions[i])
        selected.append(ScoredFile(f.key, f.fold, f.frames, f.boxes[keep], f.scores[keep]))
    return selected


def comparison(acoustic, contextual, items):
    boundaries = np.r_[0, np.cumsum([len(f.scores) for f in acoustic])]
    acoustic_order = np.argsort(-np.concatenate([f.scores for f in acoustic]), kind="stable")
    context_order = np.argsort(-np.concatenate([f.scores for f in contextual]), kind="stable")
    hours = sum(f.frames for f in acoustic) / SR / 3600
    results = {}
    for rate in RATES:
        size = math.floor(rate * hours)
        assert size <= len(acoustic_order)
        index = allocations(acoustic_order, context_order, size)
        results[rate] = {}
        for name, entries in index.items():
            assert len(entries) == len(np.unique(entries)) == size
            files = select(acoustic, boundaries, entries)
            results[rate][name] = report_score(files, items, 0.)
            assert results[rate][name]["detections"] == size
            if name == "mixed":
                point = f"review_{rate}_per_h"
                exported = export(files, ROOT / "raven" / point, 0., name, point)
                assert exported == size
                atomic_npz(ROOT / f"{point}.npz", global_proposal_indices=entries,
                           file_keys=np.asarray([f.key for f in acoustic]), file_offsets=boundaries,
                           from_acoustic=np.arange(size) < (size // 2))
    return results


def result_text(results):
    lines = [
        "# Equal allocation of April review slots", "",
        "The same stored proposals and hours enter every comparison. The fixed [allocation](REVIEW_MIX_PROTOCOL.md) "
        "uses half the review slots for acoustic scores, then fills from contextual scores. These are previously "
        "examined April dates and the findings are exploratory.", "",
        "| Budget/h | Ranking | Reviews | Chirps | Trills | Matches | Unmatched/h | Precision | Isolated | Faint | High band |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for rate, methods in results.items():
        for name, s in methods.items():
            c, t = (s["by_type"][k] for k in ("chirp", "trill"))
            iso, faint, high = (s["subgroups"][k] for k in
                               ("isolated_10s", "faint", "high_band_midpoint_ge8khz"))
            rows = (rate, NAMES[name], f"{s['detections']:,}", f"{c['hits']}/{c['total']}",
                    f"{t['hits']}/{t['total']}", s["tp"], f"{s['unmatched_per_hour']:.2f}",
                    f"{s['precision']:.2%}", f"{iso['hits']}/{iso['total']}",
                    f"{faint['hits']}/{faint['total']}", f"{high['hits']}/{high['total']}")
            lines.append("| " + " | ".join(map(str, rows)) + " |")
    lines.extend(("", "Run `python review_mix.py` to regenerate the table, selected indices and Raven exports.",
                  "[Saved metrics](artifacts/review_mix/metrics.json) · "
                  "[Raven tables at 10 reviews/hour](artifacts/review_mix/raven/review_10_per_h/)", ""))
    return "\n".join(lines)


def main():
    acoustic = load_scores(ARTIFACTS / "scores" / "acoustic")
    contextual = load_scores(ARTIFACTS / "context" / "scores" / "contextual")
    items = {item.key: item for item in april_files()}
    assert {f.key for f in acoustic} == set(items)
    for a, c in zip(acoustic, contextual, strict=True):
        assert (a.key, a.fold, a.frames) == (c.key, c.fold, c.frames)
        assert np.array_equal(a.boxes, c.boxes)
    results = comparison(acoustic, contextual, items)
    dump(ROOT / "metrics.json", dict(
        results=results, protocol_sha256=digest(HERE / "REVIEW_MIX_PROTOCOL.md"),
        ranker_metrics_sha256=digest(ARTIFACTS / "ranker_metrics.json"),
        context_manifest_sha256=digest(ARTIFACTS / "context" / "manifest.json"),
    ))
    (HERE / "REVIEW_MIX_RESULTS.md").write_text(result_text(results))


if __name__ == "__main__":
    main()
