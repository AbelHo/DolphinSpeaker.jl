"""Plot candidate ROC and full-duration event FROC from archived evaluation scores."""
from collections import Counter, defaultdict
import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from sklearn.metrics import auc, roc_curve

from data import HERE, RESEARCH
from corpus import Region, RIDGE, SR
from event import intervals, match
from experiment import ridge_blocks
from export_raven import ARTIFACTS, load_scores
from scoring import Block, digest, dump, score, threshold_curve

APRIL = RESEARCH / "artifacts" / "april"
JUNE = RESEARCH / "artifacts" / "june"
IOU = 0.30


def read_json(path):
    return json.loads(path.read_text())


def evaluation(coverage, dispositions):
    truth = defaultdict(list)
    for row in dispositions:
        start, end, _, _ = row["truth"]
        truth[row["file"]].append(SimpleNamespace(
            start=start, end=end, kind=row["type"], faint=row["faint"]))
    regions = {}
    for folder, audit in coverage.items():
        for file, info in audit["files"].items():
            assert info["sample_rate"] == SR
            key = f"{folder}/{file}"
            regions[key] = Region(key, 0, info["frames"], -1)
    assert set(truth).issubset(regions)
    return regions, truth


def ranker_blocks(path, regions, truth):
    files = load_scores(path)
    assert {f.key for f in files} == set(regions)
    blocks = []
    for file in files:
        r = regions[file.key]
        assert file.frames == r.end
        boxes = file.boxes.copy()
        boxes[:, 4] = file.scores
        blocks.append(Block(r, truth[file.key], boxes, boxes))
    return blocks


def june_blocks(regions, truth, manifest):
    blocks = []
    for key, r in regions.items():
        relative = f"scan/{key.replace('/', '_')}/{r.start}-{r.end}.npz"
        path = JUNE / relative
        assert digest(path) == manifest["output_sha256"][relative], key
        with np.load(path, allow_pickle=False) as data:
            boxes = data["reduced"]
        blocks.append(Block(r, truth[key], boxes, boxes))
    return blocks


def fixed_candidates(blocks):
    scores = np.concatenate([b.reduced[:, 4] for b in blocks])
    labels = np.zeros(len(scores), dtype=bool)
    offset = 0
    for b in blocks:
        pairs = match(intervals(b.truth), b.reduced[:, :2], IOU)
        for _, proposal, _ in pairs:
            labels[offset + proposal] = True
        offset += len(b.reduced)
    assert len(scores) and np.isfinite(scores).all() and labels.any() and (~labels).any()
    return labels, scores


def curve_data(blocks, operating_points):
    labels, values = fixed_candidates(blocks)
    fpr, tpr, _ = roc_curve(labels, values)
    area = float(auc(fpr, tpr))
    hp = sum(b.region.end for b in blocks) / SR / 3600
    samples = threshold_curve(blocks, IOU)
    floor = score(blocks, float(values.min()), IOU)
    pair = {k: {"hits": floor["by_type"][k]["hits"], "targets": floor["by_type"][k]["total"]}
            for k in ("chirp", "trill")}
    max_point = [pair[k]["hits"] / pair[k]["targets"] for k in ("chirp", "trill")]
    per_hour = [0.] + [(x["detections"] - sum(x["hits"])) / hp for x in samples]
    recalls = [[0., 0.]] + [x["recalls"] for x in samples]
    if floor["unmatched_per_hour"] > per_hour[-1]:
        per_hour.append(floor["unmatched_per_hour"])
        recalls.append(max_point)

    marks = []
    for label, expected in operating_points:
        cutoff = expected["cutoff"]
        detected = values >= cutoff
        observed = score(blocks, cutoff, IOU)
        assert all(observed[key] == expected[key] for key in ("tp", "fp", "fn")), label
        assert all(observed["by_type"][k]["hits"] == expected["by_type"][k]["hits"]
                   for k in ("chirp", "trill")), label
        recall = [observed["by_type"][k]["recall"] for k in ("chirp", "trill")]
        marks.append(dict(
            label=label, cutoff=cutoff, false_positive_rate=float((detected & ~labels).sum() / (~labels).sum()),
            candidate_recall=float((detected & labels).sum() / labels.sum()),
            unmatched_per_hour=observed["unmatched_per_hour"], recall=recall,
            tp=observed["tp"], fp=observed["fp"],
        ))
    details = dict(
        analyzed_hours=hp, recordings=len(blocks), candidate_auc=area, candidate_pool=len(values),
        matched_candidates=int(labels.sum()), unmatched_candidates=int((~labels).sum()),
        min_archived_score=float(values.min()), truth=pair, operating_points=marks,
    )
    return fpr, tpr, per_hour, np.asarray(recalls), details


def plot(title, cohort, path, blocks, operating_points):
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/dugong-roc-matplotlib")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    fpr, tpr, per_hour, recalls, details = curve_data(blocks, operating_points)
    fig, (roc, froc) = plt.subplots(1, 2, figsize=(11.6, 4.7), layout="constrained")
    fig.suptitle(f"{title} — {cohort}", fontsize=15, fontweight="semibold")
    blue, orange, ink = "#206197", "#ad5415", "#263045"
    roc.plot(fpr, tpr, color=blue, lw=2.)
    roc.plot([0, 1], [0, 1], color=".55", ls=":", lw=1.)
    roc.set(xlabel="False positive rate among unmatched candidates",
            ylabel="True positive rate among matched candidates", xlim=(0, 1), ylim=(0, 1),
            title=f"Candidate ROC · AUC {details['candidate_auc']:.3f}")
    roc.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    roc.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    inset = roc.inset_axes([.48, .12, .45, .38])
    inset.plot(fpr, tpr, color=blue, lw=1.5)
    inset.set(xlim=(0, .02), ylim=(0, 1), title="First 2% FPR")
    inset.set_xticks([0, .01, .02], ["0%", "1%", "2%"])
    inset.set_yticks([0, .5, 1], ["0%", "50%", "100%"])
    inset.tick_params(labelsize=8)
    inset.title.set_fontsize(8)

    froc.step(per_hour, recalls[:, 0], where="post", color=blue, lw=2., label="Chirp")
    froc.step(per_hour, recalls[:, 1], where="post", color=orange, lw=2., label="Trill")
    froc.axhline(.9, ls=":", color=".62", lw=1.)
    for mark, symbol in zip(details["operating_points"], ("o", "D"), strict=False):
        marker_point = (mark["false_positive_rate"], mark["candidate_recall"])
        roc.scatter(*marker_point, color=ink, marker=symbol, s=27, zorder=4)
        if marker_point[0] <= .02:
            inset.scatter(*marker_point, color=ink, marker=symbol, s=20, zorder=4)
        froc.scatter([mark["unmatched_per_hour"]]*2, mark["recall"], facecolors="white", edgecolors=ink,
                     s=34, marker=symbol, label=mark["label"], zorder=4)
    froc.set(xlabel="Unmatched detections per analyzed hour", ylabel="Recall of annotated events",
             ylim=(0, 1.025), title="Event-level FROC")
    froc.set_xscale("symlog", linthresh=1)
    froc.set_xlim(left=0)
    froc.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    froc.legend(loc="lower right", frameon=True, fontsize=8)
    for axis in (roc, froc):
        axis.grid(axis="y", alpha=.18)
        axis.spines[["top", "right"]].set_visible(False)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=145, facecolor="white")
    plt.close(fig)
    return details


def main():
    ports = {}
    a_metrics = read_json(APRIL / "mining" / "mined_metrics.json")["selected"]
    a_regions, a_truth = evaluation(read_json(APRIL / "coverage.json"), a_metrics["dispositions"])
    assert len(a_regions) == 150
    assert Counter(x.kind for values in a_truth.values() for x in values) == {"chirp": 834, "trill": 240}
    acoustic = read_json(ARTIFACTS / "ranker_metrics.json")["arms"]["acoustic"]["held_matched_budget"]["10"]
    contexts = read_json(ARTIFACTS / "context" / "metrics.json")["methods"]
    for arm, root, title, metrics in [
        ("acoustic", ARTIFACTS, "Acoustic reranker", acoustic),
        ("contextual", ARTIFACTS / "context", "Acoustic reranker with context", contexts["contextual"]["budget"]["10"]),
    ]:
        blocks = ranker_blocks(root / "scores" / arm, a_regions, a_truth)
        ports[arm] = plot(title, "held April dates", HERE / "figures" / f"{arm}_roc.png",
                          blocks, [("10 reviews/h", metrics)])

    benchmarks = read_json(JUNE / "metrics.json")
    frozen = benchmarks["frozen"]["0.30"]
    release = read_json(JUNE / "manifest.json")
    j_regions, j_truth = evaluation(read_json(JUNE / "coverage.json"), frozen["dispositions"])
    assert len(j_regions) == 99
    assert Counter(x.kind for values in j_truth.values() for x in values) == {"chirp": 123, "trill": 63}
    cnn = june_blocks(j_regions, j_truth, release)
    ports["frozen-cnn"] = plot("Frozen mined CNN", "independent June benchmark",
                               RESEARCH / "figures" / "frozen_cnn_roc.png", cnn, [("Frozen cutoff", frozen)])
    ridge, ridge_digests = ridge_blocks(cnn, "primary")
    assert ridge_digests == release["ridge_prediction_sha256"]["primary"]
    review, review_digests = ridge_blocks(cnn, "review")
    assert review_digests == release["ridge_prediction_sha256"]["review"]
    for primary_block, review_block in zip(ridge, review, strict=True):
        selected = primary_block.reduced[primary_block.reduced[:, 4] >= 3.5]
        np.testing.assert_array_equal(selected, review_block.reduced)
    # The existing benchmark stored a sentinel cutoff to score all of each export.
    pts = [("Review · 3.5", dict(benchmarks["ridge review"]["0.30"], cutoff=3.5)),
           ("Recall-first · −1.5", dict(benchmarks["ridge primary"]["0.30"], cutoff=-1.5))]
    ports["ridge"] = plot("Julia ridge score", "independent June benchmark",
                          RIDGE / "figures" / "ridge_roc.png", ridge, pts)
    dump(HERE / "figures" / "roc_metrics.json", ports)
    for name, details in ports.items():
        print(name, f"AUC {details['candidate_auc']:.4f}", details["candidate_pool"], "proposals")


if __name__ == "__main__":
    main()
