"""Apply one fixed April-only independent-neighbor rule and its shifted control."""
from pathlib import Path

from numba import njit
import numpy as np
from scipy.special import expit, logit

from data import HERE, SR, april_files, rows
from export_raven import ARTIFACTS, ScoredFile, export, load_scores, save_scores
from ranker import as_blocks, oracle_points, review_curve
from scoring import digest, dump

CONTEXT_ROOT = ARTIFACTS / "context"
RATES = (2, 10, 50)
NAMES = {
    "acoustic": "Acoustic score",
    "contextual": "Acoustic + neighboring events",
    "shifted_context": "Acoustic + shifted context",
    "published_cnn": "Released mined CNN, separate pool",
}


@njit(cache=True)
def context_bonus(boxes, candidate_freq, sources, source_centers, source_starts, source_ends, strengths):
    bonus = np.zeros(len(boxes), np.float64)
    for i, box in enumerate(boxes):
        a, b, center = box[0], box[1], box[6]
        begin = np.searchsorted(source_centers, center-15.)
        end = np.searchsorted(source_centers, center+15., side="right")
        first = -1
        primary = 0.
        candidates = np.zeros(end-begin, np.float64)
        for j in range(begin, end):
            k = sources[j]
            if i == k or max(a-source_ends[j], source_starts[j]-b) < .35:
                continue
            separation = abs(candidate_freq[i]-candidate_freq[k])
            if separation > .35:
                continue
            dt = abs(center-source_centers[j])
            value = strengths[k] * np.exp(-.5 * (separation/.18)**2) * (1-dt/15.)
            candidates[j-begin] = value
            if value > primary:
                primary = value
                first = j
        if first < 0:
            continue
        secondary = 0.
        for j in range(begin, end):
            if max(source_starts[first]-source_ends[j], source_starts[j]-source_ends[first]) >= .35:
                secondary = max(secondary, candidates[j-begin])
        bonus[i] = .55*primary + .30*secondary
    return bonus


def with_context(file, shift_fraction):
    q = file.scores
    if not len(q):
        return file, np.empty(0)
    boxes = file.boxes
    frequency = np.log(np.maximum((boxes[:, 2]+boxes[:, 3])*.5, 1.))
    odds = logit(np.clip(q, 1e-9, 1-1e-9))
    baseline = logit(np.clip(max(.02, np.quantile(q,.95)), 1e-9, 1-1e-9))
    supported = np.clip(odds-baseline, 0., 2.)
    eligible = np.flatnonzero(supported > 0)
    if not len(eligible):
        return file, np.zeros(len(q))
    time = boxes[eligible,6]
    center = (time + shift_fraction * file.frames/SR) % (file.frames/SR) if shift_fraction else time
    order = np.argsort(center, kind="stable")
    eligible = eligible[order]
    position = center[order]
    delta = position - boxes[eligible,6]
    bonus = context_bonus(boxes, frequency, eligible, position, boxes[eligible,0]+delta,
                          boxes[eligible,1]+delta, supported)
    assert (bonus >= 0).all() and bonus.max() <= 1.7 + 1e-12
    scores = q.copy()
    boosted = bonus > 0
    scores[boosted] = expit(odds[boosted]+bonus[boosted])
    assert np.array_equal(scores[~boosted], q[~boosted])
    return ScoredFile(file.key, file.fold, file.frames, boxes, scores), bonus


def line(arm, point, x):
    h = x["by_type"]
    d = x["subgroups"]
    parts = [NAMES[arm], point, f"{x['cutoff']:.10g}", f"{x['detections_per_hour']:.2f}",
             f"{h['chirp']['hits']}/{h['chirp']['total']}", f"{h['trill']['hits']}/{h['trill']['total']}",
             f"{x['tp']:,}", f"{x['fp']:,}", f"{x['unmatched_per_hour']:,.2f}", f"{x['precision']:.3%}"]
    parts.extend(f"{d[k]['hits']}/{d[k]['total']}" for k in
                 ("isolated_10s","faint","high_band_midpoint_ge8khz"))
    return "| " + " | ".join(parts) + " |"


def report(results, hashes):
    lines = [
        "# April independent-neighbor score test", "",
        "The fixed [protocol](CONTEXT_PROTOCOL.md) was committed before the comparison. The three acoustic-score rows "
        "use the same held proposals. The released mined CNN reference uses its separate archived pool. "
        "Every result covers 123.31889 hours and is scored at temporal IoU 0.30 against Raven's annotations.", "",
        "| Method | Review budget or recall condition | Score cut | Review/h | Chirps | Trills | TP | "
        "Unmatched | Unmatched/h | Precision | Isolated | Faint | High band |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for rate in RATES:
        for arm, result in results.items():
            lines.append(line(arm, f"≤{rate}/h", result["budget"][rate]))
    for arm, result in results.items():
        x = result["joint_gt90"]
        lines.append(line(arm, "Pooled both >90%", x) if x else
                     f"| {NAMES[arm]} | Pooled both >90% | — | — | — | — | — | — | — | unavailable | — | — | — |")
    lines.extend(("", "The pooled recall points use held labels to identify a threshold. "
                  "The review cutoffs use score distributions and review counts. "
                  "Isolated targets have no other annotated chirp/trill center in ±10 s. "
                  "High-band targets have annotated midpoints of at least 8 kHz.", "",
                  "- [Full-precision scores and counts](artifacts/context/metrics.json).",
                  f"- Evidence manifest SHA-256 `{hashes}`.",
                  "- [Raven inspection tables](artifacts/context/raven/).", ""))
    (HERE / "CONTEXT_RESULTS.md").write_text("\n".join(lines))


def main():
    acoustic = load_scores(ARTIFACTS / "scores" / "acoustic")
    items = {x.key:x for x in april_files()}
    assert {x.key for x in acoustic} == set(items)
    results, receipts = {}, {}
    for arm, shift in (("acoustic",None),("contextual",0.),("shifted_context",.37),("published_cnn",None)):
        if arm == "published_cnn":
            candidates = [rows(items[x.key], x.fold, "published", .05) for x in acoustic]
            files = [ScoredFile(x.key, x.fold, x.frames, b, b[:,4]) for x,b in zip(acoustic,candidates)]
        elif shift is None:
            files = acoustic
        else:
            computed = [with_context(f,shift) for f in acoustic]
            files = [f for f,_ in computed]
            boosted = sum(int((b > 0).sum()) for _,b in computed)
            receipts[arm] = dict(boosted_boxes=boosted, available=sum(len(f.boxes) for f in files))
            for f in files:
                save_scores(CONTEXT_ROOT/"scores"/arm, f.key, f.fold, f.frames, f.boxes, f.scores)
        budgets = {rate:review_curve(files,items,rate) for rate in RATES}
        points,_ = oracle_points(as_blocks(files,items), files, items)
        results[arm] = dict(budget=budgets, joint_gt90=points["0.9"])
        if shift is not None:
            for rate in RATES:
                profile = f"review_{rate}_per_h"
                n = export(files, CONTEXT_ROOT/"raven"/arm/profile, budgets[rate]["cutoff"], arm, profile)
                assert n == budgets[rate]["detections"]
        print(arm, [budgets[r]["tp"] for r in RATES], "high recall", points["0.9"]["tp"], flush=True)
    metrics = CONTEXT_ROOT / "metrics.json"
    dump(metrics, dict(methods=results, score_boosts=receipts))
    manifest = CONTEXT_ROOT / "manifest.json"
    dump(manifest, dict(protocol_sha256=digest(HERE/"CONTEXT_PROTOCOL.md"),
                        input_metrics_sha256=digest(ARTIFACTS/"ranker_metrics.json"),
                        input_score_sha256={str(p.relative_to(ARTIFACTS)):digest(p)
                                            for p in sorted((ARTIFACTS/"scores"/"acoustic").glob("fold*/*.npz"))},
                        metrics_sha256=digest(metrics), source_sha256=digest(Path(__file__))))
    report(results, digest(manifest))


if __name__ == "__main__":
    main()
