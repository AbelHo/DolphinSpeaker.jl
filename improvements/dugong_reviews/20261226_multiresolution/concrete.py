"""One actual foreground trajectory per activation. This is separate from truth-informed feasibility."""

from collections import defaultdict
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import csv
import io
import numpy as np
from scipy.optimize import linear_sum_assignment

from graph import REF, TIME, FREQ, FILE, FAINT, SOLO, counts, by_record
from lab import OUT, OLD, POOLS, SR, arrays, load, read
from tracks import Tracks, FILES, tsv
from select_rows import anchors, listen

CONDITIONS = ("short", "short256", "short512", "long")
TESTS = ("S_cut", "S_size", "R28_size", "confidence_cut")


def select(t, owner, mask, protected, score):
    # Protected activations retain their exact lead. Every added activation uses its promoting line.
    lead = np.flatnonzero(protected)
    extra = np.flatnonzero(mask & ~t.old & ~protected[owner])
    extra = extra[np.lexsort((extra, -score[extra]))]
    _, first = np.unique(owner[extra], return_index=True)
    chosen = np.r_[lead, extra[first]]
    assert np.array_equal(np.unique(owner[mask]), np.sort(owner[chosen]))
    assert mask[chosen].all()
    return chosen


def boxes(t):
    medians = np.array([np.median(t.freq[t.slice(j)]) for j in range(len(t))])
    pad = np.maximum(150.0, 0.08 * medians)
    return np.c_[t.start, t.end, np.maximum(0, t.lower - pad), t.upper + pad]


def iou(a, b):
    numerator = np.minimum(a[:, None, 1], b[:, 1]) - np.maximum(a[:, None, 0], b[:, 0])
    return np.maximum(numerator, 0.0) / (
        np.maximum(a[:, None, 1], b[:, 1]) - np.minimum(a[:, None, 0], b[:, 0])
    )


def edges(t, box):
    ref = by_record(FILE)
    by = {}
    for f, refs in enumerate(ref):
        if not len(refs):
            continue
        j = t.rows[f]
        j = j[~t.null[j]]
        a = iou(TIME[refs], box[j])
        b = iou(FREQ[refs], box[j, 2:])
        q = (a > 0).any(0)
        j, a, b = j[q], a[:, q], b[:, q]
        traversed = np.zeros(a.shape, bool)
        seen = np.zeros_like(traversed)
        for ri, ci in zip(*np.nonzero(a > 0)):
            k = j[ci]
            r = refs[ri]
            sl = t.slice(k)
            # Frozen convention on the leading line. Keep physical grid and avoid endpoint padding.
            hop = t.hop[k]
            x = t.clock[sl]
            grid = np.arange(x[0], x[-1] + 1, hop)
            z = np.interp(grid, x, t.freq[sl])
            if len(z) >= 5:
                z = np.convolve(np.pad(z, 2, mode="edge"), np.array([1, 2, 3, 2, 1]) / 9.0, mode="valid")
            points = np.linspace(*TIME[r], 40)
            y = np.interp(points, grid, z, left=-1.0, right=-1.0)
            ok = (y > FREQ[r, 0] - 150) & (y < FREQ[r, 1] + 150)
            traversed[ri, ci] = ok.sum() >= 20
            actual = np.isin(np.rint((points - x[0]) / hop) * hop + x[0], x)
            seen[ri, ci] = (ok & actual).sum() >= 20
        by[f] = (refs, j, a, b, traversed, seen)
    return by


def assess(t, chosen, per):
    m = np.zeros(len(t), bool)
    m[chosen] = True
    metrics = ("time30", "joint", "time50", "strict", "through", "seen")
    hit = {k: np.full(len(REF), -1, np.int32) for k in metrics}
    compatible = overlap = 0
    for refs, j, over, band, traversed, seen in per.values():
        idx = np.flatnonzero(m[j])
        if not len(idx):
            continue
        cols = idx[np.argsort(t.start[j[idx]], kind="stable")]
        q, b = over[:, cols], band[:, cols]
        compatible += int(((q >= 0.3) & (b >= 0.1)).any(0).sum())
        overlap += int((((q >= 0.3) & (b >= 0.1)).sum(0) > 1).sum())
        for label, good in [
            ("time30", q >= 0.3),
            ("joint", (q >= 0.3) & (b >= 0.1)),
            ("time50", q >= 0.5),
            ("strict", (q >= 0.5) & (b >= 0.1)),
        ]:
            left, right = linear_sum_assignment(np.where(good, len(refs) + 1 + q, 0.0), maximize=True)
            use = good[left, right]
            hit[label][refs[left[use]]] = j[cols[right[use]]]
        for label, good in [("through", traversed[:, cols]), ("seen", seen[:, cols])]:
            r = good.any(1)
            hit[label][refs[r]] = j[cols[good.argmax(1)[r]]]
    hit["found"] = np.where(hit["time30"] >= 0, hit["time30"], hit["through"])
    hit["observed"] = np.where(hit["time30"] >= 0, hit["time30"], hit["seen"])
    stats = {k: counts(v >= 0) for k, v in hit.items()}
    stats.update(
        joint_duplicates=compatible - sum(stats["joint"]),
        joint_merge_risks=overlap,
        isolated=int((SOLO & (hit["joint"] >= 0)).sum()),
        faint=int((FAINT & (hit["joint"] >= 0)).sum()),
    )
    return stats, hit


def emit(t, owner, active, chosen, protected, score, box, label):
    members = defaultdict(list)
    for j in np.flatnonzero(active):
        members[owner[j]].append(j)
    chosen = chosen[np.lexsort((t.start[chosen], t.file[chosen]))]
    companion = []
    rows = []
    for j in chosen:
        f = t.file[j]
        root = owner[j]
        rows.append(
            dict(
                recording=FILES[f],
                family=t.key(root),
                representative=t.key(j),
                track=int(j),
                protected=int(protected[root]),
                members=len(members[root]),
                start_s=t.start[j] / SR,
                end_s=t.end[j] / SR,
                low_hz=box[j, 2],
                high_hz=box[j, 3],
                local_score="incumbent" if protected[root] else float(score[j]),
            )
        )
        for k in members[root]:
            companion.append(
                dict(
                    recording=FILES[f],
                    family=t.key(root),
                    line=t.key(k),
                    track=int(k),
                    main=int(k == j),
                    start_s=t.start[k] / SR,
                    end_s=t.end[k] / SR,
                    min_hz=t.lower[k],
                    max_hz=t.upper[k],
                    hop_samples=int(t.hop[k]),
                )
            )
    tsv(OUT / t.pool / (label + "_alerts.tsv"), rows)
    tsv(OUT / t.pool / (label + "_members.tsv.gz"), companion)
    # One table for each file including those without hits. These are candidates, no labels.
    per = defaultdict(list)
    for row in rows:
        per[row["recording"]].append(row)
    with ZipFile(OUT / t.pool / (label + "_raven.zip"), "w") as dest:
        for file in sorted(
            r for r, s in read(OLD / "manifest.json")["recordings"].items() if s.get("group") in set("ABCD")
        ):
            content = io.StringIO()
            w = csv.writer(content, delimiter="\t", lineterminator="\n")
            w.writerow(
                [
                    "Selection",
                    "View",
                    "Channel",
                    "Begin Time (s)",
                    "End Time (s)",
                    "Low Freq (Hz)",
                    "High Freq (Hz)",
                    "Family",
                    "Representative",
                    "Measurements",
                ]
            )
            for k, row in enumerate(per[file], 1):
                w.writerow(
                    [
                        k,
                        "Spectrogram 1",
                        1,
                        row["start_s"],
                        row["end_s"],
                        row["low_hz"],
                        row["high_hz"],
                        row["family"],
                        row["representative"],
                        row["members"],
                    ]
                )
            path = file.replace(".flac", ".Table.1.selections.txt")
            dest.writestr(ZipInfo(path), content.getvalue(), compress_type=ZIP_DEFLATED)


def run(p):
    t = Tracks(p)
    root = OUT / p
    family = load(root / "families.npz")
    masks = load(root / "masks.npz")
    held = load(root / "frozen_scores.npz", ["held"])["held"]
    protected, order = anchors(t)
    box = boxes(t)
    by = edges(t, box)
    queue = {}
    for k in ("peak", "R28", "size"):
        keep = masks["old__" + k]
        chosen = np.flatnonzero(keep & (t.member == 0))
        queue["old__" + k] = (chosen, keep, family["old"])
    for case in CONDITIONS:
        for method in TESTS:
            start = protected["R28" if method == "R28_size" else "peak"]
            score = t.conf if method.startswith("confidence") else held
            mask = masks[case + "__" + method]
            own = family[case]
            chosen = select(t, own, mask, start, score)
            queue[case + "__" + method] = (chosen, mask, own)
            if method.endswith("_cut"):
                queue["cost__" + case + "_" + method] = (
                    order[: len(chosen)],
                    t.old & np.isin(family["old"], order[: len(chosen)]),
                    family["old"],
                )
            if (case, method) in [("short", "S_cut"), ("short", "R28_size"), ("short512", "R28_size")]:
                emit(t, own, mask, chosen, start, score, box, case + "_" + method)
    rows = []
    allhits = {}
    old = read(OLD / "routing" / p / "summary.json")["R_28"]
    for k, (chosen, mask, owners) in queue.items():
        stats, hit = assess(t, chosen, by)
        allhits[k + "__representative"] = chosen
        for q, v in hit.items():
            allhits[k + "__" + q] = v
        if k == "old__R28":
            for report, prior in [
                ("time30", "matched"),
                ("time50", "time50"),
                ("joint", "joint"),
                ("found", "found"),
            ]:
                assert stats[report] == old[prior], (p, report, stats[report], old[prior])
        case, method = k.split("__")
        info = listen(t, mask, owners, "old" if case == "cost" else case)
        assert info["parents"] == len(chosen)
        row = dict(pool=p, case=case, queue=method, parents=len(chosen), seconds=round(info["seconds"], 3))
        for metric, value in stats.items():
            if isinstance(value, list):
                row[metric + "_chirp"], row[metric + "_trill"] = value
            else:
                row[metric] = value
        rows.append(row)
        if case in ("old", "short", "short512", "long") and method != "confidence_cut":
            print(p, k, len(chosen), stats["joint"], stats["strict"], stats["time30"], stats["found"])
    arrays(root / "concrete.npz", **allhits)
    return rows


if __name__ == "__main__":
    tsv(OUT / "concrete.tsv", [r for p in POOLS for r in run(p)])
