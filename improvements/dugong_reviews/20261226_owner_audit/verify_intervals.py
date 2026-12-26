"""Independent graph recount of all interval policies and split diagnostics from archived outputs."""

from collections import Counter, defaultdict
import json

import numpy as np

from verify import OLD, OUT, POOLS, REF, TRILL, TRUTH, arrays, pair_ratio, read, recount, tsv


def recount_intervals(pool):
    rank = arrays(OLD / "rank" / pool / "predictions.npz")
    queues = arrays(OUT / pool / "queues.npz")
    audited = 0
    profiles = {}
    for series in ("highlights", "visibility"):
        data = arrays(OUT / pool / (series + ".npz"))
        results = read(OUT / pool / (series + ".json"))
        for name in results["all"]:
            if name + "_owner" in data:
                ids = data[name + "_owner"]
                boxes = data[name + "_boxes"]
                support = data[name + "_ab"]
            else:
                prior = arrays(OLD / "partition" / pool / (name + ".npz"))
                ids, boxes, support = prior["owner"], prior["boxes"], prior["ab"]
            assert np.array_equal(np.unique(ids), np.arange(len(rank["uid"])))
            assert np.all(boxes[:, 1] > boxes[:, 0])
            assert np.all((ids[:-1] != ids[1:]) | (boxes[:-1, 1] <= boxes[1:, 0] + 1e-10))
            if name in ("peaks", "multi", "noise", "ten"):
                mirror = (
                    "mirror"
                    if name == "peaks"
                    else ("mirror_multi" if name == "multi" else name + "_mirror")
                )
                order = np.lexsort((-support[:, 0], ids))
                assert np.array_equal(ids, data[mirror + "_owner"])
                assert np.array_equal(
                    np.diff(support[order], axis=1), np.diff(data[mirror + "_ab"], axis=1)
                )
            files = defaultdict(list)
            for k, j in enumerate(ids):
                files[rank["rec"][j]].append(k)
            edges = []
            for i, ref in enumerate(REF):
                for j in files[ref["recording"]]:
                    ov = pair_ratio(TRUTH[i], boxes[j])
                    if ov >= 0.30:
                        edges.append(
                            (
                                i,
                                j,
                                ov,
                                pair_ratio(TRUTH[i, 2:], boxes[j, 2:]),
                                False,
                                TRILL[i] == (rank["type_p"][ids[j]] > 0.5),
                            )
                        )
            for queue, metrics in results.items():
                selected = queues[queue][ids] if queue != "all" else np.ones(len(ids), bool)
                assert metrics[name]["intervals"] == selected.sum()
                answers = recount(edges, selected)
                for k in ("matched", "time50", "joint", "typed"):
                    hit = answers[k]
                    count = [int(np.count_nonzero(hit & ~TRILL)), int(np.count_nonzero(hit & TRILL))]
                    assert count == metrics[name][k], (pool, queue, name, k, count, metrics[name][k])
                    audited += 1
            profiles[name] = len(ids)
    return dict(count_pairs=audited, profiles=profiles)


def replay():
    tally = Counter()
    prior = read(OUT / "intervention_sources.json")
    unique = set()
    for v in tsv(OUT / "interventions.tsv"):
        key = (v["pool"], v["mode"], v["tag"], v["pair"])
        assert key not in unique
        unique.add(key)
        for k in ["detected", "both", "split", "bridge", "located", "inside_parent"]:
            tally[key[:3] + (k,)] += int(v[k])
    assert len(unique) == 20800
    for (pool, mode, tag, k), v in tally.items():
        assert prior["comparisons"][pool][mode][k][tag.split("_")[-1]] == v
    return len(tally)


if __name__ == "__main__":
    result = dict(pools={p: recount_intervals(p) for p in POOLS}, intervention_totals=replay())
    (OUT / "verify_intervals.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result)
