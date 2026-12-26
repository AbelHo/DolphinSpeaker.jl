"""Cross-check fragment bounds with an interval conflict graph and AUC by direct comparison."""

from collections import defaultdict
import json

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

from verify import OLD, OUT, POOLS, REF, TRILL, TRUTH, arrays, read, tsv


def matchable(p):
    z = arrays(OUT / p / "fragments.npz")
    r = arrays(OLD / "rank" / p / "predictions.npz")
    groups = defaultdict(list)
    for i, v in enumerate(REF):
        groups[v["recording"]].append(i)
    parents = z["parent"]
    start = (z["frames"][:, 0] * 256 - 128) / 48000.0
    stop = (z["frames"][:, 1] * 256 - 128) / 48000.0
    low, high = z["bands"].T
    out = []
    for name, ids in groups.items():
        select = np.flatnonzero(np.isin(parents, np.flatnonzero(r["rec"] == name)))
        for i in ids:
            a, b, c, d = TRUTH[i]
            overlap = np.maximum(0.0, np.minimum(b, stop[select]) - np.maximum(a, start[select]))
            freq = np.maximum(0.0, np.minimum(d, high[select]) - np.maximum(c, low[select]))
            time = overlap / (b - a + stop[select] - start[select] - overlap)
            band = freq / (d - c + high[select] - low[select] - freq)
            for j in np.flatnonzero((time >= 0.3) & (band >= 0.1)):
                k = select[j]
                q = parents[k]
                out.append(
                    (
                        q,
                        i,
                        *z["frames"][k],
                        bool(z["member"][k]),
                        time[j] >= 0.5,
                        (r["type_p"][q] > 0.5) == TRILL[i],
                    )
                )
    return out


def solve(edges):
    # Binary variable per feasible (interval, mark). Disallow simultaneous
    # choices at each possible onset, and more than one assignment per mark.
    by_parent = defaultdict(list)
    for k, (p, i, start, end, *_) in enumerate(edges):
        by_parent[p].append((start, end, k))
    by_ref = defaultdict(list)
    for k, e in enumerate(edges):
        by_ref[e[1]].append(k)
    constraints = list(by_ref.values())
    for fragments in by_parent.values():
        for pos in {x[0] for x in fragments}:
            options = [k for a, b, k in fragments if a <= pos < b]
            if len(options) > 1:
                constraints.append(options)
    rows = np.repeat(np.arange(len(constraints)), [len(c) for c in constraints])
    cols = np.concatenate(constraints)
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(constraints), len(edges)))
    tr = TRILL[[v[1] for v in edges]].astype(int)

    # Upper bounds on each side also reveal whether the two independent maxima coexist.
    def best(obj, minimum=False):
        cons = [LinearConstraint(A, 0.0, 1.0)]
        if minimum:
            cons.append(LinearConstraint((1 - tr)[None, :], 751.0, np.inf))
        result = milp(
            -obj.astype(float),
            bounds=Bounds(0, 1),
            integrality=np.ones_like(tr),
            constraints=cons,
            options={"mip_rel_gap": 0.0},
        )
        assert result.success and result.mip_gap == 0 and np.max(A @ np.rint(result.x)) <= 1.0
        return int(round(-result.fun))

    c, r = best(1 - tr), best(tr)
    cond = best(tr, True) if c >= 751 else None
    return (c, r, cond)


def check_fragments():
    data = {p: matchable(p) for p in POOLS}
    r28 = {p: arrays(OLD / "routing" / p / "predictions.npz")["R_28"] for p in POOLS}
    peak = {p: arrays(OUT / p / "transfer.npz")["score_peak"] for p in POOLS}
    x = arrays(OUT / "pairs.npz")["right"]
    left, right = POOLS
    data["paired"] = [e for e in data[left] if r28[left][e[0]]]
    for j, *rest in data[right]:
        if r28[right][j]:
            data["paired"].append((x[j] if x[j] >= 0 else j + len(r28[left]), *rest))
    checked = 0
    for row in read(OUT / "support.json")["metrics"]:
        p = row["pool"]
        edges = data[p]
        if p != "paired" and row["queue"] != "all":
            mask = peak[p] if row["queue"] == "score_peak" else r28[p]
            edges = [e for e in edges if mask[e[0]]]
        if row["lines"] == "lead":
            edges = [e for e in edges if not e[4]]
        if row["metric"] == "strict_joint":
            edges = [e for e in edges if e[5]]
        if row["metric"] == "typed_joint":
            edges = [e for e in edges if e[6]]
        observed = solve(edges)
        expected = (row["chirp_max"], row["trill_max"], row["trill_if_751"])
        assert observed == expected, (row, observed)
        checked += 1
    return checked


def check_waveforms():
    result = {}
    for name in ["masked", "corrected"]:
        src = arrays(OUT / (name + "_scores.npz"))
        raw = src["measures"][:, np.char.startswith(src["keys"], "pair")].reshape(2, 400, 3, 7, 7)
        recs = [r for r in tsv(OUT / (name + "_pairs.tsv")) if r["group"] == "all"]
        for q in recs:
            x = raw[int(q["ms"]) // 32 - 1, :, :, :, list(src["channels"]).index(q["cue"])]
            if q["contrast"] == "fade_stop":
                a, b = x[:, 0].min(1), x[:, 1].min(1)
            else:
                a = x[:, int(q["contrast"] == "stop_bed")].mean(1)
                b = x[:, 2].mean(1)
            wins = (a[:, None] > b) + 0.5 * (a[:, None] == b)
            assert abs(np.mean(wins) - float(q["auc"])) < 1e-6
            assert np.isclose(np.diagonal(wins).mean(), float(q["paired"]))
        natural = tsv(OUT / (name + "_natural.tsv"))
        lookup = {k: i for i, k in enumerate(src["keys"])}
        for q in natural:
            pop = tsv(OUT / q["pool"] / "reviewed.tsv")
            key = q["group"]
            rows = [
                r
                for r in pop
                if ((key == "head") == (r["keep_R1233"] == "1"))
                and (key in ("head", "extra") or key.startswith(r["predicted"]))
                and (key != "trill_away" or r["near"] == "0")
            ]
            assert len(rows) == int(q["n"])
            ids = [lookup[f"panel_{int(r['panel']):04}"] for r in rows]
            weights = np.array([float(r["weight"]) for r in rows])
            ci = np.array([r["vote"] == "C" for r in rows])
            w = weights[ci, None] * weights[~ci]
            for k in ("moving", "constant", "displaced", "peak", "band"):
                vals = src["measures"][int(q["ms"]) // 32 - 1, ids, :, list(src["channels"]).index(k)]
                score = vals[:, 3] if q["aggregate"] == "center" else vals.mean(1)
                better = (score[ci, None] > score[~ci]) + 0.5 * (score[ci, None] == score[~ci])
                assert np.isclose((better * w).sum() / w.sum(), float(q[k]))
        hz = raw[0, :, :, :, 4]
        result[name] = dict(
            edges_at_750_hz=int((hz == 750.0).sum()),
            across_clip_auc=len(recs),
            matched_pair_orderings=len(recs),
            natural_auc=len(natural) * 5,
        )
    return result


if __name__ == "__main__":
    q = dict(masked=check_waveforms(), oracle_cases=check_fragments())
    (OUT / "verify_support.json").write_text(json.dumps(q, sort_keys=True, indent=2) + "\n")
    print(q)
