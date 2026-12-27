"""Descriptive attribution. This file may use the April marks. It cannot select a queue."""

import numpy as np
from corpus import Corpus, OUT, ART, POOLS, SUM, SR, tsv, load, distance
from graph import REF, KIND, FILE, TIME, FAINT, SOLO


def tail(c):
    t, p = c.t, c.pool
    owners = c.owners["short512"]
    base = c.r28
    r10 = c.first
    avail = load(
        OUT / p / "assignments.npz",
        [
            k + "__joint__available"
            for k in ("short512__all", "short512__R28", "old__R28", "old__all", "long__all")
        ],
    )
    seen = {k.split("__joint")[0]: v for k, v in avail.items()}
    m = load(OUT / p / "concrete.npz", ["old__R28__joint"])["old__R28__joint"] >= 0
    assert np.all(m <= seen["old__R28"])
    labels = np.select(
        [m, seen["old__R28"], seen["short512__R28"], seen["short512__all"]],
        ["matched", "selected", "attached", "external"],
        default="absent",
    )
    refmid = TIME.mean(1) / SR
    dist = {}
    for name, mask in [("short", r10), ("broad", base)]:
        dist[name] = distance(
            np.r_[t.file[mask], FILE],
            np.r_[c.mid[mask], refmid],
            np.r_[np.ones(mask.sum(), bool), np.zeros(len(REF), bool)],
        )[-len(REF) :]
    out = []
    for label in ["matched", "selected", "attached", "external", "absent"]:
        for kind in [False, True]:
            subset = (labels == label) & (KIND == kind)
            out.append(
                dict(
                    pool=p,
                    status=label,
                    kind="trill" if kind else "chirp",
                    n=subset.sum(),
                    isolated=SOLO[subset].sum(),
                    faint=FAINT[subset].sum(),
                    on_original=seen["old__all"][subset].sum(),
                    on_repeats=seen["long__all"][subset].sum(),
                    **{f"{k}_{dt}s": (x[subset] <= dt).sum() for k, x in dist.items() for dt in (1, 10, 60)},
                )
            )
    edge = load(OUT / p / "edges_real.npz")
    row = edge["line"]
    members = np.flatnonzero((owners[row] >= 0) & (labels[edge["ref"]] == "external"))
    detail = []
    for r in np.flatnonzero(labels == "external"):
        lines = np.unique(row[members[edge["ref"][members] == r]])
        for v in lines:
            sl = t.slice(v)
            root = owners[v]
            feature = v if t.member[v] <= 0 else root
            score = c.pulse["held"][v] if not t.old[v] else c.old["score_S"][t.incumbent[root]]
            entries = members[(edge["ref"][members] == r) & (row[members] == v)]
            detail.append(
                dict(
                    ref=r,
                    type="T" if KIND[r] else "C",
                    line=v,
                    root=root,
                    old=int(t.old[root]),
                    view=t.view[v],
                    distance=round(dist["broad"][r], 3),
                    duration_ms=round(1000 * c.duration[v]),
                    pitch=round(float(np.median(t.freq[sl]))),
                    peak=round(float(c.x[feature, 11]), 1),
                    S=round(float(score), 2),
                    conf=round(float(t.conf[v]), 2),
                    coverage=round(edge["fraction"][entries].max(), 3),
                    long=int(seen["long__all"][r]),
                )
            )
    tsv(ART / p / "external.tsv", detail)
    return out


if __name__ == "__main__":
    rows = []
    for pool in POOLS:
        rows.extend(tail(Corpus(pool)))
    tsv(SUM / "attribution.tsv", rows)
