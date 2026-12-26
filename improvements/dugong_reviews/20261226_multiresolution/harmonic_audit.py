"""Isolate same-band timing alternatives from the additional harmonic bands at identical family cost."""

import numpy as np

from lab import OUT, POOLS, load
from tracks import Tracks, tsv
from families import relation
from assign import optimize


def check(p):
    root = OUT / p
    t = Tracks(p)
    owners = load(root / "families.npz")
    masks = load(root / "masks.npz")
    edges = load(root / "edges_real.npz")
    rows = []
    for case in ("old", "short", "short512", "short256", "long"):
        groups = owners[case]
        anchor = groups == np.arange(len(t))
        unison = anchor.copy()
        for j in np.flatnonzero((groups >= 0) & ~anchor & ~t.old):
            # A line may have joined through an old companion. Check direct
            # agreement against the root before crediting a same-band alternative.
            q = relation(t, j, groups[j])
            unison[j] = q is not None and q[0] == 0
        for queue in (
            ("all", "R28", "size", "peak")
            if case == "old"
            else ("all", "R28", "S_cut", "S_size", "R28_size")
        ):
            active = masks[case + "__" + queue]
            parents = int((active & anchor).sum())
            assert len(np.unique(groups[active])) == parents
            for strategy, part in [("one_line", anchor), ("same_band", unison), ("all_bands", groups >= 0)]:
                mask = active & part
                r = dict(
                    pool=p,
                    case=case,
                    queue=queue,
                    strategy=strategy,
                    parents=parents,
                    lines=int(mask.sum()),
                )
                for th, k in [(0.3, "joint"), (0.5, "strict")]:
                    stats, _, _, _ = optimize(edges, groups, mask, th)
                    for name in ["chirp_max", "trill_max", "total_max", "trill_if_793"]:
                        r[k + "_" + name] = stats[name]
                rows.append(r)
    return rows


if __name__ == "__main__":
    tsv(OUT / "harmonics.tsv", [row for p in POOLS for row in check(p)])
