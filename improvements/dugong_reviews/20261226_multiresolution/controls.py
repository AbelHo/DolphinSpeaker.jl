"""Apply thresholds chosen on real calibration audio unchanged to both negative controls."""

import numpy as np
from lab import OUT, POOLS, load, read, arrays
from tracks import Tracks, tsv, HOURS
from graph import scope
from assign import optimize
from select_rows import anchors, family_scores, ROLES, listen


def compare(p):
    t = Tracks(p)
    base = OUT / p
    protect = anchors(t)[0]["peak"]
    features = load(base / "frozen_scores.npz")
    family = load(base / "families.npz")
    cuts = read(base / "cuts.json")
    prior = load(base / "masks.npz")
    entries = []
    masks = {}
    for primary, conditions in [("short", ["short", "null", "shift"]), ("long", ["long", "null_long"])]:
        for kind in ("S", "confidence"):
            fence = cuts[f"{primary}__peak_{kind}"]
            threshold = np.array([fence[h]["cut"] for h in ROLES])
            for case in conditions:
                owner = family[case]
                score, _ = family_scores(t, owner, kind, features)
                selected = protect.copy()
                for h, cut in zip(ROLES, threshold):
                    selected |= (t.group == h) & (score > cut)
                rows = (owner >= 0) & selected[owner]
                if case == primary:
                    assert np.array_equal(rows, prior[case + "__" + kind + "_cut"])
                masks[case + "__" + kind] = rows
                m = listen(t, rows, owner, case)
                graph = load(base / f"edges_{scope(case)}.npz")
                result = optimize(graph, owner, rows)[0]
                added = int((selected & ~protect).sum())
                entries.append(
                    dict(
                        pool=p,
                        primary=primary,
                        score=kind,
                        condition=case,
                        extra_parents=added,
                        extra_per_hour=added / HOURS,
                        **m,
                        chirps=result["chirp_max"],
                        trills=result["trill_max"],
                    )
                )
    arrays(base / "control_masks.npz", **masks)
    return entries


if __name__ == "__main__":
    tsv(OUT / "controls.tsv", [r for p in POOLS for r in compare(p)])
