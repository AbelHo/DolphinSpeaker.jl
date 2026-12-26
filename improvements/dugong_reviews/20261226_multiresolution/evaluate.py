"""Evaluate locked queues. No detector or candidate cutoff is changed here."""

import numpy as np

from assign import optimize
from graph import scope, SOLO, FAINT
from lab import OUT, POOLS, load, save, arrays, read, sha
from tracks import Tracks, read_table, tsv

RULES = {
    "joint": dict(threshold=0.3),
    "strict": dict(threshold=0.5),
    "observed": dict(min_centers=1),
    "three": dict(min_centers=3),
    "half": dict(min_fraction=0.5),
    "whole": dict(threshold=0.3),
}


def evaluate(pool):
    t = Tracks(pool)
    d = OUT / pool
    locks = read(OUT / "selection.json")
    for key, digest in locks["outputs"].items():
        if key.startswith(pool + "/"):
            assert sha(OUT / key) == digest
    folders = load(d / "families.npz")
    masks = load(d / "masks.npz")
    intervals = load(d / "pieces.npz", ["first", "last", "row"])
    whole = (intervals["first"] == t.offset[intervals["row"]]) & (
        intervals["last"] == t.offset[intervals["row"] + 1]
    )
    eligible = {k: load(d / f"edges_{k}.npz") for k in ("real", "shift", "old_shift")}
    workload = {
        r["case"] + "__" + r["queue"]: r for r in read_table(OUT / "workload.tsv") if r["pool"] == pool
    }
    rows = []
    assignments = {}
    frontier = {}
    for key, mask in masks.items():
        case, label = key.split("__")
        w = workload[key]
        owners = folders[case]
        graph = eligible[scope(case)]
        for method, params in RULES.items():
            if method not in ("joint", "strict") and label not in (
                "all",
                "lead_all",
                "peak",
                "R28",
                "S_cut",
                "S_size",
                "R28_size",
                "size",
                "R28_local",
                "R28_neighborhood",
            ):
                continue
            info, chosen, available, alternatives = optimize(
                graph, owners, mask, whole=whole if method == "whole" else None, **params
            )
            name = key + "__" + method
            assignments[name + "__edge"] = chosen
            assignments[name + "__available"] = available
            frontier[name] = alternatives
            win = chosen >= 0
            row = dict(
                pool=pool,
                case=case,
                queue=label,
                metric=method,
                parents=int(w["parents"]),
                seconds=round(float(w["seconds"]), 3),
                intervals=int(np.count_nonzero(mask[intervals["row"]])),
                **info,
                isolated=int((win & SOLO).sum()),
                faint=int((win & FAINT).sum()),
            )
            rows.append(row)
            if (
                method == "joint"
                and label in ("all", "S_cut", "S_size", "R28_size", "R28", "size")
                and case in ("old", "short", "long", "shift", "null")
            ):
                print(
                    pool,
                    case,
                    label,
                    row["parents"],
                    info["chirp_max"],
                    info["trill_max"],
                    alternatives,
                    flush=True,
                )
    arrays(d / "assignments.npz", **assignments)
    save(d / "frontier.json", frontier)
    return rows


if __name__ == "__main__":
    rows = [r for pool in POOLS for r in evaluate(pool)]
    tsv(OUT / "ceilings.tsv", rows)
    save(
        OUT / "evaluated.json",
        dict(
            files={
                str(x.relative_to(OUT)): sha(x)
                for x in [
                    OUT / "ceilings.tsv",
                    OUT / "selection.json",
                    OUT / "links.json",
                    OUT / "pieces.json",
                    *[OUT / p / k for p in POOLS for k in ("assignments.npz", "frontier.json")],
                ]
            }
        ),
    )
