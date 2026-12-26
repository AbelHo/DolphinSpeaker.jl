"""Record the predeclared decision and the gap from the optimistic bounds to actual outputs."""

from lab import OUT, POOLS, save, sha
from tracks import read_table
from select_rows import QUOTA


def main():
    rows = read_table(OUT / "ceilings.tsv")
    terms = {(r["pool"], r["case"], r["queue"], r["metric"]): r for r in rows}
    affordable = [
        r for r in rows if r["metric"] == "joint" and int(r["parents"]) <= QUOTA and int(r["gate"])
    ]
    actual = read_table(OUT / "concrete.tsv")
    by_pool = {}
    for p in POOLS:

        def info(case, queue):
            primary = terms[p, case, queue, "joint"]
            strict = terms[p, case, queue, "strict"]
            return dict(
                parents=int(primary["parents"]),
                seconds=float(primary["seconds"]),
                joint=[int(primary[k + "_max"]) for k in ["chirp", "trill"]],
                strict=[int(strict[k + "_max"]) for k in ["chirp", "trill"]],
                strict_total=int(strict["total_max"]),
                simultaneous_at_793=int(primary["trill_if_793"]),
                margin=bool(int(primary["gate"])),
                within_budget=int(primary["parents"]) <= QUOTA,
            )

        short = info("short", "S_cut")
        baseline = info("old", "R28")
        short["stricter_gain"] = short["strict_total"] > baseline["strict_total"]
        by_pool[p] = dict(
            old=info("old", "all"),
            unlimited=info("short", "all"),
            primary=short,
            pooled=info("short", "S_size"),
            R28_expansion=info("short", "R28_size"),
            playback=info("short", "R28_neighborhood"),
            long=info("long", "all"),
        )
    # Necessary conditions only. Positive results would also require the timing and null controls.
    possible = all(
        v["primary"]["margin"] and v["primary"]["within_budget"] and v["primary"]["stricter_gain"]
        for v in by_pool.values()
    )
    result = dict(
        criterion=dict(chirps=793, trills=228, time=0.3, band=0.1, parent_budget=QUOTA),
        primary_necessary_conditions=possible,
        decision="review controls" if possible else "stop before fitting",
        affordable_cases_at_margin=[r["pool"] + "/" + r["case"] + "/" + r["queue"] for r in affordable],
        policies=len(rows),
        actual_lists=len(actual),
        pools=by_pool,
        hashes={
            f: sha(OUT / f)
            for f in [
                "ceilings.tsv",
                "concrete.tsv",
                "workload.tsv",
                "cost.tsv",
                "controls.tsv",
                "sweeps.tsv",
                "gaps.tsv",
                "restricted.json",
                "shared28.tsv",
                "changes.tsv",
            ]
        },
    )
    save(OUT / "decision.json", result)
    print(result["decision"], result["affordable_cases_at_margin"])


if __name__ == "__main__":
    main()
