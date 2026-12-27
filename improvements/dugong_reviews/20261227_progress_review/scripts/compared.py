"""What the tool lists at places of which it is known whether dugongs live there. The report about a new deployment (the tool's report.py) compares it with them.

    python scripts/compared.py hear                # the tool's self-test on the June deployment. Needs the GPU, a minute
    python scripts/compared.py                     # makes compared.json and compares it with the tool's own
    python scripts/compared.py store               # and puts it into the tool's weights/

Places without dugongs are judged by models that never heard them, April by models that never saw the marks of that date.
It also writes data/how_long.tsv: what the report would answer if a deployment had been shorter.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import sys

from common import *
import report as R
import selftest
from teach import TAUGHT, never_heard
from versions import RUNS, weights

NONE = ("LGK2021", "LGK2023", "LGK2025", "Datai2024")
KEPT = WORK / "selftest" / "june.npz"


def load(p):
    with np.load(p) as z:
        return {k: z[k] for k in z.files}


def like_the_tool(names):
    """A naming model from teach.py with the settings of the finished one."""
    final = N.load(weights(3))
    return dict(names, cuts=final["cuts"], chance=final["chance"])


def entries(todo):
    """Rows of report.gather for some kept recordings of one place, by one naming model."""
    paths, names = todo
    return [{k: r[k] for k in ("file", "hours", "strict", "default", "dolphins", "crowd")} for r in R.gather(paths, paths[0].parent, load, names)]


def total(rows):
    n = R.counted(rows)[2]
    return dict(hours=round(sum(r["hours"] for r in rows), 2), recordings=len(rows), counted=len(n), strict=sum(len(r["strict"]) for r in rows), default=sum(len(r["default"]) for r in rows), strong=sum(k >= R.STRONG for k in n))


def how_long(deployments, highest):
    """The answer of the report for every stretch of so many hours of recordings in a row. deployments: {name: rows of one or more deployments}."""
    table = []
    for name, many in deployments.items():
        for want in (5, 10, 15, 20, 30, 40):
            got = Counter()
            for rows in many:
                rows = sorted(rows, key=lambda r: r["file"])
                reach = np.cumsum([0, *(r["hours"] for r in rows)])
                for i in range(len(rows)):
                    j = int(np.searchsorted(reach, reach[i] + want))
                    if j < len(reach):
                        got[R.answer(rows[i:j], highest)] += 1
            n = sum(got.values())
            if n:
                table.append(dict(where=name, hours=want, stretches=n, **{a: round(got[a] / n, 2) for a in ("yes", "perhaps", "no", "short", "open")}))
                print("  ", table[-1])
    save("how_long.tsv", table)


def main(results):
    group = __import__("data").inventory()
    jobs = [(place, sorted((WORK / "more").glob(f"{place}__*.npz")), like_the_tool(never_heard("version3", place))) for place in NONE]
    for folder in ("D1_080426", "D1_120426"):
        files = defaultdict(list)
        for p in sorted((results / folder / "heard").glob("*.npz")):
            files[group[f"{folder}/{p.name.split('.ch')[0]}.flac"]["group"]].append(p)
        jobs += [(f"April 2026 {folder}", v, like_the_tool(N.load(TAUGHT / f"names_version3_{g}.npz"))) for g, v in files.items()]
    jobs.append(("June 2026", sorted((results / "D1_180626" / "heard").glob("*.npz")), N.load(weights(3))))
    with ProcessPoolExecutor(8) as pool:
        rows = list(pool.map(entries, [j[1:] for j in jobs]))
    of = lambda *names: [r for (name, *_), v in zip(jobs, rows) if name in names for r in v]
    with (DATA / "first_results.tsv").open() as f:
        wrong = [(float(r["listed"]) - float(r["real_calls"])) / float(r["hours"]) for r in csv.DictReader(f, delimiter="\t") if r["time"] == "whole day"]
    by_place = {p: total(of(p)) for p in NONE}
    wrong += [p["default"] / p["hours"] for p in by_place.values()]
    z, listed = load(KEPT), {}
    for name, cut in zip(("strict", "default"), N.load(weights(3))["cuts"]):
        got = selftest.judge(z, N.load(weights(3)), float(cut))[0]
        listed[name] = {k: [round(100 * float((got[(z["fainter"] == db) & (True if k == "all" else z["kind"] == k)] == "dugong").mean()), 1) for db in selftest.FAINTER] for k in (*KINDS, "all")}
    out = {"places without dugongs": dict(total(of(*NONE)), by_place=by_place), "June 2026": dict(total(of("June 2026")), listed=listed), "April 2026": total(of("April 2026 D1_080426", "April 2026 D1_120426")), "mistakes per hour": [round(min(wrong), 1), round(max(wrong), 1)]}
    made = WORK / "compared.json"
    made.write_text(json.dumps(out, indent=1) + "\n")
    print(made.read_text())
    how_long({"dugong site, June": [of("June 2026")], "dugong site, April": [of(f"April 2026 {f}") for f in ("D1_080426", "D1_120426")], "places without dugongs": [of(p) for p in NONE]}, max(p["strict"] / p["hours"] for p in by_place.values()))
    for_weights(made, "store" in sys.argv)


if __name__ == "__main__":
    results = next(p for p in (RUNS[3], WORK / "version3" / "runs") if (p / "D1_180626" / "calls.csv").exists())
    if "hear" in sys.argv:
        folder = recordings() / "D1_180626"
        heard = lambda p: load(results / "D1_180626" / "heard" / f"{p.stem}.ch1.npz")
        KEPT.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(KEPT, **selftest.run([p for p in sorted(folder.glob("*.flac")) if (results / "D1_180626" / "heard" / f"{p.stem}.ch1.npz").exists()], heard))
    else:
        main(results)
