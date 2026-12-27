"""Are the doubtful sounds chance patterns? The same minutes with every tone destroyed, through the same tool. Needs the GPU.

Random sign flips every 0.7 ms on average destroy any tone and keep every snap, splash and swell. What the tool still lists
is what noise alone can do. For each month: the ten recordings with the most listed calls that nobody had marked.

    python scripts/scrambled.py june      # about two minutes
    python scripts/scrambled.py april
    python scripts/scrambled.py report    # writes data/scrambled.tsv
"""
import sys

from common import *
import calls                                                                       # noqa: E402
import data                                                                        # noqa: E402
import describe                                                                    # noqa: E402
import ear                                                                         # noqa: E402
import hear                                                                        # noqa: E402
import voice                                                                       # noqa: E402

OUT = WORK / "scrambled"


def picked(month):
    d, refs = (april("april_b"), marks("april")) if month == "april" else (june(), marks("june"))
    free = [str(d["rec"][i]) for i in np.flatnonzero(d["score"] >= d["cut"]) if not any(a < d["end"][i] and b > d["start"][i] for a, b, *_ in refs.get(d["rec"][i], []))]
    names, n = np.unique(free, return_counts=True)
    return d, names[np.argsort(-n, kind="stable")[:10]]


def run(month):
    import torch
    d, chosen = picked(month)
    one, two = N.load(SM / "weights" / "names_april.npz"), N.load(SM / "weights" / "names_v2.npz")
    net, front = ear.load(SM / "weights" / "ear_april.pt"), ear.Front()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for k in chosen:
        w = ear.whitened(data.read(k))
        q = d["rec"] == k
        row = dict(recording=str(k), hours=len(w) / ear.SR / 3600, heard=int(q.sum()), listed=int((d["score"][q] >= d["cut"]).sum()), scrambled=0, heard_scrambled=0, listed_scrambled=0, listed_scrambled_v2=0)
        for seed in (1, 2):
            s = voice.scramble(w, ear.SR, period=0.0007, seed=seed)
            ev = calls.group(hear.hear(net, front, s, batch=4))
            row["scrambled"] += 1
            row["heard_scrambled"] += len(ev)
            if ev:
                x = np.array([describe.features(e, v) for e, v in zip(ev, describe.ride(s, ev))], np.float32)
                row["listed_scrambled"] += int((judged(one, ev, x) >= BALANCED).sum())
                row["listed_scrambled_v2"] += int((judged(two, ev, x) >= two["cuts"][1]).sum())
            del s
            torch.cuda.empty_cache()
        rows.append(row)
        print(row, flush=True)
    (OUT / f"{month}.json").write_text(json.dumps(rows))


def report():
    table = []
    for month in ("april", "june"):
        r = json.loads((OUT / f"{month}.json").read_text())
        table.append(dict(month=month, recordings=len(r), **{k: round(sum(q[k] for q in r), 1) for k in ("hours", "heard", "listed", "heard_scrambled", "listed_scrambled", "listed_scrambled_v2")}, times_scrambled=2))
        print("  ", table[-1])
    save("scrambled.tsv", table)


if __name__ == "__main__":
    report() if sys.argv[1] == "report" else run(sys.argv[1])
