"""Is a dugong still listed when dolphins whistle at the same time? Known June calls are added to recordings of dolphins.

Each meeting with dolphins is judged by a model that never heard it. The calls are redrawn as in how_loud.py, alone and in runs
of six, wherever they fall, also on top of whistles. No annotation of the dolphins is used.

    python scripts/among_dolphins.py hear 0 1 2     # any of the parts 0-14, each 13 minutes of sound. Needs the GPU, about 20 s each
    python scripts/among_dolphins.py report         # writes data/among_dolphins.tsv
"""
import sys

from added import *
from other_places import files as recorded
from teach import DOLPHINS, LGK25, unheard

LOUD, PIECE = [10, 12, 15, 18, 21], 780.0
OUT = KEPT / "among_dolphins"


def parts():
    """(place, recording, first second): both meetings, and the Langkawi recording with dolphins."""
    out = []
    for heard, p in recorded():
        where = heard.name.split("__")[0]
        if where in DOLPHINS or (where == LGK25 and p.stem == "20250504_030000"):
            seconds = float(np.load(heard)["seconds"])
            out += [(where, p, a) for a in np.arange(0, max(1, seconds - PIECE + 200), PIECE)]
    return out


def run(which):
    d, todo = june(), parts()
    known, listen = bank(d), Listener()
    for n in [n for n in which if n < len(todo)]:
        where, path, first = todo[n]
        rng, notes, w = np.random.default_rng(500 + n), Notes(), ear.whitened(sound(path, first, PIECE))
        base, bx = listen(w)
        for mode, size in (("alone", 1), ("in a run", 6)):
            for k in KINDS:
                add, groups = scatter(rng, len(w), known[k], d, size, LOUD)
                notes.groups(f"{k}|{mode}", groups, base, bx, *listen(w + torch.as_tensor(add, device=w.device)))
        notes.save(OUT / f"{n}.npz", place=where, others=len(base))
        print(n, where, path.name, int(first), "sounds of others:", len(base), flush=True)


def report():
    one, two = N.load(SM / "weights" / "names_april.npz"), N.load(SM / "weights" / "names_v2.npz")
    model = {p: N.load(WORK / "taught" / f"names_{unheard[p]}_final.npz") for p in (*DOLPHINS, LGK25)}
    paths, rows = sorted(OUT.glob("*.npz")), []
    old, new = judge(paths, one, BALANCED), judge(paths, lambda z: model[str(z["place"])], float(two["cuts"][1]))
    for t, (n, heard, dugong, either, dolphin) in new.items():
        call, where, db = t.split("|")
        rows.append(dict(call=call, where=where, level_db=int(db), added=int(n), heard=round(heard / n, 3), listed_by_version_1=round(old[t][2] / n, 3), listed_by_version_2=round(dugong / n, 3), dolphin_or_dugong=round(either / n, 3), dolphin=round(dolphin / n, 3)))
    rows.sort(key=lambda r: (r["call"], r["where"], r["level_db"]))
    save("among_dolphins.tsv", rows)
    for r in rows:
        print("  ", r)


if __name__ == "__main__":
    report() if sys.argv[1] == "report" else run([int(v) for v in sys.argv[2:]] or range(15))
