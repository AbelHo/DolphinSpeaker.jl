"""Compare sparse detector execution to filtering the continuous pass on the same R28 windows."""

from collections import Counter
import numpy as np

from assign import optimize
from families import associate
from graph import make
from lab import OUT, POOLS, SR, load, read, save, sha, arrays
from pieces import build
from select_rows import windows, listen
from tracks import FILES, FIRST, LENS, HOP, V, Tracks, Line, archived

FOLDER = OUT / "restricted"
SHORT = ("short256", "short512")


def restored(i, pool, request):
    z = load(FOLDER / f"{i:03}.npz")
    for v in (1, 2):
        prefix = pool + "_" + V[v] + "__"
        d = {k[len(prefix) :]: q for k, q in z.items() if k.startswith(prefix)}
        step = HOP[v]
        for j, (a, b) in enumerate(zip(d["offset"][:-1], d["offset"][1:])):
            lo, hi = d["core"][j]
            if b - a < 4 or hi - lo < 3:
                continue
            clock = d["frame"][a:b].astype(np.int64) * step
            begin = clock[0] - step // 2
            end = min(LENS[i], clock[-1] + step // 2)
            if begin < FIRST[i] or not len(request):
                continue
            k = np.searchsorted(request[:, 0], begin, side="right") - 1
            if k < 0 or end > request[k, 1]:
                continue
            freq = (d["bin"][a:b].astype(float) + 12 * step / 256) * (SR / (4 * step))
            odds = d["odds"][a:b].astype(np.float32)
            val = odds[lo:hi].mean() * min(1.0, (clock[hi - 1] - clock[lo] + step) / (step * 8))
            yield Line(
                i,
                v,
                0,
                j,
                -1,
                -1,
                clock.astype(np.int32),
                freq.astype(np.float32),
                odds,
                float(d["score"][j]),
                float(val),
            )


def identity(t, rows, with_strength):
    def key(j):
        sl = t.slice(j)
        v = (int(t.file[j]), int(t.view[j]), t.clock[sl].tobytes(), t.freq[sl].tobytes())
        if with_strength:
            v += (t.odds[sl].tobytes(), float(t.score[j]))
        return v

    return Counter(map(key, rows))


def compare(p):
    root = OUT / p
    full = Tracks(p)
    masks = load(root / "masks.npz", ["old__R28", "short__R28_neighborhood"])
    request = windows(full, masks["old__R28"], "old")
    old_active = masks["old__R28"][full.old]
    full_ix = np.flatnonzero(masks["short__R28_neighborhood"] & ~full.old)
    members = list(archived(p))
    for i, u in enumerate(request):
        members.extend(restored(i, p, u))
    sparse = Tracks(p, members)
    active = ~sparse.old
    active[sparse.old] = old_active
    owners, _ = associate(sparse, "short")
    ids = np.flatnonzero(~sparse.old)
    metrics = {}
    for v in (1, 2):
        select = ids[sparse.view[ids] == v]
        ref = full_ix[full.view[full_ix] == v]
        a = identity(full, ref, False)
        b = identity(sparse, select, False)
        observed = sum((a & b).values())
        c = identity(full, ref, True)
        d = identity(sparse, select, True)
        meta = [read(FOLDER / f"{i:03}.json")["meta"][p + "_" + V[v]] for i in range(len(FILES))]
        totals = {k: sum(z[k] for z in meta) for k in ("total", "active", "padded", "time")}
        metrics[V[v]] = dict(
            full=len(ref),
            restricted=len(select),
            exact_paths=observed,
            exact_with_odds=sum((c & d).values()),
            only_full=sum((a - b).values()),
            only_local=sum((b - a).values()),
            tiles=totals,
            relative_work=totals["padded"] / totals["total"],
        )
    geometry = build(sparse)
    graph = make(sparse, geometry, "real")
    result = dict(
        views=metrics,
        work=listen(sparse, active, owners, "short"),
        original_audio_seconds=sum(np.sum(u[:, 1] - u[:, 0]) for u in request) / SR,
    )
    arrays(root / "restricted_edges.npz", **graph, root=owners, eligible=active)
    for th, name in [(0.30, "joint"), (0.50, "strict")]:
        score, chosen, avail, front = optimize(graph, owners, active, th)
        expected = load(root / "assignments.npz", ["short__R28_neighborhood__" + name + "__available"])
        result[name] = dict(
            **score, frontier=front, support_changed=int((avail != next(iter(expected.values()))).sum())
        )
    print(p, metrics, result["work"], result["joint"], flush=True)
    return result


if __name__ == "__main__":
    frozen = read(OUT / "local_scan.json")
    assert all(sha(FOLDER / name) == h for name, h in frozen["files"].items())
    assert len(frozen["files"]) == len(FILES) * 2
    report = {p: compare(p) for p in POOLS}
    report["wall_seconds"] = sum(read(FOLDER / f"{i:03}.json")["seconds"] for i in range(len(FILES)))
    save(OUT / "restricted.json", report)
