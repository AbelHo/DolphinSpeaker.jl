"""Crops of spectrograms around heard sounds, the same input that our own hearing part gets.    uv run crops.py    # with the drive. Writes artifacts/crops.npy and rows.pkl

Taken are all marked dugong calls and Irrawaddy whistles, every sound at the dugong site that the owner has judged, 100 marked whistles of each trip with humpback
dolphins, and 60 sounds of each recording from places without dugongs. A crop is 288 points high and wide: 0.56 to 14 kHz and 1.54 s, with the middle of the sound in
its middle. Its three channels are those of the ear with windows of 21, 11 and 43 ms.

To see whether a model knows the call or only the place, there are also crops of the background: 2 to 9 s away from a sound, where nothing was heard.
"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import pickle
import time

import numpy as np
import torch
import torch.nn.functional as F

from marine_sound import HOME, LOCAL, computer, ear, hear, name as N, selftest, sources, teach
from marine_sound.sound import B0, DF, FRAME, HOP, SR
from pictures import ARTIFACTS, HUMPBACK, IRRAWADDY, SIZE

PREDICTIONS = LOCAL / "card" / "predictions.pkl"                     # from trials/model_card.py: all sounds that were heard, their marks, and what version 4 says of them without having heard the place
HALF, EXTRA, SHOW = SIZE // 2, 8, (2, 5, 6)                          # points, points more on each side while the spectrograms are made, channels of the ear
PER_TRIP, PER_RECORDING, NEAR, HUGE = 100, 60, (2.0, 9.0), 5e8       # whistles, sounds, seconds from a sound to its background, bytes from which only the needed seconds of a file are read


def chosen(rec, rng):
    """{(recording, line): what it is taken for in this trial}. Something can be several: a marked call that the owner has judged, too."""
    out, trips = {}, {}

    def take(i, k, role, **more):
        out.setdefault((int(i), int(k)), dict(roles=set())).update(more)
        out[int(i), int(k)]["roles"].add(role)

    for i, r in enumerate(rec):
        if r["home"]:
            for k in np.flatnonzero(np.isin(r["word"], N.KINDS) & r["use"]):
                take(i, k, "call")
        elif not r["species"]:
            for k in rng.permutation(len(r["word"]))[:PER_RECORDING]:
                take(i, k, "place")
        for k in np.flatnonzero(r["word"] == IRRAWADDY):
            take(i, k, "irrawaddy")
        for k in np.flatnonzero(r["word"] == HUMPBACK):
            trips.setdefault(r["source"], []).append((i, k))
        h = r["h"]
        for a, b, low, high, verdict, weight in r["ratings"]:        # the heard line that shares most of its time with what was judged, as in gate.opinions
            both = np.minimum(b, h["end"]) - np.maximum(a, h["start"])
            like = np.where((h["low"] <= high) & (h["high"] >= low), both / (np.maximum(b, h["end"]) - np.minimum(a, h["start"])), 0)
            if len(like) and like.max() >= 0.5:
                take(i, like.argmax(), "judged", verdict=float(verdict), weight=float(weight))
    for v in trips.values():
        for j in rng.permutation(len(v))[:PER_TRIP]:
            take(*v[j], "humpback")
    return out


def table(rec, said, rng):
    """One row for each crop: which sound it is, its line in the crop (col, row), our measurements of it (own, x) and what version 4 says (p4)."""
    rows = []
    for (i, k), m in sorted(chosen(rec, rng).items()):
        r, h = rec[i], rec[i]["h"]
        frame, freq = (h[n][h["at"][k]:h["at"][k + 1]] for n in ("frame", "freq"))
        middle = (h["start"][k] + h["end"][k]) / 2
        place = dict(rec=i, source=r["source"], group=r["group"], home=r["home"])
        first = int(round(middle / FRAME)) - HALF
        line = dict(col=np.asarray(frame) - first, row=np.asarray(freq, float) / DF - B0)
        rows.append(dict(m, **place, **line, line=k, first=first, own=teach.own(r["x"][k:k + 1])[0], x=r["x"][k], p4=said[i]["p"][k]))
        for t in middle + rng.uniform(*NEAR, 40) * rng.choice((-1, 1), 40):                             # the first try where nothing was heard
            if 1 < t < float(h["seconds"]) - 1 and not ((h["start"] < t + 0.85) & (h["end"] > t - 0.85)).any():
                rows.append(dict(roles={"background"}, of=m["roles"], **place, **line, line=-1, first=int(round(t / FRAME)) - HALF))
                break
    return rows


def cut(front, w, at, rows, js, out):
    """The crops js from a levelled sound w that begins at frame `at` of its recording."""
    n = (SIZE + 2 * EXTRA) * HOP
    for part in (js[a:a + 24] for a in range(0, len(js), 24)):
        x = []
        for j in part:
            s = (rows[j]["first"] - at - EXTRA) * HOP
            z = w[max(0, s):max(0, s + n)]
            x.append(F.pad(z, (max(0, -s), n - len(z) - max(0, -s))))
        with torch.no_grad():
            z = front(torch.stack(x))[:, SHOW, :, EXTRA:EXTRA + SIZE]
        out[part] = ((z + 1) / 6 * 255).clamp(0, 255).byte().cpu().numpy()                              # -1 to 5 on the ear's own scale: from below the noise to 22 dB above


def main():
    t, rng = time.time(), np.random.default_rng(0)
    with PREDICTIONS.open("rb") as f:
        d = pickle.load(f)
    rec, front = d["recordings"], ear.Front(ear.DEVICE)
    rows = table(rec, d["predictions"][4][0], rng)
    known, _ = sources.read(HOME / "sources.toml")
    where = {(s["name"], p.relative_to(s["folder"]).with_suffix("").as_posix()): (p, s["channel"]) for s in known for p in sources.there(s)}
    todo = {}
    for j, r in enumerate(rows):
        todo.setdefault(where[r["source"], rec[r["rec"]]["name"]], []).append(j)
    ARTIFACTS.mkdir(exist_ok=True)
    out = np.lib.format.open_memmap(ARTIFACTS / "crops.npy", "w+", np.uint8, (len(rows), len(SHOW), SIZE, SIZE))
    done, some = 0, {k for k in todo if k[0].stat().st_size > HUGE}
    print(f"{len(rows)} crops from {len(todo)} recordings", flush=True)

    def clip(job):
        (path, channel), first = job
        a = max(0.0, first * FRAME // hear.STEP - 1) * hear.STEP
        return selftest.sound(path, a, 3 * hear.STEP, channel), int(round(a / FRAME))

    with ThreadPoolExecutor(computer.cores()) as pool:
        for channel in sorted({c for _, c in todo}):                 # whole recordings, one after the other, so that the drive does not have to jump
            files = sorted(p for p, c in todo if c == channel and (p, c) not in some)
            for p, piece in computer.ahead(hear.sounds(files, channel, hear.HOUR, pool)):
                if isinstance(piece, Exception):
                    raise piece
                if piece is None:
                    done += 1
                    if done % 25 == 0:
                        print(f"  {done} of {len(todo)} recordings, {time.time() - t:.0f} s", flush=True)
                    continue
                offset, x, lo, hi = piece
                js = [j for j in todo[p, channel] if lo <= (rows[j]["first"] + HALF) * FRAME < hi]
                if js:
                    cut(front, ear.whitened(x, ear.DEVICE), int(round(offset / FRAME)), rows, js, out)
        for k in sorted(some):                                       # from huge files half a minute around each sound
            js = sorted(todo[k], key=lambda j: rows[j]["first"])
            for j, (x, at) in zip(js, pool.map(clip, [(k, rows[j]["first"] + HALF) for j in js])):
                cut(front, ear.whitened(x, ear.DEVICE), at, rows, [j], out)
            print(f"  {k[0].name}, {time.time() - t:.0f} s", flush=True)
    out.flush()
    with (ARTIFACTS / "rows.pkl").open("wb") as f:
        pickle.dump(rows, f)
    print(dict(Counter(k for r in rows for k in r["roles"])), f"{time.time() - t:.0f} s")


if __name__ == "__main__":
    main()
