"""The packaged tool, unchanged, on 16 randomly drawn HydroMoth recordings from places without dugong work, and on dolphins. Needs the GPU.

    python scripts/other_places.py heard [LGK2021 Sc1 ...]   # about 10 minutes for all, mostly reading 384 kHz files
    python scripts/other_places.py scores
    python scripts/other_places.py report
"""
import random
import sys

from common import *

ACOUSTICS = recordings().parents[1]
PLACES = {"LGK2023": "Feb 2023 - LGK", "LGK2025": "Hydromoth 2025-LGK", "PerlisKedah2022": "June 2022 - Perlis-Kedah", "LGK2021": "Oct 2021 - LGK"}
DOLPHINS = {"Sc1": "22052024 - Sc1", "Sc6": "14052024 - Sc6"}


def files():
    """Four recordings per place, drawn with a fixed seed, and all sound of the two annotated dolphin encounters."""
    rng = random.Random(20261227)
    for tag, folder in PLACES.items():
        every = sorted(p for p in (ACOUSTICS / "Hydromoth - PAM" / folder).rglob("*.flac") if p.stat().st_size > 1e8)
        for p in sorted(rng.sample(every, 4)):
            yield WORK / "elsewhere" / f"{tag}__{p.stem}.ch1.npz", p
    for tag, folder in DOLPHINS.items():
        for p in sorted((ACOUSTICS / "SoundTrap - PAM & towed" / "Indo-Pacific humpback dolphins" / folder).glob("*.wav")):
            yield WORK / "dolphins" / f"{tag}__{p.stem}.npz", p


def heard(only=()):
    import ear
    import find_calls as F
    net = front = None
    for out, p in files():
        if only and out.name.split("__")[0] not in only:
            continue
        if not out.exists():
            net, front = (net, front) if net else (ear.load(F.EAR), ear.Front())
            out.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(out, **F.listen(net, front, p, 1, 10, 4))
        print(out.name, flush=True)


def scores():
    names = N.load(SM / "weights" / "names_april.npz")
    z = {}
    for out, _ in files():
        h = dict(np.load(out))
        z[out.name.removesuffix(".npz").removesuffix(".ch1")] = N.score(names, h)[0] if len(h["start"]) else np.zeros(0)
    np.savez(WORK / "elsewhere_scores.npz", **z)


def report():
    names, z, table = N.load(SM / "weights" / "names_april.npz"), np.load(WORK / "elsewhere_scores.npz"), []
    for out, _ in files():
        h = dict(np.load(out))
        k = out.name.removesuffix(".npz").removesuffix(".ch1")
        near = h["near"].copy()                                       # the same sounds judged as if each were alone
        near[:, :7], near[:, 7:9], near[:, 9] = 0, np.log(600), 0
        alone = N.score(names, dict(h, near=near))[0] if len(z[k]) else z[k]
        table.append(dict(recording=k, hours=round(float(h["seconds"]) / 3600, 2), heard=len(z[k]), clean=int((z[k] >= CLEAN).sum()), balanced=int((z[k] >= BALANCED).sum()),
                          balanced_if_alone=int((alone >= BALANCED).sum())))
        print("  ", table[-1])
    save("other_places.tsv", table)

    d = april("april_b")                                              # tones of others at the dugong site, and why dolphins are hard
    w, cut = d["word"] == "whistle", d["cut"]
    print(f"marked whistles at the dugong site: {w.sum()} heard, {(w & (d['score'] >= cut)).sum()} listed as dugong calls")
    pitch = lambda x: 2 ** x[:, N.describe.NAMES.index("log_f")]
    dolphin = np.concatenate([pitch(np.load(f)["x"]) for f in sorted((WORK / "dolphins").glob("*.npz"))])
    chirps = (d["word"] == "chirp") & (d["score"] >= cut)
    f = pitch(d["t"]["x"])
    print(f"above 7 kHz: {(dolphin > 7000).mean():.0%} of dolphin tones, {(f[chirps] > 7000).mean():.0%} of listed marked chirps")
    if (WORK / "taught" / "dolphins400_A.npy").exists():
        from teach import on_april
        s = on_april("dolphins400")
        lost = chirps & (s < np.sort(s)[::-1][2958])
        for lo, hi in ((0, 5000), (5000, 7000), (7000, 20000)):
            q = chirps & (f >= lo) & (f < hi)
            print(f"   marked chirps at {lo}-{hi} Hz: {q.sum()} listed now, {(q & lost).sum()} lost when dolphins are taught ({(q & lost).sum() / q.sum():.0%})")


if __name__ == "__main__":
    heard(sys.argv[2:]) if sys.argv[1] == "heard" else scores() if sys.argv[1] == "scores" else report()
