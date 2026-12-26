"""Estimate frequency-specific power away from the decision, without any pitch or review inputs."""

import sys
from pathlib import Path

import numpy as np
import soundfile as sf

from masked import HOP, tf
from shared import AUD, BASE, HERE, OUT, LAB, load, read, save, sha


def remote(raw, mid):
    n = 128 * HOP
    gap = 80 * HOP
    sides = []
    for direction in [-1, 1]:
        r = raw if direction > 0 else raw[:mid][::-1]
        start = gap + mid if direction > 0 else gap
        q = r[start : start + n]
        usable = (len(q) // HOP) * HOP
        if usable:
            z = q[:usable]
            sides.append(z if direction > 0 else z[::-1])
    signal = np.concatenate(sides)
    power = tf(signal[None, :])[0]
    floor = np.median(power, axis=0) / np.log(2.0)
    return np.maximum(floor, max(1e-14, np.median(floor) * 1e-5))


def spectra():
    sys.path.insert(0, str(BASE.parent / "20261212_signal_machine"))
    import data

    source = Path(data.ROOT)
    seen = {}
    rows = sorted(
        [q for q in read(AUD / "private/panels.json") if q["tag"] == "real"],
        key=lambda r: (r["recording"], r["start"]),
    )
    for file in sorted({v["recording"] for v in rows}):
        with sf.SoundFile(source / file) as stream:
            assert stream.samplerate == 48000 and stream.channels == 1
            for q in rows:
                if q["recording"] != file:
                    continue
                mid = round((q["start"] + q["end"]) * 24000)
                half = 208 * HOP
                start = max(0, mid - half)
                stream.seek(start)
                raw = stream.read(min(len(stream), mid + half) - start, dtype="float32")
                seen[f"panel_{q['number']:04}"] = remote(raw, mid - start)
    for r in read(LAB / "injections/stimuli.json"):
        i = r["pair"]
        d = load(BASE / f"artifacts/injections/stimuli/{i:03}.npz", ["x"])
        x = d["x"]
        mid = len(x) // 2
        assert mid - r["begin"] < 80 * HOP and r["end"] - mid < 80 * HOP
        floor = remote(x, mid)
        for j in range(3):
            seen[f"pair_{i:03}_{j}"] = floor
    return seen


if __name__ == "__main__":
    floors = spectra()
    ids = sorted(floors)
    assert len(ids) == 2085
    z = load(HERE / "artifacts/masked_input.npz", ["keys"])
    assert ids == z["keys"].tolist()
    dest = OUT / "background.npz"
    np.savez_compressed(dest, keys=np.array(ids), floor=np.stack([floors[k] for k in ids]))
    save("background.json", dict(design=sha(HERE / "BACKGROUND.md"), output=sha(dest), inputs=len(floors)))
    print("Remote background measurements", len(floors))
