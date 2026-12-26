"""Cache centered raw PCM for the masked waveform pilot. No panel ratings are opened."""

from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
import soundfile as sf

from shared import AUD, BASE, HERE, LAB, inventory, load, read, save, sha

SR = 48000
HALF = 16384


def natural():
    sys.path.insert(0, str(BASE.parent / "20261212_signal_machine"))
    import data

    root = Path(data.ROOT)
    files = defaultdict(list)
    hits = read(AUD / "private/panels.json")
    assert sha(AUD / "private/panels.json") == read(AUD / "draw.json")["panels"]
    for panel in hits:
        if panel["tag"] == "real":
            center = int(round(0.5 * (panel["start"] + panel["end"]) * SR))
            files[panel["recording"]].append((center, panel["number"]))
    inv = inventory()
    result = {}
    for name in sorted(files):
        path = root / name
        record = inv[name]
        with sf.SoundFile(path) as stream:
            assert stream.samplerate == SR and stream.channels == 1 and len(stream) == record["frames"]
            assert path.stat().st_size == record["bytes"]
            for center, panel in sorted(files[name]):
                lo = max(0, center - HALF)
                stop = min(len(stream), center + HALF)
                stream.seek(lo)
                out = np.zeros(2 * HALF, np.float32)
                a = lo - center + HALF
                out[a : a + stop - lo] = stream.read(stop - lo, dtype="float32")
                result[f"panel_{panel:04}"] = out
    print(len(result), "untouched real panel centers from", len(files), "files", flush=True)
    return result


def interventions():
    from hashlib import sha256

    clips = {}
    for r in read(LAB / "injections/stimuli.json"):
        i = r["pair"]
        d = load(BASE / f"artifacts/injections/stimuli/{i:03}.npz", ["x", "signal"])
        assert sha256(d["x"].tobytes()).hexdigest() == r["bed_sha256"]
        assert sha256(d["signal"].tobytes()).hexdigest() == r["target_sha256"]
        center = len(d["x"]) // 2
        for k in range(3):
            raw = d["x"].copy()
            if k < 2:
                raw[r["begin"] : r["end"]] += d["signal"][k] * r["gain"]
            clips[f"pair_{i:03}_{k}"] = raw[center - HALF : center + HALF].copy()
    return clips


if __name__ == "__main__":
    natural_rows = natural()
    cases = interventions()
    assert len(natural_rows) == 885 and len(cases) == 1200
    cases.update(natural_rows)
    ids = sorted(cases)
    path = HERE / "artifacts/masked_input.npz"
    path.parent.mkdir(exist_ok=True)
    np.savez(path, keys=np.array(ids), samples=np.stack([cases[k] for k in ids]))
    save(
        "masked_input.json",
        dict(
            sha256=sha(path),
            cases=len(ids),
            samples=2 * HALF,
            rate=SR,
            panel_source=sha(AUD / "private/panels.json"),
            pairs_source=sha(LAB / "injections/stimuli.json"),
        ),
    )
