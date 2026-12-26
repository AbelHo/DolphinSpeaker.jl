"""Offline, read-only evidence browser. No model uses these extracts or review selections."""

import argparse
import base64
import json
import wave
import numpy as np

from diagnostics import no_center
from graph import REF, TIME, FILE, FREQ, FAINT
from lab import CACHE, HERE, OUT, POOLS, SR, load, arrays, audio_root, save, sha
from tracks import Tracks, V, FILES, INV

DIRECTORY = CACHE / "sound"
HOP = 64
WIN = 512
FFT = 1024


def pcm(name, x):
    sample = np.rint(32767 * x).clip(-32768, 32767).astype("<i2")
    with wave.open(str(DIRECTORY / name), "wb") as f:
        f.setparams((1, 2, SR, len(sample), "NONE", "uncompressed"))
        f.writeframes(sample.tobytes())


def extract(ids):
    import soundfile as sf

    folder = audio_root()
    DIRECTORY.mkdir(exist_ok=True, parents=True)
    records = {}
    data = {}
    for i in ids:
        name = FILES[FILE[i]]
        a, b = map(int, TIME[i])
        start, stop = a - SR, b + SR
        assert start >= 0 and stop <= INV[name]["frames"]
        with sf.SoundFile(folder / name) as f:
            assert f.channels == 1 and f.samplerate == SR and f.frames == INV[name]["frames"]
            f.seek(start)
            raw = f.read(stop - start, dtype="float32")
        # Use identical gain for both clips so their levels are comparable.
        raw = raw * (0.95 / max(1.0e-10, float(np.max(abs(raw)))))
        pcm(f"{i}_context.wav", raw)
        pcm(f"{i}_target.wav", raw[SR:-SR])
        assert len(raw[SR:-SR]) == b - a
        mid = (a + b) // 2
        w = max(int(0.24 * SR), b - a)
        slots = np.arange(-w, w + 1, HOP)
        sections = np.lib.stride_tricks.sliding_window_view(raw, WIN)[slots + mid - start - WIN // 2]
        power = abs(np.fft.rfft(sections * np.hanning(WIN), n=FFT, axis=1)) ** 2
        scale = np.median(power, axis=0)
        z = 10 * np.log10((power + 1.0e-12) / (scale[None, :] + 1.0e-12))
        y0, y1 = FREQ[i]
        margin = max(1200, 0.65 * (y1 - y0))
        k0 = max(0, int((y0 - margin) * FFT / SR))
        k1 = min(320, int(np.ceil((y1 + margin) * FFT / SR)))
        pixels = np.rint(255 * np.clip((z[:, k0:k1] + 3) / 24, 0, 1)).astype(np.uint8)
        data[f"map_{i}"] = pixels
        records[str(i)] = dict(
            first=int(slots[0] + mid),
            last=int(slots[-1] + mid),
            low=k0 * SR / FFT,
            high=k1 * SR / FFT,
            target=sha(DIRECTORY / f"{i}_target.wav"),
            context=sha(DIRECTORY / f"{i}_context.wav"),
        )
    arrays(OUT / "listening_maps.npz", **data)
    save(OUT / "listening_maps.json", records)


def describe(p, ids, limits):
    t = Tracks(p)
    root = OUT / p
    mm = load(root / "masks.npz")
    e = load(root / "edges_real.npz")
    a = load(root / "assignments.npz")
    results = {}
    for i in ids:
        loc = limits[str(i)]
        same = t.file == FILE[i]
        visible = (
            same
            & ~t.null
            & (t.start < loc["last"])
            & (t.end > loc["first"])
            & (t.lower < loc["high"])
            & (t.upper > loc["low"])
        )
        traces = []
        for j in np.flatnonzero(visible):
            sl = t.slice(j)
            time = t.clock[sl]
            use = (time >= loc["first"]) & (time <= loc["last"])
            if not use.any():
                continue
            traces.append(
                dict(
                    id=t.key(j),
                    view=V[t.view[j]],
                    hop=int(t.hop[j]),
                    t=time[use].tolist(),
                    y=t.freq[sl][use].tolist(),
                    size=bool(mm["short__R28_size"][j]),
                    cut=bool(mm["short__S_cut"][j]),
                )
            )
        groups = {}
        for key in (
            "short__all",
            "short__R28_size",
            "short__S_cut",
            "long__all",
            "short256__all",
            "short512__all",
        ):
            eligible = (e["ref"] == i) & mm[key][e["line"]]
            if eligible.any():
                k = max(
                    np.flatnonzero(eligible),
                    key=lambda k: (e["fraction"][k], e["time_iou"][k], e["band_iou"][k]),
                )
                groups[key] = dict(
                    line=t.key(e["line"][k]),
                    time=float(e["time_iou"][k]),
                    band=float(e["band_iou"][k]),
                    points=int(e["observed"][k]),
                    fraction=float(e["fraction"][k]),
                    assigned=bool(a[key + "__joint__edge"][i] >= 0),
                )
            else:
                groups[key] = None
        results[str(i)] = dict(traces=traces, cases=groups)
    return results


def main(use_audio):
    ids = [int(i) for i in np.flatnonzero(no_center())]
    if use_audio:
        extract(ids)
    loc = json.loads((OUT / "listening_maps.json").read_bytes())
    pixels = load(OUT / "listening_maps.npz")
    info = [describe(p, ids, loc) for p in POOLS]
    rows = []
    for i in ids:
        f = loc[str(i)]
        x = pixels[f"map_{i}"]
        rows.append(
            dict(
                ref=i,
                name=REF[i]["id"],
                filename=FILES[FILE[i]],
                start=int(TIME[i, 0]),
                end=int(TIME[i, 1]),
                low=float(FREQ[i, 0]),
                high=float(FREQ[i, 1]),
                faint=bool(FAINT[i]),
                limits=[f[k] for k in ("first", "last", "low", "high")],
                shape=list(x.shape),
                power=base64.b64encode(x.tobytes()).decode("ascii"),
                ears=[v[str(i)] for v in info],
            )
        )
    text = (
        (HERE / "listen.html.in")
        .read_text()
        .replace("EMBEDDED_EVIDENCE", json.dumps(rows, separators=(",", ":")).replace("<", "\\u003c"))
    )
    (OUT / "index.html").write_text(text)
    print(len(ids), "comparison panels")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--audio", action="store_true")
    main(ap.parse_args().audio)
