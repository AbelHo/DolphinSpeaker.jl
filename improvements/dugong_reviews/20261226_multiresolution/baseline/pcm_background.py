"""Optional April PCM step. Cache only a scalar per reference."""

import hashlib
from pathlib import Path
import sys

import numpy as np
import soundfile as sf

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "20261212_signal_machine"))
import data  # noqa: E402

sys.path.insert(0, str(HERE.parents[1] / "20261226_owner_audit"))
from shared import LAB, inventory, table  # noqa: E402

BLOCK = 1536
GAP = 12000
SIDE = 30 * BLOCK
BINS = slice(32, 385)  # 1–12 kHz, 31.25 Hz spacing


def noise(source, start, stop):
    values = []
    for lo in (start - GAP - SIDE, stop + GAP):
        assert 0 <= lo and lo + SIDE <= source.frames
        source.seek(lo)
        pcm = source.read(SIDE, dtype="float64", always_2d=True)[:, 0]
        spectrum = np.fft.rfft(pcm.reshape(-1, BLOCK))
        values.extend(2 * np.sum(abs(spectrum[:, BINS]) ** 2, axis=1) / BLOCK**2)
    return 10 * np.log10(max(np.median(values), 1e-20))


def main():
    refs = table(LAB / "references.tsv")
    inv = inventory()
    readings = {}
    for name in sorted({r["recording"] for r in refs}):
        path = data.ROOT / name
        with path.open("rb") as f:
            assert hashlib.sha256(f.read(42)).hexdigest() == inv[name]["header_sha256"]
        with sf.SoundFile(path) as source:
            assert source.samplerate == 48000 and source.frames == inv[name]["frames"]
            for r in refs:
                if r["recording"] == name:
                    readings[r["id"]] = noise(
                        source, int(r["start_sample"]), int(r["stop_sample"])
                    )
        print(name, len(readings), flush=True)
    assert len(readings) == len(refs) == 1074
    with (HERE / "background.tsv").open("w") as f:
        f.write("id\tdbfs\n")
        for r in refs:
            f.write(f"{r['id']}\t{readings[r['id']]:.6f}\n")


if __name__ == "__main__":
    main()
