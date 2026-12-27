"""Obtain the same local sideband projection on any measured companion or half-hop lead."""

import numpy as np
import soundfile as sf

from corpus import ART, OUT, POOLS, SUM, FILES, LENS, SR, Tracks, load, arrays, tsv
from lab import audio_root
from persistent import measurements
from regions import basic, Projection


def needed():
    sizes = {p: len(Tracks(p)) for p in POOLS}
    result = {p: np.zeros(sizes[p], bool) for p in POOLS}
    for p, q in (POOLS, POOLS[::-1]):
        keys = ["aligned__sum__" + tag for tag in ("cut20", "cut24", "cut28", "size28")]
        mask = np.logical_or.reduce(list(load(ART / p / "paired" / "selected.npz", keys).values()))
        owner = load(ART / p / "paired" / "owners.npz", ["aligned"])["aligned"]
        member = (owner >= 0) & mask[owner]
        result[p] |= member[: sizes[p]]
        result[q] |= member[sizes[p] :]
        old = load(OUT / p / "masks.npz", ["old__R28"])["old__R28"]
        result[p] |= old
    return result


def per_file(stream, t, jobs):
    """Read successive groups of overlapping clips once. Never store PCM."""
    items = sorted(
        [(int(t.clock[t.offset[j]]) - 512, int(t.clock[t.offset[j + 1] - 1]) + 512, int(j)) for j in jobs]
    )
    lo = hi = -1
    begin = 0
    while begin < len(items):
        lo, hi, _ = items[begin]
        end = begin + 1
        while end < len(items) and items[end][0] <= hi + int(0.5 * SR):
            hi = max(hi, items[end][1])
            end += 1
        a, b = max(0, lo), min(stream.frames, hi)
        stream.seek(a)
        x = np.pad(stream.read(b - a, dtype="float32"), (a - lo, hi - b))
        assert len(x) == hi - lo
        for start, stop, j in items[begin:end]:
            _, f, _, seen = basic(t, j)
            values = measurements(x[start - lo : stop - lo], f, t.hop[j] / SR, seen)
            yield j, np.stack(values, axis=1)
        begin = end


def run(p, mask):
    dest = ART / p / "bands"
    t = Tracks(p)
    proj = Projection(p)
    values = {}
    audio = audio_root()
    for i, row in enumerate(t.rows):
        ix = row[mask[row]]
        if not len(ix):
            continue
        with sf.SoundFile(audio / FILES[i]) as stream:
            assert stream.samplerate == SR and stream.channels == 1 and stream.frames == LENS[i]
            values.update(per_file(stream, t, ix))
    ids = np.flatnonzero(mask)
    assert sorted(values) == ids.tolist()
    check = []
    for j in ids:
        if t.member[j] == 0:
            k = proj.get(t, j)
            diff = np.max(abs(k - values[j]))
            check.append(float(diff))
            np.testing.assert_allclose(k, values[j], rtol=1e-6, atol=3e-5)
    off = np.cumsum([0] + [len(values[k]) for k in ids])
    energy = np.concatenate([values[k] for k in ids])
    arrays(dest / "energy.npz", track=ids, offset=off, energy=energy)
    receipt = dict(
        pool=p,
        tracks=len(ids),
        measurements=len(energy),
        original_leads=len(check),
        peak_abs_discrepancy=max(check),
        seconds=float(np.sum((t.end[ids] - t.start[ids])) / SR),
    )
    print(receipt, flush=True)
    return receipt


if __name__ == "__main__":
    required = needed()
    tsv(SUM / "reprojection.tsv", [run(p, required[p]) for p in POOLS])
