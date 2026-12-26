"""Sparse equivalent of the pinned grown decoder in its native bin/frame coordinates."""

import os
import numpy as np
from lab import CACHE, SR, ear_source

os.environ.setdefault("NUMBA_CACHE_DIR", str(CACHE / "numba"))
SM = ear_source()
import decode


def link(v, frames, bins):
    if len(v) == 0:
        return []
    ft = v[:, 0].astype(np.int64)
    fk = v[:, 1].astype(np.int64)
    fv = v[:, 2].astype(np.float32) - 1.6
    fs = v[:, 3].astype(np.float32) * 50000.0 * decode.FRAME / decode.dream.DF
    order = v[:, 4].astype(np.int64)
    assert np.all(fv > -3.0) and np.all(np.diff(ft * bins + fk) > 0)
    ix = np.flatnonzero(fv > -1.0)
    if not len(ix):
        return []
    t, k = ft[ix], fk[ix]
    first = np.searchsorted(t, np.arange(frames + 1))
    score, prev = decode._link(t, k, np.minimum(fv[ix], decode.TOP), fs[ix], first, 10, 1.0, 1.0, 12.0)
    a, n, s, cells = decode._harvest(t, k, score, prev, 3.0, frames, bins, 3)
    ff = np.searchsorted(ft, np.arange(frames + 1))
    claimed = np.zeros((frames, bins), bool)
    for i in range(len(s)):
        c = ix[cells[a[i] : a[i] + n[i]]]
        claimed[ft[c], fk[c]] = True
    out = []
    for i in range(len(s)):
        c = ix[cells[a[i] : a[i] + n[i]][::-1]]
        left = decode._grow(ft, fk, fv, fs, ff, c[0], -1, claimed)
        right = decode._grow(ft, fk, fv, fs, ff, c[-1], 1, claimed)
        core = (len(left), len(left) + len(c))
        c = np.concatenate((np.asarray(left[::-1], np.int64), c, np.asarray(right, np.int64)))
        out.append(
            dict(
                core=core,
                score=float(s[i]),
                frame=ft[c].astype(np.int32),
                bin=fk[c].astype(np.int16),
                odds=fv[c],
                slope=fs[c],
                order=np.bincount(order[c], minlength=6)[1:6].astype(np.int16),
            )
        )
    return sorted(out, key=lambda e: e["frame"][0])


def pack(events):
    offsets = np.cumsum([0] + [len(e["frame"]) for e in events], dtype=np.int64)

    def cat(k, dt):
        return np.concatenate([e[k] for e in events]).astype(dt) if events else np.empty(0, dt)

    return dict(
        offset=offsets,
        core=np.asarray([e["core"] for e in events], np.int32).reshape(-1, 2),
        frame=cat("frame", np.int32),
        bin=cat("bin", np.int16),
        odds=cat("odds", np.float16),
        slope=cat("slope", np.float16),
        score=np.asarray([e["score"] for e in events], np.float32),
        order=np.asarray([e["order"] for e in events], np.int16).reshape(-1, 5),
    )


def parity(cells, full):
    """Original reference decoder and compressed-input version on exactly the same posterior."""
    observed = link(cells, len(full), full.shape[1])
    expected = decode.decode(full[:, :, 0], full[:, :, 1], 1 + full[:, :, 2:].argmax(2), floor=3.0)
    assert len(observed) == len(expected), (len(observed), len(expected))
    for a, b in zip(observed, expected):
        for k in ("core", "frame", "order", "odds", "score"):
            np.testing.assert_array_equal(a[k], b[k])
        np.testing.assert_array_equal((a["bin"] + 12) * (SR / 1024), b["freq"])
        np.testing.assert_allclose(a["slope"] * decode.dream.DF / decode.FRAME, b["slope"], rtol=1.0e-6)
    return len(observed)
