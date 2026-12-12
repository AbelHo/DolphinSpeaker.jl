"""Find and name calls in a folder of recordings. Writes one Raven table per recording.

    python find_calls.py learn heard/june_b names/april.pkl          # once, from marks that exist
    python find_calls.py run RECORDINGS OUT --ear ears/june_b.pt --names names/april.pkl --keep 24

`--keep` is the number of calls per hour to export, best first, over the whole
folder. `--score` exports everything above a fixed score instead, which is what
a frozen setting needs. The score is the log-odds that an annotator's mark would
sit there. Marks miss calls, so it understates how likely a real call is.
"""
import argparse
import csv
import pickle
import sys
import time

import numpy as np
import soundfile as sf
from pathlib import Path

import calls
import data
import describe
import ear
import hear
import name as N
import table as T
from scan import ART, log_error

COLUMNS = ["Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)", "High Freq (Hz)",
           "Begin File", "Type", "Score", "Voice Odds", "Lines"]


def learn(folder):
    """Ranking model from all marked dates, and chirp against trill from the marks themselves."""
    t = T.load(folder)
    x, y = N.matrix(t, near=False), N.target(t)
    ok = y >= 0
    rank = N.fit(x[ok], y[ok], N.weights(t, y)[ok])
    m = np.isin(t["word"], data.KINDS)
    kind = N.logistic()
    kind.fit(x[m], t["word"][m] == "trill")
    return dict(rank=rank, kind=kind, features=describe.NAMES, source=folder, marks=int(m.sum()))


def read(path):
    """Mono float32 at 48 kHz."""
    x, sr = sf.read(path, dtype="float32", always_2d=True)
    x = x[:, 0]
    if sr != ear.SR:
        from math import gcd
        from scipy.signal import resample_poly
        g = gcd(sr, ear.SR)
        x = resample_poly(x, ear.SR // g, sr // g).astype(np.float32)
    return x


def describe_file(net, front, x):
    w = ear.whitened(x)
    ev = calls.group(hear.hear(net, front, w))
    if not ev:
        return [], np.zeros((0, len(describe.NAMES)), np.float32)
    return ev, np.stack([describe.features(e, v) for e, v in zip(ev, describe.ride(w, ev))])


def write(path, file, events, kinds, scores):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(COLUMNS)
        for n, (e, k, s) in enumerate(zip(events, kinds, scores), 1):
            w.writerow([n, "Spectrogram 1", 1, f"{e['start']:.4f}", f"{e['end']:.4f}", f"{e['low'] - 100:.0f}", f"{e['high'] + 100:.0f}",
                        file, "trill" if k else "chirp", f"{s:.3f}", f"{e['odds'].mean():.2f}", e["lines"]])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    a = sub.add_parser("learn")
    a.add_argument("folder")
    a.add_argument("names")
    a = sub.add_parser("run")
    a.add_argument("recordings")
    a.add_argument("out")
    a.add_argument("--ear", default="ears/june_b.pt")
    a.add_argument("--names", default="names/april.pkl")
    a.add_argument("--keep", type=float, default=24)
    a.add_argument("--score", type=float)
    args = ap.parse_args()
    if args.what == "learn":
        path = ART / args.names
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("wb") as f:
            pickle.dump(learn(args.folder), f)
        return
    with (ART / args.names).open("rb") as f:                          # written by `learn`
        names = pickle.load(f)
    net, front = ear.load(ART / args.ear), ear.Front()
    files = [p for p in sorted(Path(args.recordings).glob("*")) if p.suffix.lower() in (".flac", ".wav")]
    found, hours, t0 = [], 0.0, time.time()
    for n, p in enumerate(files):
        try:
            x = read(p)
            if len(x) < ear.SR:
                continue
            hours += len(x) / ear.SR / 3600
            ev, feats = describe_file(net, front, x)
            if ev:
                found.append((p.name, ev, N.apply(names["rank"], feats), names["kind"].predict(feats)))
        except Exception:
            log_error(f"find_calls {p.name}")
            raise
        print(f"[{n + 1}/{len(files)}] {p.name}: {len(ev)} voices, {time.time() - t0:.0f}s", flush=True)
    every = np.sort(np.concatenate([f[2] for f in found]))[::-1] if found else np.zeros(0)
    cut = args.score if args.score is not None else (every[min(len(every), int(args.keep * hours)) - 1] if len(every) else np.inf)
    total = 0
    for file, ev, s, k in found:
        ok = np.flatnonzero(s >= cut)
        total += len(ok)
        write(Path(args.out) / f"{file}.Table.1.selections.txt", file, [ev[i] for i in ok], k[ok], s[ok])
    print(f"{total} calls in {hours:.1f} h ({total / max(hours, 1e-9):.1f}/h), score cut {cut:.3f}")


if __name__ == "__main__":
    sys.exit(main())
