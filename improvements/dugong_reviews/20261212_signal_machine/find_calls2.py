"""Find dugong calls in recordings, version 2. See USAGE.md.

    python find_calls2.py check                            # does it work on this computer? about a minute
    python find_calls2.py run RECORDINGS RESULTS           # one Raven table per recording, plus calls.csv and summary.csv
    python find_calls2.py run RECORDINGS RESULTS --setting clean
    python find_calls2.py best RECORDINGS RESULTS          # the most dugong-like sounds in one file, for a quick look at a new place
    python find_calls2.py test RECORDINGS RESULTS          # optional: 59 random sounds for you to judge by ear
    python find_calls2.py count RESULTS                    # and the share of real calls by your answers

RECORDINGS is a folder (searched with its subfolders) or one .wav or .flac file.
What was heard is kept in RESULTS/heard, so another setting takes seconds, and an
interrupted run goes on where it stopped.

What differs from find_calls.py: one call is one entry (one_call.py), almost level
machine tones are left out, groups of dolphins are left out (around.py), the naming
step also learned from Langkawi what is not a dugong, and every call has a chance in
percent.
"""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys
import time

import numpy as np

import around
import ear
import find_calls as F
import name as N
import one_call
from scan import log_error

NAMES = F.WEIGHTS / "names_v2.npz"
SETTINGS = ("clean", "balanced", "complete")
COLUMNS = ["Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)", "High Freq (Hz)", "Begin File", "Type", "Chance (%)", "Notes"]
CALLS = ["file", "start_s", "end_s", "low_hz", "high_hz", "type", "chance", "score", "lines"]
SUMMARY = ["file", "hours", "chirps", "trills", "calls_per_hour", "real_calls_expected", "seconds_of_calling", "check"]
FEW, COMPANY = 10, 0.2                                               # calls, share


def chance(names, score):
    """Chance in percent that a sound with this score is a call: mean of the curves fitted to Abel's ratings of April and of June."""
    a = names["chance"]
    return 100 * (1 / (1 + np.exp(-(a[:, :1] + a[:, 1:] * np.atleast_1d(score))))).mean(0)


def cut_for(names, percent):
    """The score at which the chance reaches this many percent."""
    grid = np.linspace(-16.2, 16.2, 6481)
    return float(grid[min(np.searchsorted(chance(names, grid), percent), len(grid) - 1)])


def alone(x, near):
    """The surroundings of a sound that has no company."""
    near = near.copy()
    near[:, :7], near[:, 7:9], near[:, 9] = 0, np.log(600), 0
    return np.concatenate((near, around.alone(x)), 1)


def whole(names, h, cut):
    """Calls of one recording from the voices heard in it, and the share of them that would be listed without company."""
    if not len(h["start"]):
        return [], 1.0
    score, trill = N.score(names, dict(x=h["x"], near=np.concatenate((h["near"], around.surroundings(h["x"], h["start"], h["end"])), 1)))
    rows = np.flatnonzero((score >= cut) & ~one_call.flat(h["low"], h["high"], h["start"], h["end"]))
    if not len(rows):
        return [], 1.0
    lines = [(h["frame"][h["at"][i]:h["at"][i + 1]], h["freq"][h["at"][i]:h["at"][i + 1]].astype(float)) for i in rows]
    out = []
    for g in one_call.join(lines, h["start"][rows], h["end"][rows], trill[rows]):
        best = rows[max(g, key=lambda i: score[rows[i]])]
        own = rows[[g[i] for i in one_call.lowest([lines[i] for i in g])]]
        g = rows[g]
        out.append(dict(start=float(h["start"][g].min()), end=float(h["end"][g].max()), low=float(h["low"][own].min()), high=float(h["high"][own].max()),
                        type="trill" if trill[best] else "chirp", score=float(score[best]), chance=float(chance(names, score[best])[0]), lines=[int(i) for i in g]))
    lonely = N.score(names, dict(x=h["x"][rows], near=alone(h["x"][rows], h["near"][rows])))[0] >= cut
    return sorted(out, key=lambda c: c["start"]), float(lonely.mean())


def covered(calls):
    """Seconds with at least one call."""
    total, reach = 0.0, -np.inf
    for c in calls:
        total += max(0.0, c["end"] - max(c["start"], reach))
        reach = max(reach, c["end"])
    return total


def write_table(path, file, channel, calls):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for n, c in enumerate(calls, 1):
            w.writerow([n, "Spectrogram 1", channel, f"{max(0, c['start'] - 0.01):.4f}", f"{c['end'] + 0.01:.4f}", f"{max(0, c['low'] - 150):.0f}", f"{c['high'] + 150:.0f}",
                        file, c["type"], f"{c['chance']:.0f}", ""])


def recordings(source):
    """Files to work on and the folder their names are relative to."""
    source = Path(source)
    files = [source] if source.is_file() else sorted(p for p in source.rglob("*") if p.suffix.lower() in (".wav", ".flac"))
    if not files:
        sys.exit(f"no .wav or .flac recordings in {source}")
    return files, source.parent if source.is_file() else source


def find(source, out, setting="balanced", percent=None, ear_file=F.EAR, names_file=NAMES, channel=1, minutes=60, batch=4, again=False):
    files, base = recordings(source)
    out, names, tag = Path(out), N.load(names_file), sha256(Path(ear_file).read_bytes()).hexdigest()[:12]
    cut = float(names["cuts"][SETTINGS.index(setting)]) if percent is None else cut_for(names, percent)
    net = front = None
    every, summary, failed, odd, whistles, t0 = [], [], [], [], [], time.time()
    for n, p in enumerate(files, 1):
        rel = p.relative_to(base)
        kept = out / "heard" / rel.with_suffix(f".ch{channel}.npz")
        try:
            h = None
            if kept.exists() and not again:
                with np.load(kept, allow_pickle=False) as f:
                    h = {k: f[k] for k in f.files}
                if str(h["ear"]) != tag or "freq" not in h:          # another ear, or kept by version 1
                    h = None
            if h is None:
                if net is None:
                    net, front = ear.load(ear_file), ear.Front()
                h = dict(F.listen(net, front, p, channel, minutes, batch, lines=True), ear=tag)
                kept.parent.mkdir(parents=True, exist_ok=True)
                tmp = kept.with_suffix(".tmp.npz")
                np.savez_compressed(tmp, **h)
                tmp.replace(kept)
        except Exception as e:                                        # one bad file must not stop a long run
            if "no readable sound" not in str(e):                    # an empty recording is no fault of the program
                log_error(f"find_calls2 {p}")
            failed.append((rel, e))
            summary.append([str(rel), "0.000", 0, 0, "", "0.0", "0.0", "could not be read"])
            print(f"[{n}/{len(files)}] {rel}: FAILED, {type(e).__name__}: {str(e).splitlines()[0] if str(e) else ''}", flush=True)
            continue
        found, lonely = whole(names, h, cut)
        write_table(out / rel.with_suffix(".Table.1.selections.txt"), p.name, channel, found)
        every += [[str(rel), f"{c['start']:.3f}", f"{c['end']:.3f}", f"{c['low']:.0f}", f"{c['high']:.0f}", c["type"], f"{c['chance']:.0f}", f"{c['score']:.2f}", len(c["lines"])] for c in found]
        hours, t = float(h["seconds"]) / 3600, sum(c["type"] == "trill" for c in found)
        warn = len(found) >= FEW and lonely < COMPANY
        group = len(h["start"]) > 0 and around.dolphins(h["x"], h["start"], h["end"], one_call.flat(h["low"], h["high"], h["start"], h["end"]))
        summary.append([str(rel), f"{hours:.3f}", len(found) - t, t, f"{len(found) / hours:.1f}" if hours else "", f"{sum(c['chance'] for c in found) / 100:.1f}", f"{covered(found):.1f}",
                        ", ".join(["one repeating sound?"] * warn + ["dolphins?"] * group)])
        if group:
            whistles.append(rel)
        if warn:
            odd.append((rel, sorted(found, key=lambda c: -c["score"])[:3], len(found)))
        print(f"[{n}/{len(files)}] {rel}: {len(found) - t} chirps, {t} trills ({time.time() - t0:.0f} s)", flush=True)
    out.mkdir(parents=True, exist_ok=True)
    for name, head, rows in (("calls.csv", CALLS, every), ("summary.csv", SUMMARY, summary)):
        with (out / name).open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head, *rows])
    hours = sum(float(r[1]) for r in summary)
    print(f"\n{len(every)} calls listed in {hours:.1f} hours of {len(summary) - len(failed)} recordings ({len(every) / max(hours, 1e-9):.1f} per hour), about {sum(float(r[5]) for r in summary):.0f} of them real if this deployment is like the average of April and June 2026. Results in {out}")
    if whistles:
        print("\nProbably dolphins, many sounds above 7 kHz within ten minutes: " + ", ".join(map(str, whistles)) + ". High sounds among theirs are left out of the list.")
    if odd:
        print("\nPlease listen before you trust these recordings. Almost everything listed there was believed only because similar sounds are near it, as with people talking, boats, fish or other animals:")
        for rel, best, k in odd:
            print(f"  {rel}: {k} listed. For example at " + ", ".join(f"{int(c['start'] // 60)}:{c['start'] % 60:04.1f}" for c in best) + " (minutes:seconds)")
    if failed:
        print(f"{len(failed)} recording(s) could not be read: " + ", ".join(str(f) for f, _ in failed))
    return every, failed


def check():
    """Calls drawn by the computer, with a known answer. No recording is needed."""
    import tempfile
    import example
    for line in (F.WEIGHTS / "SHA256SUMS").read_text().splitlines():
        want, name = line.split()
        if sha256((F.WEIGHTS / name).read_bytes()).hexdigest() != want:
            sys.exit(f"weights/{name} is damaged. Fetch it again, for example with: git checkout -- weights/{name}")
    print("device: " + (f"cuda ({ear.torch.cuda.get_device_name()})" if ear.DEVICE == "cuda" else "cpu (no NVIDIA GPU found, this will be slow but works)"))
    with tempfile.TemporaryDirectory() as d:
        truth = example.write(Path(d) / "drawn.wav")
        got, failed = find(Path(d) / "drawn.wav", Path(d) / "out")
    if failed:
        sys.exit("The example could not be read. See the message above.")
    hit = sum(any(abs(a - float(g[1])) < 0.06 and abs(b - float(g[2])) < 0.06 and kind == g[5] for g in got) for a, b, kind in truth)
    print(f"{hit} of the {len(truth)} drawn calls were found, {len(got)} in all.")
    if hit >= 0.9 * len(truth) and len(got) <= 1.2 * len(truth):
        print("OK. Everything works.")
    else:
        sys.exit("NOT OK. The result differs from the expected one. Check the package versions in requirements.txt.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    sub.add_parser("check", help="test the installation on calls drawn by the computer")
    a = sub.add_parser("run", help="find calls in a folder or a file")
    a.add_argument("recordings")
    a.add_argument("results")
    a.add_argument("--setting", choices=SETTINGS, default="balanced", help="clean: few mistakes. complete: few misses. Default: balanced")
    a.add_argument("--chance", type=float, help="list everything with at least this chance in percent, instead of a named setting")
    a.add_argument("--channel", type=int, default=1)
    a.add_argument("--minutes", type=float, default=60, help="sound handled at once. Lower it if memory runs out")
    a.add_argument("--batch", type=int, default=4, help="lower it to 1 if GPU memory runs out")
    a.add_argument("--again", action="store_true", help="listen again even if RESULTS already holds this recording")
    a.add_argument("--ear", default=F.EAR, help="another ear from train.py")
    a.add_argument("--names", default=NAMES, help="another naming model")
    for what, text in (("best", "put the most dugong-like sounds of the results into one file, best first"), ("test", "draw 59 random sounds from the results for you to judge by ear")):
        b = sub.add_parser(what, help=text)
        b.add_argument("recordings")
        b.add_argument("results")
        b.add_argument("--channel", type=int, default=1)
        if what == "best":
            b.add_argument("--without", nargs="*", default=(), metavar="NAME", help="leave out recordings with this in their name, for example the one in which people put the recorder into the water")
    c = sub.add_parser("count", help="how many of the listed calls are real, by your answers")
    c.add_argument("results")
    c.add_argument("table", nargs="?", help="your table, if you saved it under another name")
    args = ap.parse_args()
    if args.what == "check":
        return check()
    if args.what in ("best", "test", "count"):
        import rate
        if args.what == "count":
            rate.count(args.results, args.table)
        elif args.what == "best":
            rate.best(args.recordings, args.results, args.channel, args.without)
        else:
            rate.draw(args.recordings, args.results, args.channel)
        return 0
    _, failed = find(args.recordings, args.results, args.setting, args.chance, args.ear, args.names, args.channel, args.minutes, args.batch, args.again)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
