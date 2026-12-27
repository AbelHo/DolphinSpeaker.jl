"""A 20-minute listening test: how many June detections are real calls? Answered by Abel on 27 December 2026.

    python scripts/vetting.py draw                       # writes vetting/june_reel.flac and its Raven table
    python scripts/vetting.py count                      # his answers, counted
    python scripts/vetting.py again                      # a second look at the sounds he was unsure about, with more around them

59 sounds in one file: 52 June detections that nobody marked, drawn at random within three score bands, and 7 random
moments where the detector heard nothing. The first ten minutes and the retrieval (people talking) are left out.
The rule for counting was fixed here before anyone listened. How notes are read is in the tool's rate.py, which draws the
same kind of test for any other results folder.
"""
import sys

import soundfile as sf

from common import *
from pictures import DUGONG, SR, cut
from repeats import as_calls
from rate import answers, rows as table_rows, understood, verdict

OUT = HERE / "vetting"
REEL, TABLE, KEY = OUT / "june_reel.flac", OUT / "june_reel.Table.1.selections.txt", OUT / "key_open_only_after_listening.json"
MINE = OUT / "june_reel.Table.1.selections_ABEL.txt"
AGAIN, AGAIN_TABLE = OUT / "june_second_look.flac", OUT / "june_second_look.Table.1.selections.txt"
BANDS = (("sure", 0.79, 99.0, 12), ("likely", -1.0, 0.79, 18), ("doubtful", -2.7, -1.0, 22))
FIRST, LAST = "D1_180626/20260618_080058.flac", "D1_180626/20260622_100000.flac"
handled = lambda rec, t: (rec == FIRST and t < 600) or (rec == LAST and t >= 1500)
MARKED_ARE_REAL = 0.95                                                # your April ratings: 93-96% of detections on a mark are clear calls
PAD, GAP = 1.2, 0.6


def population():
    d, refs = june(), marks("june")
    lead, span, _, _ = as_calls(d, np.flatnonzero(d["score"] >= d["cut"]), first_version=True)
    keep = [n for n, i in enumerate(lead) if not handled(d["rec"][i], span[n][0])]
    marked = [n for n in keep if any(a < span[n][1] + 0.25 and b > span[n][0] - 0.25 for a, b, *_ in refs.get(d["rec"][lead[n]], []))]
    free = sorted(set(keep) - set(marked))
    return d, lead, span, marked, free


def draw():
    for p in OUT.glob(TABLE.stem + "*.txt") if KEY.exists() else ():  # without a key, the same test comes out again
        if any(r["Notes"] for r in table_rows(p)):
            sys.exit(f"{p.name} already holds verdicts. Drawing again would replace the key they belong to.")
    rng = np.random.default_rng(20261227)
    d, lead, span, marked, free = population()
    items, size = [], {}
    for name, lo, hi, n in BANDS:
        ids = [i for i in free if lo <= d["score"][lead[i]] < hi]
        size[name] = len(ids)
        for i in rng.choice(ids, n, replace=False):
            j = lead[i]
            items.append(dict(kind=name, recording=str(d["rec"][j]), start=float(span[i][0]), end=float(span[i][1]), low=float(d["low"][j]), high=float(d["high"][j]), score=float(d["score"][j])))
    busy = sorted({str(d["rec"][lead[i]]) for i in free})
    while sum(q["kind"] == "blank" for q in items) < 7:
        r, t = busy[rng.integers(len(busy))], float(rng.uniform(5, 2990))
        if (DUGONG / r).stat().st_size > 1e8 and not handled(r, t) and not ((d["rec"] == r) & (d["start"] < t + 3) & (d["end"] > t - 3)).any() and not any(a < t + 3 and b > t - 3 for a, b, *_ in marks("june").get(r, [])):
            items.append(dict(kind="blank", recording=r, start=t, end=t + 0.12, low=2800.0, high=4400.0, score=None))
    rng.shuffle(items)
    sound, rows, at = [], [], 0.0
    for n, q in enumerate(items, 1):
        x, t0 = cut(DUGONG / q["recording"], q["start"] - PAD, q["end"] + PAD)
        x = np.tanh(x * 0.2 / (np.percentile(np.abs(x), 99) + 1e-9) / 0.8) * 0.8
        a = at + q["start"] - t0
        rows.append([n, "Spectrogram 1", 1, f"{a - 0.02:.4f}", f"{a + q['end'] - q['start'] + 0.02:.4f}", f"{max(0, q['low'] - 200):.0f}", f"{q['high'] + 200:.0f}", REEL.name, ""])
        q["number"] = n
        sound += [x.astype(np.float32), np.zeros(int(GAP * SR), np.float32)]
        at += len(x) / SR + int(GAP * SR) / SR
    OUT.mkdir(exist_ok=True)
    sf.write(REEL, np.concatenate(sound), SR, subtype="PCM_16")
    with TABLE.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)", "High Freq (Hz)", "Begin File", "Notes"])
        w.writerows(rows)
    KEY.write_text(json.dumps(dict(marked=len(marked), bands=size, items=items), indent=1))
    print(f"{len(items)} sounds, {at / 60:.1f} minutes. Stands for {len(marked)} detections on a mark and {size} without one.")


def again(around=5.0):
    """The unsure sounds once more, in the order of the first test: five seconds before and after, without the rumble below 300 Hz."""
    import rate
    if AGAIN_TABLE.exists() and any(r["Notes"] for r in table_rows(AGAIN_TABLE)):
        sys.exit(f"{AGAIN_TABLE.name} already holds answers.")
    notes, items = answers(TABLE, MINE)[0], json.loads(KEY.read_text())["items"]
    sound, table, at = [], [], 0.0
    for q in sorted((q for q in items if verdict(notes[q["number"]]) == 0.5), key=lambda q: q["number"]):
        x, t0 = rate.cut(DUGONG / q["recording"], q["start"] - around, q["end"] + around)
        x = np.tanh(x * 0.2 / (np.percentile(np.abs(x), 99) + 1e-9) / 0.8) * 0.8
        a = at + q["start"] - t0
        table.append([q["number"], "Spectrogram 1", 1, f"{a - 0.02:.4f}", f"{a + q['end'] - q['start'] + 0.02:.4f}", f"{max(0, q['low'] - 200):.0f}", f"{q['high'] + 200:.0f}", AGAIN.name, ""])
        sound += [x.astype(np.float32), np.zeros(int(GAP * SR), np.float32)]
        at += (len(x) + int(GAP * SR)) / SR
    sf.write(AGAIN, np.concatenate(sound), SR, subtype="PCM_16")
    with AGAIN_TABLE.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)", "High Freq (Hz)", "Begin File", "Notes"])
        w.writerows(table)
    print(f"{len(table)} sounds, {at / 60:.1f} minutes: {AGAIN}")


def final_notes(first=MINE):
    """{number: note} after the first test, with the answers of the second look put in where there are any. Also how many those are."""
    notes = answers(TABLE, first)[0]
    second = answers(AGAIN_TABLE, AGAIN_TABLE)[0] if AGAIN_TABLE.exists() else {}
    second = {k: v for k, v in second.items() if v}
    return {**notes, **second}, len(second)


def count(table=MINE):
    notes, added = answers(TABLE, table)
    print("understood as:", understood(notes.values()))
    print("rows you added:", [(round(r["start"], 2), r["Notes"]) for r in added])
    out = tally(notes)
    print(json.dumps(out, indent=1))
    better, n = final_notes(table)
    if n:
        print(f"\nafter the second look at {n} sounds:", understood(better.values()))
        print(json.dumps(tally(better), indent=1))
    return out


def tally(notes):
    key = json.loads(KEY.read_text())
    said = {k: verdict(v) for k, v in notes.items()}
    empty = [q["number"] for q in key["items"] if said.get(q["number"]) is None]
    if empty:
        sys.exit(f"no verdict yet for: {empty}")
    v = {name: np.array([said[q["number"]] for q in key["items"] if q["kind"] == name]) for name in (*key["bands"], "blank")}
    total = key["marked"] + sum(key["bands"].values())
    share = lambda f: (key["marked"] * MARKED_ARE_REAL + sum(n * f(v[k]) for k, n in key["bands"].items())) / total
    rng = np.random.default_rng(0)
    b = [share(lambda x: rng.choice(x, len(x)).mean()) for _ in range(5000)]
    lo, hi = np.percentile(b, [5, 95])
    return dict(real_calls=round(share(np.mean), 3), low90=round(lo, 3), high90=round(hi, 3), unsure_as_no=round(share(lambda x: (x == 1).mean()), 3), unsure_as_yes=round(share(lambda x: (x > 0).mean()), 3),
                by_band={k: f"{(v[k] == 1).sum()} yes, {(v[k] == 0.5).sum()} unsure, {(v[k] == 0).sum()} no" for k in v}, calls_heard_where_the_detector_heard_nothing=int((v["blank"] == 1).sum()))


if __name__ == "__main__":
    draw() if sys.argv[1] == "draw" else again() if sys.argv[1] == "again" else count(*sys.argv[2:])
