#!/usr/bin/env python3
"""Example-case figure (spec 7.2): audio of one short stretch with every labelling below it.

    python3 -I plot_case.py --t0 451.2 --t1 451.8 [--name burst_vs_echo] [--channel 5]
    python3 -I plot_case.py --all      # every case listed under "cases" in config.json (spec 7.2, section 13)

Top: ch5 (default) spectrogram after a 5 kHz high-pass, then its waveform. Below: one row per run (train clicks
coloured by the consensus train of the event they belong to, black if their event is not in a consensus train, with
the run's own train number written above them so its own splits and merges show; false detections as small grey
ticks), then the consensus (representative detections), Eszter's segments and the
user's ranges (review/user_labels_*.txt, when present). Output: cases/case_<name or t0-t1>.png.
Reads data/train_clicks.csv, events.csv, event_members.csv, eszter_segments.csv; no scipy (FFT high-pass).
"""
import argparse, glob, os, re, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import soundfile as sf  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import GREY, data_path, load_config, ordered_runs, out_dir, paths, read_detection_times  # noqa: E402

# Consensus-train colours in order of first appearance in the window (reference palette slots 1-8, never cycled;
# a 9th or later train in the same window is drawn dark grey and named "other" in the legend).
TRAIN_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
OTHER = "#555555"
TEXT2 = "#666666"
NO_TRAIN = "#000000"


def settings():
    c = {"highpass_hz": 5000, "nfft": "auto", "fmax_khz": 96, "pad_s": 0.0, "label_every_max": 40}
    c.update(load_config().get("plot_case", {}))
    return c


def read_audio(t0, t1, channel):
    path = data_path(paths()["audio"])
    fs = sf.info(path).samplerate
    x, fs = sf.read(path, start=int(round(t0 * fs)), stop=int(round(t1 * fs)), always_2d=True)
    return x[:, channel - 1], fs


def highpass(x, fs, fc):
    """FFT high-pass with a 1 kHz cosine taper (no scipy)."""
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1 / fs)
    g = np.clip((f - (fc - 1000)) / 1000, 0, 1)
    g = 0.5 - 0.5 * np.cos(np.pi * g)
    return np.fft.irfft(X * g, n=len(x))


def read_audacity_ranges(path):
    rows = []
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[0] != "\\":
                rows.append((float(p[0]), float(p[1]), p[2]))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--t0", type=float)
    ap.add_argument("--t1", type=float)
    ap.add_argument("--name", default="")
    ap.add_argument("--channel", type=int, default=5)
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args()
    if a.all:
        for case in load_config().get("cases", []):
            plot(case["t0"], case["t1"], case["name"], a.channel, case.get("what", ""))
    elif a.t0 is None or a.t1 is None:
        ap.error("give --t0 and --t1, or --all")
    else:
        plot(a.t0, a.t1, a.name, a.channel)


def plot(t0, t1, name="", channel=5, what=""):
    c = settings()
    d = out_dir("data")

    tdet = read_detection_times()
    in_win = np.flatnonzero((tdet >= t0) & (tdet <= t1)) + 1  # idx is 1-based (line number in the detection file)
    tc = pd.read_csv(os.path.join(d, "train_clicks.csv"))
    tc = tc[(tc["t"] >= t0) & (tc["t"] <= t1)]
    runs = ordered_runs(r for r in tc["run"].unique() if r != "consensus") or ordered_runs(paths()["runs"])

    # consensus train of each (run, idx) through the events
    ev_path, mem_path = os.path.join(d, "events.csv"), os.path.join(d, "event_members.csv")
    ctrain, cons = {}, pd.DataFrame(columns=["t", "train", "votes"])
    if os.path.exists(ev_path) and os.path.exists(mem_path):
        ev = pd.read_csv(ev_path, keep_default_na=False)
        ev = ev[(ev["t_median"] >= t0 - 0.01) & (ev["t_median"] <= t1 + 0.01)]
        mem = pd.read_csv(mem_path)
        mem = mem[mem["event_id"].isin(ev["event_id"])].merge(ev[["event_id", "consensus_train"]], on="event_id")
        ctrain = {(r, i): str(ct) for r, i, ct in zip(mem["run"], mem["idx"], mem["consensus_train"])}
        ce = ev[ev["consensus_train"].astype(str) != ""]
        cons = pd.DataFrame({"t": tdet[ce["rep_idx"].to_numpy(int) - 1], "train": ce["consensus_train"].astype(str),
                             "votes": ce["votes"]})
    order = list(dict.fromkeys(sorted(cons["train"], key=lambda s: cons.loc[cons["train"] == s, "t"].min())))
    color = {tr: (TRAIN_COLORS[k] if k < len(TRAIN_COLORS) else OTHER) for k, tr in enumerate(order)}

    seg = None
    sp = os.path.join(d, "eszter_segments.csv")
    if os.path.exists(sp):
        seg = pd.read_csv(sp, keep_default_na=False)
        seg = seg[(seg["end"] >= t0) & (seg["start"] <= t1) & (seg["is_note"].astype(str) == "False")]
    user = []  # the user's exported labels: association points (spec 14) and any ranges
    for pat in ("user_assoc_*.txt", "user_labels_*.txt"):
        for f in sorted(glob.glob(os.path.join(out_dir("review"), pat))):
            user += [r for r in read_audacity_ranges(f) if r[1] >= t0 and r[0] <= t1]

    x, fs = read_audio(t0 - c["pad_s"], t1 + c["pad_s"], channel)
    xh = highpass(x, fs, c["highpass_hz"])
    tt = t0 - c["pad_s"] + np.arange(len(xh)) / fs

    rows = runs + ["consensus", "Eszter", "user"]
    fig = plt.figure(figsize=(12, 3.2 + 0.5 * len(rows)))
    gs = fig.add_gridspec(3, 1, height_ratios=[2.2, 1.0, 0.5 * len(rows)], hspace=0.08)
    ax_width_in = 12 * 0.78  # approximate plot width, for spacing the train-number labels
    ax_s = fig.add_subplot(gs[0])
    ax_w = fig.add_subplot(gs[1], sharex=ax_s)
    ax_l = fig.add_subplot(gs[2], sharex=ax_s)
    dur = t1 - t0
    nfft = c["nfft"] if c["nfft"] != "auto" else (64 if dur <= 0.1 else 128 if dur <= 0.5 else 256)
    spec, _, _, im = ax_s.specgram(xh, NFFT=nfft, Fs=fs, noverlap=nfft * 7 // 8, xextent=(tt[0], tt[-1]),
                                   cmap="Greys", scale="dB", mode="psd")
    db = 10 * np.log10(spec[spec > 0])
    im.set_clim(*np.percentile(db, [50, 99.9]))  # noise floor light, clicks dark
    ax_s.set_ylim(c["highpass_hz"], c["fmax_khz"] * 1e3)
    ax_s.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e3:g}"))
    ax_s.set_ylabel("kHz")
    ax_s.grid(False)
    title = (f"{name + ': ' if name else ''}{t0:.3f}-{t1:.3f} s, ch{channel}, high-pass {c['highpass_hz'] / 1e3:g} kHz, "
             f"FFT {nfft}")
    ax_s.set_title(title + (f"\n{what}" if what else ""), loc="left", fontsize=10)
    ax_w.plot(tt, xh, color="#333333", lw=0.5)
    ax_w.set_ylabel("ch%d" % channel)
    ax_w.grid(False)
    for ax in (ax_s, ax_w, ax_l):
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter(useOffset=False))
    for ax in (ax_s, ax_w):
        plt.setp(ax.get_xticklabels(), visible=False)

    ax = ax_l
    ax.grid(False)
    n = len(rows)
    ypos = {r: n - 1 - k for k, r in enumerate(rows)}
    for r in runs:
        y = ypos[r]
        mine = tc[tc["run"] == r]
        false_idx = np.setdiff1d(in_win, mine["idx"].to_numpy())
        ax.vlines(tdet[false_idx - 1], y - 0.12, y + 0.12, color=GREY, lw=0.6)
        cols = [color.get(ctrain.get((r, i), ""), NO_TRAIN) for i in mine["idx"]]
        ax.vlines(mine["t"], y - 0.3, y + 0.3, color=cols, lw=1.2)
        # the run's own train numbers, so its own splits and merges are visible: on every tick when the row has
        # <= label_every_max ticks, otherwise where the run's train changes along time
        mine = mine.sort_values("t")
        own = [f"t{int(m.group(1))}" if (m := re.search(r"(\d+)$", str(tr))) else str(tr) for tr in mine["train"]]
        every = len(mine) <= c["label_every_max"]
        last = [-np.inf, -np.inf]  # right edge of the last label on each of two text levels
        for k, (ti, lab) in enumerate(zip(mine["t"], own)):
            if not (every or k == 0 or lab != own[k - 1]):
                continue
            half = len(lab) * 5 * 0.6 / 72 / ax_width_in * (t1 - t0) / 2  # half the label width in seconds
            for lev, yl in enumerate((y + 0.32, y + 0.52)):
                if ti - half > last[lev]:
                    ax.text(ti, yl, lab, fontsize=5, ha="center", va="bottom", color=TEXT2, clip_on=True)
                    last[lev] = ti + half
                    break
    y = ypos["consensus"]
    if len(cons):
        ax.vlines(cons["t"], y - 0.38, y + 0.38, color=[color[t] for t in cons["train"]], lw=1.2)
    y = ypos["Eszter"]
    if seg is not None:
        for s in seg.itertuples():
            ax.fill_between([max(s.start, t0), min(s.end, t1)], y - 0.35, y + 0.35, color="#6a4ce2", alpha=0.25,
                            lw=0)
            ax.text(max(s.start, t0), y, f" {s.raw_label}", fontsize=7, va="center", ha="left", clip_on=True)
    y = ypos["user"]
    for s0, s1, lab in user:
        if s1 - s0 < 1e-6:  # a marked click: tick with its letter
            ax.vlines(s0, y - 0.3, y + 0.3, color="#f2a600", lw=1.2)
            ax.text(s0, y + 0.32, lab, fontsize=5, ha="center", va="bottom", color=TEXT2, clip_on=True)
        else:
            ax.fill_between([max(s0, t0), min(s1, t1)], y - 0.35, y + 0.35, color="#f2a600", alpha=0.35, lw=0)
            ax.text(max(s0, t0), y, f" {lab}", fontsize=7, va="center", ha="left", clip_on=True)
    ax.set_yticks([ypos[r] for r in rows], rows)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(t0, t1)
    ax.set_xlabel("time in the combined recording (s)")
    handles = [matplotlib.lines.Line2D([], [], color=color[tr], lw=2, label=tr) for tr in order[:len(TRAIN_COLORS)]]
    if len(order) > len(TRAIN_COLORS):
        handles.append(matplotlib.lines.Line2D([], [], color=OTHER, lw=2, label="other"))
    handles += [matplotlib.lines.Line2D([], [], color=NO_TRAIN, lw=2, label="not in a consensus train"),
                matplotlib.lines.Line2D([], [], color=GREY, lw=1, label="false (run)")]
    ax.legend(handles=handles, fontsize=7, ncol=min(len(handles), 6), loc="upper center",
              bbox_to_anchor=(0.5, -0.32), frameon=False, title="consensus train",
              title_fontsize=7)
    stem = name or f"{t0:.3f}-{t1:.3f}"
    p = os.path.join(out_dir("cases"), f"case_{stem}.png")
    fig.savefig(p, dpi=150, bbox_inches="tight")
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
