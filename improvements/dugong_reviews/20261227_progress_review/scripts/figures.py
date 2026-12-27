"""The charts in REVIEW.md and PLAN.md, drawn from data/. The examples figure needs the recordings.

    python scripts/figures.py [progress ratings loud diary sounds]
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from common import *

BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#b9b9b9"                 # checked for colour blindness as a pair, gray for context
INK, SOFT, GRID = "#191919", "#666666", "#e7e7e7"
RAMP = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": GRID,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white", "axes.axisbelow": True})
FIG = HERE / "figures"

# marked calls of April matched one to one in the best 1,233 detections, as reported by each round
ROUNDS = [("1 Dec", "Neural network on boxes", 152, 0), ("3 Dec", "+ measured tone features", 330, 0), ("3 Dec", "+ neighbouring detections", 345, 0), ("4 Dec", "Second network checks each box", 285, 0),
          ("9 Dec", "Same, with 37 corrected marks", 268, 0), ("10 Dec", "Trill pieces assembled", 330, 0), ("10 Dec", "Ranked by contour shape", 384, 0), ("11 Dec", "Released few-example model", 29, 0),
          ("12 Dec", "Trained on added calls (pairs)", 135, 0), ("12 Dec", "Search near other alerts", 436, 0), ("12 Dec", "New: learns from synthetic calls", 549, 1), ("12 Dec", "+ existing marks name the calls", 652, 1),
          ("13 Dec", "+ unmarked is unknown (= the tool)", 700, 1), ("14 Dec", "+ chirps and trills ranked apart", 705, 1)]


def read(name):
    with (DATA / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def head(fig, title, sub, x=0.012):
    fig.text(x, 0.975, title, fontsize=12.5, fontweight="bold", va="top")
    fig.text(x, 0.975 - 0.27 / fig.get_figheight(), sub, fontsize=9.5, color=SOFT, va="top")


def progress():
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    fig.subplots_adjust(left=0.42, right=0.96, top=0.85, bottom=0.03)
    for i, (day, label, v, new) in enumerate(ROUNDS):
        ax.barh(i, v, 0.62, color=BLUE if new else GRAY)
        ax.text(v + 10, i, f"{v}", va="center", fontsize=9.5)
        ax.text(-0.012, i, label, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=9.5)
        ax.text(-0.76, i, day, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9, color=SOFT)
    ax.set_ylim(len(ROUNDS) - 0.4, -0.6)
    ax.set_xlim(0, 800)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["bottom"].set_visible(False)
    head(fig, "The jump came from changing what the detector learns from", "Marked calls (of 1,074) among the best 1,233 detections in April. Gray: scores boxes. Blue: follows tones.")
    fig.savefig(FIG / "progress.png", dpi=130)


def ratings():
    rows = [r for r in read("ratings_by_rank.tsv") if r["detector"] == "packaged"]
    fig, ax = plt.subplots(figsize=(7.6, 4.1))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.76, bottom=0.17)
    for i, r in enumerate(rows):
        p, lo, hi, m = (100 * float(r[k]) for k in ("clear_call", "low90", "high90", "has_a_mark"))
        ax.bar(i - 0.17, m, 0.30, color=GRAY)
        ax.bar(i + 0.17, p, 0.30, color=BLUE)
        ax.plot([i + 0.17] * 2, [lo, hi], color=INK, lw=1.1)
        ax.text(i - 0.17, m + 1.5, f"{m:.0f}", ha="center", fontsize=9.5)
        ax.text(i + 0.33, p + 1.5, f"{p:.0f}", ha="left", fontsize=9.5)
    ax.set_xticks(range(len(rows)), ["best 600", "601 to 1,233", "1,234 to 1,850", "1,851 to 2,466", "2,467 to 2,959"])
    ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    ax.set_ylim(0, 106)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(length=0)
    ax.set_xlabel("detections in order of score, April")
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=GRAY), plt.Rectangle((0, 0), 1, 1, color=BLUE)], labels=["has a mark by the annotator", "a clear call by your ear (line: 90% interval)"], loc="upper left", bbox_to_anchor=(0.005, 0.865), ncol=2, frameon=False, fontsize=9.5, handlelength=1, handleheight=0.9)
    head(fig, "Most 'false alarms' at the top of the list are real calls", "Share of detections, packaged detector, dates it never learned from")
    fig.savefig(FIG / "ratings.png", dpi=130)


def loud():
    rows, level = read("how_loud.tsv"), json.loads((DATA / "level_of_marked_june_calls.json").read_text())
    fig, axs = plt.subplots(1, 2, figsize=(8.8, 4.5), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.69, bottom=0.13, wspace=0.08)
    for ax, kind in zip(axs, KINDS):
        g = lambda where, k: ([int(r["level_db"]) for r in rows if r["call"] == kind and r["where"] == where], [100 * float(r[k]) for r in rows if r["call"] == kind and r["where"] == where])
        for (x, y), c in ((g("alone", "heard"), GRAY), (g("in a run", "listed"), BLUE), (g("alone", "listed"), ORANGE)):
            ax.plot(x, y, color=c, lw=2, marker="o", ms=5.5, mec="white", mew=1)
        quiet, _, mid, _, _ = level[kind]
        for v in (quiet, mid):
            ax.axvline(v, color=SOFT, lw=1.2, ls=(0, (6, 4)), zorder=0)
        ax.set_title(f"{kind}s", loc="left", fontsize=11, fontweight="bold", pad=20)
        ax.text(quiet, 103, f"5%: {quiet:.0f} dB", ha="center", fontsize=8.5, color=SOFT)
        ax.text(mid, 103, f"half: {mid:.0f} dB", ha="center", fontsize=8.5, color=SOFT)
        ax.set_xlim(3.5, 19.6)
        ax.set_ylim(0, 101)
        ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(length=0)
        ax.set_xlabel("loudness above the background, dB")
    fig.legend(handles=[plt.Line2D([], [], color=c, lw=2, marker="o", ms=5.5) for c in (GRAY, BLUE, ORANGE)], labels=["heard", "listed, in a run of calls", "listed, on its own"], loc="upper left", bbox_to_anchor=(0.003, 0.885), ncol=3, frameon=False, fontsize=9.5)
    head(fig, "Weak lone calls are heard but not listed", "Known June calls added to quiet recordings at set levels. Dashed: how loud the marked calls of June were.")
    fig.savefig(FIG / "how_loud.png", dpi=130)


def diary():
    """Real calls per recording: each listed call counts with its chance of being real, learned from your April ratings."""
    from sklearn.linear_model import LogisticRegression
    import data
    from repeats import as_calls
    from vetting import handled
    d, u = april("april_b"), june()
    q = d["code"] != ""
    q &= d["code"] != "U"
    m = LogisticRegression(C=1e6).fit(d["score"][q][:, None], d["code"][q] == "C", sample_weight=d["weight"][q])
    total = defaultdict(float)
    for e, rows in ((d, top(d, 2959)), (u, np.flatnonzero(u["score"] >= u["cut"]))):
        lead, span, _, _ = as_calls(e, rows)
        p = m.predict_proba(e["score"][lead][:, None])[:, 1]
        for i, s, v in zip(lead, span, p):
            if not handled(e["rec"][i], s[0]):
                total[str(e["rec"][i])] += v
    names = sorted(data.inventory()) + sorted("D1_180626/" + p.name for p in (recordings() / "D1_180626").glob("*.flac"))
    save("calls_by_hour.tsv", [dict(recording=k, real_calls_estimated=round(total[k], 1)) for k in names])
    hour = lambda k: int(k.split("/")[1][9:11])
    for tag, part in (("April", "0426"), ("June", "0626")):
        a, b = ([total[k] for k in names if part in k and (7 <= hour(k) < 12) == v] for v in (True, False))
        print(f"{tag}: about {sum(a) + sum(b):.0f} real calls. Per recording {np.mean(a):.1f} between 07h and 12h ({len(a)} recordings), {np.mean(b):.1f} at other hours ({len(b)})")
    days = sorted({k.split("/")[1][:8] for k in names})
    grid = np.full((len(days), 24), np.nan)
    for k in names:
        f = k.split("/")[1]
        grid[days.index(f[:8]), int(f[9:11])] = np.nan_to_num(grid[days.index(f[:8]), int(f[9:11])]) + total[k]
    fig, ax = plt.subplots(figsize=(8.8, 4.3))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.80, bottom=0.11)
    y = [i + (0.5 if day[4:6] == "06" else 0) for i, day in enumerate(days)]
    for i, day in enumerate(days):
        for h in range(24):
            v = grid[i, h]
            if not np.isnan(v):
                ax.add_patch(plt.Rectangle((h + 0.03, y[i] - 0.45), 0.94, 0.9, color="#f1f1f1" if v < 1 else RAMP(min(1.0, np.log10(v) / 2.6))))
                if v >= 1:
                    ax.text(h + 0.5, y[i], f"{v:.0f}", ha="center", va="center", fontsize=8, color="white" if v > 18 else INK)
    ax.set_xlim(0, 24)
    ax.set_ylim(y[-1] + 0.6, -0.6)
    ax.set_xticks(np.arange(0, 24, 3) + 0.5, [f"{h:02d}h" for h in range(0, 24, 3)])
    ax.set_yticks(y, [f"{int(day[6:])} {'Apr' if day[4:6] == '04' else 'Jun'}" for day in days])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    head(fig, "Calls come in short bursts, and rarely in the morning", "Estimated real calls in each 50-minute recording. Light gray: recorded, fewer than one. White: not recorded.")
    fig.savefig(FIG / "calling_diary.png", dpi=130)


def sounds():
    import examples as E
    from pictures import HEARD, MARK, OLD
    pick = ["01_chirp", "03_trill", "05_unmarked_chirp", "08_faint", "09_old_snap", "10_old_pieces", "13_dolphins", "14_grunts", "16_missed"]
    names = ["Clear chirps", "A long trill", "Real chirps nobody had marked", "You called it clear: audible, hardly visible", "Old mistake: snap taken for a chirp", "Old mistake: one trill, 89 entries", "Today: dolphin whistles listed as chirps", "Today: repeated grunts listed as trills", "Missed: a faint trill among snaps"]
    fig, axs = plt.subplots(3, 3, figsize=(12.6, 8.2))
    for ax, name, title in zip(axs.flat, pick, names):
        E.picture(ax, next(s for s in E.SET if s[0] == name), title=False)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.tick_params(labelsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("pitch, kHz")
    for ax in axs[-1]:
        ax.set_xlabel("seconds")
    fig.subplots_adjust(left=0.045, right=0.99, top=0.915, bottom=0.055, hspace=0.32, wspace=0.12)
    hs = [plt.Line2D([], [], color=c, ls=s, lw=1.8, label=t) for c, s, t in ((MARK, "--", "marked by the annotator"), (HEARD, "-", "listed by the current tool"), (OLD, "-", "listed by an earlier detector"))]
    fig.legend(handles=hs, loc="upper right", ncol=3, fontsize=9, facecolor="#2a1a3a", labelcolor="white", framealpha=1, edgecolor="none")
    fig.text(0.008, 0.982, "Typical sounds", fontsize=13, fontweight="bold", va="top")
    fig.savefig(FIG / "typical_sounds.png", dpi=105)


if __name__ == "__main__":
    for f in sys.argv[1:] or ("progress", "ratings", "loud", "diary", "sounds"):
        globals()[f]()
        print(f)
