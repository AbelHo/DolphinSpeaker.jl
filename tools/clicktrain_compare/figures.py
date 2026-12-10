#!/usr/bin/env python3
"""Figures 1-10 of spec 7.1 (figure 10: association listening set, spec 14.3, once the user's marks exist), PNG, one per item, consistent run colours.

    python3 -I figures.py            # every figure whose input tables exist
    python3 -I figures.py 3 5        # only figures 3 and 5

Inputs: data/*.csv written by compare_core.py (lead1), summary.py, strata.py and eszter.py. A figure whose input is
missing is skipped with a message, not an error. Output: figures/figNN_<name>.png.
"""
import os, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (GREY, INTERVAL_CLASSES, LEVEL_BINS, RUN_COLORS, RUN_MARKERS, TAG_GROUP_ORDER,  # noqa: E402
                    core, load_config, ordered_runs, out_dir)

TEXT = "#191919"
TEXT2 = "#666666"
GROUP_COLORS = {"echo_like": "#008a17", "noise_like": "#6a4ce2", "isolated_like": "#ec4647", "untagged": GREY,
                "other": "#cccccc"}
CATEGORY_COLORS = {"weak_train": "#ec4647", "burst_vs_echo": "#008a17", "split_merge": "#6a4ce2",
                   "two_animals": "#f2a600"}
VOTE_COLORS = ["#d6e6f9", "#9cc3ef", "#5a9be4", "#257de0", "#164d8c"]  # one hue, light -> dark (votes 1..5)

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.edgecolor": "#bbbbbb",
    "axes.labelcolor": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#eeeeee", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "figure.dpi": 110, "savefig.dpi": 150,
    "savefig.bbox": "tight", "lines.linewidth": 2})


def cfg():
    c = {"tmax_main_ms": 6, "consensus_min_votes": 3, "timeline_bin_s": 5.0, "eszter_margin_s": 0.5}
    c.update({k: core()[k] for k in ("tmax_main_ms", "consensus_min_votes") if k in core()})
    c.update(load_config().get("figures", {}))
    return c


def data(name):
    p = os.path.join(out_dir("data"), name)
    return pd.read_csv(p, keep_default_na=False, na_values=[""]) if os.path.exists(p) else None


def save(fig, name):
    p = os.path.join(out_dir("figures"), name)
    fig.savefig(p)
    plt.close(fig)
    print(f"  wrote {p}")


def caption(fig, text):
    fig.text(0.0, -0.02, text, ha="left", va="top", fontsize=8, color=TEXT2, wrap=True)


def heatmap(ax, M, labels, fmt="{:.2f}", vmin=None, vmax=None, cmap="Blues", title=""):
    im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(len(labels)), labels, rotation=30, ha="right")
    ax.set_yticks(range(len(labels)), labels)
    ax.grid(False)
    lo, hi = np.nanmin(M) if vmin is None else vmin, np.nanmax(M) if vmax is None else vmax
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                frac = (M[i, j] - lo) / (hi - lo) if hi > lo else 0
                ax.text(j, i, fmt.format(M[i, j]), ha="center", va="center", fontsize=8,
                        color="white" if frac > 0.6 else TEXT)
    ax.set_title(title)
    return im


def pair_matrix(df, col, runs, symmetric):
    M = np.full((len(runs), len(runs)), np.nan)
    pos = {r: i for i, r in enumerate(runs)}
    for r in df.itertuples():
        x, y = getattr(r, "run_x"), getattr(r, "run_y")
        if x in pos and y in pos:
            M[pos[x], pos[y]] = getattr(r, col)
            if symmetric and not np.isfinite(M[pos[y], pos[x]]):
                M[pos[y], pos[x]] = getattr(r, col)
    return M


# ---------------------------------------------------------------- figure 1
def fig1():
    s = data("runs_summary.csv")
    if s is None:
        return print("fig1: no runs_summary.csv (run summary.py)")
    runs = ordered_runs(s["run"])
    s = s.set_index("run").loc[runs]
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4))
    x = np.arange(len(runs))
    for ax, col, title in ((axs[0], "trains", "Trains"), (axs[1], "train_clicks", "Detections in trains")):
        ax.bar(x, s[col], color=[RUN_COLORS.get(r, GREY) for r in runs], width=0.7)
        for i, v in enumerate(s[col]):
            ax.text(i, v, f"{v:,.0f}", ha="center", va="bottom", fontsize=8, color=TEXT)
        ax.set_xticks(x, runs)
        ax.set_title(title)
    bottom = np.zeros(len(runs))
    names = {"untagged": "untagged", "other": "other (consensus: minority / short)"}
    for g in TAG_GROUP_ORDER:
        c = next((k for k in (f"false_{g}", f"false_{g.replace('_', '-')}") if k in s), None)
        if c is None or not s[c].sum():
            continue
        axs[2].bar(x, s[c], bottom=bottom, color=GROUP_COLORS[g], width=0.7,
                   label=names.get(g, g.replace("_", "-")), edgecolor="white", linewidth=1)
        bottom += s[c].to_numpy()
    axs[2].set_xticks(x, runs)
    axs[2].set_title("False detections by tag group")
    axs[2].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    for ax in axs:
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.suptitle("Per-run totals (135,200 detections)", x=0.0, ha="left")
    fig.tight_layout()
    save(fig, "fig01_runs_overview.png")


# ---------------------------------------------------------------- figure 2
def fig2():
    tc = data("train_clicks.csv")
    if tc is None:
        return print("fig2: no train_clicks.csv")
    tc = tc.sort_values(["run", "train", "t"])
    tc["gap_ms"] = tc.groupby(["run", "train"])["t"].diff() * 1e3
    size = tc.groupby(["run", "train"]).size()
    med = tc.groupby(["run", "train"])["gap_ms"].median().dropna()
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    for r in ordered_runs(tc["run"]):
        for ax, v in ((axs[0], size.loc[r]), (axs[1], med.loc[r] if r in med.index.get_level_values(0) else [])):
            v = np.sort(np.asarray(v, float))
            if len(v):
                ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=RUN_COLORS.get(r, GREY),
                        label=f"{r} (n={len(v):,})", lw=1.6)
    axs[0].set(xscale="log", xlabel="clicks per train", ylabel="share of trains (ECDF)", title="Train size")
    axs[1].set(xscale="log", xlabel="median gap inside the train (ms)", title="Median train interval")
    axs[1].legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    save(fig, "fig02_train_size_interval_ecdf.png")


# ---------------------------------------------------------------- figure 3
def fig3():
    pc = data("pairwise_click.csv")
    if pc is None:
        return print("fig3: no pairwise_click.csv")
    tm = cfg()["tmax_main_ms"]
    runs = ordered_runs(list(pc["run_x"]) + list(pc["run_y"]))
    main = pc[pc["tmax_ms"] == tm]
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.9), gridspec_kw={"width_ratios": [1, 1, 1.2]})
    heatmap(axs[0], pair_matrix(main, "F1", runs, True), runs, vmin=0, vmax=1,
            title=f"Click F1, matched within {tm:g} ms")
    heatmap(axs[1], pair_matrix(main, "kappa_strict", runs, True), runs, vmin=0, vmax=1,
            title="Strict detection-level kappa (no tolerance)")
    ends = []
    rr = [r for r in runs if r != "consensus"]
    pairs = [(x, y) for i, x in enumerate(rr) for y in rr[i + 1:]]  # the 10 unordered run pairs
    alpha = data("pairwise_click_alpha.csv")
    tms = sorted(pc["tmax_ms"].unique())
    xa = tms[-1] + 1.5  # extra x position: tolerance factor alpha 0.25 at the main T_MAX
    for x, y in pairs:
        g = pc[(pc["run_x"] == x) & (pc["run_y"] == y)].sort_values("tmax_ms")
        if not len(g):
            continue
        axs[2].plot(g["tmax_ms"], g["F1"], color=GREY, lw=1.2, marker="o", ms=4)
        end = [g["F1"].iloc[-1], f"{x}-{y}", g["tmax_ms"].iloc[-1]]
        if alpha is not None:
            a = alpha[(alpha["run_x"] == x) & (alpha["run_y"] == y)]
            if len(a):
                axs[2].plot([a["tmax_ms"].iloc[0], xa], [g.loc[g["tmax_ms"] == a["tmax_ms"].iloc[0], "F1"].iloc[0],
                                                         a["F1"].iloc[0]], color=GREY, lw=1, ls="--")
                axs[2].plot(xa, a["F1"].iloc[0], "o", mfc="white", mec=TEXT2, ms=4)
                end = [a["F1"].iloc[0], f"{x}-{y}", xa]
        ends.append(end)
    ends.sort()
    lo, hi = axs[2].get_ylim()
    gap = (hi - lo) * 0.045  # spread end labels so they never overlap
    for k in range(1, len(ends)):
        ends[k][0] = max(ends[k][0], ends[k - 1][0] + gap)
    for yv, name, xv in ends:
        axs[2].text(xv + 0.15, yv, name, fontsize=7, va="center", color=TEXT2)
    axs[2].set(xlabel="T_MAX (ms); last point: tau factor alpha 0.25 instead of 0.5", ylabel="F1",
               title="F1 against the matching tolerance")
    if alpha is not None and len(alpha):
        axs[2].set_xticks(tms + [xa], [f"{v:g}" for v in tms] + [f"{alpha['tmax_ms'].iloc[0]:g}\nα {alpha['tau_alpha'].iloc[0]:g}"])
    else:
        axs[2].set_xticks(tms)
    fig.tight_layout()
    save(fig, "fig03_pairwise_click.png")


# ---------------------------------------------------------------- figure 4
def fig4():
    tm = cfg()["tmax_main_ms"]
    m = data(f"matches_tmax{tm:g}.csv")
    if m is None:
        return print(f"fig4: no matches_tmax{tm:g}.csv")
    pairs = list(m.groupby(["run_x", "run_y"], sort=False).groups)
    nc = 5
    nr = int(np.ceil(len(pairs) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(13, 2.4 * nr), sharex=True, squeeze=False)
    bins = np.arange(-tm, tm + 0.25, 0.25)
    for ax, (x, y) in zip(axs.flat, pairs):
        g = m[(m["run_x"] == x) & (m["run_y"] == y)]
        same = g["same_detection"].astype(str).str.lower().eq("true")
        ax.hist(g.loc[~same, "dt_ms"], bins=bins, color=RUN_COLORS.get(y, GREY), edgecolor="white", lw=0.5)
        ax.set_title(f"{x} vs {y}: same detection {same.mean():.1%}", fontsize=9)
        ax.axvline(0, color=TEXT2, lw=0.8)
    for ax in axs.flat[len(pairs):]:
        ax.axis("off")
    fig.supxlabel("t_y - t_x (ms), matches on different detections", fontsize=9)
    fig.suptitle(f"Arrival choice: signed time offset of matched clicks that are not the same detection "
                 f"(T_MAX {tm:g} ms)", x=0.0, ha="left")
    fig.tight_layout()
    save(fig, "fig04_dt_hist.png")


# ---------------------------------------------------------------- figure 5
def fig5():
    pl, tmt = data("pairwise_link.csv"), data("train_matches.csv")
    if pl is None or tmt is None:
        return print("fig5: needs pairwise_link.csv and train_matches.csv")
    runs = ordered_runs(list(pl["run_x"]) + list(pl["run_y"]))
    split = tmt.assign(s=tmt["n_split"] >= 2).groupby(["run_x", "run_y"])["s"].sum().reset_index()
    # 'found only by X': matched_frac < 0.1 (lead1: Jaccard punishes cutting the same clicks into more trains)
    frac = "matched_frac" if "matched_frac" in tmt else "jaccard"
    only = tmt.assign(o=tmt[frac] < 0.1).groupby(["run_x", "run_y"])["o"].sum().reset_index()
    ntr = tmt.groupby(["run_x", "run_y"])["train_x"].nunique().reset_index()
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
    heatmap(axs[0], pair_matrix(pl, "agreement", runs, False), runs, vmin=0, vmax=1,
            title="Link agreement: X links kept together in Y")
    heatmap(axs[1], pair_matrix(split, "s", runs, False), runs, fmt="{:.0f}", cmap="Oranges",
            title="X trains split across >= 2 Y trains\n(column Y: Y merges them, read transposed)")
    M = pair_matrix(only, "o", runs, False) / pair_matrix(ntr, "train_x", runs, False)
    heatmap(axs[2], M, runs, fmt="{:.0%}", vmin=0, vmax=1, cmap="Greys",
            title="Share of X trains found only by X\n(< 10 % of its clicks matched in Y)")
    for ax in axs:
        ax.set_ylabel("X (row)")
        ax.set_xlabel("Y (column)")
    fig.tight_layout()
    save(fig, "fig05_links_trains.png")


# ---------------------------------------------------------------- figure 6
def fig6():
    ev = data("events.csv")
    if ev is None:
        return print("fig6: no events.csv")
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"width_ratios": [1, 1.5]})
    vc = ev["votes"].value_counts().reindex(range(1, 6), fill_value=0)
    axs[0].bar(vc.index, vc.values, color=VOTE_COLORS, edgecolor="white", width=0.75)
    for v, n in vc.items():
        axs[0].text(v, n, f"{n:,}", ha="center", va="bottom", fontsize=8)
    axs[0].set(xlabel="runs that call the event a train click (votes)", ylabel="union events",
               title=f"Votes per union event (n={len(ev):,})")
    classes = [c for c in INTERVAL_CLASSES if c in set(ev["interval_class"].astype(str))]
    tab = ev.groupby(["interval_class", "votes"]).size().unstack(fill_value=0).reindex(classes).reindex(
        columns=range(1, 6), fill_value=0)
    share = tab.div(tab.sum(axis=1), axis=0)
    left = np.zeros(len(classes))
    for v in range(1, 6):
        axs[1].barh(range(len(classes)), share[v], left=left, color=VOTE_COLORS[v - 1], edgecolor="white",
                    label=f"{v}")
        left += share[v].to_numpy()
    axs[1].set_yticks(range(len(classes)), [f"{c} ms (n={tab.loc[c].sum():,})" for c in classes])
    axs[1].set(xlabel="share of events", title="Votes by interval class (median local interval)")
    axs[1].legend(title="votes", ncol=5, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    save(fig, "fig06_votes.png")


# ---------------------------------------------------------------- figure 7
def fig7():
    st = data("stratified_vs_consensus.csv")
    if st is None:
        return print("fig7: no stratified_vs_consensus.csv (run strata.py)")
    runs = ordered_runs(st["run"])
    fig, axs = plt.subplots(2, 2, figsize=(11, 6), sharey=True)
    for j, (strat, order) in enumerate((("level", [n for _, _, n in LEVEL_BINS]),
                                        ("interval_class", INTERVAL_CLASSES))):
        sub = st[st["stratifier"] == strat]
        for i, metric in enumerate(("recall", "precision")):
            ax = axs[i, j]
            for k, r in enumerate(runs):
                g = sub[sub["run"] == r].set_index("stratum").reindex(order)
                xpos = np.arange(len(order)) + (k - (len(runs) - 1) / 2) * 0.12
                y = g[metric].to_numpy(float)
                err = np.vstack([y - g[f"{metric}_lo"].to_numpy(float), g[f"{metric}_hi"].to_numpy(float) - y])
                ax.errorbar(xpos, y, yerr=np.where(np.isfinite(err), err, 0), fmt=RUN_MARKERS.get(r, "o"),
                            color=RUN_COLORS.get(r, GREY), ms=5, lw=1, capsize=0, label=r)
            n = sub[sub["run"] == runs[0]].set_index("stratum").reindex(order)["n_consensus"]
            ax.set_xticks(range(len(order)), [f"{o}\n(n={0 if pd.isna(c) else int(c):,})" for o, c in zip(order, n)])
            ax.set_ylim(0, 1.02)
            ax.set_ylabel(metric if j == 0 else "")
            if i == 0:
                ax.set_title("by level, pp_db (dB)" if strat == "level" else "by interval class (ms)")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), ncol=len(runs), fontsize=8, loc="lower center",
               bbox_to_anchor=(0.5, -0.04))
    fig.suptitle(f"Each run against the consensus (votes >= {cfg()['consensus_min_votes']}); "
                 "bars = 95 % bootstrap over bouts; n = consensus events", x=0.0, ha="left")
    fig.tight_layout()
    save(fig, "fig07_vs_consensus.png")


# ---------------------------------------------------------------- figure 8
def fig8():
    ev = data("events.csv")
    if ev is None:
        return print("fig8: no events.csv")
    c = cfg()
    nruns = 5
    ev["dis"] = np.minimum(ev["votes"], nruns - ev["votes"])
    b = c["timeline_bin_s"]
    edges = np.arange(0, ev["t_median"].max() + b, b)
    dis, _ = np.histogram(ev["t_median"], bins=edges, weights=ev["dis"])
    cons, _ = np.histogram(ev.loc[ev["votes"] >= c["consensus_min_votes"], "t_median"], bins=edges)
    fig, axs = plt.subplots(3, 1, figsize=(13, 5.2), sharex=True, gridspec_kw={"height_ratios": [2, 2, 1.2]})
    ws = data("windows_scored.csv")
    if ws is not None:  # lead1's window scores: disputed events + disputed links, by category
        ws = ws.sort_values("start")
        mid = (ws["start"] + ws["end"]).to_numpy() / 2
        bottom = np.zeros(len(ws))
        step = float(np.median(np.diff(ws["start"]))) if len(ws) > 1 else 0.5
        for cat, col in CATEGORY_COLORS.items():
            v = ws.get(f"D_{cat}")
            if v is None:
                continue
            axs[0].bar(mid, v, bottom=bottom, width=step, color=col, lw=0, label=cat)
            bottom += v.to_numpy()
        axs[0].set_ylabel("disagreement D\nper 2.5 s window")
        axs[0].set_title("Disagreement along the recording (windows of spec 6.1, by dispute category)", loc="left")
        axs[0].legend(fontsize=7, ncol=4, loc="upper right")
    else:
        axs[0].fill_between(edges[:-1], dis, step="post", color="#ec4647", alpha=0.8, lw=0)
        axs[0].set_ylabel(f"disagreement\nper {b:g} s")
        axs[0].set_title("Disagreement along the recording: sum over events of min(votes, 5 - votes)", loc="left")
    axs[1].fill_between(edges[:-1], cons, step="post", color="#257de0", alpha=0.8, lw=0)
    axs[1].set_ylabel(f"consensus events\nper {b:g} s")
    ax = axs[2]
    ax.grid(False)
    ax.set_yticks([0.5, 1.5, 2.5], ["bouts", "Eszter", "windows"])
    ax.set_ylim(0, 3)
    if ws is not None:  # every bout, including bouts with false detections only
        bt = ws.groupby("bout_id").agg(min=("start", "min"), max=("end", "max"))
    else:
        bt = ev.groupby("bout_id")["t_median"].agg(["min", "max"])
    for k, (lo, hi) in enumerate(bt.itertuples(index=False)):
        ax.axvspan(lo, max(hi, lo + 0.5), ymin=0.02, ymax=0.31, color="#bbbbbb" if k % 2 else "#888888", lw=0)
    seg = data("eszter_segments.csv")
    if seg is not None:
        seg = seg[seg["type"].isin(["clicks", "burst", "mixed"])]
        for s in seg.itertuples():
            ax.axvspan(s.start, max(s.end, s.start + 0.5), ymin=0.35, ymax=0.64, color="#6a4ce2", lw=0, alpha=0.7)
    w = data("windows_ranked.csv")
    if w is not None:
        for s in w.itertuples():
            ax.axvspan(s.start, s.end, ymin=0.68, ymax=0.97, color="#f2a600", lw=0)
            if s.rank <= 12:  # alternate heights so neighbouring labels do not collide
                ax.text((s.start + s.end) / 2, 3.0 + 0.45 * (s.rank % 2), f"W{s.rank:02d}", fontsize=6,
                        ha="center", va="bottom", color=TEXT, clip_on=False)
    ax.set_xlabel("time in the combined recording (s)")
    t_end = ev["t_last" if "t_last" in ev else "t_median"].max()
    if ws is not None:  # windows cover every bout, including bouts with false detections only
        t_end = max(t_end, ws["end"].max())
    ax.set_xlim(0, t_end + 10)
    fig.tight_layout()
    save(fig, "fig08_timeline.png")


# ---------------------------------------------------------------- figure 9
def fig9():
    e = data("eszter_eval.csv")
    if e is None:
        return print("fig9: no eszter_eval.csv (eszter.py evaluate, stage 2)")
    m = cfg()["eszter_margin_s"]
    e = e[np.isclose(e["margin_s"], m)]
    subjects = ordered_runs(e["subject"])
    split = e[e["in_type_split"].astype(str).str.lower() == "true"]
    groups = [(t, g) for t in ("clicks", "burst") for g in ("heard_here", "OD", "uncoded")]
    fig, axs = plt.subplots(1, 2, figsize=(13, 3.9), gridspec_kw={"width_ratios": [1.6, 1]})
    w = 0.8 / len(subjects)
    for k, s in enumerate(subjects):
        es = split[split["subject"] == s]
        rec = [es[(es["type"] == t) & (es["device_group"] == g)]["hit"].astype(str).str.lower().eq("true").mean()
               for t, g in groups]
        axs[0].bar(np.arange(len(groups)) + (k - (len(subjects) - 1) / 2) * w, rec, width=w * 0.95,
                   color=RUN_COLORS.get(s, GREY), label=s)
    ns = [split[(split["subject"] == subjects[0]) & (split["type"] == t) & (split["device_group"] == g)].shape[0]
          for t, g in groups]
    axs[0].set_xticks(range(len(groups)), [f"{t}\n{g.replace('_', ' ')}\n(n={n})" for (t, g), n in zip(groups, ns)])
    axs[0].set(ylim=(0, 1.02), ylabel="share of her segments with >= 3 train clicks",
               title=f"Segment recall by her type and device code (margin +-{m:g} s)")
    axs[0].legend(ncol=len(subjects), fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.3))
    for k, s in enumerate(subjects):
        for j, t in enumerate(("clicks", "burst")):
            v = split[(split["subject"] == s) & (split["type"] == t)]["median_interval_ms"].dropna()
            x = j + (k - (len(subjects) - 1) / 2) * 0.12
            if len(v):
                q = np.percentile(v, [25, 50, 75])
                axs[1].plot([x, x], [q[0], q[2]], color=RUN_COLORS.get(s, GREY), lw=3, solid_capstyle="round")
                axs[1].plot(x, q[1], RUN_MARKERS.get(s, "o"), color=RUN_COLORS.get(s, GREY), ms=6,
                            markeredgecolor="white", label=s if j == 0 else None)
    axs[1].set(yscale="log", ylabel="within-segment median interval (ms)",
               title="Interval inside her segments (median, IQR)")
    axs[1].set_xticks([0, 1], ["clicks", "burst"])
    axs[1].set_xlim(-0.5, 1.5)
    axs[1].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    axs[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.suptitle("Initial gauge against Eszter's labels: rough, her positives only, not ground truth",
                 x=0.0, ha="left")
    fig.tight_layout()
    save(fig, "fig09_eszter_gauge.png")


# ---------------------------------------------------------------- figure 10
def fig10():
    sc, bw, js = data("assoc_scores.csv"), data("assoc_scores_by_window.csv"), data("assoc_judgement_summary.csv")
    if sc is None or bw is None:
        return print("fig10: no assoc_scores.csv (assoc_score.py runs once review/user_assoc_*.json exists)")
    echo = data(os.path.join("assoc_echo_reading", "assoc_scores.csv"))
    runs = ordered_runs(sc["run"])
    sc = sc.set_index("run").loc[runs]
    echo = echo.set_index("run") if echo is not None else None
    nwin = int(sc["windows"].max())
    judged = js is not None and len(js)
    layout = [["head", "scores"], ["win", "fate"]] + ([["judge", "judge"]] if judged else [])
    fig, axs = plt.subplot_mosaic(layout, figsize=(13, 11.5 if judged else 8),
                                  gridspec_kw={"height_ratios": [1, 1.15] + ([0.9] if judged else [])})

    def dots(ax, cols, labels, ylab, title):
        """cols: (frame, column, filled marker); one x position per entry, runs side by side."""
        for j, r in enumerate(runs):
            for i, (df, c, mfill) in enumerate(cols):
                if df is None or r not in df.index:
                    continue
                x = i + (j - (len(runs) - 1) / 2) * 0.12
                lo, hi = df.loc[r].get(f"{c}_lo", np.nan), df.loc[r].get(f"{c}_hi", np.nan)
                if np.isfinite(lo) and np.isfinite(hi):
                    ax.plot([x, x], [lo, hi], color=RUN_COLORS.get(r, GREY), lw=1.2)
                ax.plot(x, df.loc[r, c], RUN_MARKERS.get(r, "o"), color=RUN_COLORS.get(r, GREY), ms=7,
                        mfc=RUN_COLORS.get(r, GREY) if mfill else "white", mew=1.5, label=r if i == 0 else None)
        ax.set_xticks(range(len(cols)), labels)
        ax.set(ylim=(0, 1.02), ylabel=ylab, title=title)

    head = [(sc, "right_train_share", True), (sc, "right_train_share_overlap", False)]
    head_lab = ["all scored clicks", "while two or more of the\nuser's trains are active"]
    if echo is not None:
        head.append((echo, "right_train_share", True))
        head_lab.append("echo reading: later-arrival\ntrains left out (all clicks)")
    dots(axs["head"], head, head_lab, "share of the user's train\nclicks in the right train",
         "Headline: the user's clicks put in the right train (95 % CI, bootstrap over windows)")
    axs["head"].legend(ncol=len(runs), fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.36))
    dots(axs["scores"], [(sc, c, True) for c in ("pair_f1", "bcubed_f1", "click_recall", "click_precision")],
         ["pair F1", "B-cubed F1", "click recall", "click precision"], "score", "Association and click scores")

    ax = axs["win"]
    bw = bw.copy()
    bw["share"] = bw["correct"] / bw["n_user_lettered"].where(bw["n_user_lettered"] > 0)
    M = bw.pivot(index="rank", columns="run", values="share").reindex(columns=runs)
    meta = bw.drop_duplicates("rank").set_index("rank")
    flag = meta["flagged"].astype(str).str.lower() == "true" if "flagged" in meta else pd.Series(False, meta.index)
    und = meta["n_user_undetected"] if "n_user_undetected" in meta else pd.Series(0, meta.index)
    ylab = [f"A{r:02d} {meta.loc[r, 'category']}" + (" (o)" if flag.get(r, False) else "")
            + (f", {int(und.loc[r])} undet." if und.get(r, 0) else "") for r in M.index]
    im = ax.imshow(M.to_numpy(float), aspect="auto", cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(len(runs)), runs)
    ax.set_yticks(range(len(M)), ylab, fontsize=7)
    ax.grid(False)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.iat[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7, color="white" if v > 0.6 else TEXT)
    ax.set_title("Per reviewed window: share in the right train\n((o) = flagged by the user's comment; "
                 "undet. = user clicks with no detection, not scored)", fontsize=9)
    fig.colorbar(im, ax=ax, fraction=0.04)

    ax = axs["fate"]
    parts = [("right train", "right_train_share", "#164d8c"), ("wrong train", "wrong_train_share", "#ec4647"),
             ("missed (no run click)", "missed_share", "#cccccc")]
    w = 0.36
    for k, (suf, xoff, tag) in enumerate([("", -0.2, "all"), ("_overlap", 0.2, "overlap")]):
        x = np.arange(len(runs)) + xoff
        bottom = np.zeros(len(runs))
        for name, col, color in parts:
            v = sc[col + suf].to_numpy(float)
            ax.bar(x, v, width=w, bottom=bottom, color=color, edgecolor="white", lw=1, label=name if k == 0 else None)
            bottom += np.nan_to_num(v)
        for xi, v in zip(x, sc["right_train_share" + suf].to_numpy(float)):
            if np.isfinite(v):
                ax.text(xi, v / 2, f"{v:.2f}", ha="center", va="center", fontsize=7, color="white", rotation=90)
            ax.text(xi, 1.02, tag, ha="center", va="bottom", fontsize=6.5, color=TEXT2)
    ax.set_xticks(range(len(runs)), runs)
    ax.set(ylim=(0, 1.12), ylabel="share of the user's scored train clicks",
           title="Where the user's train clicks end up: all clicks and at overlap times")
    ax.legend(fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.08))
    ax.grid(axis="x", visible=False)

    if judged:
        ax = axs["judge"]
        js = js.set_index("run").reindex([r for r in runs if r != "consensus"]).fillna(0)
        words = ["merge", "split", "swap", "miss", "extra", "arrival"]
        wcol = {"merge": "#6a4ce2", "split": "#ec4647", "swap": "#f2a600", "miss": GREY, "extra": "#008a17",
                "arrival": "#257de0"}
        x = np.arange(len(js))
        ax.bar(x - 0.2, js["best"], width=0.35, color=TEXT, label="judged best")
        bottom = np.zeros(len(js))
        for wd in words:
            ax.bar(x + 0.2, js[wd], width=0.35, bottom=bottom, color=wcol[wd], label=wd, edgecolor="white", lw=0.5)
            bottom += js[wd].to_numpy()
        ax.set_xticks(x, js.index)
        ax.set(ylabel="windows", title="Phase B (the user's judgement, names unshuffled): best and error words")
        ax.legend(fontsize=7, ncol=7, loc="upper center", bbox_to_anchor=(0.5, -0.12))
        ax.set_ylim(0, max(js["best"].max(), bottom.max()) * 1.15 + 0.5)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    fig.suptitle(f"Association listening set: the five runs and the consensus against the user's marks "
                 f"({nwin} reviewed windows, phase A{' and B' if judged else ' only'}; one listener's reading)",
                 x=0.0, ha="left")
    fig.tight_layout()
    save(fig, "fig10_assoc_scores.png")


FIGS = {1: fig1, 2: fig2, 3: fig3, 4: fig4, 5: fig5, 6: fig6, 7: fig7, 8: fig8, 9: fig9, 10: fig10}


def main(argv):
    which = [int(a) for a in argv[1:]] or sorted(FIGS)
    for k in which:
        print(f"figure {k}")
        FIGS[k]()


if __name__ == "__main__":
    main(sys.argv)
