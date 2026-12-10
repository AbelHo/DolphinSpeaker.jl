#!/usr/bin/env python3
"""Core engine of the click-train annotation comparison (spec reviews/plans/clicktrain-comparison_2026-12-10.md,
sections 4.2-4.5; window scoring 6.1-6.2 is added in stage 2).

usage: python3 -I compare_core.py [--config config.json] [--check]

Reads the detections, the features table and each run's impulses_relabeled__audacity.txt (read only; md5 checked
before and after), and writes into <out_dir>/data and <out_dir>/labels:
  train_clicks.csv, matches_tmax<T>.csv, pairwise_click.csv, pairwise_link.csv, train_matches.csv, events.csv,
  event_members.csv, consensus_links.csv, runs_summary.csv, labels_wide.csv, core_checks.json,
  consensus__impulses_relabeled__audacity.txt, consensus__clicktrains__audacity.txt, disputed__audacity.txt
idx is the 1-based line number in the detection file (same as the features table's idx). Deterministic: no random
numbers. numpy + pandas only (scipy is broken in the base env).
"""
import argparse, collections, hashlib, json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
LABEL_FILES = ("impulses_relabeled__audacity.txt", "clicktrains__audacity.txt")


# ---------------------------------------------------------------- inputs

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_file_md5s(cfg):
    return {(r, f): md5(os.path.join(cfg["data_dir"], d, f)) for r, d in cfg["runs"].items() for f in LABEL_FILES}


def read_col3(path, n_expected, src_col1):
    lab = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)
    if len(lab) != n_expected or not (lab[0].values == src_col1).all():
        sys.exit(f"{path}: line count or start times differ from the detection file")
    return lab[2].values.astype(str)


class Run:
    """One labelling: train clicks sorted by time, with train codes and local interval ell (s)."""

    def __init__(self, name, col3, t_all):
        self.name, self.col3 = name, col3
        prim = np.array([c.split(" ")[0] for c in col3])
        is_train = np.char.startswith(prim, "train_")
        self.is_train = is_train
        self.idx = np.flatnonzero(is_train)                      # 0-based, ascending = time order
        self.t = t_all[self.idx]
        self.train = prim[self.idx]
        self.uncertain = np.array([c.endswith(" uncertain") for c in col3[self.idx]])
        self.train_names, self.tr = np.unique(self.train, return_inverse=True)
        self.n_train = np.bincount(self.tr, minlength=len(self.train_names))
        self.ell = local_interval(self.t, self.tr)
        self.pos_of_idx = np.full(len(t_all), -1)
        self.pos_of_idx[self.idx] = np.arange(len(self.idx))


def local_interval(t, tr):
    """Smaller gap to the previous/next click of the same train (one neighbour: that gap)."""
    o = np.lexsort((t, tr))
    to, tro = t[o], tr[o]
    same_prev = np.r_[False, tro[1:] == tro[:-1]]
    same_next = np.r_[tro[:-1] == tro[1:], False]
    d = np.diff(to)
    gp = np.where(same_prev, np.r_[np.inf, d], np.inf)
    gn = np.where(same_next, np.r_[d, np.inf], np.inf)
    ell = np.empty(len(t))
    ell[o] = np.minimum(gp, gn)
    return ell


def train_links(run):
    """Consecutive click pairs inside each train, as positions (a, b) into the run's arrays."""
    o = np.lexsort((run.t, run.tr))
    same = run.tr[o][1:] == run.tr[o][:-1]
    return o[:-1][same], o[1:][same]


# ---------------------------------------------------------------- 4.2 matching

def match(X, Y, tmax, alpha):
    """One-to-one tolerant matching. Returns positions (i into X, j into Y), sorted by i. Symmetric by construction:
    candidates |dt| <= min(tmax, alpha * min(ell_x, ell_y)), accepted greedily by (|dt|, same detection first,
    smaller idx, larger idx)."""
    eps = 1e-9
    lo = np.searchsorted(Y.t, X.t - tmax - eps, "left")
    hi = np.searchsorted(Y.t, X.t + tmax + eps, "right")
    cnt = hi - lo
    i = np.repeat(np.arange(len(X.t)), cnt)
    j = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo, cnt)
    d = np.abs(Y.t[j] - X.t[i])
    tau = np.minimum(tmax, alpha * np.minimum(X.ell[i], Y.ell[j]))
    k = d <= tau
    i, j, d = i[k], j[k], d[k]
    a, b = X.idx[i], Y.idx[j]
    order = np.lexsort((np.maximum(a, b), np.minimum(a, b), a != b, d))
    ux = np.zeros(len(X.t), bool)
    uy = np.zeros(len(Y.t), bool)
    out_i, out_j = [], []
    for ii, jj in zip(i[order].tolist(), j[order].tolist()):
        if not ux[ii] and not uy[jj]:
            ux[ii] = uy[jj] = True
            out_i.append(ii)
            out_j.append(jj)
    out_i, out_j = np.array(out_i, int), np.array(out_j, int)
    s = np.argsort(out_i, kind="stable")
    return out_i[s], out_j[s]


def kappa_strict(x, y):
    n = len(x)
    po = np.mean(x == y)
    pe = np.mean(x) * np.mean(y) + np.mean(~x) * np.mean(~y)
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


# ---------------------------------------------------------------- 4.3 links, 4.4 train matching

def link_agreement(X, Y, mi, mj):
    """X's links judged by Y through the matching (mi into X, mj into Y)."""
    partner = np.full(len(X.t), -1)
    partner[mi] = mj
    a, b = train_links(X)
    pa, pb = partner[a], partner[b]
    both = (pa >= 0) & (pb >= 0)
    same = both & (Y.tr[np.maximum(pa, 0)] == Y.tr[np.maximum(pb, 0)])
    sup, spl = int(same.sum()), int((both & ~same).sum())
    return dict(links_x=len(a), supported=sup, split=spl, undecided=int((~both).sum()),
                agreement=sup / (sup + spl) if sup + spl else np.nan)


def train_matching(X, Y, mi, mj, cfg):
    shared = pd.DataFrame({"tx": X.tr[mi], "ty": Y.tr[mj]}).value_counts().rename("shared").reset_index()
    shared["n_x"] = X.n_train[shared.tx.values]
    shared["n_y"] = Y.n_train[shared.ty.values]
    shared["jaccard"] = shared.shared / (shared.n_x + shared.n_y - shared.shared)
    thr = np.maximum(cfg["split_min_clicks"], cfg["split_min_frac"] * shared.n_x)
    n_split = shared[shared.shared >= thr].groupby("tx").size()
    best = shared.sort_values(["tx", "jaccard", "shared", "ty"], ascending=[True, False, False, True]) \
        .drop_duplicates("tx").set_index("tx")
    matched = np.bincount(X.tr[mi], minlength=len(X.train_names))
    rows = []
    for k, name in enumerate(X.train_names):
        mf = matched[k] / X.n_train[k]
        if k in best.index:
            r = best.loc[k]
            rows.append((X.name, name, int(X.n_train[k]), Y.name, Y.train_names[int(r.ty)], int(r.shared),
                         float(r.jaccard), int(n_split.get(k, 0)), mf, int(r.shared) / X.n_train[k]))
        else:
            rows.append((X.name, name, int(X.n_train[k]), Y.name, "", 0, 0.0, 0, mf, 0.0))
    return rows


# ---------------------------------------------------------------- 4.5 events and consensus

class UnionFind:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        p = self.p
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra < rb:
                self.p[rb] = ra
            else:
                self.p[ra] = rb


def split_component(members, run_order):
    """members: list of (run_k, pos, t). Split until no run appears twice: the run with most clicks (ties: run order)
    supplies anchors; every other click joins its nearest anchor in time (ties: earlier anchor)."""
    cnt = collections.Counter(m[0] for m in members)
    top = max(cnt.values())
    if top == 1:
        return [members]
    anchor_run = min((r for r, c in cnt.items() if c == top), key=run_order.index)
    anchors = sorted((m for m in members if m[0] == anchor_run), key=lambda m: m[2])
    at = np.array([m[2] for m in anchors])
    groups = [[a] for a in anchors]
    for m in members:
        if m[0] == anchor_run:
            continue
        groups[int(np.argmin(np.abs(at - m[2])))].append(m)
    out = []
    for g in groups:
        out.extend(split_component(g, run_order))
    return out


def build_events(runs, matches_main, t_all):
    names = list(runs)
    off = np.cumsum([0] + [len(runs[r].idx) for r in names])
    uf = UnionFind(int(off[-1]))
    for (rx, ry), (mi, mj) in matches_main.items():
        ox, oy = off[names.index(rx)], off[names.index(ry)]
        for a, b in zip((mi + ox).tolist(), (mj + oy).tolist()):
            uf.union(a, b)
    comp = collections.defaultdict(list)
    for k, r in enumerate(names):
        R = runs[r]
        for p in range(len(R.idx)):
            comp[uf.find(int(off[k] + p))].append((k, p, float(R.t[p])))
    events, n_split_comp = [], 0
    for members in comp.values():
        parts = split_component(members, list(range(len(names))))
        n_split_comp += len(parts) > 1
        events.extend(parts)
    return events, n_split_comp


def event_table(events, runs, t_all, feat, cfg):
    names = list(runs)
    rows, mem = [], []
    for members in events:
        ts = np.array([m[2] for m in members])
        tmed = float(np.median(ts))
        idxs = [int(runs[names[m[0]]].idx[m[1]]) for m in members]
        c = collections.Counter(idxs)
        top = max(c.values())
        rep = min((i for i in c if c[i] == top), key=lambda i: (abs(t_all[i] - tmed), i))
        ell = float(np.median([runs[names[m[0]]].ell[m[1]] for m in members])) * 1e3
        rows.append(dict(t_median=tmed, rep_idx=rep, votes=len(members), n_detections=len(c),
                         runs=";".join(names[k] for k in sorted(m[0] for m in members)), interval_ms=ell,
                         t_first=float(ts.min()), t_last=float(ts.max())))
        mem.append([(names[m[0]], int(runs[names[m[0]]].idx[m[1]])) for m in members])
    ev = pd.DataFrame(rows)
    order = np.lexsort((ev.rep_idx.values, ev.t_median.values))
    ev = ev.iloc[order].reset_index(drop=True)
    mem = [mem[o] for o in order]
    ev.insert(0, "event_id", np.arange(1, len(ev) + 1))
    ev["interval_class"] = pd.cut(ev.interval_ms, [-np.inf] + cfg["interval_bins_ms"] + [np.inf], right=False,
                                  labels=cfg["interval_labels"]).astype(str)
    ev["pp_db"] = feat.pp_db.values[ev.rep_idx.values]
    ev["level_class"] = pd.cut(ev.pp_db, [-np.inf] + cfg["level_bins_db"] + [np.inf], right=False,
                               labels=cfg["level_labels"]).astype(str)
    ev["bout_id"] = feat.bout_id.values[ev.rep_idx.values]
    gap = np.r_[np.inf, np.diff(t_all)] * 1e3
    ev["det_gap_prev_ms"] = gap[ev.rep_idx.values]
    members = pd.DataFrame([(e + 1, r, i) for e, ms in enumerate(mem) for r, i in ms], columns=["event_id", "run", "idx"])
    return ev, members


def consensus(ev, members, runs, cfg):
    """Consensus links and trains (spec 4.5). Candidate links: consecutive consensus events within a run's train
    (the run's clicks that are not in consensus events are skipped, so a lone extra click does not cut a train)."""
    names = list(runs)
    cons = ev.votes.values >= cfg["consensus_min_votes"]
    # event of each (run, pos)
    ev_of = {r: np.full(len(runs[r].idx), -1) for r in names}
    pos_lookup = {r: runs[r].pos_of_idx for r in names}
    for e, r, i in members.itertuples(index=False):
        ev_of[r][pos_lookup[r][i]] = e - 1
    cand = set()
    for r in names:
        R = runs[r]
        e = ev_of[r]
        keep = cons[e]
        o = np.lexsort((R.t[keep], R.tr[keep]))
        ek, trk = e[keep][o], R.tr[keep][o]
        same = trk[1:] == trk[:-1]
        a, b = ek[:-1][same], ek[1:][same]
        cand.update(zip(np.minimum(a, b).tolist(), np.maximum(a, b).tolist()))
    cand = sorted(cand)
    a = np.array([c[0] for c in cand], int)
    b = np.array([c[1] for c in cand], int)
    # train of each run in each event (-1: run not in event)
    tr_in = np.full((len(ev), len(names)), -1)
    for k, r in enumerate(names):
        has = ev_of[r] >= 0
        tr_in[ev_of[r][has], k] = runs[r].tr[has]
    ta, tb = tr_in[a], tr_in[b]
    both = (ta >= 0) & (tb >= 0)
    s = (both & (ta == tb)).sum(1)
    d = (both & (ta != tb)).sum(1)
    kept = (s > d) & (s >= cfg["consensus_link_min_support"])
    links = pd.DataFrame({"event_a": a + 1, "event_b": b + 1, "t_a": ev.t_median.values[a],
                          "t_b": ev.t_median.values[b], "s": s, "d": d, "kept": kept, "disputed": (s > 0) & (d > 0),
                          "runs_same": [";".join(names[k] for k in range(len(names)) if both[q, k] and ta[q, k] == tb[q, k])
                                        for q in range(len(a))],
                          "runs_diff": [";".join(names[k] for k in range(len(names)) if both[q, k] and ta[q, k] != tb[q, k])
                                        for q in range(len(a))]})
    uf, merged, votes = group_vote_merge(a, b, s, d, kept, tr_in, ev.t_median.values, cfg)
    links["merged"] = merged
    links["group_same"], links["group_diff"] = votes[:, 0], votes[:, 1]     # -1: groups already joined
    groups = collections.defaultdict(list)
    for e in np.flatnonzero(cons):
        groups[uf.find(int(e))].append(int(e))
    trains = [sorted(g, key=lambda e: ev.t_median.values[e]) for g in groups.values()
              if len(g) >= cfg["consensus_min_train_events"]]
    trains.sort(key=lambda g: ev.t_median.values[g[0]])
    ctrain = np.array([""] * len(ev), dtype=object)
    for k, g in enumerate(trains):
        ctrain[g] = f"train_{k + 1:04d}"
    return links, ctrain


def group_vote_merge(a, b, s, d, kept, tr_in, t_ev, cfg):
    """Join consensus events into trains along kept links, strongest first ((s - d), then s, then time). Two groups
    are joined only if the runs agree at group level. For each run with events in both groups, rate = share of its
    cross pairs (event in group 1, event in group 2) that lie in one of its trains; it votes 'same' if rate >
    group_vote_same_min, 'different' if rate < group_vote_diff_max, and abstains in between (a run that is itself
    inconsistent across the two groups does not decide). Join if same > different and same >=
    consensus_link_min_support. Without this, one weak link joins two whole trains (seen at 1720.8 s: two
    interleaved trains that A, E and light keep apart were one consensus train).
    group_vote_local_events = K > 0: each run judges only its K events of each group nearest the link in time (its
    local opinion at the junction; at 603.06 s C keeps the train whole there but cuts it elsewhere in the group,
    which made it abstain). K = 0: all events of both groups."""
    import bisect
    n_ev, n_runs = tr_in.shape
    K = int(cfg.get("group_vote_local_events") or 0)
    uf = UnionFind(n_ev)
    mem = {}                       # root -> per run: (times, trains) sorted by time, or None
    for e in set(a[kept].tolist()) | set(b[kept].tolist()):
        mem[e] = [([float(t_ev[e])], [int(tr_in[e, k])]) if tr_in[e, k] >= 0 else None for k in range(n_runs)]

    def near(m, tm):
        times, trains = m
        if K <= 0 or len(times) <= K:
            return trains
        i = bisect.bisect_left(times, tm)
        lo, hi = max(0, i - K), min(len(times), i + K)
        sel = sorted(range(lo, hi), key=lambda j: (abs(times[j] - tm), j))[:K]
        return [trains[j] for j in sel]

    q = np.flatnonzero(kept)
    q = q[np.lexsort((t_ev[a[q]], -s[q], -(s[q] - d[q])))]
    merged = np.zeros(len(a), bool)
    votes = np.full((len(a), 2), -1)            # group vote (same, different) where the link was judged
    min_s = cfg["consensus_link_min_support"]
    same_min, diff_max = cfg["group_vote_same_min"], cfg["group_vote_diff_max"]
    for k in q.tolist():
        ra, rb = uf.find(int(a[k])), uf.find(int(b[k]))
        if ra == rb:
            merged[k] = True
            continue
        tm = 0.5 * (t_ev[a[k]] + t_ev[b[k]])
        ma, mb = mem[ra], mem[rb]
        vs = vd = 0
        for r in range(n_runs):
            if ma[r] is None or mb[r] is None:
                continue
            x, y = collections.Counter(near(ma[r], tm)), collections.Counter(near(mb[r], tm))
            rate = sum(v * y.get(t, 0) for t, v in x.items()) / (sum(x.values()) * sum(y.values()))
            vs += rate > same_min
            vd += rate < diff_max
        votes[k] = (vs, vd)
        if vs > vd and vs >= min_s:
            uf.union(ra, rb)
            root = uf.find(ra)
            other = rb if root == ra else ra
            for r in range(n_runs):
                o = mem[other][r]
                if o is None:
                    continue
                g = mem[root][r]
                if g is None:
                    mem[root][r] = o
                    continue
                if len(o[0]) > len(g[0]):
                    g, o = o, g
                if len(o[0]) <= 16:
                    for t, tr in zip(*o):
                        j = bisect.bisect_right(g[0], t)
                        g[0].insert(j, t)
                        g[1].insert(j, tr)
                else:
                    z = sorted(zip(g[0] + o[0], g[1] + o[1]))
                    g = ([t for t, _ in z], [tr for _, tr in z])
                mem[root][r] = g
            del mem[other]
            merged[k] = True
    return uf, merged, votes


def consensus_labels(ev, ctrain, t_all, col3_src_lines):
    """Representative detections of events in consensus trains -> train_NNNN; everything else false with a tag:
    'minority' (rep of an event with votes < 3), 'short' (consensus event outside every consensus train)."""
    n = len(t_all)
    lab = np.array(["false"] * n, dtype=object)
    votes = ev.votes.values
    rep = ev.rep_idx.values
    clash = 0
    # write weaker labels first so stronger ones overwrite them
    for e in np.argsort(votes, kind="stable"):
        cur = lab[rep[e]]
        if ctrain[e]:
            if cur.startswith("train_"):
                clash += 1
                continue
            lab[rep[e]] = ctrain[e]
        elif not cur.startswith("train_"):
            lab[rep[e]] = "false short" if votes[e] >= 3 else "false minority"
    return lab, clash


def write_audacity_relabeled(path, src_lines, lab):
    with open(path, "w") as fh:
        for line, l in zip(src_lines, lab):
            c = line.split("\t")
            fh.write(f"{c[0]}\t{c[1]}\t{l}\n")


def write_audacity_trains(path, run, ev_votes_by_idx=None):
    rows = []
    for k, name in enumerate(run.train_names):
        sel = run.tr == k
        t = run.t[sel]
        ici = np.median(np.diff(t)) * 1e3 if len(t) > 1 else np.nan
        extra = ""
        if ev_votes_by_idx is not None:
            extra = f" votes_med={np.median(ev_votes_by_idx[run.idx[sel]]):.0f}"
        rows.append((t.min(), t.max(), f"{name} n={len(t)} ici_med={ici:.1f}ms{extra}"))
    rows.sort()
    with open(path, "w") as fh:
        for a, b, l in rows:
            fh.write(f"{float(a)!r}\t{float(b)!r}\t{l}\n")


# ---------------------------------------------------------------- 6.1-6.2 listening windows

CATS = ("burst_vs_echo", "weak_train", "split_merge", "two_animals")


def dispute_items(ev, links, names, cfg):
    """Every disputed event and disputed link as an item (time, weight, category, per-run stance)."""
    v = ev.votes.values
    dis = (v >= 1) & (v <= len(names) - 1)
    burst = (ev.det_gap_prev_ms.values < cfg["burst_gap_ms"]) & (ev.interval_ms.values < cfg["burst_interval_ms"])
    e = ev[dis]
    items = pd.DataFrame({"t": e.t_median.values, "w": np.minimum(v[dis], len(names) - v[dis]),
                          "cat": np.where(burst[dis], "burst_vs_echo", "weak_train"), "kind": "event",
                          "yes": e.runs.values, "no": [";".join(r for r in names if r not in s.split(";"))
                                                       for s in e.runs.values]})
    cs = ev[ev.consensus_train.fillna("") != ""].groupby("consensus_train").t_median.agg(["min", "max"])
    st, en = np.sort(cs["min"].values), np.sort(cs["max"].values)
    dl = links[links.disputed]
    mid = (dl.t_a.values + dl.t_b.values) / 2
    active = np.searchsorted(st, mid, "right") - np.searchsorted(en, mid, "left")
    li = pd.DataFrame({"t": mid, "w": 1, "cat": np.where(active >= 2, "two_animals", "split_merge"), "kind": "link",
                       "yes": dl.runs_same.fillna("").values, "no": dl.runs_diff.fillna("").values})
    return pd.concat([items, li], ignore_index=True).sort_values("t", kind="stable").reset_index(drop=True)


def stance_text(sub, names):
    """Runs on each side, by majority over the items: (runs that include/join, runs that reject/split)."""
    yes = collections.Counter(r for s in sub.yes for r in s.split(";") if r)
    no = collections.Counter(r for s in sub.no for r in s.split(";") if r)
    a = [r for r in names if yes[r] > no[r]]
    b = [r for r in names if no[r] > yes[r]]
    return a, b


def join_runs(rs, verb=None):
    """'A, C and E' (+ verb in the right number: verb=('counts', 'count'))."""
    txt = "no run" if not rs else rs[0] if len(rs) == 1 else ", ".join(rs[:-1]) + " and " + rs[-1]
    if verb is None:
        return txt
    return f"{txt} {verb[0] if len(rs) <= 1 else verb[1]}"


def score_windows(ev, links, t_all, feat, names, cfg):
    """All candidate windows (2.5 s, 0.5 s step, per bout) with disagreement D and per-category weights."""
    items = dispute_items(ev, links, names, cfg)
    L, step = cfg["window_s"], cfg["window_step_s"]
    bouts = pd.DataFrame({"t": t_all, "b": feat.bout_id.values}).groupby("b").t.agg(["min", "max"])
    rows = []
    for b, (b0, b1) in bouts.iterrows():
        if b1 - b0 <= L:
            starts = [(b0 + b1) / 2 - L / 2]
        else:
            n = int(np.ceil((b1 - b0 - L) / step - 1e-9))
            starts = [b0 + k * step for k in range(n + 1)]
        for s in starts:
            rows.append((int(b), s, s + L))
    win = pd.DataFrame(rows, columns=["bout_id", "start", "end"])
    t = items.t.values
    lo, hi = np.searchsorted(t, win.start.values, "left"), np.searchsorted(t, win.end.values, "left")
    for c in CATS:
        cw = np.r_[0, np.cumsum(np.where(items.cat.values == c, items.w.values, 0))]
        win[f"D_{c}"] = cw[hi] - cw[lo]
    win["D"] = win[[f"D_{c}" for c in CATS]].sum(1)
    ce = np.r_[0, np.cumsum(items.kind.values == "event")]
    win["disputed_events"] = ce[hi] - ce[lo]
    win["disputed_links"] = (hi - lo) - win.disputed_events
    te = ev.t_median.values
    elo, ehi = np.searchsorted(te, win.start.values), np.searchsorted(te, win.end.values)
    c5 = np.r_[0, np.cumsum(ev.votes.values == len(names))]
    win["events"] = ehi - elo
    win["agreed_events"] = c5[ehi] - c5[elo]
    win["detections"] = np.searchsorted(t_all, win.end.values) - np.searchsorted(t_all, win.start.values)
    win["dominant"] = np.array(CATS)[np.argmax(win[[f"D_{c}" for c in CATS]].values, 1)]
    win.loc[win.D == 0, "dominant"] = "none"
    return win, items


def question(cat, w, items, ev, names):
    s, e = w.start, w.end
    sub = items[(items.t >= s) & (items.t < e) & (items.cat == cat)]
    a, b = stance_text(sub, names)
    span = f"{s:.2f}-{e:.2f} s"
    if cat == "burst_vs_echo":
        es = ev[(ev.t_median >= s) & (ev.t_median < e) & ev.t_median.isin(sub.t)]
        return (f"{span}: {len(sub)} disputed detections {es.det_gap_prev_ms.median():.1f} ms after another detection, "
                f"in trains of about {es.interval_ms.median():.1f} ms. {join_runs(a, ('counts', 'count'))} them as train "
                f"clicks (burst or a second train); {join_runs(b, ('calls', 'call'))} them false (echo). "
                f"Burst/buzz, second train, or echo?")
    if cat == "weak_train":
        es = ev[(ev.t_median >= s) & (ev.t_median < e) & ev.t_median.isin(sub.t)]
        return (f"{span}: {len(sub)} detections (interval about {es.interval_ms.median():.0f} ms, level "
                f"{es.pp_db.median():.0f} dB) that {join_runs(a, ('puts', 'put'))} in trains and "
                f"{join_runs(b, ('calls', 'call'))} false. "
                f"Is there a train here?")
    if cat == "split_merge":
        return (f"{span}: {len(sub)} links between agreed clicks: {join_runs(a, ('keeps', 'keep'))} them in one "
                f"train, {join_runs(b, ('cuts', 'cut'))} it into several. One train or several?")
    if cat == "two_animals":
        return (f"{span}: two or more consensus trains overlap; on {len(sub)} disputed links "
                f"{join_runs(a, ('joins', 'join'))} the clicks and {join_runs(b, ('keeps', 'keep'))} them apart. "
                f"How many trains (animals) are there?")
    if cat == "control_clean":
        return f"{span}: control, all runs agree on {int(w.agreed_events)} clicks in trains. Label the trains you hear."
    return (f"{span}: control, {int(w.detections)} detections that every run calls false. "
            f"Is there any train or burst?")


def rank_windows(win, items, ev, names, cfg):
    imp = items.groupby("cat").w.sum().reindex(list(CATS)).fillna(0)
    order = list(imp.sort_values(ascending=False, kind="stable").index)
    chosen = []

    def free(r, rank):
        for c in chosen:
            if r.start < c["end"] and c["start"] < r.end:
                return False
        nb = sum(c["bout_id"] == r.bout_id for c in chosen)
        if nb >= cfg["max_windows_per_bout"] or (rank <= cfg["top_ranks_one_per_bout"] and nb >= 1):
            return False
        return True

    def take(cat, rank):
        if cat == "control_clean":
            cand = win[(win.D == 0) & (win.agreed_events > 0)].sort_values(["agreed_events", "start"],
                                                                           ascending=[False, True])
            if not len(cand):
                cand = win[win.agreed_events > 0].assign(r=lambda x: x.D / x.agreed_events) \
                    .sort_values(["r", "agreed_events", "start"], ascending=[True, False, True])
        elif cat == "control_noise":
            cand = win[(win.events == 0)].sort_values(["detections", "start"], ascending=[False, True])
        else:
            cand = win[win[f"D_{cat}"] > 0].sort_values([f"D_{cat}", "D", "start"], ascending=[False, False, True])
        for r in cand.itertuples():
            if free(r, rank):
                chosen.append(dict(rank=rank, start=r.start, end=r.end, bout_id=r.bout_id, category=cat, D=r.D,
                                   disputed_events=r.disputed_events, disputed_links=r.disputed_links,
                                   **{f"D_{c}": getattr(r, f"D_{c}") for c in CATS}, dominant=r.dominant,
                                   events=r.events, agreed_events=r.agreed_events, detections=r.detections))
                return True
        return False

    rank, k, misses = 1, 0, 0
    controls = dict(zip(cfg["control_ranks"], ("control_clean", "control_noise")))
    while rank <= cfg["n_windows"] and misses < len(order):
        if rank in controls:
            take(controls[rank], rank)
            rank += 1
            continue
        cat = order[k % len(order)]
        k += 1
        if take(cat, rank):
            rank += 1
            misses = 0
        else:
            misses += 1
    out = pd.DataFrame(chosen)
    qs, rd = [], []
    for w in out.itertuples():
        sub = items[(items.t >= w.start) & (items.t < w.end) & (items.cat == w.category)]
        a, b = stance_text(sub, names)
        rd.append(f"yes:{';'.join(a)}|no:{';'.join(b)}" if w.category in CATS else "")
        qs.append(f"W{w.rank:02d} {w.category}, " + question(w.category, w, items, ev, names))
    out["runs_disagreeing"] = rd
    out["question"] = qs
    cols = ["rank", "start", "end", "bout_id", "category", "D", "disputed_events", "disputed_links",
            "runs_disagreeing", "question"]
    return out[cols + [c for c in out.columns if c not in cols]], imp


def frozen_windows(f, win, items, names):
    """The window set handed to the user, re-scored with the current tables (times, rank, category and question
    text stay as handed out)."""
    rows = []
    for r in f.itertuples():
        hit = win[(np.abs(win.start - r.start) < 1e-5) & (np.abs(win.end - r.end) < 1e-5)]
        if not len(hit):
            sys.exit(f"frozen window {r.rank} ({r.start}-{r.end}) is not on the window grid")
        x = hit.iloc[0]
        sub = items[(items.t >= x.start) & (items.t < x.end) & (items.cat == r.category)]
        a, b = stance_text(sub, names) if r.category in CATS else ([], [])
        rows.append(dict(rank=r.rank, start=x.start, end=x.end, bout_id=x.bout_id, category=r.category, D=x.D,
                         disputed_events=x.disputed_events, disputed_links=x.disputed_links,
                         runs_disagreeing=f"yes:{';'.join(a)}|no:{';'.join(b)}" if r.category in CATS else "",
                         question=r.question, **{f"D_{c}": x[f"D_{c}"] for c in CATS}, dominant=x.dominant,
                         events=x.events, agreed_events=x.agreed_events, detections=x.detections))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 14.1 association windows

def overlapping_trains(t, tr, min_clicks=3, min_frac=0.3):
    """True if at least two trains (>= min_clicks clicks here) overlap in time by >= min_frac of the shorter span."""
    spans = []
    for k in np.unique(tr):
        tk = t[tr == k]
        if len(tk) >= min_clicks:
            spans.append((tk.min(), tk.max()))
    for i in range(len(spans)):
        for j in range(i + 1, len(spans)):
            (a0, a1), (b0, b1) = spans[i], spans[j]
            ov = min(a1, b1) - max(a0, b0)
            if ov > 0 and ov >= min_frac * min(a1 - a0, b1 - b0):
                return True
    return False


def grow_windows(centres, t_events, target, lmin, lmax):
    """Smallest symmetric window around each centre holding >= target events, clipped to [lmin, lmax]."""
    lo_h, hi_h = np.full(len(centres), lmin / 2), np.full(len(centres), lmax / 2)
    count = lambda h: np.searchsorted(t_events, centres + h) - np.searchsorted(t_events, centres - h)
    for _ in range(30):
        mid = (lo_h + hi_h) / 2
        ok = count(mid) >= target
        hi_h = np.where(ok, mid, hi_h)
        lo_h = np.where(ok, lo_h, mid)
    h = np.where(count(np.full(len(centres), lmin / 2)) >= target, lmin / 2, hi_h)
    return centres - h, centres + h


def assoc_window_stats(starts, ends, ev, links, items, runs, ctrain, t_all, feat, cfg):
    cons = ev.votes.values >= cfg["consensus_min_votes"]
    te = ev.t_median.values
    tc, ic = te[cons], ev.interval_ms.values[cons]
    ct = np.asarray(ctrain)[cons]
    dl = links[links.disputed].sort_values("t_a")
    dta, dtb = dl.t_a.values, dl.t_b.values
    it, icat, ikind = items.t.values, items.cat.values, items.kind.values
    rows = []
    for s, e in zip(starts, ends):
        a, b = np.searchsorted(tc, s), np.searchsorted(tc, e)
        la, lb = np.searchsorted(dta, s), np.searchsorted(dta, e)
        nd = int((dtb[la:lb] < e).sum())
        ia, ib = np.searchsorted(it, s), np.searchsorted(it, e)
        ss = int(((icat[ia:ib] == "burst_vs_echo") & (ikind[ia:ib] == "event")).sum())
        ro = 0
        for R in runs.values():
            ra, rb = np.searchsorted(R.t, s), np.searchsorted(R.t, e)
            ro += overlapping_trains(R.t[ra:rb], R.tr[ra:rb])
        cmask = ct[a:b] != ""
        co = overlapping_trains(tc[a:b][cmask], ct[a:b][cmask]) if cmask.any() else False
        mid = (s + e) / 2
        rows.append(dict(start=s, end=e, bout_id=int(feat.bout_id.values[min(np.searchsorted(t_all, mid), len(t_all) - 1)]),
                         n_consensus=int(b - a), n_detections=int(np.searchsorted(t_all, e) - np.searchsorted(t_all, s)),
                         runs_overlap=int(ro), disputed_links=nd, second_source_items=ss, disputed_items=int(ib - ia),
                         consensus_overlap=bool(co),
                         median_interval_ms=float(np.median(ic[a:b])) if b > a else np.nan))
    return pd.DataFrame(rows)


def assoc_windows(ev, links, items, runs, ctrain, t_all, feat, cfg):
    target, lmin, lmax = cfg["assoc_target_events"], cfg["assoc_min_s"], cfg["assoc_max_s"]
    cons_t = np.sort(ev.t_median.values[ev.votes.values >= cfg["consensus_min_votes"]])
    dl = links[links.disputed]
    mids = np.sort((dl.t_a.values + dl.t_b.values) / 2)
    centres = []
    last = -np.inf
    for m in mids:                                   # dedupe relative to the last kept centre
        if m - last >= cfg["assoc_dedupe_s"]:
            centres.append(m)
            last = m
    centres = np.array(centres)
    s0, e0 = grow_windows(centres, cons_t, target, lmin, lmax)
    cand = assoc_window_stats(s0, e0, ev, links, items, runs, ctrain, t_all, feat, cfg)
    # control candidates: centres every assoc_dedupe_s on consensus events, kept only without disputed links
    cc = []
    last = -np.inf
    for m in cons_t:
        if m - last >= cfg["assoc_dedupe_s"]:
            cc.append(m)
            last = m
    s1, e1 = grow_windows(np.array(cc), cons_t, target, lmin, lmax)
    ctl = assoc_window_stats(s1, e1, ev, links, items, runs, ctrain, t_all, feat, cfg)
    ctl = ctl[ctl.disputed_links == 0].copy()
    ctl["category"] = "control"
    ctl["score"] = ctl.consensus_overlap.astype(int) * 1000 + ctl.n_consensus - 5 * ctl.disputed_items
    m5 = cand.disputed_links >= cfg["assoc_min_disputed_links"]
    cat = np.where(m5 & (cand.runs_overlap >= 2), "overlap",
                   np.where(m5 & (cand.second_source_items >= 0.5 * cand.disputed_items), "second_source",
                            np.where(m5, "split_merge", "")))
    cand["category"] = cat
    cand["score"] = cand.disputed_links + 10 * cand.runs_overlap
    cand = cand[cand.category != ""]
    pools = {"split_merge": cand[cand.category == "split_merge"],
             "second_source": cand[cand.category == "second_source"],
             "overlap_fast": cand[(cand.category == "overlap") & (cand.median_interval_ms < 5)],
             "overlap_slow": cand[(cand.category == "overlap") & (cand.median_interval_ms >= 5)],
             "control": ctl}
    pools = {k: v.sort_values(["score", "start"], ascending=[False, True]) for k, v in pools.items()}
    slots = {int(k): v for k, v in cfg["assoc_slots"].items()}
    chosen, k_over = [], 0

    def ok(r, rank):
        for c in chosen:
            if r.start < c["end"] and c["start"] < r.end:
                return False
        nb = sum(c["bout_id"] == r.bout_id for c in chosen)
        return not (nb >= cfg["assoc_max_per_bout"] or (rank <= cfg["assoc_top_one_per_bout"] and nb >= 1))

    def take(pool, rank):
        for r in pools[pool].itertuples():
            if ok(r, rank):
                d = r._asdict()
                d.pop("Index")
                chosen.append(dict(rank=rank, **d))
                return True
        return False

    for rank in range(1, cfg["assoc_n_windows"] + 1):
        want = slots.get(rank)
        if want and take(want, rank):
            continue
        order = ["overlap_fast", "overlap_slow"] if k_over % 2 == 0 else ["overlap_slow", "overlap_fast"]
        k_over += 1
        if not any(take(p, rank) for p in order):
            take("split_merge", rank) or take("second_source", rank)
    out = pd.DataFrame(chosen)
    # move each edge into the widest gap between detections within +-assoc_edge_search_s, so no click sits on an
    # edge (growing to exactly N events puts the edges on clicks); then recompute the window statistics
    out["start"] = [quiet_edge(x, t_all, cfg["assoc_edge_search_s"]) for x in out.start]
    out["end"] = [quiet_edge(x, t_all, cfg["assoc_edge_search_s"]) for x in out.end]
    st = assoc_window_stats(out.start.values, out.end.values, ev, links, items, runs, ctrain, t_all, feat, cfg)
    for c in st.columns:
        if c not in ("start", "end", "bout_id"):
            out[c] = st[c].values
    cols = ["rank", "start", "end", "bout_id", "category", "n_consensus", "n_detections", "runs_overlap",
            "disputed_links", "second_source_items", "median_interval_ms", "score"]
    return out[cols + [c for c in out.columns if c not in cols]], cand, ctl


def quiet_edge(x, t_all, search):
    """Middle of the widest gap between consecutive detections within x +- search (x itself if none)."""
    a, b = np.searchsorted(t_all, x - search), np.searchsorted(t_all, x + search)
    t = np.r_[x - search, t_all[a:b], x + search]
    k = int(np.argmax(np.diff(t)))
    return float((t[k] + t[k + 1]) / 2)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(HERE, "config.json"))
    ap.add_argument("--check", action="store_true", help="also verify symmetry of every matching (slower)")
    args = ap.parse_args()
    cfg = json.load(open(args.config))["core"]
    out = cfg["out_dir"]
    os.makedirs(os.path.join(out, "data"), exist_ok=True)
    os.makedirs(os.path.join(out, "labels"), exist_ok=True)
    dd = lambda *p: os.path.join(out, "data", *p)
    checks = {}

    md5_before = run_file_md5s(cfg)
    src_path = os.path.join(cfg["data_dir"], cfg["detections"])
    src_lines = open(src_path).read().splitlines()
    src = pd.read_csv(src_path, sep="\t", header=None, dtype=str)
    t_all = src[0].astype(float).values
    feat = pd.read_csv(os.path.join(cfg["data_dir"], cfg["features"]), usecols=["idx", "pp_db", "bout_id"])
    assert len(feat) == len(t_all) and (feat.idx.values == np.arange(1, len(t_all) + 1)).all()
    names = list(cfg["runs"])
    runs = {r: Run(r, read_col3(os.path.join(cfg["data_dir"], d, LABEL_FILES[0]), len(t_all), src[0].values), t_all)
            for r, d in cfg["runs"].items()}
    print("runs loaded:", {r: (len(R.train_names), len(R.idx)) for r, R in runs.items()}, flush=True)

    # train_clicks.csv
    pd.concat([pd.DataFrame({"run": r, "idx": R.idx + 1, "t": R.t, "train": R.train, "ell_ms": R.ell * 1e3,
                             "uncertain": R.uncertain, "pp_db": feat.pp_db.values[R.idx],
                             "bout_id": feat.bout_id.values[R.idx]}) for r, R in runs.items()]) \
        .to_csv(dd("train_clicks.csv"), index=False)

    # 4.2 matching, 4.3 links, 4.4 train matching
    pairs = [(names[a], names[b]) for a in range(len(names)) for b in range(a + 1, len(names))]
    alpha = cfg["tau_alpha"]
    matches = {}
    sym_ok = True
    for tmax_ms in cfg["tmax_ms"]:
        rows = []
        for rx, ry in pairs:
            X, Y = runs[rx], runs[ry]
            mi, mj = match(X, Y, tmax_ms / 1e3, alpha)
            matches[(tmax_ms, rx, ry)] = (mi, mj)
            if args.check or tmax_ms == cfg["tmax_main_ms"]:
                yi, yj = match(Y, X, tmax_ms / 1e3, alpha)
                ok = set(zip(mi.tolist(), mj.tolist())) == set(zip(yj.tolist(), yi.tolist()))
                sym_ok &= ok
            rows.append(pd.DataFrame({"run_x": rx, "run_y": ry, "idx_x": X.idx[mi] + 1, "idx_y": Y.idx[mj] + 1,
                                      "dt_ms": (Y.t[mj] - X.t[mi]) * 1e3, "same_detection": X.idx[mi] == Y.idx[mj]}))
        pd.concat(rows).to_csv(dd(f"matches_tmax{tmax_ms}.csv"), index=False)
    checks["matching_symmetric"] = bool(sym_ok)
    print("matching done; symmetric:", sym_ok, flush=True)

    # 4.5 events and consensus (main tmax)
    T = cfg["tmax_main_ms"]
    main_m = {(rx, ry): matches[(T, rx, ry)] for rx, ry in pairs}
    events, n_split_comp = build_events(runs, main_m, t_all)
    ev, members = event_table(events, runs, t_all, feat, cfg)
    n_tc = sum(len(R.idx) for R in runs.values())
    once = (len(members) == n_tc and not members.duplicated(["run", "idx"]).any()
            and not members.duplicated(["event_id", "run"]).any())
    checks["every_train_click_in_one_event"] = bool(once)
    checks["components_split"] = int(n_split_comp)
    links, ctrain = consensus(ev, members, runs, cfg)
    ev["consensus_train"] = ctrain
    lab, clash = consensus_labels(ev, ctrain, t_all, src_lines)
    checks["consensus_rep_clashes"] = int(clash)
    cons_run = Run("consensus", lab.astype(str), t_all)
    print("events:", len(ev), "consensus events:", int((ev.votes >= 3).sum()), "consensus trains:",
          len(cons_run.train_names), "clashes:", clash, flush=True)

    cols = ["event_id", "t_median", "rep_idx", "votes", "runs", "interval_ms", "interval_class", "pp_db", "bout_id",
            "consensus_train", "level_class", "det_gap_prev_ms", "t_first", "t_last", "n_detections"]
    ev_out = ev[cols].copy()
    ev_out["rep_idx"] += 1
    ev_out.to_csv(dd("events.csv"), index=False)
    members.assign(idx=members.idx + 1).to_csv(dd("event_members.csv"), index=False)
    links.to_csv(dd("consensus_links.csv"), index=False)

    # consensus label files
    write_audacity_relabeled(os.path.join(out, "labels", "consensus__impulses_relabeled__audacity.txt"), src_lines, lab)
    votes_by_idx = np.zeros(len(t_all))
    votes_by_idx[ev.rep_idx.values] = ev.votes.values
    write_audacity_trains(os.path.join(out, "labels", "consensus__clicktrains__audacity.txt"), cons_run, votes_by_idx)
    with open(os.path.join(out, "labels", "disputed__audacity.txt"), "w") as fh:
        rows = [(r.t_median, r.t_median, f"[E] v{r.votes} {r.runs}") for r in ev.itertuples() if r.votes < 5]
        rows += [(min(r.t_a, r.t_b), max(r.t_a, r.t_b), f"[L] s{r.s} d{r.d} same:{r.runs_same} diff:{r.runs_diff}")
                 for r in links.itertuples() if r.disputed]
        for a, b, l in sorted(rows):
            fh.write(f"{float(a)!r}\t{float(b)!r}\t{l}\n")

    # pairwise tables, both orders, consensus included as a sixth labelling
    allruns = dict(runs, consensus=cons_run)
    alln = names + ["consensus"]
    pc, pl, tm = [], [], []
    for tmax_ms in cfg["tmax_ms"]:
        for a in range(len(alln)):
            for b in range(len(alln)):
                if a == b:
                    continue
                rx, ry = alln[a], alln[b]
                X, Y = allruns[rx], allruns[ry]
                if (tmax_ms, rx, ry) in matches:
                    mi, mj = matches[(tmax_ms, rx, ry)]
                elif (tmax_ms, ry, rx) in matches:
                    mj, mi = matches[(tmax_ms, ry, rx)]
                    s = np.argsort(mi)
                    mi, mj = mi[s], mj[s]
                else:
                    mi, mj = match(X, Y, tmax_ms / 1e3, alpha)
                    matches[(tmax_ms, rx, ry)] = (mi, mj)
                n = len(mi)
                P, R_ = n / len(X.idx), n / len(Y.idx)
                pc.append(dict(run_x=rx, run_y=ry, tmax_ms=tmax_ms, n_x=len(X.idx), n_y=len(Y.idx), matched=n,
                               P=P, R=R_, F1=2 * P * R_ / (P + R_) if n else 0.0,
                               same_detection_share=float(np.mean(X.idx[mi] == Y.idx[mj])) if n else np.nan,
                               kappa_strict=kappa_strict(X.is_train, Y.is_train)))
                if tmax_ms == T:
                    pl.append(dict(run_x=rx, run_y=ry, **link_agreement(X, Y, mi, mj)))
                    tm.extend(train_matching(X, Y, mi, mj, cfg))
    pc = pd.DataFrame(pc)
    pc.to_csv(dd("pairwise_click.csv"), index=False)
    # sensitivity to the interval share of the tolerance (alpha), five runs only, main T_MAX
    pa = []
    for alpha_s in cfg["tau_alpha_sensitivity"]:
        for rx, ry in pairs:
            X, Y = runs[rx], runs[ry]
            mi, mj = match(X, Y, T / 1e3, alpha_s)
            n = len(mi)
            P, R_ = n / len(X.idx), n / len(Y.idx)
            pa.append(dict(run_x=rx, run_y=ry, tmax_ms=T, tau_alpha=alpha_s, matched=n, P=P, R=R_,
                           F1=2 * P * R_ / (P + R_), same_detection_share=float(np.mean(X.idx[mi] == Y.idx[mj]))))
    pd.DataFrame(pa).to_csv(dd("pairwise_click_alpha.csv"), index=False)
    pd.DataFrame(pl).to_csv(dd("pairwise_link.csv"), index=False)
    pd.DataFrame(tm, columns=["run_x", "train_x", "n_x", "run_y", "best_train_y", "shared", "jaccard", "n_split",
                          "matched_frac", "containment"]) \
        .to_csv(dd("train_matches.csv"), index=False)

    # pilot values
    pil = []
    for p in cfg["pilot_check"]:
        r = pc[(pc.run_x == p["x"]) & (pc.run_y == p["y"]) & (pc.tmax_ms == p["tmax_ms"])].iloc[0]
        got = dict(P=r.P, R=r.R, F1=r.F1, same=r.same_detection_share)
        pil.append(all(abs(got[k] - p[k]) < 0.0015 for k in ("P", "R", "F1", "same")))
        print("pilot", p["x"], p["y"], {k: round(v, 3) for k, v in got.items()}, "ok" if pil[-1] else "DIFFERENT")
    checks["pilot_values_reproduced"] = bool(all(pil))

    # 6.1-6.2 listening windows
    win, items = score_windows(ev, links, t_all, feat, names, cfg)
    win.to_csv(dd("windows_scored.csv"), index=False)
    ranked, imp = rank_windows(win, items, ev, names, cfg)
    fz = os.path.join(out, cfg["windows_frozen"]) if cfg.get("windows_frozen") else None
    if fz and os.path.isfile(fz):
        # the user labels the set already handed out; the ranking the current tables would give is kept beside it
        ranked.to_csv(dd("windows_ranked_recomputed.csv"), index=False)
        ranked = frozen_windows(pd.read_csv(fz), win, items, names)
        checks["windows_frozen"] = cfg["windows_frozen"]
    ranked.to_csv(dd("windows_ranked.csv"), index=False)
    imp = imp.rename("D_total").to_frame()
    imp["share"] = imp.D_total / imp.D_total.sum()
    imp["items"] = items.groupby("cat").size().reindex(imp.index).fillna(0).astype(int)
    imp.rename_axis("category").to_csv(dd("dispute_categories.csv"))
    ov = [(a.start < b.end and b.start < a.end) for i, a in enumerate(ranked.itertuples())
          for b in list(ranked.itertuples())[i + 1:]]
    checks["windows_non_overlapping"] = not any(ov)
    checks["all_categories_in_top8"] = set(CATS) <= set(ranked[ranked["rank"] <= 8].category)
    print("windows:", len(win), "ranked:", len(ranked), "category shares:", imp.share.round(3).to_dict(), flush=True)

    # 14.1 association windows (frozen once handed out)
    afz = os.path.join(out, cfg["assoc_windows_frozen"]) if cfg.get("assoc_windows_frozen") else None
    if afz and os.path.isfile(afz):
        aw = pd.read_csv(afz)
        checks["assoc_windows_frozen"] = cfg["assoc_windows_frozen"]
    else:
        aw, acand, actl = assoc_windows(ev, links, items, runs, ctrain, t_all, feat, cfg)
        acand.to_csv(dd("assoc_candidates.csv"), index=False)
    aw.to_csv(dd("assoc_windows.csv"), index=False)
    ov = [(a.start < b.end and b.start < a.end) for i, a in enumerate(aw.itertuples())
          for b in list(aw.itertuples())[i + 1:]]
    checks["assoc_windows_non_overlapping"] = not any(ov)
    print("association windows:", len(aw), aw.category.value_counts().to_dict(), flush=True)

    # runs summary and wide labels
    groups = cfg["tag_groups"]
    summ = []
    for r in alln:
        R = allruns[r]
        c3 = pd.Series(R.col3)
        fl = c3[c3.str.startswith("false")]
        tag = fl.str.split(" ", n=1).str[1].fillna("")
        row = dict(run=r, trains=len(R.train_names), train_clicks=len(R.idx), uncertain=int(R.uncertain.sum()),
                   false_total=len(fl), median_train_n=float(np.median(R.n_train)))
        for g, tags in groups.items():
            row[f"false_{g}"] = int(tag.isin(tags).sum())
        row["false_untagged"] = int((tag == "").sum())
        row["false_other"] = len(fl) - sum(row[f"false_{g}"] for g in groups) - row["false_untagged"]
        summ.append(row)
    pd.DataFrame(summ).to_csv(dd("runs_summary.csv"), index=False)
    wide = pd.DataFrame({"idx": np.arange(1, len(t_all) + 1), "t": t_all})
    for r in alln:
        wide[r] = allruns[r].col3
    wide.to_csv(dd("labels_wide.csv"), index=False)

    md5_after = run_file_md5s(cfg)
    checks["run_files_unchanged"] = md5_before == md5_after
    json.dump(checks, open(dd("core_checks.json"), "w"), indent=1)
    print("checks:", checks)
    if not all(v for k, v in checks.items() if isinstance(v, bool)):
        sys.exit("a core check failed (see core_checks.json)")


if __name__ == "__main__":
    main()
