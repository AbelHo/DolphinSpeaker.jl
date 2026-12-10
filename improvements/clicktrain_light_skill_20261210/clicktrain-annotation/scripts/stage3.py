"""Stage 3: resolve echo families, accept trains, fill missed clicks, write the label files.

Light's stage 3, generalised to any number of TDOA channels: a direction jump must be confirmed by at least half of
the other comparable channels, a junction must match on at least half of the comparable channels, and every constant
comes from the parameter file. With 2 TDOA channels these are light's rules; with the d3_dolphin_pool preset the
labels are light's, byte for byte. The rejected chains are saved (work/rejected_chains.csv, used by review.py) and
the counts are saved (work/summary.json, used by report.py).

Run:  python3 stage3.py --params <out_dir>/params.toml   (needs work/chains_stage1.pkl and work/chains_slow.pkl)
Writes <out_dir>/clicktrains__audacity.txt, <out_dir>/impulses_relabeled__audacity.txt and, in work/,
labels_debug.csv, trains_debug.csv, rejected_chains.csv, summary.json
"""
import os, sys, json, pickle
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, load_features, read_labels, parser, work, out   # sets NUMBA_CACHE_DIR first
import numpy as np, pandas as pd
import tracker, families, chainstats

MINLEN = 5          # minimum clicks per train (species.min_train_clicks)
TSUM_MIN = 3.0      # timing-evidence sum that accepts a train without direction or echo-family support
                    # (acceptance.timing_threshold; set from a time-jitter null test, see null_test.py)
COV_MAIN = 0.5      # an earlier path is the train only if it accompanies at least this share of the later path's
                    # clicks (families.main_path_coverage)
FAM_MIN = 5         # relations with this many matched clicks mark a family (families.family_min_matched)
JOIN_GAP = 3.5      # parts of a family closer than this many intervals (+ delay) are joined (families.join_gap_ici)


def choose_direction(A, B, r1, r2, Lmed):
    """r1: B after A, r2: A after B. Returns (early, late, r)."""
    if r2 is None: return A, B, r1
    if r1 is None: return B, A, r2
    if r1['n_in'] >= r2['n_in'] + 2: return A, B, r1
    if r2['n_in'] >= r1['n_in'] + 2: return B, A, r2
    if r1['resid'] < 0.6 * r2['resid']: return A, B, r1
    if r2['resid'] < 0.6 * r1['resid']: return B, A, r2
    if Lmed[A] >= Lmed[B] + 2.0: return A, B, r1
    if Lmed[B] >= Lmed[A] + 2.0: return B, A, r2
    return (A, B, r1) if r1['d0'] <= r2['d0'] else (B, A, r2)


def resolve(t, chains, rel, Lmed):
    """Returns per-chain boolean arrays: covered[c][k] = click k of chain c is a later/other arrival of a click that
    another chain represents; role[c][k] = 1 echo (later path), 2 multipath (pre-arrival of the main path);
    by[c][k] = dominating chain; and the list of (dominated, dominant) pairs for adjacency."""
    covered = {c: np.zeros(len(chains[c]), bool) for c in range(len(chains))}
    role = {c: np.zeros(len(chains[c]), np.int8) for c in range(len(chains))}
    by = {c: np.full(len(chains[c]), -1, np.int64) for c in range(len(chains))}
    directed = []
    for A, B, r1, r2 in rel:
        E, Lt, r = choose_direction(A, B, r1, r2, Lmed)
        directed.append((E, Lt, r))
    # coverage of each later chain by all of its earlier paths together
    late_cov = {}
    for E, Lt, r in directed:
        late_cov.setdefault(Lt, set()).update(r['b_idx'].tolist())
    pairs = []
    for E, Lt, r in directed:
        tE = t[chains[E]]; tL = t[chains[Lt]]
        d0 = r['d0']
        cov_total = len(late_cov[Lt]) / len(chains[Lt])
        if cov_total >= COV_MAIN:
            # earlier path is the train; later path's clicks inside its span are echoes
            m = (tL >= tE[0] + d0 - 0.0005) & (tL <= tE[-1] + d0 + 0.0005)
            new = m & ~covered[Lt]
            covered[Lt] |= m; role[Lt][new] = 1; by[Lt][new] = E
            pairs.append((Lt, E, r))
        else:
            # earlier path is a sparse pre-arrival of the main (later) path
            m = (tE >= tL[0] - d0 - 0.0005) & (tE <= tL[-1] - d0 + 0.0005)
            new = m & ~covered[E]
            covered[E] |= m; role[E][new] = 2; by[E][new] = Lt
            pairs.append((E, Lt, r))
    return covered, role, by, pairs, directed


def _side_median(a, nodes, ch, lo, hi, thr):
    """median TDOA (channel index ch) of the reliable clicks among chain positions lo..hi-1 (nan if fewer than 2)"""
    sel = nodes[max(lo, 0):max(hi, 0)]
    ok = a['XE'][sel, ch] >= thr
    return np.median(a['TD'][sel, ch][ok]) if ok.sum() >= 2 else np.nan


def split_direction_jumps(a, chains, P):
    """Split a chain where its direction changes abruptly (the DP only compares neighbouring clicks, so it can hop
    between two overlapping trains through one or two clicks whose TDOA is corrupted).
    A cut needs a jump of the median TDOA (K reliable clicks before vs after, both sides tight) of >= the channel's
    jump on one channel that is confirmed (>= the channel's confirmation jump) by at least half of the other channels
    that have reliable values on both sides; if none has, the jumping channel must be very reliable (xcorr >=
    cleanup.split_solo_xcorr). A jump on one channel while the others stay put is a cross-correlation cycle slip, not
    a new direction."""
    C = P["cleanup"]; d = P["_d"]
    K = int(C["split_window"]); thr = float(P["features"]["reliable_xcorr"]); spread = float(C["split_max_spread"])
    solo = float(C["split_solo_xcorr"]); jumps = d["ch_jump"]; conf = d["ch_conf"]; nch = a['K']
    out = []; nsplit = 0
    for nodes in chains:
        nodes = np.asarray(nodes)
        cuts = set()
        for ch in range(nch):
            rel = np.where(a['XE'][nodes, ch] >= thr)[0]
            if len(rel) < 6: continue
            v = a['TD'][nodes, ch][rel]
            jump = jumps[ch]
            k = 3
            while k <= len(rel) - 3:
                left = v[max(0, k - K):k]; right = v[k:k + K]
                ml = np.median(left); mr = np.median(right)
                if abs(ml - mr) >= jump and np.median(np.abs(left - ml)) <= spread and np.median(np.abs(right - mr)) <= spread:
                    best = k; bestd = abs(ml - mr)
                    for kk in range(max(3, k - 2), min(len(rel) - 3, k + 2) + 1):
                        l2 = v[max(0, kk - K):kk]; r2 = v[kk:kk + K]
                        dd = abs(np.median(l2) - np.median(r2)) - np.median(np.abs(l2 - np.median(l2))) - np.median(np.abs(r2 - np.median(r2)))
                        if dd > bestd:
                            bestd = dd; best = kk
                    pos = int(rel[best])          # chain position of the first reliable click of the right part
                    p0 = int(rel[max(0, best - K)])
                    p1 = int(rel[min(len(rel) - 1, best + K - 1)]) + 1
                    ncomp = 0; nconf = 0
                    for other in range(nch):
                        if other == ch: continue
                        ol = _side_median(a, nodes, other, p0, pos, thr); orr = _side_median(a, nodes, other, pos, p1, thr)
                        if not (np.isnan(ol) or np.isnan(orr)):
                            ncomp += 1
                            if abs(ol - orr) >= conf[other]: nconf += 1
                    if ncomp == 0:
                        confirmed = (np.median(a['XE'][nodes, ch][rel[max(0, best - K):best]]) >= solo and
                                     np.median(a['XE'][nodes, ch][rel[best:best + K]]) >= solo)
                    else:
                        confirmed = nconf >= (ncomp + 1) // 2
                    if confirmed: cuts.add(pos)
                    k = best + 3
                else:
                    k += 1
        if not cuts:
            out.append(nodes); continue
        cs = sorted(cuts); prev = 0
        for c in cs:
            if c - prev >= 1: out.append(nodes[prev:c])
            prev = c
        out.append(nodes[prev:])
        nsplit += len(cs)
    return out, nsplit


def _end_stats(a, nodes, tail, thr):
    """ICI, TDOA medians (reliable clicks only), level and centroid over the last (tail=True) or first 5 clicks"""
    t = a['t']
    sel = nodes[-5:] if tail else nodes[:5]
    g = np.diff(t[nodes])
    ici = np.median(g[-3:]) if tail else np.median(g[:3])
    out = dict(ici=ici, L=np.median(a['Lm'][sel]), cen=np.median(a['cen'][sel]))
    td = []
    for ch in range(a['K']):
        ok = a['XE'][sel, ch] >= thr
        td.append(np.median(a['TD'][sel, ch][ok]) if ok.sum() >= 2 else np.nan)
    out['td'] = td
    return out


def merge_fragments(a, chains, P):
    """Join chains that continue each other: same path (direction), compatible ICI and level, separated by a gap
    of a few ICIs (missed weak clicks or clicks with corrupted features broke the chain)."""
    C = P["cleanup"]; d = P["_d"]
    max_gap_ici = float(C["merge_max_gap_ici"]); mt0 = float(C["merge_tol_base"]); mgrow = d["ch_mgrow"]; mcap = d["ch_mcap"]
    lvl = float(C["merge_max_level_diff_db"]); lrmax = float(C["merge_max_log_ici_ratio"])
    thr = float(P["features"]["reliable_xcorr"])
    t = a['t']
    chains = [np.asarray(c) for c in chains]
    changed = True; n_merge = 0
    while changed:
        changed = False
        order = np.argsort([t[c[0]] for c in chains])
        chains = [chains[i] for i in order]
        starts = np.array([t[c[0]] for c in chains]); ends = np.array([t[c[-1]] for c in chains])
        tails = [_end_stats(a, c, True, thr) for c in chains]; heads = [_end_stats(a, c, False, thr) for c in chains]
        cand = []
        for i in range(len(chains)):
            A = tails[i]
            j0 = np.searchsorted(starts, ends[i])
            for j in range(j0, len(chains)):
                g = starts[j] - ends[i]
                if g > max_gap_ici * A['ici'] * 1.5: break
                if j == i: continue
                B = heads[j]
                imax = max(A['ici'], B['ici']); imin = min(A['ici'], B['ici'])
                if g <= 0.5 * imin or g > max_gap_ici * min(imax, 2.0 * imin): continue
                r = B['ici'] / A['ici']
                lr = abs(np.log(r))
                lr2 = min(lr, abs(np.log(r / 2.0)), abs(np.log(r * 2.0)))   # one end may have every other click missed
                if lr2 > lrmax: continue
                if abs(A['L'] - B['L']) > lvl: continue
                ncomp = 0; nmatch = 0
                for ch in range(len(A['td'])):
                    if not (np.isnan(A['td'][ch]) or np.isnan(B['td'][ch])):
                        ncomp += 1
                        tol = min(mt0 + mgrow[ch] * g * 1e3, mcap[ch])
                        if abs(A['td'][ch] - B['td'][ch]) <= tol: nmatch += 1
                # direction must agree on at least half of the comparable channels (with 2 channels: one; a
                # mismatch on the other one alone can be a cross-correlation cycle slip)
                if ncomp > 0 and nmatch < (ncomp + 1) // 2: continue
                if nmatch == 0 and lr > lrmax: continue
                if ncomp == 0:
                    # no usable direction at the junction: same ICI, same level, at most ~4 missed clicks
                    m = g / (0.5 * (A['ici'] + B['ici']))
                    if lr > 0.2 or abs(A['L'] - B['L']) > 4.0 or m > 4.5: continue
                # prefer the continuation that falls on the train's own click grid, then the nearest one
                m = g / min(A['ici'], B['ici'])
                phase = abs(m - round(m)) if m <= 4.5 else 0.25
                cand.append((phase + 0.02 * m, i, j))
        cand.sort()
        used_tail = set(); used_head = set(); nxt = {}
        for g, i, j in cand:
            if i in used_tail or j in used_head: continue
            used_tail.add(i); used_head.add(j); nxt[i] = j
        if nxt:
            changed = True
            n_merge += len(nxt)
            heads_set = set(nxt.values())
            new = []
            for i in range(len(chains)):
                if i in heads_set: continue
                c = [chains[i]]; k = i
                while k in nxt:
                    k = nxt[k]; c.append(chains[k])
                new.append(np.concatenate(c))
            chains = new
    return chains, n_merge


def chain_score(a, nodes, lam):
    """Score of a fixed click sequence under the stage-1 model (features + timing, best missed-click states)."""
    t = a['t']
    n = len(nodes)
    F = tracker.fa(a); T = tracker.ta(a)
    feats = [tracker.feat_llr(nodes[k], nodes[k + 1], t, *F) for k in range(n - 1)]
    d = np.diff(t[nodes])
    S = np.full(3, -1e9)
    S[0] = feats[0] - np.log(lam[nodes[1]] * d[0] * 5.5)
    for k in range(1, n - 1):
        new = np.full(3, -1e9)
        for m2 in range(3):
            best = -1e9
            for m1 in range(3):
                if S[m1] < -1e8: continue
                tim = tracker.timing_llr(d[k - 1] / (m1 + 1), d[k], m2, lam[nodes[k + 1]], *T)
                if tim < -1e8: continue
                best = max(best, S[m1] + feats[k] + tim)
            new[m2] = best
        if new.max() < -1e8:
            # a junction the model cannot explain (merged gap): restart the timing, keep the accumulated score
            new[0] = S.max() + feats[k] - np.log(lam[nodes[k + 1]] * d[k] * 5.5)
        S = new
    return float(S.max())


class UF:
    def __init__(self, n): self.p = list(range(n))
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b: self.p[max(a, b)] = min(a, b)


def local_ici(tt, k):
    """median of up to 3 gaps on each side of gap k (gap k is between clicks k and k+1)"""
    g = np.diff(tt)
    lo = max(0, k - 3); hi = min(len(g), k + 4)
    nb = np.r_[g[lo:k], g[k + 1:hi]]
    return np.median(nb) if len(nb) else g[k]


def one_round(a, t, chains, covered_tag, fam_node):
    """Find echo relations among `chains`, mark covered clicks (covered_tag: per-detection 0/1 echo/2 multipath),
    and return the kept click sets grouped into trains."""
    Lmed = np.array([np.median(a['Lm'][c]) for c in chains])
    rel = families.find_relations(t, chains, minlen=MINLEN)
    covered, role, by, pairs, directed = resolve(t, chains, rel, Lmed)
    for E, Lt, r in directed:
        if r['n_in'] >= FAM_MIN:
            fam_node[chains[E]] = True; fam_node[chains[Lt]] = True
    uf = UF(len(chains))
    for D, K, r in pairs:
        keptD = ~covered[D]
        if keptD.sum() == 0: continue
        tD = t[chains[D]][keptD]; tK = t[chains[K]]
        icK = np.median(np.diff(tK))
        gap = min(np.abs(tD - tK[0]).min(), np.abs(tD - tK[-1]).min())
        if gap <= JOIN_GAP * icK + abs(r['d0']):
            uf.union(D, K)
    groups = {}
    for c in range(len(chains)):
        groups.setdefault(uf.find(c), []).append(c)
    for c in range(len(chains)):
        cv = covered[c]
        if cv.any():
            covered_tag[chains[c][cv]] = role[c][cv]
    out = []
    for root, members in groups.items():
        nodes = np.sort(np.concatenate([chains[c][~covered[c]] for c in members]))
        if len(nodes): out.append(nodes)
    return out, len(rel)


def fill_missing(a, t, trains, label, tag, P):
    """Add detections that sit where a train misses clicks (gap = 2..6 local ICIs) and that are not already a train
    click or a later arrival. The candidate must be near the expected time, within 8 dB of the neighbours and not
    contradict both neighbours' features."""
    FN = P["finishing"]
    mmax = int(FN["fill_max_missing"]); ttol = float(FN["fill_time_tol"]); lmax = float(FN["fill_max_level_diff_db"])
    fmin = float(FN["fill_min_llr"])
    free = (label < 0) & (tag != 'echo') & (tag != 'multipath')
    Lm = a['Lm']; filled = 0
    fa = tracker.fa(a)
    for gi in range(len(trains)):
        nodes = list(trains[gi]); tt = t[nodes]; add = []
        for k in range(len(nodes) - 1):
            g = tt[k + 1] - tt[k]
            I = local_ici(tt, k)
            if I <= 0 or g / I < 1.6: continue
            m = int(round(g / I)) - 1
            if m < 1 or m > mmax: continue
            Lref = 0.5 * (Lm[nodes[k]] + Lm[nodes[k + 1]])
            for q in range(1, m + 1):
                te = tt[k] + q * g / (m + 1)
                tol = max(ttol * g / (m + 1), 0.0001)
                lo = np.searchsorted(t, te - tol); hi = np.searchsorted(t, te + tol)
                best = -1; bd = 1e9
                for c in range(lo, hi):
                    if not free[c]: continue
                    if abs(Lm[c] - Lref) > lmax: continue
                    f1 = tracker.feat_llr(nodes[k], c, t, *fa); f2 = tracker.feat_llr(c, nodes[k + 1], t, *fa)
                    if max(f1, f2) < fmin: continue
                    if abs(t[c] - te) < bd:
                        bd = abs(t[c] - te); best = c
                if best >= 0:
                    add.append(best); free[best] = False
        if add:
            filled += len(add)
            trains[gi] = np.sort(np.r_[trains[gi], add])
            label[add] = gi
    return filled


def clean_train(t, nodes, dup=0.4, cut=7.0):
    """Tidy one train's click list. (1) Two clicks closer than 0.4 of the local ICI are two arrivals of one emitted
    click: drop the one whose removal leaves the more regular spacing. (2) Cut at gaps longer than 7 local ICIs.
    Returns (list of pieces, dropped nodes)."""
    nodes = list(nodes); dropped = []
    changed = True
    while changed and len(nodes) >= 4:
        changed = False
        tt = t[nodes]; g = np.diff(tt)
        for k in range(len(g)):
            I = local_ici(tt, k)
            if g[k] < dup * I:
                # candidates: drop click k or click k+1
                def irr(drop):
                    keep = [x for i, x in enumerate(nodes) if i != drop]
                    gg = np.diff(t[keep]); j = min(max(drop - 1, 0), len(gg) - 1)
                    return abs(np.log(max(gg[j], 1e-6) / I))
                d = k if irr(k) < irr(k + 1) else k + 1
                dropped.append(nodes[d]); del nodes[d]
                changed = True
                break
    tt = t[nodes]; g = np.diff(tt)
    cuts = [k + 1 for k in range(len(g)) if g[k] > cut * max(local_ici(tt, k), 1e-6) and len(g) >= 3]
    pieces = []; prev = 0
    for c in cuts + [len(nodes)]:
        pieces.append(np.array(nodes[prev:c], dtype=np.int64)); prev = c
    return pieces, dropped


def main():
    global MINLEN, TSUM_MIN, COV_MAIN, FAM_MIN, JOIN_GAP
    P = load_params(parser(__doc__).parse_args().params)
    AC = P["acceptance"]; FN = P["finishing"]; EN = P["environment"]; d = P["_d"]
    MINLEN = int(P["species"]["min_train_clicks"]); TSUM_MIN = float(AC["timing_threshold"])
    COV_MAIN = float(P["families"]["main_path_coverage"]); FAM_MIN = int(P["families"]["family_min_matched"])
    JOIN_GAP = float(P["families"]["join_gap_ici"])
    families.configure(P)
    print(f"timing threshold {TSUM_MIN} ({d['timing_threshold_source']}); cues: {d['cues_source']}")
    df = load_features(P); a = tracker.prepare(df, P); t = a['t']; n = len(t)
    a['cen'] = df.centroid_khz.values.astype(float); a['dur'] = df.dur_10db_us.values.astype(float)
    raw = pickle.load(open(work(P, 'chains_stage1.pkl'), 'rb')); lam = raw['lam']
    all_chains = [np.asarray(c[0]) for c in raw['chains']]
    slow = pickle.load(open(work(P, 'chains_slow.pkl'), 'rb'))['chains']
    slow = [np.asarray(c[0]) for c in slow if len(c[0]) >= MINLEN]
    taken = np.zeros(n, bool)
    for c in slow: taken[c] = True
    all_chains = [c[~taken[c]] for c in all_chains] + slow     # slow chains were built from detections of short stage-1 chains too
    print(f"stage-1 chains: {len(raw['chains'])}; slow-pass chains (n>={MINLEN}): {len(slow)}")
    pieces, nsplit = split_direction_jumps(a, [c for c in all_chains if len(c) >= 3], P)
    merged, n_merge = merge_fragments(a, [c for c in pieces if len(c) >= 3], P)
    chains = [c for c in merged if len(c) >= MINLEN]
    print(f"direction-jump splits: {nsplit}; fragment merges: {n_merge}; chains n>={MINLEN}: {len(chains)}")
    chained = np.zeros(n, bool)
    for c in chains: chained[c] = True

    covered_tag = np.zeros(n, np.int8); fam_node = np.zeros(n, bool)
    sets = chains
    for it in range(int(P["families"]["rounds"])):
        # resolve echo relations, then join what continues (relations between merged trains show up next round)
        sets, nrel = one_round(a, t, [c for c in sets if len(c) >= MINLEN], covered_tag, fam_node)
        sets, nm = merge_fragments(a, [c for c in sets if len(c) >= 3], P)
        print(f"round {it + 1}: echo relations {nrel}; merges {nm}; click sets {len(sets)}; covered clicks {(covered_tag > 0).sum()}")
        if nrel == 0 and nm == 0: break
    cands = [c for c in sets if len(c) >= MINLEN]

    # --- acceptance
    tag = np.array(['noise'] * n, dtype=object)
    tag[covered_tag == 1] = 'echo'; tag[covered_tag == 2] = 'multipath'
    trains = []; why_list = []; rej = 0; ntonal = 0
    rejected = []      # (kind, nodes) of chains that were not accepted, for review.py
    for nodes in cands:
        nodes = nodes[covered_tag[nodes] == 0]
        if len(nodes) < MINLEN: continue
        s = chainstats.chain_stats(a, nodes, chain_score(a, nodes, lam), P)
        tsum = s['score'] - s['feat_mean'] * (s['n'] - 1)
        fam = fam_node[nodes].sum() >= max(int(AC["family_min_clicks"]), float(AC["family_min_share"]) * len(nodes))
        # very even spacing: 90 % of the interval ratios within 4 % (missed-click ratios near 2 set aside)
        rho = np.abs(np.diff(np.log(np.diff(t[nodes]))))
        skip = (np.abs(rho - np.log(2)) <= 0.1) | (np.abs(rho - np.log(3)) <= 0.1)
        ns = rho[~skip]
        ev = float(AC["even_max_log_ratio"]); rn = AC["regular_min_clicks"]; rs = AC["regular_min_share"]
        even = ((len(nodes) >= 6 and len(ns) >= max(3, 0.6 * len(rho)) and np.quantile(ns, 0.9) <= ev) or
                (len(nodes) == 5 and rho.max() <= ev / 2))
        why = ('family' if fam else 'direction' if s['sup_any'] >= float(AC["direction_support_share"]) else
               'timing' if tsum >= TSUM_MIN else
               'regular' if ((s['n'] >= rn[0] and s['f_reg'] >= rs[0]) or (s['n'] >= rn[1] and s['f_reg'] >= rs[1]) or even) else '')
        if why and np.median(a['dur'][nodes]) >= float(P["species"]["tonal_min_duration_us"]):
            tag[nodes] = 'tonal'; ntonal += 1      # envelope within 10 dB of its peak for > 0.3 ms: not an impulse
            rejected.append(('tonal', nodes))
            continue
        if not why:
            tag[nodes] = 'weak'; rej += 1
            rejected.append(('weak', nodes))
            continue
        trains.append(nodes); why_list.append(why)
    print(f"accepted trains: {len(trains)}; rejected weak: {rej}; tonal: {ntonal}")
    PRI = {'family': 3, 'direction': 2, 'timing': 1, 'regular': 0}
    def carry_why(new_sets, old_trains, old_why):
        owner = np.full(n, -1, np.int64)
        for gi, nodes in enumerate(old_trains): owner[nodes] = gi
        out = []
        for nodes in new_sets:
            o = owner[nodes]; o = o[o >= 0]
            out.append(max((old_why[k] for k in set(o.tolist())), key=lambda w: PRI[w]))
        return out
    label = np.full(n, -1, np.int64)
    for gi, nodes in enumerate(trains): label[nodes] = gi
    filled = fill_missing(a, t, trains, label, tag, P)
    for it in range(int(FN["rounds"])):
        # filled trains can now continue each other; merged trains can reveal further echo relations
        merged, nm = merge_fragments(a, trains, P)
        sets, nrel = one_round(a, t, merged, covered_tag, fam_node)
        sets = [c for c in sets if len(c) >= MINLEN]
        why_list = carry_why(sets, trains, why_list)
        dropped = np.ones(n, bool)
        for c in sets: dropped[c] = False
        trains = sets
        label[:] = -1
        for gi, nodes in enumerate(trains): label[nodes] = gi
        tag[covered_tag == 1] = 'echo'; tag[covered_tag == 2] = 'multipath'
        f2 = fill_missing(a, t, trains, label, tag, P); filled += f2
        print(f"post round {it + 1}: merges {nm}; echo relations {nrel}; trains {len(trains)}; newly filled {f2}")
        if nm == 0 and nrel == 0 and f2 == 0: break
    print("filled clicks:", filled)

    # --- tidy: duplicate arrivals inside a train, and over-long internal gaps
    new_trains = []; new_why = []; ndup = 0; ncut = 0; nsmall = 0
    for nodes, why in zip(trains, why_list):
        pieces, dropped = clean_train(t, nodes, float(FN["duplicate_ici_ratio"]), float(FN["cut_gap_ici"]))
        ndup += len(dropped)
        tag[dropped] = 'echo'
        ncut += len(pieces) - 1
        for pc in pieces:
            if len(pc) >= MINLEN:
                new_trains.append(pc); new_why.append(why)
            else:
                tag[pc] = 'weak'; nsmall += len(pc)
                rejected.append(('short_piece', pc))
    trains, why_list = new_trains, new_why
    label[:] = -1
    for gi, nodes in enumerate(trains): label[nodes] = gi
    print(f"tidy: duplicate arrivals dropped {ndup}; cuts at long gaps {ncut}; clicks in pieces < {MINLEN} dropped {nsmall}; trains {len(trains)}")

    # --- unchained followers: tag as echo
    L5 = a['Lref']
    fw0, fw1 = (float(x) for x in EN["follower_window_ms"]); fsl = float(EN["follower_ms_per_db"])
    fref = float(np.median(L5)) if EN["follower_level_db"] == "auto" else float(EN["follower_level_db"])
    for i in np.where(label >= 0)[0]:
        # light: 3 ms after a -75 dB click ... 30 ms after -50 dB (window grows with the reference-channel level)
        w = min(max(fw0 + fsl * (L5[i] - fref), fw0), fw1) * 1e-3
        lo = np.searchsorted(t, t[i] + d["echo_dmin_s"]); hi = np.searchsorted(t, t[i] + w, side='right')
        if hi > lo:
            seg = np.arange(lo, hi)
            m = (label[seg] < 0) & (tag[seg] == 'noise')
            tag[seg[m]] = 'echo'
    lw = d["louder_window_s"]; ld = float(EN["follower_louder_db"])
    for j in np.where((label < 0) & (tag == 'noise'))[0]:               # 2 ms after any detection >= 3 dB louder
        lo = np.searchsorted(t, t[j] - lw)
        if lo < j and (L5[lo:j] - L5[j]).max() >= ld:
            tag[j] = 'echo'

    # --- number trains by start time and write
    order = np.argsort([t[nodes[0]] for nodes in trains])
    lab = read_labels(P)
    assert len(lab) == n, f"label file has {len(lab)} lines, feature table {n} rows"
    final = np.zeros(n, np.int64); rows = []
    with open(out(P, 'clicktrains__audacity.txt'), 'w') as f:
        for k, gi in enumerate(order, 1):
            nodes = trains[gi]
            final[nodes] = k
            f.write(f"{lab.a.values[nodes[0]]}\t{lab.a.values[nodes[-1]]}\ttrain_{k:03d} n={len(nodes)}\n")
            ici = np.diff(t[nodes]) * 1e3
            rows.append(dict(train=k, n=len(nodes), t0=t[nodes[0]], t1=t[nodes[-1]], why=why_list[gi], ici_med=np.median(ici), ici_min=ici.min(), ici_max=ici.max(),
                             L_med=np.median(a['Lref'][nodes])))
    with open(out(P, 'impulses_relabeled__audacity.txt'), 'w') as f:
        for i in range(n):
            if final[i] > 0:
                f.write(f"{lab.a.values[i]}\t{lab.b.values[i]}\ttrain_{final[i]:03d}\n")
            else:
                f.write(f"{lab.a.values[i]}\t{lab.b.values[i]}\tfalse {tag[i]}\n")
    pd.DataFrame(rows, columns=["train", "n", "t0", "t1", "why", "ici_med", "ici_min", "ici_max", "L_med"]).to_csv(work(P, 'trains_debug.csv'), index=False)
    pd.DataFrame(dict(idx=df.idx.values, train=final, tag=np.where(final > 0, 'train', tag), chain=np.where(chained, 1, -1))).to_csv(work(P, 'labels_debug.csv'), index=False)
    pd.DataFrame([dict(kind=k, n=len(nd), t0=t[nd[0]], t1=t[nd[-1]],
                       ici_med_ms=float(np.median(np.diff(t[nd])) * 1e3) if len(nd) > 1 else np.nan,
                       idx=" ".join(str(int(x) + 1) for x in nd))
                  for k, nd in rejected if len(nd)], columns=["kind", "n", "t0", "t1", "ici_med_ms", "idx"]).to_csv(work(P, 'rejected_chains.csv'), index=False)
    false_tags = pd.Series(tag[final == 0]).value_counts()
    ici = pd.DataFrame(rows)['ici_med'] if rows else pd.Series(dtype=float)
    c0, c1 = (float(x) for x in P["species"]["interval_classes_ms"])
    cls = lambda m: dict(trains=int(m.sum()), clicks=int(pd.DataFrame(rows)['n'][m].sum()) if rows else 0)
    summary = dict(detections=int(n), trains=len(trains), clicks_in_trains=int((final > 0).sum()),
                   false_total=int((final == 0).sum()), false_by_tag={k: int(v) for k, v in false_tags.items()},
                   accept_reasons={k: int(v) for k, v in pd.Series(why_list).value_counts().items()},
                   by_interval=dict(burst=cls(ici < c0), regular=cls((ici >= c0) & (ici <= c1)), slow=cls(ici > c1),
                                    limits_ms=[c0, c1]),
                   train_length=dict(median=float(np.median([len(x) for x in trains])) if trains else 0,
                                     max=int(max(len(x) for x in trains)) if trains else 0),
                   filled_clicks=int(filled), duplicate_arrivals_dropped=int(ndup), min_train_clicks=MINLEN,
                   accept_timing_threshold=TSUM_MIN, timing_threshold_source=d["timing_threshold_source"],
                   cues_source=d["cues_source"])
    json.dump(summary, open(work(P, 'summary.json'), 'w'), indent=1)
    print("trains:", len(trains), " clicks in trains:", int((final > 0).sum()))
    print("false by tag:", false_tags.to_dict())
    print("accept reasons:", pd.Series(why_list).value_counts().to_dict())


if __name__ == '__main__':
    main()
