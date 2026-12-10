"""Stage 1: find "path trains" = chains of detections with regular timing and consistent direction/level/spectrum.

The "light" method, generalised to any array of 2 or more sensors (K = N - 1 TDOA channels against the reference).
With the d3_dolphin_pool preset it computes exactly what light's tracker computed (same operations in the same
order), so its labels are reproduced byte for byte.

Method: every ordered pair of detections within the click-interval range gets a feature log-likelihood ratio (same
path vs. chance) from the TDOA change on every TDOA channel (weighted by xcorr; the sum is weighted by
tracker.direction_weight so that many sensors do not overcount one direction), the change of mean level, of the
channel level pattern and of the band spectrum shape. Chains are then found by dynamic programming over pairs
("edges"): the score of a chain is the sum of its edge feature LLRs plus a timing LLR for every consecutive pair of
intervals (regular ICI, with 1-2 missed clicks allowed at a cost), where the chance term uses the local rate of
detections that are at least as loud. The best chain of a segment is extracted, its detections removed, and the DP
repeated.

Run:  python3 tracker.py --params <out_dir>/params.toml      -> <out_dir>/work/chains_stage1.pkl
"""
import os, sys, pickle, time
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, load_features, columns, parser, work   # sets NUMBA_CACHE_DIR first
from math import log, exp, sqrt
import numpy as np
from numba import njit

# indices into the cue-parameter vector CP
(CP_LXMIN, CP_KNEE, CP_GROW, CP_FMAX, CP_LSCALE, CP_LCHANCE, CP_LMIN, CP_LMAX, CP_PZERO, CP_PSLOPE, CP_PMIN, CP_PMAX,
 CP_SZERO, CP_SSLOPE, CP_SMIN, CP_SMAX, CP_DIRW) = range(17)


@njit(cache=True)
def _ps(m, edges, probs):
    """probability that the same path matches in TDOA, by xcorr bin"""
    for b in range(len(edges)):
        if m < edges[b]: return probs[b]
    return probs[len(edges)]


@njit(cache=True)
def tdoa_llr(dtd, m, dt_ms, k, CH, CP, edges, probs):
    """CH[k] = (tolerance base, growth per ms, cap, chance rate) of TDOA channel k"""
    tol = CH[k, 0] + CH[k, 1] * dt_ms
    if tol > CH[k, 2]: tol = CH[k, 2]
    ps = _ps(m, edges, probs)
    pr = CH[k, 3] * tol / CH[k, 0]
    if pr > 0.95: pr = 0.95
    lm = log(ps / pr)
    lx = log((1.0 - ps) / (1.0 - pr))
    if lx < CP[CP_LXMIN]: lx = CP[CP_LXMIN]
    a = abs(dtd)
    if a <= tol: return lm
    if a >= 2.0 * tol: return lx
    f = (a - tol) / tol
    return lm + f * (lx - lm)


@njit(cache=True)
def feat_llr(i, j, t, LV, TD, XE, Bn, CH, CP, edges, probs):
    """LV[n, N]: levels (TDOA channels, then the reference); TD, XE [n, K]: TDOA and effective xcorr per channel"""
    dt_ms = (t[j] - t[i]) * 1e3
    f = 1.0 + max(0.0, dt_ms - CP[CP_KNEE]) / CP[CP_GROW]
    if f > CP[CP_FMAX]: f = CP[CP_FMAX]
    s = 0.0
    for k in range(TD.shape[1]):
        s += tdoa_llr(TD[j, k] - TD[i, k], min(XE[i, k], XE[j, k]), dt_ms, k, CH, CP, edges, probs)
    if CP[CP_DIRW] != 1.0: s *= CP[CP_DIRW]
    N = LV.shape[1]
    dm = 0.0
    for c in range(N):
        dm += LV[j, c] - LV[i, c]
    dm = dm / N
    sL = CP[CP_LSCALE] * f
    a = abs(dm)
    dens = 0.85 * exp(-a / sL) / (2.0 * sL) + 0.15 * exp(-a / (4.0 * sL)) / (8.0 * sL)
    l = log(dens * CP[CP_LCHANCE])
    if l < CP[CP_LMIN]: l = CP[CP_LMIN]
    if l > CP[CP_LMAX]: l = CP[CP_LMAX]
    acc = 0.0
    for c in range(N):
        acc += ((LV[j, c] - LV[i, c]) - dm) ** 2
    pat = sqrt(acc / N)
    sf = sqrt(f)
    lp = CP[CP_PZERO] - CP[CP_PSLOPE] * pat / sf
    if lp < CP[CP_PMIN]: lp = CP[CP_PMIN]
    if lp > CP[CP_PMAX]: lp = CP[CP_PMAX]
    acc = 0.0
    nb_ = Bn.shape[1]
    for k in range(nb_):
        d = Bn[i, k] - Bn[j, k]
        acc += d * d
    ds = sqrt(acc / nb_)
    lsp = CP[CP_SZERO] - CP[CP_SSLOPE] * ds / sf
    if lsp < CP[CP_SMIN]: lsp = CP[CP_SMIN]
    if lsp > CP[CP_SMAX]: lsp = CP[CP_SMAX]
    return s + l + lp + lsp


def fa(a):
    """the feature arrays feat_llr takes after (i, j, t)"""
    return (a['LV'], a['TD'], a['XE'], a['Bn'], a['CH'], a['CP'], a['edges'], a['probs'])


@njit(cache=True)
def build_edges(t, LV, TD, XE, Bn, CH, CP, edges, probs, dmin, dmax, fprune):
    n = len(t)
    # pass 1: count
    cnt = np.zeros(n + 1, np.int64)
    for i in range(n):
        j = i + 1
        while j < n and t[j] - t[i] <= dmax:
            if t[j] - t[i] >= dmin:
                if feat_llr(i, j, t, LV, TD, XE, Bn, CH, CP, edges, probs) >= fprune:
                    cnt[i + 1] += 1
            j += 1
    estart = np.cumsum(cnt)
    ne = estart[n]
    esrc = np.empty(ne, np.int64); edst = np.empty(ne, np.int64); efeat = np.empty(ne, np.float64)
    for i in range(n):
        k = estart[i]
        j = i + 1
        while j < n and t[j] - t[i] <= dmax:
            if t[j] - t[i] >= dmin:
                f = feat_llr(i, j, t, LV, TD, XE, Bn, CH, CP, edges, probs)
                if f >= fprune:
                    esrc[k] = i; edst[k] = j; efeat[k] = f; k += 1
            j += 1
    # incoming CSR (edge ids ordered by src)
    icnt = np.zeros(n + 1, np.int64)
    for e in range(ne):
        icnt[edst[e] + 1] += 1
    in_ptr = np.cumsum(icnt)
    fill = in_ptr[:-1].copy()
    in_idx = np.empty(ne, np.int64)
    for e in range(ne):
        d = edst[e]
        in_idx[fill[d]] = e; fill[d] += 1
    return estart, esrc, edst, efeat, in_ptr, in_idx


def build_edges_P(a, P, dmin, dmax, fprune):
    return build_edges(a['t'], *fa(a), dmin, dmax, fprune)


@njit(cache=True)
def find_edge(i, j, estart, edst):
    """edge id of (i -> j) or -1 (edges of i are sorted by dst)"""
    lo = estart[i]; hi = estart[i + 1] - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        d = edst[mid]
        if d == j: return mid
        if d < j: lo = mid + 1
        else: hi = mid - 1
    return -1


@njit(cache=True)
def mark_blocked(estart, esrc, edst, efeat, bthr):
    """An edge (i -> j) is blocked when some detection k between them matches both i and j strongly
    (feature LLR >= bthr on both sides): a chain may not skip over a click that clearly belongs to it."""
    ne = len(esrc)
    blocked = np.zeros(ne, np.bool_)
    n = len(estart) - 1
    for i in range(n):
        for e1 in range(estart[i], estart[i + 1]):
            if efeat[e1] < bthr: continue
            k = edst[e1]
            # every strong edge (k -> j) blocks (i -> j)
            for e2 in range(estart[k], estart[k + 1]):
                if efeat[e2] < bthr: continue
                e = find_edge(i, edst[e2], estart, edst)
                if e >= 0: blocked[e] = True
    return blocked


@njit(cache=True)
def sig_rho(ici_s, kn, sv, st):
    """spread of log(interval ratio) at base interval ici_s: piecewise linear over the knots (ms)"""
    ms = ici_s * 1e3
    if ms <= kn[0]: return sv[0]
    for q in range(len(kn) - 1):
        if ms <= kn[q + 1]: return sv[q] + st[q] * (ms - kn[q]) / (kn[q + 1] - kn[q])
    return sv[len(sv) - 1]


@njit(cache=True)
def timing_llr(base, d2, m2, lamj, kn, sv, st, TP):
    """LLR that the next click falls d2 after the last one, given base ICI `base` and that d2 spans m2+1 intervals
    (m2 = 0: next click, 1: one click missed, 2: two missed); -1e9 if outside the gate.
    TP = (timing spread factor, penalty one missed, penalty two missed)."""
    if m2 == 0:
        g = 0.4; sc = 1.0; pen = 0.0
    elif m2 == 1:
        g = 0.2; sc = 1.2; pen = TP[1]
    else:
        g = 0.15; sc = 1.2; pen = TP[2]
    rho = log(d2 / ((m2 + 1) * base))
    if abs(rho) > g: return -1e9
    s = sig_rho(base, kn, sv, st) * TP[0] * sc
    dens = 0.9 * exp(-rho * rho / (2.0 * s * s)) / (s * 2.5066) + 0.1 * exp(-rho * rho / (18.0 * s * s)) / (3.0 * s * 2.5066)
    return log(dens / (lamj * d2)) - pen


def ta(a):
    """the timing arrays timing_llr takes after (base, d2, m2, lamj)"""
    return (a['kn'], a['sv'], a['st'], a['TP'])


@njit(cache=True)
def run_dp(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, link_min, blocked, kn, sv, st, TP):
    """S[e, m]: best score of a chain ending with edge e, where e spans m+1 base intervals. P: predecessor state
    (edge*3 + m) or -1 for a chain start."""
    for i in range(n0, n1):
        if not alive[i]:
            for e in range(estart[i], estart[i + 1]):
                for m in range(3):
                    S[e, m] = -1e9; P[e, m] = -1
            continue
        for e in range(estart[i], estart[i + 1]):
            j = edst[e]
            if (not alive[j]) or blocked[e]:
                for m in range(3):
                    S[e, m] = -1e9; P[e, m] = -1
                continue
            d2 = t[j] - t[i]
            fe = efeat[e]
            for m2 in range(3):
                best = -1e9; bp = -1
                if m2 == 0:
                    best = fe - log(lam[j] * d2 * 5.5)
                for q in range(in_ptr[i], in_ptr[i + 1]):
                    e1 = in_idx[q]
                    d1 = t[i] - t[esrc[e1]]
                    r = d2 / d1
                    if r > 4.8 or r < 0.2: continue
                    for m1 in range(3):
                        s1 = S[e1, m1]
                        if s1 < -1e8: continue
                        tim = timing_llr(d1 / (m1 + 1), d2, m2, lam[j], kn, sv, st, TP)
                        if tim < -1e8: continue
                        link = fe + tim
                        if link < link_min: continue
                        v = s1 + link
                        if v > best:
                            best = v; bp = e1 * 3 + m1
                S[e, m2] = best; P[e, m2] = bp


@njit(cache=True)
def best_edge(n0, n1, estart, S):
    be = -1; bm = 0; bs = -1e9
    for e in range(estart[n0], estart[n1]):
        for m in range(3):
            if S[e, m] > bs:
                bs = S[e, m]; be = e; bm = m
    return be, bm, bs


@njit(cache=True)
def invalidate_incoming(x, in_ptr, in_idx, S):
    for q in range(in_ptr[x], in_ptr[x + 1]):
        for m in range(3):
            S[in_idx[q], m] = -1e9


def prepare(df, P):
    """Arrays used by every stage (TDOA in samples at 192 kHz), with the parameter arrays the numba code takes."""
    d = P["_d"]; F = P["features"]; C = P["cues"]
    c = columns(P)
    s = d["tdoa_scale"]
    K = d["K"]; n = len(df)
    t = df.peak_time_s.values.astype(np.float64)
    LV = np.empty((n, K + 1)); TD = np.empty((n, K)); XC = np.empty((n, K))
    for k in range(K):
        LV[:, k] = df[c["L"][k]].values.astype(np.float64)
        TD[:, k] = df[c["td"][k]].values.astype(np.float64) * s
        XC[:, k] = df[c["xc"][k]].values.astype(np.float64)
    LV[:, K] = df[c["L_ref"]].values.astype(np.float64)
    EDGE = d["edge"]; cap = float(F["implausible_xcorr_cap"])
    edge = np.abs(TD) >= EDGE
    check = P["array"]["check"]
    if check == "triangle":
        # light's rule: an equilateral array with the reference at one corner: (td_a, td_b) inside the ellipse below
        maxt = d["triangle_maxt"]
        td3, td4 = TD[:, 0], TD[:, 1]
        q = (td3 ** 2 - td3 * td4 + td4 ** 2) / (maxt ** 2 * 0.75)
        bad = (q > 1.3) | (np.abs(td3) >= EDGE) | (np.abs(td4) >= EDGE)
        XE = np.empty((n, K))
        for k in range(K):
            xe = np.where(bad, np.minimum(XC[:, k], cap), XC[:, k])
            XE[:, k] = np.where(np.abs(TD[:, k]) >= EDGE, 0.0, xe)
    else:
        M = np.asarray(d["max_tdoa"]); Mp = np.asarray(d["max_tdoa_pair"]); slack = d["slack"]
        fail = np.zeros((n, K), bool)
        if check == "pairwise":
            fail |= np.abs(TD) > (M + slack)[None, :]
            for k in range(K):
                for j in range(k + 1, K):
                    pf = (np.abs(TD[:, k] - TD[:, j]) > Mp[k, j] + slack) & ~edge[:, k] & ~edge[:, j]
                    fail[:, k] |= pf & (XC[:, k] <= XC[:, j])        # blame the less reliable channel of the pair
                    fail[:, j] |= pf & (XC[:, j] <= XC[:, k])
        XE = np.where(fail | edge, np.minimum(XC, cap), XC)
        XE = np.where(edge, 0.0, XE)
        q = np.max(np.abs(TD) / M[None, :], axis=1)                  # |TDOA| relative to the limit (reporting)
    bands = [col for col in df.columns if col.startswith('bp_')]
    B = df[bands].values.astype(np.float64)
    B = B[:, np.isfinite(B).any(axis=0)]                              # bands above the Nyquist frequency are empty
    Bn = np.clip(B - B.max(axis=1, keepdims=True), float(F["spectrum_floor_db"]), 0.0)[:, int(F["skip_first_bands"]):]
    Bn = np.ascontiguousarray(Bn)
    Lm = LV[:, 0].copy()
    for k in range(1, K + 1):
        Lm = Lm + LV[:, k]
    Lm = Lm / float(K + 1)
    CH = np.ascontiguousarray(np.c_[d["ch_tol0"], d["ch_grow"], d["ch_cap"], d["ch_crate"]], dtype=np.float64)
    CP = np.array([C["tdoa_mismatch_floor"], C["level_knee_ms"], C["level_growth_ms"], C["level_growth_max"],
                   C["level_scale_db"], C["level_chance_db"], C["level_llr_range"][0], C["level_llr_range"][1],
                   C["pattern_zero"], C["pattern_slope"], C["pattern_llr_range"][0], C["pattern_llr_range"][1],
                   C["spectrum_zero"], C["spectrum_slope"], C["spectrum_llr_range"][0], C["spectrum_llr_range"][1],
                   d["direction_weight"]], np.float64)
    TP = np.array([C["timing_spread_factor"], C["missed_click_penalty"][0], C["missed_click_penalty"][1]], np.float64)
    return dict(t=t, LV=np.ascontiguousarray(LV), TD=np.ascontiguousarray(TD), XC=XC, XE=np.ascontiguousarray(XE),
                q=q, Bn=Bn, Lm=Lm, Lref=LV[:, K].copy(), CH=CH, CP=CP,
                edges=np.array(C["xcorr_edges"], np.float64), probs=np.array(C["xcorr_match_prob"], np.float64),
                kn=d["sig_knots"], sv=d["sig_vals"], st=d["sig_steps"], TP=TP, K=K)


@njit(cache=True)
def local_rate(t, Lm, half, margin):
    """rate (1/s) of detections within +-half s that are at least as loud as (own level - margin)"""
    n = len(t)
    lam = np.empty(n, np.float64)
    lo = 0; hi = 0
    for i in range(n):
        while t[i] - t[lo] > half: lo += 1
        while hi < n and t[hi] - t[i] <= half: hi += 1
        c = 0
        thr = Lm[i] - margin
        for k in range(lo, hi):
            if Lm[k] >= thr: c += 1
        lam[i] = c / (2.0 * half)
    return lam


def extract_chains(a, P, verbose=True):
    d = P["_d"]; T = P["tracker"]
    t = a['t']; n = len(t)
    lam = local_rate(t, a['Lm'], d["rate_half_s"], float(T["rate_margin_db"]))
    t0 = time.time()
    estart, esrc, edst, efeat, in_ptr, in_idx = build_edges(t, *fa(a), d["dmin_s"], d["dmax_s"], float(T["prune_llr"]))
    if verbose: print(f"edges: {len(esrc)} ({len(esrc)/n:.1f} per detection) built in {time.time()-t0:.1f}s", flush=True)
    blocked = mark_blocked(estart, esrc, edst, efeat, float(T["block_llr"]))
    if verbose: print(f"blocked edges: {blocked.sum()}", flush=True)
    S = np.full((len(esrc), 3), -1e9); Pr = np.full((len(esrc), 3), -1, np.int64)
    alive = np.ones(n, np.bool_)
    link_min = float(T["link_min_llr"]); tmin = float(T["min_chain_score"]); dmax = d["dmax_s"]
    # segments: no edge spans a gap > the longest interval
    brk = np.where(np.diff(t) > dmax)[0] + 1
    seg0 = np.r_[0, brk]; seg1 = np.r_[brk, n]
    chains = []
    t0 = time.time()
    for si, (n0, n1) in enumerate(zip(seg0, seg1)):
        if n1 - n0 < 3: continue
        run_dp(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, Pr, link_min, blocked, *ta(a))
        while True:
            be, bm, bs = best_edge(n0, n1, estart, S)
            if be < 0 or bs < tmin: break
            nodes = [edst[be]]; e = be; m = bm
            while e >= 0:
                nodes.append(esrc[e])
                p = Pr[e, m]
                if p < 0: break
                e = p // 3; m = p % 3
            nodes = np.array(nodes[::-1])
            chains.append((nodes, float(bs)))
            alive[nodes] = False
            for x in nodes: invalidate_incoming(x, in_ptr, in_idx, S)
            run_dp(int(nodes[0]), n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, Pr, link_min, blocked, *ta(a))
        if verbose and si % 100 == 0:
            print(f"segment {si}/{len(seg0)} nodes {n0}-{n1} chains so far {len(chains)} elapsed {time.time()-t0:.0f}s", flush=True)
    if verbose: print(f"done: {len(chains)} chains in {time.time()-t0:.0f}s", flush=True)
    return chains, lam


if __name__ == '__main__':
    P = load_params(parser(__doc__).parse_args().params)
    df = load_features(P)
    a = prepare(df, P)
    chains, lam = extract_chains(a, P)
    with open(work(P, 'chains_stage1.pkl'), 'wb') as f:
        pickle.dump(dict(chains=chains, lam=lam), f)
    ln = np.array([len(c[0]) for c in chains]); sc = np.array([c[1] for c in chains])
    mn = int(P["species"]["min_train_clicks"])
    print(f"chains: {len(chains)}  with n>={mn}: {(ln >= mn).sum()}  detections in n>={mn} chains: {ln[ln >= mn].sum()}")
    if len(chains):
        print("length quantiles:", np.quantile(ln, [.1, .25, .5, .75, .9, .99]), "max", ln.max())
        print("score quantiles:", np.quantile(sc, [.1, .25, .5, .75, .9, .99]).round(1))
