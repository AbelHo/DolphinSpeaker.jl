"""Stage 1: find "path trains" = chains of detections with regular timing and consistent direction/level/spectrum.

Ported unchanged from the "light" run (manual_clicktrains_20261112_light/scripts/tracker.py); only the data
preparation reads its column names, sample rate and array facts from the config. Internally the reference channel is
called "5" and the two TDOA channels "3" and "4" (as in the recording the method was built on).

Method: every ordered pair of detections 1-250 ms apart gets a feature log-likelihood ratio (same path vs. chance)
from the TDOA change on both channels (weighted by xcorr), the change of mean level, of the channel level pattern
and of the band spectrum shape. Chains are then found by dynamic programming over pairs ("edges"): the score of a
chain is the sum of its edge feature LLRs plus a timing LLR for every consecutive pair of intervals (regular ICI,
with 1-2 missed clicks allowed at a cost), where the chance term uses the local rate of detections that are at least
as loud. The best chain of a segment is extracted, its detections removed, and the DP repeated.

Run:  python3 tracker.py --config <out_dir>/config.json      -> <out_dir>/work/chains_stage1.pkl
"""
import os, sys, pickle, time
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, load_features, columns, parser, work, REF_FS   # sets NUMBA_CACHE_DIR first
from math import log, exp, sqrt
import numpy as np
from numba import njit

DMIN = 1.0e-3      # shortest inter-click interval considered (s)
DMAX = 0.25        # longest interval between consecutive chain members (s)
F_PRUNE = -2.0     # edges with a feature LLR below this are dropped
T_MIN = 8.0        # chains are extracted while the best chain score is at least this
B_THR = 4.5        # an edge is blocked if an in-between detection matches both ends with a feature LLR >= this
LINK_MIN = 0.0     # a chain is only extended by links whose own LLR (features + timing) is at least this
MAXT = 22.4        # physical TDOA limit (samples at 192 kHz); prepare() takes it from the config
EDGE = 28.9        # |TDOA| at the edge of the +-0.15 ms lag search of click_features.jl = a failed estimate


@njit(cache=True)
def _ps(m):
    if m < 0.3: return 0.30
    if m < 0.4: return 0.45
    if m < 0.5: return 0.68
    if m < 0.6: return 0.82
    if m < 0.7: return 0.92
    if m < 0.8: return 0.97
    return 0.99


@njit(cache=True)
def tdoa_llr(dtd, m, dt_ms):
    tol = 0.6 + 0.015 * dt_ms
    if tol > 2.5: tol = 2.5
    ps = _ps(m)
    pr = 0.04 * tol / 0.6
    lm = log(ps / pr)
    lx = log((1.0 - ps) / (1.0 - pr))
    if lx < -3.5: lx = -3.5
    a = abs(dtd)
    if a <= tol: return lm
    if a >= 2.0 * tol: return lx
    f = (a - tol) / tol
    return lm + f * (lx - lm)


@njit(cache=True)
def feat_llr(i, j, t, L3, L4, L5, td3, td4, xe3, xe4, Bn):
    dt_ms = (t[j] - t[i]) * 1e3
    f = 1.0 + max(0.0, dt_ms - 16.0) / 40.0
    if f > 3.0: f = 3.0
    s = tdoa_llr(td3[j] - td3[i], min(xe3[i], xe3[j]), dt_ms) + tdoa_llr(td4[j] - td4[i], min(xe4[i], xe4[j]), dt_ms)
    d3 = L3[j] - L3[i]; d4 = L4[j] - L4[i]; d5 = L5[j] - L5[i]
    dm = (d3 + d4 + d5) / 3.0
    sL = 0.8 * f
    a = abs(dm)
    dens = 0.85 * exp(-a / sL) / (2.0 * sL) + 0.15 * exp(-a / (4.0 * sL)) / (8.0 * sL)
    l = log(dens * 12.0)
    if l < -4.0: l = -4.0
    if l > 2.0: l = 2.0
    pat = sqrt(((d3 - dm) ** 2 + (d4 - dm) ** 2 + (d5 - dm) ** 2) / 3.0)
    sf = sqrt(f)
    lp = 1.5 - 1.5 * pat / sf
    if lp < -2.5: lp = -2.5
    if lp > 1.2: lp = 1.2
    acc = 0.0
    nb_ = Bn.shape[1]
    for k in range(nb_):
        d = Bn[i, k] - Bn[j, k]
        acc += d * d
    ds = sqrt(acc / nb_)
    lsp = 1.55 - 0.55 * ds / sf
    if lsp < -2.5: lsp = -2.5
    if lsp > 1.2: lsp = 1.2
    return s + l + lp + lsp


@njit(cache=True)
def build_edges(t, L3, L4, L5, td3, td4, xe3, xe4, Bn, dmin, dmax, fprune):
    n = len(t)
    # pass 1: count
    cnt = np.zeros(n + 1, np.int64)
    for i in range(n):
        j = i + 1
        while j < n and t[j] - t[i] <= dmax:
            if t[j] - t[i] >= dmin:
                if feat_llr(i, j, t, L3, L4, L5, td3, td4, xe3, xe4, Bn) >= fprune:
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
                f = feat_llr(i, j, t, L3, L4, L5, td3, td4, xe3, xe4, Bn)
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
def sig_rho(ici_s):
    ms = ici_s * 1e3
    if ms <= 5.0: return 0.04
    if ms <= 20.0: return 0.04 + 0.04 * (ms - 5.0) / 15.0
    if ms <= 50.0: return 0.08 + 0.04 * (ms - 20.0) / 30.0
    return 0.12


@njit(cache=True)
def timing_llr(base, d2, m2, lamj):
    """LLR that the next click falls d2 after the last one, given base ICI `base` and that d2 spans m2+1 intervals
    (m2 = 0: next click, 1: one click missed, 2: two missed); -1e9 if outside the gate."""
    if m2 == 0:
        g = 0.4; sc = 1.0; pen = 0.0
    elif m2 == 1:
        g = 0.2; sc = 1.2; pen = 1.6
    else:
        g = 0.15; sc = 1.2; pen = 3.2
    rho = log(d2 / ((m2 + 1) * base))
    if abs(rho) > g: return -1e9
    s = sig_rho(base) * sc
    dens = 0.9 * exp(-rho * rho / (2.0 * s * s)) / (s * 2.5066) + 0.1 * exp(-rho * rho / (18.0 * s * s)) / (3.0 * s * 2.5066)
    return log(dens / (lamj * d2)) - pen


@njit(cache=True)
def run_dp(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, link_min, blocked):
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
                        tim = timing_llr(d1 / (m1 + 1), d2, m2, lam[j])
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


def prepare(df, cfg=None):
    """Arrays used by every stage. With cfg=None the original D3 layout is assumed (ref ch5, TDOA ch3/ch4,
    192 kHz, equilateral 0.18 m triangle)."""
    c = columns(cfg) if cfg else dict(L_ref="pp_db_ch5", L_a="pp_db_ch3", L_b="pp_db_ch4", td_a="tdoa_ch3_smp",
                                      td_b="tdoa_ch4_smp", xc_a="xcorr_ch3", xc_b="xcorr_ch4")
    s = REF_FS / float(cfg["sample_rate_hz"]) if cfg else 1.0          # TDOA in samples at 192 kHz
    maxt = float(cfg["max_tdoa_samples"]) * s if cfg else MAXT
    equi = bool(cfg["equilateral_array"]) if cfg else True
    t = df.peak_time_s.values.astype(np.float64)
    L5 = df[c["L_ref"]].values.astype(np.float64); L3 = df[c["L_a"]].values.astype(np.float64); L4 = df[c["L_b"]].values.astype(np.float64)
    td3 = df[c["td_a"]].values.astype(np.float64) * s; td4 = df[c["td_b"]].values.astype(np.float64) * s
    xc3 = df[c["xc_a"]].values.astype(np.float64); xc4 = df[c["xc_b"]].values.astype(np.float64)
    # an equilateral array with the reference at one corner: (td3, td4) must lie inside the ellipse below
    q = (td3 ** 2 - td3 * td4 + td4 ** 2) / (maxt ** 2 * 0.75) if equi else np.zeros_like(td3)
    bad = (q > 1.3) | (np.abs(td3) >= EDGE) | (np.abs(td4) >= EDGE)
    xe3 = np.where(bad, np.minimum(xc3, 0.35), xc3)
    xe4 = np.where(bad, np.minimum(xc4, 0.35), xc4)
    xe3 = np.where(np.abs(td3) >= EDGE, 0.0, xe3); xe4 = np.where(np.abs(td4) >= EDGE, 0.0, xe4)
    bands = [c for c in df.columns if c.startswith('bp_')]
    B = df[bands].values.astype(np.float64)
    Bn = np.clip(B - B.max(axis=1, keepdims=True), -25.0, 0.0)[:, 1:]
    Bn = np.ascontiguousarray(Bn)
    Lm = (L3 + L4 + L5) / 3.0
    return dict(t=t, L3=L3, L4=L4, L5=L5, Lm=Lm, td3=td3, td4=td4, xc3=xc3, xc4=xc4, xe3=xe3, xe4=xe4, q=q, Bn=Bn)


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


def extract_chains(a, verbose=True):
    t = a['t']; n = len(t)
    lam = local_rate(t, a['Lm'], 0.05, 3.0)
    t0 = time.time()
    estart, esrc, edst, efeat, in_ptr, in_idx = build_edges(t, a['L3'], a['L4'], a['L5'], a['td3'], a['td4'], a['xe3'], a['xe4'], a['Bn'], DMIN, DMAX, F_PRUNE)
    if verbose: print(f"edges: {len(esrc)} ({len(esrc)/n:.1f} per detection) built in {time.time()-t0:.1f}s", flush=True)
    blocked = mark_blocked(estart, esrc, edst, efeat, B_THR)
    if verbose: print(f"blocked edges: {blocked.sum()}", flush=True)
    S = np.full((len(esrc), 3), -1e9); P = np.full((len(esrc), 3), -1, np.int64)
    alive = np.ones(n, np.bool_)
    # segments: no edge spans a gap > DMAX
    brk = np.where(np.diff(t) > DMAX)[0] + 1
    seg0 = np.r_[0, brk]; seg1 = np.r_[brk, n]
    chains = []
    t0 = time.time()
    for si, (n0, n1) in enumerate(zip(seg0, seg1)):
        if n1 - n0 < 3: continue
        run_dp(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, LINK_MIN, blocked)
        while True:
            be, bm, bs = best_edge(n0, n1, estart, S)
            if be < 0 or bs < T_MIN: break
            nodes = [edst[be]]; e = be; m = bm
            while e >= 0:
                nodes.append(esrc[e])
                p = P[e, m]
                if p < 0: break
                e = p // 3; m = p % 3
            nodes = np.array(nodes[::-1])
            chains.append((nodes, float(bs)))
            alive[nodes] = False
            for x in nodes: invalidate_incoming(x, in_ptr, in_idx, S)
            run_dp(int(nodes[0]), n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, LINK_MIN, blocked)
        if verbose and si % 100 == 0:
            print(f"segment {si}/{len(seg0)} nodes {n0}-{n1} chains so far {len(chains)} elapsed {time.time()-t0:.0f}s", flush=True)
    if verbose: print(f"done: {len(chains)} chains in {time.time()-t0:.0f}s", flush=True)
    return chains, lam


if __name__ == '__main__':
    cfg = load_config(parser(__doc__).parse_args().config)
    df = load_features(cfg)
    a = prepare(df, cfg)
    chains, lam = extract_chains(a)
    with open(work(cfg, 'chains_stage1.pkl'), 'wb') as f:
        pickle.dump(dict(chains=chains, lam=lam), f)
    ln = np.array([len(c[0]) for c in chains]); sc = np.array([c[1] for c in chains])
    print("chains:", len(chains), " with n>=5:", (ln >= 5).sum(), " detections in n>=5 chains:", ln[ln >= 5].sum())
    print("length quantiles:", np.quantile(ln, [.1, .25, .5, .75, .9, .99]), "max", ln.max())
    print("score quantiles:", np.quantile(sc, [.1, .25, .5, .75, .9, .99]).round(1))
