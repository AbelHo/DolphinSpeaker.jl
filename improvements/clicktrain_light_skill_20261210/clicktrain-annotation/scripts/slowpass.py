"""Stage 1b: slow / irregular trains among the detections that stage 1 left unchained.

Same DP as tracker.py but with intervals of 30-500 ms, a loose timing model (interval ratio 0.47-2.1, no
missed-click states) and only edges with positive feature evidence (in practice: matching direction).
Ported unchanged from the "light" run; paths come from the config.
Run: python3 slowpass.py --config <out_dir>/config.json  -> <out_dir>/work/chains_slow.pkl
"""
import os, sys, pickle, time
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, load_features, parser, work   # sets NUMBA_CACHE_DIR first
from math import log, exp
import numpy as np
from numba import njit
import tracker

S_DMIN = 0.030; S_DMAX = 0.5; S_FPRUNE = 1.0; S_SIG = 0.3; S_GATE = 0.75; S_TMIN = 8.0


@njit(cache=True)
def run_dp_slow(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, blocked, sig, gate):
    for i in range(n0, n1):
        for e in range(estart[i], estart[i + 1]):
            j = edst[e]
            if (not alive[i]) or (not alive[j]) or blocked[e]:
                S[e] = -1e9; P[e] = -1
                continue
            d2 = t[j] - t[i]
            fe = efeat[e]
            best = fe - log(lam[j] * d2 * 5.5); bp = -1
            for q in range(in_ptr[i], in_ptr[i + 1]):
                e1 = in_idx[q]
                s1 = S[e1]
                if s1 < -1e8: continue
                d1 = t[i] - t[esrc[e1]]
                rho = log(d2 / d1)
                if abs(rho) > gate: continue
                dens = 0.9 * exp(-rho * rho / (2.0 * sig * sig)) / (sig * 2.5066) + 0.1 * exp(-rho * rho / (18.0 * sig * sig)) / (3.0 * sig * 2.5066)
                link = fe + log(dens / (lam[j] * d2))
                if link < 0.0: continue
                v = s1 + link
                if v > best:
                    best = v; bp = e1
            S[e] = best; P[e] = bp


@njit(cache=True)
def best_edge1(e0, e1, S):
    be = -1; bs = -1e9
    for e in range(e0, e1):
        if S[e] > bs:
            bs = S[e]; be = e
    return be, bs


def extract_slow(a, lam_full, sub):
    """sub: indices (into the full table) of the detections to use"""
    t = a['t'][sub]; n = len(t)
    args = [np.ascontiguousarray(a[k][sub]) for k in ('L3', 'L4', 'L5', 'td3', 'td4', 'xe3', 'xe4')]
    Bn = np.ascontiguousarray(a['Bn'][sub])
    lam = lam_full[sub]
    estart, esrc, edst, efeat, in_ptr, in_idx = tracker.build_edges(t, *args, Bn, S_DMIN, S_DMAX, S_FPRUNE)
    blocked = tracker.mark_blocked(estart, esrc, edst, efeat, tracker.B_THR)
    print(f"slow pass: {n} detections, {len(esrc)} edges, {blocked.sum()} blocked", flush=True)
    S = np.full(len(esrc), -1e9); P = np.full(len(esrc), -1, np.int64)
    alive = np.ones(n, np.bool_)
    brk = np.where(np.diff(t) > S_DMAX)[0] + 1
    seg0 = np.r_[0, brk]; seg1 = np.r_[brk, n]
    chains = []
    for n0, n1 in zip(seg0, seg1):
        if n1 - n0 < 3: continue
        run_dp_slow(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, blocked, S_SIG, S_GATE)
        while True:
            be, bs = best_edge1(estart[n0], estart[n1], S)
            if be < 0 or bs < S_TMIN: break
            nodes = [edst[be]]; e = be
            while e >= 0:
                nodes.append(esrc[e]); e = P[e]
            nodes = np.array(nodes[::-1])
            chains.append((sub[nodes], float(bs)))
            alive[nodes] = False
            run_dp_slow(n0, n1, t, lam, estart, esrc, edst, efeat, in_ptr, in_idx, alive, S, P, blocked, S_SIG, S_GATE)
    return chains


if __name__ == '__main__':
    cfg = load_config(parser(__doc__).parse_args().config)
    df = load_features(cfg); a = tracker.prepare(df, cfg)
    raw = pickle.load(open(work(cfg, 'chains_stage1.pkl'), 'rb'))
    used = np.zeros(len(df), bool)
    for nodes, sc in raw['chains']:
        if len(nodes) >= 5: used[nodes] = True
    sub = np.where(~used)[0]
    t0 = time.time()
    chains = extract_slow(a, raw['lam'], sub)
    ln = np.array([len(c[0]) for c in chains])
    print(f"slow chains: {len(chains)}; n>=5: {(ln >= 5).sum()}; detections in n>=5: {ln[ln >= 5].sum()}; {time.time()-t0:.0f}s")
    pickle.dump(dict(chains=chains), open(work(cfg, 'chains_slow.pkl'), 'wb'))
