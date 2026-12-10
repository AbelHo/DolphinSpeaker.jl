"""Stage 2: find echo relations between stage-1 chains.

Chain B is an "echo path" of chain A when most clicks of B follow a click of A by a delay that stays (nearly)
constant along the chain: the same emitted clicks arriving by a longer path. Unrelated trains (other animal, other
ICI) do not keep a constant delay.

echo_test(tA, tB) -> None or dict(k, d0, slope, n_in, n_span, resid)
Light's echo test; its constants come from the parameter file (configure(P), called by stage3.py).
"""
import numpy as np

DMAX = 0.030        # longest echo delay considered (s)                 environment.echo_delay_ms[1]
DMIN_ECHO = 0.0003  # shortest (detector spacing is 0.4 ms)             environment.echo_delay_ms[0]
RES_TOL = 0.00025   # largest click-to-click change of the echo delay (s); 2 % of the ICI if that is smaller
MAX_SLOPE = 0.006   # allowed delay drift (s per s)                      environment.echo_delay_drift_ms_per_s
MIN_IN = 4          # matched clicks needed                              families.min_matched
MIN_FRAC = 0.6      # coverage needed                                    families.min_coverage


def configure(P):
    global DMAX, DMIN_ECHO, RES_TOL, MAX_SLOPE, MIN_IN, MIN_FRAC
    d = P["_d"]
    DMAX, DMIN_ECHO, RES_TOL, MAX_SLOPE = d["echo_dmax_s"], d["echo_dmin_s"], d["echo_step_s"], d["echo_drift"]
    MIN_IN, MIN_FRAC = int(P["families"]["min_matched"]), float(P["families"]["min_coverage"])


def _fit_line(tb, d, tol=None):
    """robust line d = d0 + s*(t - tm); returns d0, s, tm, inlier mask"""
    tol = RES_TOL if tol is None else tol
    tm = np.median(tb)
    d0 = np.median(d); s = 0.0
    inl = np.abs(d - d0) <= 3 * tol
    for _ in range(4):
        if inl.sum() < 3: break
        x = tb[inl] - tm; y = d[inl]
        if np.ptp(x) > 1e-6:
            s = np.polyfit(x, y, 1)[0]
            s = float(np.clip(s, -MAX_SLOPE, MAX_SLOPE))
        else:
            s = 0.0
        d0 = np.median(y - s * x)
        new = np.abs(d - (d0 + s * (tb - tm))) <= tol
        if (new == inl).all(): break
        inl = new
    return d0, s, tm, inl


def _smooth_runs(tb, d, step_tol, max_hole):
    """Indices (into tb/d) that belong to runs of >= 4 consecutive clicks whose delay changes smoothly:
    each step within step_tol + MAX_SLOPE*dt, and the whole run drifting no faster than MAX_SLOPE."""
    n = len(d)
    keep = np.zeros(n, bool)
    s0 = 0
    for j in range(1, n + 1):
        brk = (j == n)
        if not brk:
            dt = tb[j] - tb[j - 1]
            brk = (dt > max_hole) or (abs(d[j] - d[j - 1]) > step_tol + MAX_SLOPE * dt)
        if brk:
            if j - s0 >= 4:
                dur = tb[j - 1] - tb[s0]
                if abs(d[j - 1] - d[s0]) <= step_tol + MAX_SLOPE * dur:
                    keep[s0:j] = True
            s0 = j
    return keep


def echo_test(tA, tB, min_in=None, min_frac=None):
    """Is B a delayed copy of A (B's clicks follow A's clicks by a slowly varying delay)?
    Tries the k-th preceding A click for k = 0.. (needed when the delay exceeds the ICI). The delay must change
    smoothly from click to click (runs of >= 4 clicks, drift <= MAX_SLOPE), which unrelated trains do not do.
    Coverage is measured both ways: cov_B = matched / B clicks inside A's span, cov_A = matched / A clicks inside
    B's span; the relation holds when the better of the two is >= min_frac."""
    min_in = MIN_IN if min_in is None else min_in
    min_frac = MIN_FRAC if min_frac is None else min_frac
    best = None
    icA = np.median(np.diff(tA)) if len(tA) > 1 else 1.0
    icB = np.median(np.diff(tB)) if len(tB) > 1 else 1.0
    tol = min(RES_TOL, 0.02 * min(icA, icB))
    kmax = int(min(8, np.ceil(DMAX / max(icA, 1e-4))))
    pos = np.searchsorted(tA, tB, side='right') - 1          # last A click at or before each b
    for k in range(0, kmax + 1):
        idx = pos - k
        ok = idx >= 0
        d = np.full(len(tB), np.nan)
        d[ok] = tB[ok] - tA[idx[ok]]
        ok &= (d >= DMIN_ECHO) & (d <= DMAX)
        if ok.sum() < min_in: continue
        w = np.where(ok)[0]
        inl = _smooth_runs(tB[w], d[w], tol, 4.5 * icB)
        n_in = int(inl.sum())
        if n_in < min_in: continue
        d0 = float(np.median(d[w][inl]))
        nB = int(((tB >= tA[0] + d0 - 0.001) & (tB <= tA[-1] + d0 + 0.001)).sum())
        nA = int(((tA >= tB[0] - d0 - 0.001) & (tA <= tB[-1] - d0 + 0.001)).sum())
        cov_B = n_in / max(nB, 1); cov_A = n_in / max(nA, 1)
        if max(cov_A, cov_B) < min_frac: continue
        dd = np.diff(d[w][inl])
        r = dict(k=k, d0=d0, slope=0.0, n_in=n_in, nA=nA, nB=nB, cov_A=cov_A, cov_B=cov_B,
                 resid=float(np.sqrt(np.mean(dd ** 2))) if len(dd) else 0.0,
                 b_idx=w[inl], a_idx=idx[w][inl])
        if best is None or (r['n_in'], -r['resid']) > (best['n_in'], -best['resid']):
            best = r
    return best


def find_relations(t, chains, minlen=5):
    """All ordered chain pairs (A, B) where B is a delayed copy of A. chains: list of node arrays."""
    ids = [c for c in range(len(chains)) if len(chains[c]) >= minlen]
    t0 = np.array([t[chains[c][0]] for c in ids]); t1 = np.array([t[chains[c][-1]] for c in ids])
    order = np.argsort(t0)
    rel = []
    for oi, ia in enumerate(order):
        A = ids[ia]
        tA = t[chains[A]]
        for ib in order[oi + 1:]:
            if t0[ib] > t1[ia] + DMAX: break
            B = ids[ib]
            tB = t[chains[B]]
            r1 = echo_test(tA, tB)      # B after A
            r2 = echo_test(tB, tA)      # A after B
            if r1 is None and r2 is None: continue
            rel.append((A, B, r1, r2))
    return rel
