"""Per-chain statistics used for the acceptance rule (timing regularity, direction support, feature evidence).

Direction support of an interval (two consecutive clicks): a TDOA channel is reliable there when both clicks have
xcorr >= features.support_xcorr, and supports when it is reliable and its TDOA changed by at most the tolerance; the
interval is supported when at least max(1, ceil(reliable channels / 2)) channels support it. With 2 TDOA channels
this is light's rule (either channel supports).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: F401  (sets NUMBA_CACHE_DIR before numba loads)
import numpy as np, pandas as pd
import tracker


def chain_stats(a, nodes, score, P):
    t = a['t']; n = len(nodes)
    d = np.diff(t[nodes])
    rho = np.diff(np.log(d)) if n > 2 else np.array([])
    ar = np.abs(rho)
    reg = ar <= 0.1
    skip = (np.abs(ar - np.log(2)) <= 0.15) | (np.abs(ar - np.log(3)) <= 0.12)
    F = tracker.fa(a)
    feats = np.array([tracker.feat_llr(nodes[k], nodes[k+1], t, *F) for k in range(n-1)])
    i = nodes[:-1]; j = nodes[1:]
    dtms = d * 1e3
    CH = a['CH']; TD = a['TD']; XE = a['XE']
    thr = float(P["features"]["support_xcorr"])
    nrel = np.zeros(n - 1, int); nsup = np.zeros(n - 1, int); ok_all = np.ones(n - 1, bool)
    for k in range(a['K']):
        tol = np.minimum(CH[k, 0] + CH[k, 1] * dtms, CH[k, 2])
        m = np.minimum(XE[i, k], XE[j, k])
        ok = np.abs(TD[j, k] - TD[i, k]) <= tol
        rel = m >= thr
        nrel += rel; nsup += ok & rel; ok_all &= ok
    supported = nsup >= np.maximum(1, (nrel + 1) // 2)
    Lm = a['Lm'][nodes]
    return dict(n=n, score=score, spl=score / (n - 1), t0=t[nodes[0]], t1=t[nodes[-1]], ici_med=np.median(d) * 1e3,
                rho_med=np.median(ar) if len(ar) else np.nan, rho_mean=np.mean(np.minimum(ar, 0.4)) if len(ar) else np.nan,
                f_reg=reg.mean() if len(ar) else np.nan, n_reg=int(reg.sum()), f_skip=skip.mean() if len(ar) else np.nan,
                f_irr=(~reg & ~skip).mean() if len(ar) else np.nan,
                feat_mean=feats.mean(), feat_med=np.median(feats),
                sup_any=supported.mean(), sup_all=((nsup == nrel) & (nrel > 0)).mean(), match_all=ok_all.mean(),
                L_med=np.median(Lm), L_sd=np.std(Lm), dL_med=np.median(np.abs(np.diff(Lm))),
                lam_med=np.nan)


def table(a, chains, P):
    return pd.DataFrame([chain_stats(a, np.asarray(c[0]), c[1], P) for c in chains])
