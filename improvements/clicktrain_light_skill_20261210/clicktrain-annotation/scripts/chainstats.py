"""Per-chain statistics used for the acceptance rule (timing regularity, direction support, feature evidence).
Ported unchanged from the "light" run."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: F401  (sets NUMBA_CACHE_DIR before numba loads)
import numpy as np, pandas as pd
import tracker

def chain_stats(a, nodes, score):
    t = a['t']; n = len(nodes)
    d = np.diff(t[nodes])
    rho = np.diff(np.log(d)) if n > 2 else np.array([])
    ar = np.abs(rho)
    reg = ar <= 0.1
    skip = (np.abs(ar - np.log(2)) <= 0.15) | (np.abs(ar - np.log(3)) <= 0.12)
    feats = np.array([tracker.feat_llr(nodes[k], nodes[k+1], t, a['L3'], a['L4'], a['L5'], a['td3'], a['td4'], a['xe3'], a['xe4'], a['Bn']) for k in range(n-1)])
    i = nodes[:-1]; j = nodes[1:]
    dtms = d * 1e3
    tol = np.minimum(0.6 + 0.015 * dtms, 2.5)
    m3 = np.minimum(a['xe3'][i], a['xe3'][j]); m4 = np.minimum(a['xe4'][i], a['xe4'][j])
    ok3 = np.abs(a['td3'][j] - a['td3'][i]) <= tol; ok4 = np.abs(a['td4'][j] - a['td4'][i]) <= tol
    sup3 = ok3 & (m3 >= 0.5); sup4 = ok4 & (m4 >= 0.5)
    Lm = a['Lm'][nodes]
    return dict(n=n, score=score, spl=score / (n - 1), t0=t[nodes[0]], t1=t[nodes[-1]], ici_med=np.median(d) * 1e3,
                rho_med=np.median(ar) if len(ar) else np.nan, rho_mean=np.mean(np.minimum(ar, 0.4)) if len(ar) else np.nan,
                f_reg=reg.mean() if len(ar) else np.nan, n_reg=int(reg.sum()), f_skip=skip.mean() if len(ar) else np.nan,
                f_irr=(~reg & ~skip).mean() if len(ar) else np.nan,
                feat_mean=feats.mean(), feat_med=np.median(feats),
                sup3=sup3.mean(), sup4=sup4.mean(), sup_any=(sup3 | sup4).mean(), sup_both=(sup3 & sup4).mean(),
                match3=ok3.mean(), match4=ok4.mean(),
                L_med=np.median(Lm), L_sd=np.std(Lm), dL_med=np.median(np.abs(np.diff(Lm))),
                lam_med=np.nan)

def table(a, chains):
    return pd.DataFrame([chain_stats(a, np.asarray(c[0]), c[1]) for c in chains])
