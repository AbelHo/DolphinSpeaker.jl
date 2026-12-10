"""Fits the tracker's cue statistics to one recording (run by run_pipeline.sh when cues.mode = "auto").

The tracker scores a pair of detections by how much more likely its changes of direction, level, channel pattern,
band spectrum and timing are for two consecutive clicks of one train than for two unrelated detections. The values
it uses were set by hand on one pool recording. This script measures them on the recording at hand, keeping the
shapes, clips and structural constants:

  per TDOA channel   cues.tdoa_tol_base (tolerance base) and cues.tdoa_chance_rate (chance of a match)
  pooled             cues.xcorr_match_prob (P(match | same path) per xcorr bin, non-decreasing)
                     cues.level_scale_db, cues.pattern_zero, cues.spectrum_zero
  measured only      cues.timing_spread_factor (applied only with calibration.fit_timing_spread = true: on the pool
                     recording the fit narrowed light's spreads 2.5x, raised the null-test threshold from 3.0 to 5.5
                     and lowered the share of clicks a listener put in the right train from 0.61 to 0.58). The
                     report suggests turning it on when the factor is >= calibration.timing_hint_factor.

Each cue is fitted on pairs chosen WITHOUT that cue (no circularity):
  1. Followers (quieter detections just after a louder one: echoes) are set aside by level.
  2. Timing anchors: runs of >= calibration.run_min_intervals consecutive intervals inside species.click_interval_ms
     whose ratios agree within calibration.run_ratio_tol. Their consecutive pairs fit the DIRECTION cues. How many
     such runs chance makes is measured on a time-jittered copy of the table (as in the null test).
  3. Direction anchors: each detection paired with the next detection that matches it on every TDOA channel where
     both are reliable (at least 2 channels, or half of them with more than 4; both with 2 or fewer). These pairs fit the LEVEL, PATTERN, SPECTRUM and TIMING cues.
     How often chance makes such a pair is measured by pairing each detection with the detections a few seconds
     later instead.
  4. Chance pairs: random pairs of detections at least calibration.min_separation_s apart.
A cue keeps its fallback value (the preset value, scaled by the baseline) when it has fewer than
calibration.min_anchors anchors or a contaminated anchor set, and every fitted value is clipped to
calibration.bounds_factor around its fallback. work/calibration.md says which.

Run:  python3 calibrate.py --params <out_dir>/params.toml   -> work/calibration.json (read by every later step),
                                                                work/calibration.md
"""
import os, sys, json, math
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, load_features, parser, work   # sets NUMBA_CACHE_DIR first
import numpy as np
from numba import njit
import tracker


# ------------------------------------------------------------------------------------------------ anchors
def followers(t, L, P):
    """Detections that follow a louder one (by follower_louder_db or more) within its follower window: echoes."""
    d, EN = P["_d"], P["environment"]
    fw0, fw1 = (float(x) for x in EN["follower_window_ms"]); fsl = float(EN["follower_ms_per_db"])
    fref = float(np.median(L)) if EN["follower_level_db"] == "auto" else float(EN["follower_level_db"])
    ld = float(EN["follower_louder_db"])
    w = np.clip(fw0 + fsl * (L - fref), fw0, fw1) * 1e-3
    lo = np.searchsorted(t, t + d["echo_dmin_s"]); hi = np.searchsorted(t, t + w, side="right")
    fol = np.zeros(len(t), bool)
    for i in np.where(hi > lo)[0]:
        seg = np.arange(lo[i], hi[i])
        fol[seg[L[seg] <= L[i] - ld]] = True
    return fol


def timing_runs(t, keep, dmin, dmax, ratio_tol, min_intervals):
    """Consecutive pairs (i, j) of the kept detections that lie in a run of >= min_intervals regular intervals."""
    idx = np.where(keep)[0]
    if len(idx) < 3:
        return np.zeros((0, 2), np.int64)
    g = np.diff(t[idx])
    ok = (g >= dmin) & (g <= dmax)
    with np.errstate(divide="ignore", invalid="ignore"):
        reg = np.abs(np.log(g[1:] / g[:-1])) <= math.log1p(ratio_tol)
    link = ok[:-1] & ok[1:] & reg                      # intervals q and q+1 both in range and alike
    inrun = np.zeros(len(g), bool)
    q = 0
    while q < len(link):
        if link[q]:
            e = q
            while e + 1 < len(link) and link[e + 1]:
                e += 1
            if e - q + 2 >= min_intervals:
                inrun[q:e + 2] = True
            q = e + 1
        else:
            q += 1
    return np.c_[idx[:-1][inrun], idx[1:][inrun]].astype(np.int64)


@njit(cache=True)
def next_matched(t, TD, XE, rel, nreq, tol0, grow, cap, dmin, dmax, keep, shift):
    """For each kept detection reliable on at least nreq channels: the first kept detection j with
    t_j - t_i - shift in [dmin, dmax] that matches it within the tolerance on every channel where both are reliable,
    those being at least nreq (-1: none)."""
    n = len(t); K = TD.shape[1]
    out = -np.ones(n, np.int64)
    for i in range(n):
        if not keep[i]:
            continue
        nr = 0
        for k in range(K):
            if XE[i, k] >= rel:
                nr += 1
        if nr < nreq:
            continue
        j = np.searchsorted(t, t[i] + shift + dmin)
        while j < n and t[j] - t[i] - shift <= dmax:
            if keep[j] and j != i:
                dt_ms = (t[j] - t[i] - shift) * 1e3
                ok = True; nm = 0
                for k in range(K):
                    if XE[i, k] < rel or XE[j, k] < rel:
                        continue
                    tol = tol0[k] + grow[k] * dt_ms
                    if tol > cap[k]:
                        tol = cap[k]
                    if abs(TD[j, k] - TD[i, k]) > tol:
                        ok = False
                        break
                    nm += 1
                if ok and nm >= nreq:
                    out[i] = j
                    break
            j += 1
    return out


def n_required(K):
    """channels that must be reliable and match for a direction anchor: all of 1 or 2, else at least half (>= 2)"""
    return min(K, max(2, math.ceil(K / 2)))


def chance_pairs(t, m, min_sep, rng):
    i = rng.integers(0, len(t), m); j = rng.integers(0, len(t), m)
    s = np.abs(t[j] - t[i]) >= min_sep
    return i[s], j[s]


# ------------------------------------------------------------------------------------------------ fits
def clip_to(v, fb, bf):
    """clip v to [bf[0], bf[1]] x fallback; returns (value, clipped?)"""
    lo, hi = sorted((fb * bf[0], fb * bf[1]))
    c = min(max(v, lo), hi)
    return float(c), bool(c != v)


def pav(y, w):
    """non-decreasing least-squares fit (pool adjacent violators)"""
    y = list(map(float, y)); w = list(map(float, w)); blocks = [[y[0], w[0], 1]]
    for v, ww in zip(y[1:], w[1:]):
        blocks.append([v, ww, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            a, b = blocks[-2], blocks.pop()
            a[0] = (a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]); a[1] += b[1]; a[2] += b[2]
    out = []
    for v, _, c in blocks:
        out += [v] * c
    return out


def tol_at(dt_ms, tol0, grow, cap):
    return np.minimum(tol0 + grow * dt_ms, cap)


def level_f(dt_ms, C):
    return np.minimum(1.0 + np.maximum(0.0, dt_ms - C["level_knee_ms"]) / C["level_growth_ms"], C["level_growth_max"])


def fit_level_scale(dm, f, dm_chance, w, grid):
    """ML scale of light's level-change density (0.85 Laplace(s f) + 0.15 Laplace(4 s f)), the anchors being a
    mixture with share w of chance pairs (density from the chance pairs' histogram)."""
    edges = np.arange(-60.0, 60.25, 0.5)
    h, _ = np.histogram(np.clip(dm_chance, -59.9, 59.9), edges, density=True)
    pc = np.maximum(h[np.clip(np.searchsorted(edges, dm, side="right") - 1, 0, len(h) - 1)], 1e-6)
    a = np.abs(dm)
    best = (-np.inf, None)
    for s in grid:
        sL = s * f
        dens = 0.85 * np.exp(-a / sL) / (2 * sL) + 0.15 * np.exp(-a / (4 * sL)) / (8 * sL)
        ll = np.sum(np.log((1 - w) * dens + w * pc))
        if ll > best[0]:
            best = (ll, float(s))
    return best[1]


def fit_zero(x_a, x_c, slope):
    """Intercept z of the log-likelihood ratio z - slope * x (anchors against chance pairs), by logistic regression
    with the slope fixed and the class sizes as offset."""
    o = math.log(len(x_a) / len(x_c))
    sig = lambda u: 1.0 / (1.0 + np.exp(-u))
    score = lambda z: np.sum(1 - sig(z - slope * x_a + o)) - np.sum(sig(z - slope * x_c + o))
    lo, hi = -10.0, 15.0
    for _ in range(80):                               # the score falls as z grows
        mid = 0.5 * (lo + hi)
        if score(mid) > 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def fit_timing_factor(rho, base_s, P, a, w_fixed, grid):
    """ML factor on light's timing spreads: rho = log(d2/d1) of direction-linked click triples inside the gate,
    a mixture of the timing model's core (0.9 N(0, s) + 0.1 N(0, 3s), s = spread(d1) x factor) and a flat share."""
    g = 0.4
    sv = np.array([tracker.sig_rho(b, a["kn"], a["sv"], a["st"]) for b in base_s])
    best = (-np.inf, None, None)
    for fct in grid:
        s = sv * fct
        core = 0.9 * np.exp(-rho ** 2 / (2 * s * s)) / (s * 2.5066) + 0.1 * np.exp(-rho ** 2 / (18 * s * s)) / (3 * s * 2.5066)
        # mass of the core inside the gate (normalise; the flat part is 1 / 2g)
        from math import erf
        mass = np.array([0.9 * erf(g / (x * math.sqrt(2))) + 0.1 * erf(g / (3 * x * math.sqrt(2))) for x in s])
        core = core / mass
        w = 0.1 if w_fixed is None else w_fixed
        for _ in range(50 if w_fixed is None else 1):     # EM on the flat share
            pc = w / (2 * g); pk = (1 - w) * core
            r = pc / (pc + pk)
            if w_fixed is None: w = float(np.clip(r.mean(), 1e-4, 0.9))
        ll = np.sum(np.log((1 - w) * core + w / (2 * g)))
        if ll > best[0]:
            best = (ll, float(fct), float(w))
    return best[1], best[2]


# ------------------------------------------------------------------------------------------------ main
def calibrate(P, df, log=print):
    d, C, CA = P["_d"], P["cues"], P["calibration"]
    rng = np.random.default_rng(int(CA["seed"]))
    a = tracker.prepare(df, P)
    t, TD, XE, LV, Bn, K = a["t"], a["TD"], a["XE"], a["LV"], a["Bn"], a["K"]
    n = len(t); N = K + 1
    rel = float(P["features"]["reliable_xcorr"]); sup = float(P["features"]["support_xcorr"])
    bf = [float(x) for x in CA["bounds_factor"]]; pr0, pr1 = (float(x) for x in CA["prob_range"])
    nmin, nbin, cmax = int(CA["min_anchors"]), int(CA["min_bin_anchors"]), float(CA["max_contamination"])
    fb_tol0, fb_crate = np.asarray(d["ch_tol0"], float), np.asarray(d["ch_crate"], float)
    grow, capfb = np.asarray(d["ch_grow"], float), np.asarray(d["ch_cap"], float)
    res = dict(tdoa_channels=d["tdoa_channels"], per_channel={}, cues={})
    diag = dict(detections=n, fallback={}, clipped=[], notes=[])

    # --- 1-2. followers, timing anchors and their contamination (jittered copy)
    fol = followers(t, a["Lref"], P)
    pairs = timing_runs(t, ~fol, d["dmin_s"], d["dmax_s"], float(CA["run_ratio_tol"]), int(CA["run_min_intervals"]))
    J = float(P["null_test"]["jitter_ms"]) / 1e3
    tj = t + rng.uniform(-J, J, n); o = np.argsort(tj, kind="stable")
    folj = followers(tj[o], a["Lref"][o], P)
    pj = timing_runs(tj[o], ~folj, d["dmin_s"], d["dmax_s"], float(CA["run_ratio_tol"]), int(CA["run_min_intervals"]))
    w_t = len(pj) / max(len(pairs), 1)
    diag.update(followers_share=round(float(fol.mean()), 3), timing_anchors=int(len(pairs)),
                timing_anchors_jittered=int(len(pj)), timing_contamination=round(w_t, 4))
    log(f"followers {fol.mean():.1%}; timing anchors {len(pairs)} (jittered copy: {len(pj)}, contamination {w_t:.3f})")
    ci, cj = chance_pairs(t, int(CA["chance_pairs"]), float(CA["min_separation_s"]), rng)
    ai, aj = pairs[:, 0], pairs[:, 1]
    dt_a = (t[aj] - t[ai]) * 1e3
    use_timing = len(pairs) >= nmin and w_t <= cmax
    if not use_timing:
        why = f"{len(pairs)} timing anchors (need {nmin})" if len(pairs) < nmin else f"contamination {w_t:.2f} > {cmax}"
        for k in ("tdoa_tol_base", "tdoa_chance_rate", "xcorr_match_prob"):
            diag["fallback"][k] = why

    # --- per-channel tolerance base and chance rate
    tol0 = fb_tol0.copy()
    if use_timing:
        meds, ns = [], []
        for k in range(K):
            r = (XE[ai, k] >= rel) & (XE[aj, k] >= rel)
            x = np.abs(TD[aj, k] - TD[ai, k])     # within a regular run the change does not grow with the interval
            meds.append(float(np.median(x[r])) if r.sum() else np.nan); ns.append(int(r.sum()))
        pooled = [m for m, c in zip(meds, ns) if c >= nbin]
        pooled = float(np.median(pooled)) if pooled else None
        for k in range(K):
            if ns[k] >= nbin:
                v = float(CA["tol_per_median"]) * meds[k]
            elif pooled is not None:
                v = float(CA["tol_per_median"]) * pooled
                diag["notes"].append(f"channel {d['tdoa_channels'][k]}: {ns[k]} reliable anchors, tolerance from the other channels")
            else:
                diag["fallback"]["tdoa_tol_base"] = f"fewer than {nbin} reliable anchors on every channel"
                break
            tol0[k], c = clip_to(v, fb_tol0[k], bf)
            if c: diag["clipped"].append(f"tdoa_tol_base ch{d['tdoa_channels'][k]} ({v:.3f})")
        else:
            res["per_channel"]["tol0"] = [round(float(x), 4) for x in tol0]
        diag["tdoa_median_change"] = [None if not np.isfinite(m) else round(m, 4) for m in meds]
        diag["tdoa_reliable_anchors"] = ns
    # with the (fitted) tolerance base: cap, then chance rate on pairs both >= support xcorr
    cap = np.maximum(tol0, capfb) if P["array"]["scale_by_baseline"] else capfb
    crate = fb_crate.copy()
    sens = {}
    for k in range(K):
        s = (XE[ci, k] >= sup) & (XE[cj, k] >= sup)
        dc = np.abs(TD[cj, k] - TD[ci, k])[s]
        if len(dc) >= nmin and use_timing:
            v = float(np.mean(dc <= tol0[k]))
            crate[k], c = clip_to(v, fb_crate[k], bf)
            if c: diag["clipped"].append(f"tdoa_chance_rate ch{d['tdoa_channels'][k]} ({v:.4f})")
            far = s & (np.abs(t[cj] - t[ci]) >= 10 * float(CA["min_separation_s"]))
            sens[d["tdoa_channels"][k]] = [round(v, 4), round(float(np.mean(np.abs(TD[cj, k] - TD[ci, k])[far] <= tol0[k])), 4)]
    if use_timing:
        res["per_channel"]["crate"] = [round(float(x), 5) for x in crate]
        diag["chance_rate_by_separation"] = dict(separations_s=[float(CA["min_separation_s"]), 10 * float(CA["min_separation_s"])],
                                                 by_channel=sens)

    # --- P(match | same path) per xcorr bin, pooled over channels, corrected for the contamination
    edges, fbp = a["edges"], a["probs"]
    nb = len(fbp)
    if use_timing:
        mm, mt, cm, ct = np.zeros(nb), np.zeros(nb), np.zeros(nb), np.zeros(nb)
        for k in range(K):
            tol = tol_at(dt_a, tol0[k], grow[k], cap[k])
            m = np.minimum(XE[ai, k], XE[aj, k]); b = np.searchsorted(edges, m, side="right")
            hit = np.abs(TD[aj, k] - TD[ai, k]) <= tol
            np.add.at(mt, b, 1); np.add.at(mm, b, hit)
            mc = np.minimum(XE[ci, k], XE[cj, k]); bc = np.searchsorted(edges, mc, side="right")
            np.add.at(ct, bc, 1); np.add.at(cm, bc, np.abs(TD[cj, k] - TD[ci, k]) <= tol0[k])
        raw = np.where(mt > 0, mm / np.maximum(mt, 1), np.nan)
        prc = np.where(ct > 0, cm / np.maximum(ct, 1), 0.0)
        ps = np.where(mt >= nbin, (raw - w_t * prc) / (1 - w_t), fbp)
        ps = np.clip(pav(np.clip(ps, pr0, pr1), np.maximum(mt, 1)), pr0, pr1)
        res["cues"]["xcorr_match_prob"] = [round(float(x), 4) for x in ps]
        diag["xcorr_bins"] = dict(anchors=mt.astype(int).tolist(), raw_match=[None if not np.isfinite(x) else round(float(x), 4) for x in raw],
                                  fallback=[round(float(x), 3) for x in fbp], fitted=res["cues"]["xcorr_match_prob"])

    # --- 3. direction anchors and their contamination (pairs a few seconds apart)
    keep = ~fol
    nreq = n_required(K)
    nx = next_matched(t, TD, XE, rel, nreq, tol0, grow, cap, d["dmin_s"], d["dmax_s"], keep, 0.0)
    S = max(3.0, 3 * float(CA["min_separation_s"]))
    nxs = next_matched(t, TD, XE, rel, nreq, tol0, grow, cap, d["dmin_s"], d["dmax_s"], keep, S)
    i1 = np.where(nx >= 0)[0]; j1 = nx[i1]
    inside = t[i1] + S + d["dmax_s"] <= t[-1]
    dtr = t[j1] - t[i1]
    has = nxs[i1] >= 0
    dts = np.where(has, t[np.maximum(nxs[i1], 0)] - t[i1] - S, np.inf)
    w_d = float(np.mean(dts[inside] <= dtr[inside])) if inside.any() else 1.0
    diag.update(direction_anchors=int(len(i1)), direction_contamination=round(w_d, 4), direction_channels_required=nreq)
    log(f"direction anchors {len(i1)} (contamination {w_d:.3f})")
    use_dir = len(i1) >= nmin and w_d <= cmax
    if not use_dir:
        why = f"{len(i1)} direction anchors (need {nmin})" if len(i1) < nmin else f"contamination {w_d:.2f} > {cmax}"
        for k in ("level_scale_db", "pattern_zero", "spectrum_zero", "timing_spread_factor"):
            diag["fallback"][k] = why
    else:
        nrc = np.zeros(len(ci), int)
        for k in range(K):
            nrc += (XE[ci, k] >= rel) & (XE[cj, k] >= rel)
        qi, qj = ci[nrc >= nreq], cj[nrc >= nreq]                # chance pairs as reliable as the anchors
        if len(qi) < nmin:
            qi, qj = ci, cj
            diag["notes"].append("few reliable chance pairs: level, pattern and spectrum compared with all chance pairs")
        dtd_ms = dtr * 1e3
        dt_c = rng.choice(dtd_ms, len(qi))                       # chance pairs get the anchors' interval distribution
        fA, fC = level_f(dtd_ms, C), level_f(dt_c, C)
        dlA, dlC = LV[j1] - LV[i1], LV[qj] - LV[qi]
        dmA, dmC = dlA.mean(axis=1), dlC.mean(axis=1)
        grid = float(C["level_scale_db"]) * np.exp(np.linspace(math.log(0.2), math.log(5.0), 121))
        v = fit_level_scale(dmA, fA, dmC, w_d, grid)
        res["cues"]["level_scale_db"], c = clip_to(round(v, 3), float(C["level_scale_db"]), bf)
        if c: diag["clipped"].append(f"level_scale_db ({v:.3f})")
        patA = np.sqrt(((dlA - dmA[:, None]) ** 2).mean(axis=1)) / np.sqrt(fA)
        patC = np.sqrt(((dlC - dmC[:, None]) ** 2).mean(axis=1)) / np.sqrt(fC)
        spA = np.sqrt(((Bn[i1] - Bn[j1]) ** 2).mean(axis=1)) / np.sqrt(fA)
        spC = np.sqrt(((Bn[qi] - Bn[qj]) ** 2).mean(axis=1)) / np.sqrt(fC)
        for key, slope, xa, xc in (("pattern_zero", C["pattern_slope"], patA, patC), ("spectrum_zero", C["spectrum_slope"], spA, spC)):
            v = fit_zero(xa, xc, float(slope))
            res["cues"][key], c = clip_to(round(v, 3), float(C[key]), bf)
            if c: diag["clipped"].append(f"{key} ({v:.3f})")
        diag["cue_medians"] = dict(level_change_anchor=round(float(np.median(np.abs(dmA))), 3),
                                   level_change_chance=round(float(np.median(np.abs(dmC))), 3),
                                   pattern_anchor=round(float(np.median(patA)), 3), pattern_chance=round(float(np.median(patC)), 3),
                                   spectrum_anchor=round(float(np.median(spA)), 3), spectrum_chance=round(float(np.median(spC)), 3))
        # timing: direction-linked triples i -> j -> k
        k1 = nx[j1]; s3 = k1 >= 0
        d1 = (t[j1] - t[i1])[s3]; d2 = (t[k1[s3]] - t[j1[s3]])
        rho = np.log(d2 / d1); g = np.abs(rho) <= 0.4
        diag["timing_triples"] = int(g.sum())
        if g.sum() >= nmin:
            grid = np.exp(np.linspace(math.log(0.25), math.log(4.0), 81))
            v, wflat = fit_timing_factor(rho[g], d1[g], P, a, None, grid)
            diag["timing_spread_factor_measured"] = round(v, 3)
            diag["timing_flat_share"] = round(wflat, 3)
            if CA["fit_timing_spread"]:
                res["cues"]["timing_spread_factor"], c = clip_to(round(v, 3), float(C["timing_spread_factor"]), bf)
                if c: diag["clipped"].append(f"timing_spread_factor ({v:.3f})")
            else:
                diag["notes"].append(f"timing_spread_factor measured {v:.2f}, not applied (calibration.fit_timing_spread = false)")
                if v >= float(CA["timing_hint_factor"]):
                    diag["notes"].append(
                        f"TIMING HINT: the measured factor {v:.2f} is at least {float(CA['timing_hint_factor']):g}: the "
                        "clicks are less regular than the preset's timing model. Consider calibration.fit_timing_spread "
                        "= true (SKILL.md step 4), then rerun from the calibrate step")
        else:
            diag["fallback"]["timing_spread_factor"] = f"{int(g.sum())} triples (need {nmin})"
    res["diagnostics"] = diag
    return res


def report_md(P, res):
    d, C = P["_d"], P["cues"]
    g = res["diagnostics"]; ch = d["tdoa_channels"]
    L = ["# Cue calibration", "",
         f"{g['detections']} detections; followers set aside {g['followers_share']:.1%}.", "",
         "## Anchors", "",
         f"- timing anchors (regular runs): {g['timing_anchors']} pairs; a time-jittered copy gives "
         f"{g['timing_anchors_jittered']}, so about {g['timing_contamination']:.1%} are chance",
         f"- direction anchors (next detection matching on every channel where both are reliable, at least "
         f"{g['direction_channels_required']}): {g['direction_anchors']} pairs; about "
         f"{g['direction_contamination']:.1%} chance (pairs a few seconds apart)", "",
         "## Fitted values", "", "| value | fallback | fitted |", "|---|---|---|"]
    pc = res["per_channel"]
    for k, c in enumerate(ch):
        L.append(f"| tdoa_tol_base ch{c} | {d['ch_tol0'][k]:.3f} | {pc['tol0'][k] if 'tol0' in pc else '(fallback)'} |")
    for k, c in enumerate(ch):
        L.append(f"| tdoa_chance_rate ch{c} | {d['ch_crate'][k]:.4f} | {pc['crate'][k] if 'crate' in pc else '(fallback)'} |")
    for key in ("xcorr_match_prob", "level_scale_db", "pattern_zero", "spectrum_zero", "timing_spread_factor"):
        v = res["cues"].get(key, "(fallback)")
        if key == "timing_spread_factor" and key not in res["cues"] and "timing_spread_factor_measured" in g:
            v = f"(measured {g['timing_spread_factor_measured']}, not applied)"
        L.append(f"| {key} | {C[key]} | {v} |")
    if g["fallback"]:
        L += ["", "## Fallbacks", ""] + [f"- {k}: {v}" for k, v in g["fallback"].items()]
    if g["clipped"]:
        L += ["", "## Clipped to the bounds (calibration.bounds_factor)", ""] + [f"- {x}" for x in g["clipped"]]
    if g["notes"]:
        L += ["", "## Notes", ""] + [f"- {x}" for x in g["notes"]]
    if "chance_rate_by_separation" in g:
        s = g["chance_rate_by_separation"]
        L += ["", f"Chance rate by the separation of the chance pairs ({s['separations_s'][0]} s / {s['separations_s'][1]} s): "
              + ", ".join(f"ch{c} {v[0]} / {v[1]}" for c, v in s["by_channel"].items())]
    if "xcorr_bins" in g:
        b = g["xcorr_bins"]
        L += ["", "xcorr bins (edges " + ", ".join(str(x) for x in C["xcorr_edges"]) + "): anchors "
              + str(b["anchors"]) + "; raw match share " + str(b["raw_match"])]
    L += ["", "Diagnostics in full: work/calibration.json."]
    return "\n".join(L) + "\n"


def main():
    P = load_params(parser(__doc__).parse_args().params, write_resolved=False, use_calibration=False)
    if P["cues"]["mode"] != "auto":
        print("cues.mode is not auto: nothing to calibrate (the preset values are used)")
        return
    df = load_features(P)
    res = calibrate(P, df)
    json.dump(res, open(work(P, "calibration.json"), "w"), indent=1)
    md = report_md(P, res)
    open(work(P, "calibration.md"), "w").write(md)
    print(md)


if __name__ == "__main__":
    main()
