"""Parameters of the click-train method: schema, loading, checking and derived values.

A job is described by one TOML file (`params.toml`, see assets/params.example.toml):

    preset = "generic"            # assets/presets/<preset>.toml supplies a scenario's starting values
    [inputs]  ...                 # then any key of any section below can be overridden here

Order of precedence: built-in defaults (SCHEMA below: the values the method was built with, the "light" run on a
3-hydrophone pool recording) < preset < the job file. Unknown sections or keys, wrong types, and required values that
are still missing stop the job with a message that names the key and says what it means.

`load_params(path)` returns a dict: one dict per section, plus `_d` with the derived values every stage uses
(channels, per-channel TDOA limits and tolerances, unit conversions). It also writes work/params_resolved.json.
Units: times in the file are in ms (or s where the key says so); TDOA values inside the method are in samples at
192 kHz whatever the recording's rate (the tolerances were built at that rate).
"""
import json, math, os, sys
from decimal import Decimal

try:
    import tomllib
except ModuleNotFoundError:          # Python < 3.11
    sys.exit("Python 3.11 or newer is needed (tomllib reads the parameter file)")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PRESET_DIR = os.path.normpath(os.path.join(HERE, "..", "assets", "presets"))
REF_FS = 192000.0        # TDOA unit inside the method: samples at 192 kHz
REF_M = 22.4             # max |TDOA| of the array the cue values were built on (0.18 m at 192 kHz); baseline scaling
REQUIRED = "REQUIRED"    # a preset value that the job file must replace

# type codes: float, int, bool, str, floats (list of numbers), ints (list of integers), float|auto, floats|auto, sensors, choice:a|b|c
SCHEMA = {
    "inputs": {
        "features_csv": ("str", REQUIRED, "click feature table (one row per detection; references/feature_table.md)"),
        "labels_txt": ("str", REQUIRED, "the detection label file the feature table was made from (Audacity format)"),
        "out_dir": ("str", ".", "output folder (relative paths are relative to the parameter file)"),
        "audio": ("str", "", "the recording, only named in the notes (optional)"),
        "min_detections": ("int", 200, "the input check stops below this many detections (too few to calibrate or train)"),
    },
    "array": {
        "sample_rate_hz": ("float", REQUIRED, "sample rate of the recording the feature table was made from"),
        "sound_speed_m_s": ("float", REQUIRED, "speed of sound (about 1480-1540 in water, 343 in air)"),
        "ref_channel": ("int", REQUIRED, "the feature table's reference channel (TDOAs are measured against it)"),
        "sensors": ("sensors", REQUIRED, "[[array.sensors]] channel = <number in the feature table>, "
                    "position_m = [x, y, z]; at least 2 sensors, the reference among them"),
        "check": ("choice:pairwise|triangle|none", "pairwise", "TDOA plausibility check: pairwise physical limits "
                  "(any array), triangle (light's rule for an equilateral 3-sensor array), none"),
        "max_tdoa_samples": ("floats|auto", "auto", "largest physical |TDOA| per TDOA channel in samples at the "
                             "recording's rate; auto = from the positions and the sound speed"),
        "tdoa_slack_samples": ("float", 1.0, "pairwise check: allowance beyond the physical limit (samples at the recording's rate)"),
        "lag_search_edge_samples": ("float|auto", "auto", "|TDOA| at the edge of the feature extractor's lag search "
                                    "(a failed estimate); auto = ceil(features.max_tdoa_ms x rate) - 0.1"),
        "scale_by_baseline": ("bool", True, "scale direction-change tolerances and chance rates by each channel's "
                              "baseline (max TDOA) relative to the 22.4-sample array the values were built on"),
    },
    "species": {
        "click_interval_ms": ("floats", [1.0, 250.0], "shortest and longest interval between consecutive clicks of a train"),
        "slow_pass": ("bool", True, "look for slow / irregular trains among the unchained detections"),
        "slow_interval_ms": ("floats", [30.0, 500.0], "interval range of the slow pass"),
        "min_train_clicks": ("int", 5, "minimum clicks per train"),
        "interval_classes_ms": ("floats", [5.0, 100.0], "report classes: burst below the first, slow above the second; "
                                "the first is also the burst limit of the bursts-as-false reading"),
        "tonal_min_duration_us": ("float", 300.0, "trains whose median 10-dB duration reaches this are tonal sounds, not clicks"),
    },
    "environment": {
        "echo_delay_ms": ("floats", [0.3, 30.0], "shortest and longest delay of a later arrival (echo) after its click"),
        "echo_delay_step_ms": ("float", 0.25, "largest click-to-click change of an echo delay (2 % of the interval if smaller)"),
        "echo_delay_drift_ms_per_s": ("float", 6.0, "largest drift of an echo delay along a train"),
        "follower_window_ms": ("floats", [3.0, 30.0], "unchained detections this long after a train click are tagged echo: "
                               "shortest window (quiet clicks) and longest (loud clicks)"),
        "follower_ms_per_db": ("float", 1.1, "growth of the follower window per dB of the click's reference level"),
        "follower_level_db": ("float|auto", "auto", "reference level where the follower window is shortest; "
                              "auto = median reference-channel level of all detections"),
        "follower_louder_db": ("float", 3.0, "an unchained detection after a louder one (by this much) ..."),
        "follower_louder_window_ms": ("float", 2.0, "... within this time is tagged echo"),
    },
    "features": {
        "reliable_xcorr": ("float", 0.6, "a channel's TDOA is reliable at or above this xcorr (splits, joins, input check)"),
        "support_xcorr": ("float", 0.5, "xcorr needed for a channel to count as direction support at acceptance"),
        "implausible_xcorr_cap": ("float", 0.35, "xcorr is capped at this when the TDOA fails the plausibility check"),
        "skip_first_bands": ("int", 1, "band-power columns (bp_*) left out of the spectrum cue, lowest first"),
        "spectrum_floor_db": ("float", -25.0, "band powers are taken relative to the strongest band and floored here"),
        "max_tdoa_ms": ("float", 0.15, "lag-search range the feature extractor used (max_tdoa_s, in ms)"),
    },
    "cues": {
        "mode": ("choice:preset|auto", "auto", "preset = use the values below; auto = fit them to this recording "
                 "(calibrate.py; the values below are the fallback for any cue with too few anchors)"),
        "tdoa_tol_base": ("float", 0.6, "TDOA tolerance between consecutive clicks (samples at 192 kHz)"),
        "tdoa_tol_growth_per_ms": ("float", 0.015, "growth of the TDOA tolerance per ms of interval (the animal moves)"),
        "tdoa_tol_cap": ("float", 2.5, "largest TDOA tolerance"),
        "tdoa_chance_rate": ("float", 0.04, "chance that an unrelated detection matches within the base tolerance"),
        "tdoa_mismatch_floor": ("float", -3.5, "lowest log-likelihood of a TDOA mismatch (advanced)"),
        "xcorr_edges": ("floats", [0.3, 0.4, 0.5, 0.6, 0.7, 0.8], "xcorr bin edges of the match probability"),
        "xcorr_match_prob": ("floats", [0.30, 0.45, 0.68, 0.82, 0.92, 0.97, 0.99],
                             "probability that the same path matches in TDOA, per xcorr bin (one more than the edges)"),
        "level_knee_ms": ("float", 16.0, "level and pattern tolerances start growing after this interval (advanced)"),
        "level_growth_ms": ("float", 40.0, "... by a factor 1 + (interval - knee) / this (advanced)"),
        "level_growth_max": ("float", 3.0, "... up to this factor (advanced)"),
        "level_scale_db": ("float", 0.8, "typical change of the mean level between consecutive clicks of a train"),
        "level_chance_db": ("float", 12.0, "width of the chance distribution of level changes"),
        "level_llr_range": ("floats", [-4.0, 2.0], "clip of the level log-likelihood (advanced)"),
        "pattern_zero": ("float", 1.5, "channel-pattern log-likelihood at no change"),
        "pattern_slope": ("float", 1.5, "its drop per dB of RMS pattern change"),
        "pattern_llr_range": ("floats", [-2.5, 1.2], "clip of the pattern log-likelihood (advanced)"),
        "spectrum_zero": ("float", 1.55, "band-spectrum log-likelihood at no change"),
        "spectrum_slope": ("float", 0.55, "its drop per dB of RMS band change"),
        "spectrum_llr_range": ("floats", [-2.5, 1.2], "clip of the spectrum log-likelihood (advanced)"),
        "timing_sigma_knots_ms": ("floats", [5.0, 20.0, 50.0], "interval knots of the timing spread"),
        "timing_sigma": ("floats", [0.04, 0.08, 0.12], "spread of log(interval ratio) at the knots (linear between)"),
        "timing_spread_factor": ("float", 1.0, "factor on the timing spreads"),
        "missed_click_penalty": ("floats", [1.6, 3.2], "log-likelihood cost of one and of two missed clicks (advanced)"),
    },
    "tracker": {
        "prune_llr": ("float", -2.0, "pairs with a feature log-likelihood below this are dropped"),
        "min_chain_score": ("float", 8.0, "chains are extracted while the best chain score is at least this"),
        "block_llr": ("float", 4.5, "a pair is blocked when a detection between them matches both ends this well"),
        "link_min_llr": ("float", 0.0, "a chain only grows by links whose own log-likelihood is at least this"),
        "rate_half_window_ms": ("float", 50.0, "chance rate: detections within +- this ..."),
        "rate_margin_db": ("float", 3.0, "... that are at most this much quieter than the click"),
        "direction_weight": ("float|auto", "auto", "weight of the summed TDOA evidence; auto = min(1, rank of the "
                             "sensor baselines / number of TDOA channels), so many sensors do not overcount direction"),
    },
    "slowpass": {
        "prune_llr": ("float", 1.0, "only pairs with at least this feature evidence (in practice: matching direction)"),
        "timing_sigma": ("float", 0.3, "spread of log(interval ratio)"),
        "timing_gate": ("float", 0.75, "largest |log(interval ratio)|"),
        "min_chain_score": ("float", 8.0, "chains are extracted while the best chain score is at least this"),
    },
    "cleanup": {
        "split_window": ("int", 5, "direction-jump split: reliable clicks compared on each side"),
        "split_jump": ("float", 3.0, "median TDOA jump that suggests a new direction (samples at 192 kHz)"),
        "split_confirm": ("float", 2.0, "jump the other channels must confirm"),
        "split_max_spread": ("float", 1.0, "both sides must be tight: median absolute deviation at most this"),
        "split_solo_xcorr": ("float", 0.7, "without comparable other channels the jumping channel needs this xcorr"),
        "merge_max_gap_ici": ("float", 6.5, "fragments are joined across gaps of up to this many intervals"),
        "merge_tol_base": ("float", 1.2, "TDOA tolerance at a junction"),
        "merge_tol_growth_per_ms": ("float", 0.015, "its growth per ms of gap"),
        "merge_tol_cap": ("float", 3.0, "its largest value"),
        "merge_max_level_diff_db": ("float", 6.0, "largest level difference at a junction"),
        "merge_max_log_ici_ratio": ("float", 0.4, "largest |log(interval ratio)| at a junction"),
    },
    "families": {
        "min_matched": ("int", 4, "an echo relation needs at least this many matched clicks"),
        "min_coverage": ("float", 0.6, "... covering at least this share of the overlapping clicks"),
        "main_path_coverage": ("float", 0.5, "an earlier path is the train when it accompanies this share of the later one"),
        "family_min_matched": ("int", 5, "relations with this many matched clicks mark a family (acceptance support)"),
        "join_gap_ici": ("float", 3.5, "parts of a family closer than this many intervals (+ delay) are joined"),
        "rounds": ("int", 5, "rounds of echo resolution and joining"),
    },
    "acceptance": {
        "timing_threshold": ("float|auto", "auto", "timing-evidence sum that accepts a train without direction or "
                             "family support; auto = the null test's recommendation (null_test.py)"),
        "direction_support_share": ("float", 0.5, "share of a train's intervals with direction support for 'direction'"),
        "family_min_clicks": ("int", 5, "clicks in an echo family needed for 'family' ..."),
        "family_min_share": ("float", 0.3, "... or this share of the train, whichever is larger"),
        "regular_min_clicks": ("ints", [8, 12], "'regular': trains of at least these sizes ..."),
        "regular_min_share": ("floats", [0.85, 0.7], "... with at least these shares of regular intervals"),
        "even_max_log_ratio": ("float", 0.04, "'regular' also: 90 % of interval ratios within this (5 clicks: half of it)"),
    },
    "finishing": {
        "fill_max_missing": ("int", 5, "missed clicks are filled in gaps of up to this many missing clicks"),
        "fill_time_tol": ("float", 0.12, "a filled detection lies within this share of the interval of the expected time"),
        "fill_max_level_diff_db": ("float", 8.0, "... within this level of its neighbours"),
        "fill_min_llr": ("float", -4.5, "... and matches at least one neighbour at least this well"),
        "duplicate_ici_ratio": ("float", 0.4, "two train clicks closer than this share of the interval: one is a duplicate arrival"),
        "cut_gap_ici": ("float", 7.0, "trains are cut at gaps longer than this many intervals"),
        "rounds": ("int", 4, "rounds of filling, joining and echo resolution after acceptance"),
    },
    "review": {
        "copy_lag_ms": ("floats", [0.3, 1.5], "close copies: lag range of a second sequence next to a train"),
        "copy_max_level_drop_db": ("float", 8.0, "close copies: at most this much quieter than the train"),
        "copy_max_level_gain_db": ("float", 6.0, "close copies louder than this are listed as louder later arrivals"),
        "copy_max_lag_iqr_ms": ("float", 0.15, "close copies: the lag must stay locked (IQR)"),
        "copy_min_share": ("float", 0.5, "close copies: share of the train's clicks with a copy"),
        "copy_min_clicks": ("int", 5, "close copies: at least this many copied clicks"),
    },
    "calibration": {
        "min_separation_s": ("float", 1.0, "chance pairs are detections at least this far apart (closer pairs often "
                             "belong to one train)"),
        "chance_pairs": ("int", 300000, "number of random chance pairs drawn"),
        "seed": ("int", 0, "random seed of the chance pairs and the jittered table"),
        "run_ratio_tol": ("float", 0.05, "timing anchors: consecutive intervals within this ratio of each other (0.05 = 5 %)"),
        "run_min_intervals": ("int", 4, "timing anchors: runs of at least this many regular intervals"),
        "tol_per_median": ("float", 10.0, "TDOA tolerance base = this x the median TDOA change of reliable anchors "
                           "(10 gives light's 0.6 on the recording the method was built on)"),
        "min_anchors": ("int", 200, "fewer anchors than this: the cue keeps its fallback value"),
        "min_bin_anchors": ("int", 50, "xcorr bins (and TDOA channels) with fewer anchors keep the fallback value"),
        "bounds_factor": ("floats", [0.25, 4.0], "a fitted value is clipped to this factor range around its fallback"),
        "fit_timing_spread": ("bool", False, "also apply the fitted factor on the timing spreads (measured and reported "
                              "either way; off by default because on the pool recording it narrowed the spreads 2.5x "
                              "and lost agreement with the listener; the agent may turn it on, SKILL.md step 4)"),
        "timing_hint_factor": ("float", 1.5, "calibration.md suggests turning fit_timing_spread on when the measured "
                               "timing-spread factor is at least this (clicks less regular than the timing model)"),
        "prob_range": ("floats", [0.05, 0.995], "range of the fitted match probabilities"),
        "max_contamination": ("float", 0.3, "anchor sets estimated to hold more chance pairs than this are not used"),
    },
    "null_test": {
        "jitter_ms": ("float", 20.0, "detection times are shifted by U(-jitter, +jitter)"),
        "seed": ("int", 0, "random seed"),
        "base": ("float", 3.0, "smallest threshold recommended"),
        "step": ("float", 0.5, "threshold step"),
        "max_share": ("float", 0.002, "share of chance chains (without direction support) allowed to reach the threshold"),
    },
    "decisions": {
        "arrival": ("choice:first", "first", "which arrival of a click is labelled: the first one"),
        "bursts_are_trains": ("bool", True, "burst pulses count as trains (false: a second reading labels them false burst)"),
        "close_copies": ("choice:echo|train|both", "both", "close copies: echo (default labels only), train (reading "
                         "with copies as trains), both"),
    },
}


class ParamError(SystemExit):
    pass


def _fail(msgs):
    raise ParamError("PARAMS FAIL:\n" + "\n".join("  - " + m for m in msgs))


def _deep_merge(base, over):
    out = dict(base)
    for k, v in over.items():
        out[k] = _deep_merge(base[k], v) if isinstance(v, dict) and isinstance(base.get(k), dict) else v
    return out


def _check_type(code, v):
    num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
    if code == "float": return num(v)
    if code == "int": return isinstance(v, int) and not isinstance(v, bool)
    if code == "bool": return isinstance(v, bool)
    if code == "str": return isinstance(v, str)
    if code == "floats": return isinstance(v, list) and len(v) > 0 and all(num(x) for x in v)
    if code == "ints": return isinstance(v, list) and len(v) > 0 and all(isinstance(x, int) and not isinstance(x, bool) for x in v)
    if code == "float|auto": return v == "auto" or num(v)
    if code == "floats|auto": return v == "auto" or num(v) or (isinstance(v, list) and len(v) > 0 and all(num(x) for x in v))
    if code.startswith("choice:"): return v in code[7:].split("|")
    if code == "sensors":
        return (isinstance(v, list) and all(isinstance(s, dict) and set(s) == {"channel", "position_m"} and
                                            _check_type("int", s["channel"]) and _check_type("floats", s["position_m"]) and
                                            len(s["position_m"]) == 3 for s in v))
    raise ValueError(code)


def defaults():
    return {sec: {k: spec[1] for k, spec in keys.items()} for sec, keys in SCHEMA.items()}


def preset_names():
    return sorted(f[:-5] for f in os.listdir(PRESET_DIR) if f.endswith(".toml"))


def _read_toml(path, what):
    try:
        with open(path, "rb") as f:
            return tomllib.load(f)
    except FileNotFoundError:
        _fail([f"{what} not found: {path}"])
    except tomllib.TOMLDecodeError as e:
        _fail([f"{what} {path} is not valid TOML: {e}"])


def merged(path):
    """defaults <- preset <- job file, checked. Returns (params dict, preset name)."""
    user = _read_toml(path, "parameter file")
    name = user.pop("preset", "generic")
    if not isinstance(name, str) or not os.path.isfile(os.path.join(PRESET_DIR, name + ".toml")):
        _fail([f"preset {name!r} does not exist; choose one of {preset_names()}"])
    pre = _read_toml(os.path.join(PRESET_DIR, name + ".toml"), "preset")
    pre.pop("preset", None)
    msgs = []
    for src, layer in (("preset " + name, pre), (os.path.basename(path), user)):
        for sec, keys in layer.items():
            if sec not in SCHEMA:
                msgs.append(f"{src}: unknown section [{sec}] (sections: {', '.join(SCHEMA)})")
                continue
            if not isinstance(keys, dict):
                msgs.append(f"{src}: [{sec}] must be a section, not a value"); continue
            for k, v in keys.items():
                if k not in SCHEMA[sec]:
                    msgs.append(f"{src}: unknown key {sec}.{k} (keys of [{sec}]: {', '.join(SCHEMA[sec])})")
                elif v != REQUIRED and not _check_type(SCHEMA[sec][k][0], v):
                    msgs.append(f"{src}: {sec}.{k} = {v!r} has the wrong type; expected {SCHEMA[sec][k][0]}: {SCHEMA[sec][k][2]}")
    if msgs:
        _fail(msgs)
    P = _deep_merge(_deep_merge(defaults(), pre), user)
    missing = [f"{sec}.{k}: {SCHEMA[sec][k][2]}" for sec in SCHEMA for k in SCHEMA[sec] if P[sec][k] == REQUIRED]
    if missing:
        _fail([f"required value missing (set it in {os.path.basename(path)}): {m}" for m in missing])
    return P, name


def ms(x):
    """ms -> s, exact in decimal (1.0 -> 0.001, 0.3 -> 0.0003: the same double as writing the literal in seconds)."""
    return float(Decimal(repr(float(x))) / Decimal(1000))


def dec_diff(a, b):
    """b - a as the decimal numbers written (0.12 - 0.08 -> 0.04 exactly as the literal)."""
    return float(Decimal(repr(float(b))) - Decimal(repr(float(a))))


def _per_channel(P, M, tol0):
    """Per-channel cue arrays [K]: tolerance growth, cap, chance rate, split jump and confirmation, merge growth and
    cap, given the tolerance base tol0 (scaled by the baseline M / 22.4 when array.scale_by_baseline)."""
    A, C = P["array"], P["cues"]
    K = len(M)
    f = M / REF_M if A["scale_by_baseline"] else np.ones(K)
    one = lambda v: np.full(K, float(v))
    if A["scale_by_baseline"]:
        grow = C["tdoa_tol_growth_per_ms"] * f
        cap = np.maximum(tol0, C["tdoa_tol_cap"] * f)
        crate = C["tdoa_chance_rate"] / f
        jump = np.maximum(P["cleanup"]["split_jump"] * f, 2.5 * tol0)
        conf = np.maximum(P["cleanup"]["split_confirm"] * f, 1.5 * tol0)
        mgrow = P["cleanup"]["merge_tol_growth_per_ms"] * f
        mcap = np.maximum(P["cleanup"]["merge_tol_base"], P["cleanup"]["merge_tol_cap"] * f)
    else:
        grow, cap, crate = one(C["tdoa_tol_growth_per_ms"]), one(C["tdoa_tol_cap"]), one(C["tdoa_chance_rate"])
        jump, conf = one(P["cleanup"]["split_jump"]), one(P["cleanup"]["split_confirm"])
        mgrow, mcap = one(P["cleanup"]["merge_tol_growth_per_ms"]), one(P["cleanup"]["merge_tol_cap"])
    return (tol0, np.asarray(grow, float), np.asarray(cap, float), np.asarray(crate, float), np.asarray(jump, float),
            np.asarray(conf, float), np.asarray(mgrow, float), np.asarray(mcap, float))


def _derive(P, name):
    msgs = []
    A = P["array"]
    fs = float(A["sample_rate_hz"]); s = REF_FS / fs
    sens = A["sensors"]
    chans = [int(x["channel"]) for x in sens]
    ref = int(A["ref_channel"])
    if len(set(chans)) != len(chans): msgs.append(f"array.sensors: a channel appears twice ({chans})")
    if len(chans) < 2: msgs.append("array.sensors: at least 2 sensors are needed (TDOA needs a pair)")
    if ref not in chans: msgs.append(f"array.ref_channel {ref} is not one of the sensors {chans}")
    if msgs: _fail(msgs)
    tch = [c for c in chans if c != ref]              # TDOA channels, in the order given
    K = len(tch)
    pos = {int(x["channel"]): np.array(x["position_m"], float) for x in sens}
    c = float(A["sound_speed_m_s"])
    base = np.array([pos[k] - pos[ref] for k in tch])                      # K x 3 baselines to the reference
    Mgeo = np.linalg.norm(base, axis=1) / c * REF_FS                         # max |TDOA| per channel (192 kHz samples)
    if np.any(Mgeo <= 0): _fail(["array.sensors: a TDOA channel sits at the reference position"])
    mt = A["max_tdoa_samples"]
    if mt == "auto":
        M = Mgeo
    else:
        mt = [mt] * K if not isinstance(mt, list) else mt
        if len(mt) != K: _fail([f"array.max_tdoa_samples has {len(mt)} values for {K} TDOA channels {tch}"])
        M = np.array([float(v) * s for v in mt])
    Mpair = np.zeros((K, K))
    for i in range(K):
        for j in range(K):
            Mpair[i, j] = np.linalg.norm(pos[tch[i]] - pos[tch[j]]) / c * REF_FS
    sv = np.linalg.svd(base, compute_uv=False)
    rank = int((sv > 1e-3 * sv.max()).sum())
    if A["check"] == "triangle" and K != 2:
        _fail([f"array.check = 'triangle' needs exactly 3 sensors (has {K + 1}); use 'pairwise'"])
    edge = A["lag_search_edge_samples"]
    edge = (math.ceil(P["features"]["max_tdoa_ms"] * 1e-3 * fs) - 0.1) if edge == "auto" else float(edge)
    dw = P["tracker"]["direction_weight"]
    dw = min(1.0, rank / K) if dw == "auto" else float(dw)

    C = P["cues"]
    if len(C["xcorr_match_prob"]) != len(C["xcorr_edges"]) + 1:
        msgs.append("cues.xcorr_match_prob needs one value more than cues.xcorr_edges")
    if len(C["timing_sigma"]) != len(C["timing_sigma_knots_ms"]) or len(C["timing_sigma"]) < 2:
        msgs.append("cues.timing_sigma and cues.timing_sigma_knots_ms need the same length (at least 2)")
    for sec, k in (("species", "click_interval_ms"), ("species", "slow_interval_ms"), ("environment", "echo_delay_ms"),
                   ("environment", "follower_window_ms"), ("review", "copy_lag_ms"), ("species", "interval_classes_ms"),
                   ("cues", "level_llr_range"), ("cues", "pattern_llr_range"), ("cues", "spectrum_llr_range"),
                   ("cues", "missed_click_penalty"), ("acceptance", "regular_min_clicks"), ("acceptance", "regular_min_share")):
        v = P[sec][k]
        if len(v) != 2: msgs.append(f"{sec}.{k} needs 2 values, has {len(v)}")
        elif k not in ("regular_min_clicks", "regular_min_share", "missed_click_penalty") and not v[0] < v[1]:
            msgs.append(f"{sec}.{k} = {v}: the first value must be smaller")
    if msgs: _fail(msgs)

    tol0, grow, cap, crate, jump, conf, mgrow, mcap = _per_channel(P, M, np.full(K, float(C["tdoa_tol_base"])))
    kn, sg = C["timing_sigma_knots_ms"], C["timing_sigma"]
    d = dict(
        fs=fs, tdoa_scale=s, ref=ref, tdoa_channels=tch, K=K, N=K + 1, positions={k: pos[k].tolist() for k in chans},
        max_tdoa=M.tolist(), max_tdoa_geometry=Mgeo.tolist(), max_tdoa_pair=Mpair.tolist(), baseline_rank=rank,
        direction_weight=dw, edge=edge * s, slack=float(A["tdoa_slack_samples"]) * s,
        triangle_maxt=float(M[0]) if A["check"] == "triangle" else None,
        dmin_s=ms(P["species"]["click_interval_ms"][0]), dmax_s=ms(P["species"]["click_interval_ms"][1]),
        slow_dmin_s=ms(P["species"]["slow_interval_ms"][0]), slow_dmax_s=ms(P["species"]["slow_interval_ms"][1]),
        rate_half_s=ms(P["tracker"]["rate_half_window_ms"]),
        echo_dmin_s=ms(P["environment"]["echo_delay_ms"][0]), echo_dmax_s=ms(P["environment"]["echo_delay_ms"][1]),
        echo_step_s=ms(P["environment"]["echo_delay_step_ms"]),
        echo_drift=float(Decimal(repr(float(P["environment"]["echo_delay_drift_ms_per_s"]))) / Decimal(1000)),
        louder_window_s=ms(P["environment"]["follower_louder_window_ms"]),
        ch_tol0=tol0, ch_grow=np.asarray(grow, float), ch_cap=np.asarray(cap, float), ch_crate=np.asarray(crate, float),
        ch_jump=np.asarray(jump, float), ch_conf=np.asarray(conf, float),
        ch_mgrow=np.asarray(mgrow, float), ch_mcap=np.asarray(mcap, float),
        sig_knots=np.array(kn, float), sig_vals=np.array(sg, float),
        sig_steps=np.array([dec_diff(sg[i], sg[i + 1]) for i in range(len(sg) - 1)], float),
        cues_source="preset values" if C["mode"] == "preset" else "fallback (not calibrated yet)",
        timing_threshold_source="parameter file",
    )
    return d


def _apply_calibration(P, work_dir):
    """cues.mode = auto: per-channel and scalar cue values from work/calibration.json (calibrate.py), if present."""
    p = os.path.join(work_dir, "calibration.json")
    if P["cues"]["mode"] != "auto" or not os.path.isfile(p):
        return
    cal = json.load(open(p))
    d = P["_d"]
    if cal.get("tdoa_channels") != d["tdoa_channels"]:
        _fail([f"{p} was made for TDOA channels {cal.get('tdoa_channels')}, not {d['tdoa_channels']}: rerun calibrate.py"])
    for k, v in cal.get("cues", {}).items():
        P["cues"][k] = v
    pc = cal.get("per_channel", {})
    if "tol0" in pc:                     # the values that follow from the tolerance base (cap, split jump, ...)
        names = ("tol0", "grow", "cap", "crate", "jump", "conf", "mgrow", "mcap")
        for k, v in zip(names, _per_channel(P, np.asarray(d["max_tdoa"], float), np.asarray(pc["tol0"], float))):
            d["ch_" + k] = v
    for k, v in pc.items():
        d["ch_" + k] = np.asarray(v, float)
    if "timing_sigma" in cal.get("cues", {}):
        sg = P["cues"]["timing_sigma"]
        d["sig_vals"] = np.array(sg, float)
        d["sig_steps"] = np.array([dec_diff(sg[i], sg[i + 1]) for i in range(len(sg) - 1)], float)
    d["cues_source"] = "calibrated (work/calibration.json)"


def _apply_null_test(P, work_dir):
    v = P["acceptance"]["timing_threshold"]
    if v != "auto":
        return
    p = os.path.join(work_dir, "null_test.json")
    if os.path.isfile(p):
        P["acceptance"]["timing_threshold"] = float(json.load(open(p))["recommended_threshold"])
        P["_d"]["timing_threshold_source"] = "null test (work/null_test.json)"
    else:
        P["acceptance"]["timing_threshold"] = float(P["null_test"]["base"])
        P["_d"]["timing_threshold_source"] = "fallback: null test not run yet"


def load_params(path, write_resolved=True, use_calibration=True):
    """use_calibration=False: ignore work/calibration.json (calibrate.py needs the fallback values)."""
    path = os.path.abspath(path)
    P, name = merged(path)
    here = os.path.dirname(path)
    I = P["inputs"]
    for k in ("features_csv", "labels_txt", "out_dir", "audio"):
        if I[k]:
            I[k] = os.path.normpath(os.path.join(here, os.path.expanduser(I[k])))
    P["preset"] = name
    P["params_path"] = path
    P["work_dir"] = os.path.join(I["out_dir"], "work")
    P["review_dir"] = os.path.join(I["out_dir"], "review")
    os.makedirs(P["work_dir"], exist_ok=True)
    P["_d"] = _derive(P, name)
    if use_calibration:
        _apply_calibration(P, P["work_dir"])
    _apply_null_test(P, P["work_dir"])
    if write_resolved:
        def enc(o):
            if isinstance(o, np.ndarray): return o.tolist()
            if isinstance(o, (np.floating, np.integer)): return o.item()
            raise TypeError(type(o))
        with open(os.path.join(P["work_dir"], "params_resolved.json"), "w") as f:
            json.dump(P, f, indent=1, default=enc)
    return P


def template(preset=None):
    """A commented TOML listing every key with its default (python3 params.py --template)."""
    out = ["# Every parameter with its built-in default. Copy only the keys you change into params.toml.", ""]
    for sec, keys in SCHEMA.items():
        out.append(f"[{sec}]")
        for k, (code, dflt, doc) in keys.items():
            out.append(f"# {doc}  ({code})")
            if code == "sensors":
                out.append("# [[array.sensors]] channel = 3, position_m = [0.0, 0.0, 0.0]   (one block per sensor)")
            else:
                out.append(f"{k} = {json.dumps(dflt)}" if dflt != REQUIRED else f"# {k} = REQUIRED")
        out.append("")
    return "\n".join(out)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--template":
        print(template())
    elif len(sys.argv) > 1:
        P = load_params(sys.argv[1])
        print("PARAMS OK:", P["preset"], "->", os.path.join(P["work_dir"], "params_resolved.json"))
    else:
        print("usage: python3 params.py <params.toml> | --template")
