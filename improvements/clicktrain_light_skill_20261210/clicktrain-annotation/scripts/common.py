"""Shared configuration and loading for the click-train pipeline (the "light" method).

Every script takes `--config <out_dir>/config.json`. Paths in the config may be absolute or relative to the config
file's folder. Outputs go to `out_dir`; intermediate files to `out_dir/work`; review lists to `out_dir/review`.
"""
import argparse, json, os, sys, tempfile

# numba writes its compile cache next to the scripts unless told otherwise; keep the skill folder clean
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "clicktrain_numba_cache"))

import numpy as np
import pandas as pd

DEFAULTS = {
    "audio": None,
    "sample_rate_hz": 192000,
    "ref_channel": 5,
    "tdoa_channels": [3, 4],
    "max_tdoa_samples": 22.4,
    "equilateral_array": True,
    "min_train_clicks": 5,
    "accept_timing_threshold": 3.0,
    "decisions": {"arrival": "first", "bursts_are_trains": True, "close_copies": "both"},
    "close_copy": {"min_lag_ms": 0.3, "max_lag_ms": 1.5, "max_level_drop_db": 8.0, "max_level_gain_db": 6.0,
                   "max_lag_iqr_ms": 0.15, "min_share": 0.5, "min_clicks": 5},
}

# The tracker's tolerances were calibrated in samples at 192 kHz; TDOA columns are converted to that scale.
REF_FS = 192000.0


def parser(doc):
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="path to <out_dir>/config.json")
    return ap


def _merge(base, over):
    out = dict(base)
    for k, v in over.items():
        out[k] = _merge(base[k], v) if isinstance(v, dict) and isinstance(base.get(k), dict) else v
    return out


def load_config(path):
    path = os.path.abspath(path)
    with open(path) as f:
        user = json.load(f)
    cfg = _merge(DEFAULTS, user)
    here = os.path.dirname(path)
    for k in ("features_csv", "labels_txt", "out_dir", "audio"):
        if cfg.get(k):
            cfg[k] = os.path.normpath(os.path.join(here, os.path.expanduser(cfg[k])))
    for k in ("features_csv", "labels_txt", "out_dir"):
        if not cfg.get(k):
            sys.exit(f"config {path}: '{k}' is missing")
    cfg["config_path"] = path
    cfg["work_dir"] = os.path.join(cfg["out_dir"], "work")
    cfg["review_dir"] = os.path.join(cfg["out_dir"], "review")
    os.makedirs(cfg["work_dir"], exist_ok=True)
    return cfg


def columns(cfg):
    """Feature-table column names for the reference channel and the two TDOA channels."""
    r = cfg["ref_channel"]
    a, b = cfg["tdoa_channels"]
    return dict(L_ref=f"pp_db_ch{r}", L_a=f"pp_db_ch{a}", L_b=f"pp_db_ch{b}",
                td_a=f"tdoa_ch{a}_smp", td_b=f"tdoa_ch{b}_smp", xc_a=f"xcorr_ch{a}", xc_b=f"xcorr_ch{b}")


REQUIRED = ["idx", "peak_time_s", "pp_db", "dur_10db_us", "centroid_khz"]


def required_columns(cfg):
    c = columns(cfg)
    return REQUIRED + [c[k] for k in ("L_ref", "L_a", "L_b", "td_a", "td_b", "xc_a", "xc_b")]


def load_features(cfg):
    return pd.read_csv(cfg["features_csv"])


def read_labels(cfg):
    """The detection label file as three string columns (times copied unchanged into every output)."""
    return pd.read_csv(cfg["labels_txt"], sep="\t", header=None, names=["a", "b", "c"], dtype=str,
                       keep_default_na=False, quoting=3)


def work(cfg, name):
    return os.path.join(cfg["work_dir"], name)
