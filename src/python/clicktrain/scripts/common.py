"""Shared loading for the click-train pipeline (the "light" method, generalised to any array of 2 or more sensors).

Every script takes `--params <out_dir>/params.toml` (see params.py and assets/params.example.toml). Paths in the
file may be absolute or relative to its folder. Outputs go to `out_dir`; intermediate files to `out_dir/work`;
review lists to `out_dir/review`.
"""
import argparse, os, sys, tempfile

# numba writes its compile cache next to the scripts unless told otherwise; keep the skill folder clean
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "clicktrain_numba_cache"))

import numpy as np
import pandas as pd
from params import load_params, REF_FS, ParamError   # noqa: F401  (re-exported)


def parser(doc):
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--params", required=True, help="path to <out_dir>/params.toml")
    return ap


def columns(P):
    """Feature-table column names: reference level, and per TDOA channel (in the order of array.sensors) the level,
    TDOA and xcorr columns."""
    d = P["_d"]
    return dict(L_ref=f"pp_db_ch{d['ref']}",
                L=[f"pp_db_ch{c}" for c in d["tdoa_channels"]],
                td=[f"tdoa_ch{c}_smp" for c in d["tdoa_channels"]],
                xc=[f"xcorr_ch{c}" for c in d["tdoa_channels"]])


REQUIRED = ["idx", "peak_time_s", "pp_db", "dur_10db_us", "centroid_khz"]


def required_columns(P):
    c = columns(P)
    return REQUIRED + [c["L_ref"]] + c["L"] + c["td"] + c["xc"]


def load_features(P):
    return pd.read_csv(P["inputs"]["features_csv"])


def read_labels(P):
    """The detection label file as three string columns (times copied unchanged into every output)."""
    return pd.read_csv(P["inputs"]["labels_txt"], sep="\t", header=None, names=["a", "b", "c"], dtype=str,
                       keep_default_na=False, quoting=3)


def work(P, name):
    return os.path.join(P["work_dir"], name)


def out(P, name):
    return os.path.join(P["inputs"]["out_dir"], name)
