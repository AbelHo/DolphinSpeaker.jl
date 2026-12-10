"""Shared paths and helpers for lead2's comparison scripts (not compare_core.py, which lead1 owns).

Paths and shared parameters come from config.json "core" (compare_core.py's section, owned by lead1: read here,
never written), falling back to the defaults below. lead2's own parameters sit under their own top-level keys.
Set the environment variable CLICKTRAIN_COMPARE_OUT to send every output to another folder (tests on fake tables).
"""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))

DEFAULT_PATHS = {
    "data_folder": "/media/spin/anas2/data/calf/upload/results/tmp_20261007/Two-way_2males_06_10_2025/New_device_short",
    "out_subfolder": "manual_click_comparison",
    "runs": {
        "A": "manual_clicktrains_20261108",
        "C": "manual_clicktrains_20261108_c",
        "D": "manual_clicktrains_20261108_d",
        "E": "manual_clicktrains_20261108_e",
        "light": "manual_clicktrains_20261112_light",
    },
    "detections": "combined_impulse__audacity.txt",
    "features": "combined_impulse__audacity__features.csv",
    "audio": "combined__251006_001_0001.WAV_251006_001_0002.WAV_251006_001_0003.WAV.WAV",
    "eszter": "manual/manual_eszter_251006.txt_edited.txt",
}

# Consistent run colours across every figure (consensus is the sixth "run"). Slots 1-5 of the dataviz reference
# categorical palette (validated: adjacent CVD dE >= 11.8); the four light slots are below 3:1 contrast, so every
# figure carries a legend or direct labels, and the numbers are in data/*.csv.
RUN_ORDER = ["A", "C", "D", "E", "light", "consensus"]
RUN_COLORS = {"A": "#257de0", "C": "#f47230", "D": "#00b894", "E": "#f2a600", "light": "#ee7fac",
              "consensus": "#333333"}
RUN_MARKERS = {"A": "o", "C": "s", "D": "^", "E": "D", "light": "v", "consensus": "*"}
GREY = "#9c9c9c"

# Spec 4.6: false-tag groups.
TAG_GROUPS = {"echo": "echo_like", "multipath": "echo_like", "reverb": "echo_like",
              "noise": "noise_like", "clutter": "noise_like", "tonal": "noise_like",
              "isolated": "isolated_like", "weak": "isolated_like"}
TAG_GROUP_ORDER = ["echo_like", "noise_like", "isolated_like", "untagged", "other"]

# Spec 4.6: strata.
LEVEL_BINS = [(-1e9, -80, "<-80"), (-80, -70, "-80..-70"), (-70, -60, "-70..-60"), (-60, 1e9, ">=-60")]
INTERVAL_CLASSES = ["<2", "2-5", "5-20", "20-100", ">100"]

# Eszter gauge rules approved by lead1 (2026-12-10): the recall pool is click, burst and the one mixed clicks+burst
# segment, certainty normal or medium; the clicks-vs-burst type split leaves the mixed one out; whistle stays out.
ESZTER_RECALL_TYPES = ("clicks", "burst", "mixed")
ESZTER_SPLIT_TYPES = ("clicks", "burst")
ESZTER_CERTAINTY = ("normal", "medium")


def device_group(device, overlay_marked):
    """heard_here = ND + not marked + both; OD = OD only; uncoded = no device code and not 'not marked'."""
    if device in ("ND", "both") or (not device and overlay_marked == "no"):
        return "heard_here"
    if device == "OD":
        return "OD"
    return "uncoded"


def device_subgroup(device, overlay_marked):
    """Sub-rows of heard_here: ND, not_marked, both (others: same as device_group)."""
    if device == "ND":
        return "ND"
    if device == "both":
        return "both"
    if not device and overlay_marked == "no":
        return "not_marked"
    return device_group(device, overlay_marked)


def level_bin(pp_db):
    for lo, hi, name in LEVEL_BINS:
        if lo <= pp_db < hi:
            return name
    return ""


def tag_group(label):
    """'train_*' -> 'train'; 'false[ tag]' -> its spec 4.6 group."""
    if label.startswith("train_"):
        return "train"
    parts = label.split()
    if len(parts) == 1:
        return "untagged"
    return TAG_GROUPS.get(parts[1], "other")


def read_label_column(path):
    """Column 3 of an Audacity label file (one entry per line, line order kept)."""
    with open(path) as f:
        return [l.rstrip("\n").split("\t")[2] for l in f]


def read_detection_times(path=None):
    import numpy as np
    return np.loadtxt(path or data_path(paths()["detections"]), usecols=0)


def ordered_runs(names):
    """Runs in RUN_ORDER first, then any others alphabetically."""
    names = list(dict.fromkeys(names))
    return [r for r in RUN_ORDER if r in names] + sorted(r for r in names if r not in RUN_ORDER)


def load_config():
    p = os.path.join(HERE, "config.json")
    if os.path.exists(p):
        with open(p) as f:
            return json.load(f)
    return {}


def core():
    """config.json "core" (read only)."""
    return load_config().get("core", {})


def paths():
    cfg = dict(DEFAULT_PATHS)
    c = core()
    for k_core, k in (("data_dir", "data_folder"), ("runs", "runs"), ("detections", "detections"),
                      ("features", "features")):
        if k_core in c:
            cfg[k] = c[k_core]
    if "out_dir" in c:
        cfg["out_subfolder"] = os.path.relpath(c["out_dir"], cfg["data_folder"])
    return cfg


def data_path(name):
    """Absolute path of an input file in the data folder."""
    return os.path.join(paths()["data_folder"], name)


def out_dir(*sub):
    """Output folder (D/manual_click_comparison or $CLICKTRAIN_COMPARE_OUT), created on demand."""
    base = os.environ.get("CLICKTRAIN_COMPARE_OUT") or os.path.join(paths()["data_folder"], paths()["out_subfolder"])
    d = os.path.join(base, *sub)
    os.makedirs(d, exist_ok=True)
    return d
