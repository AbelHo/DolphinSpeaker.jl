"""Writes golden.json, the reference values of the regression (run_regression.py). A person runs this when a change
of results is intended; the runner never does.

    python3 -I -B make_golden.py [--part all|md5|auto] [--margin 0.02] [--final] [--jobs N]

md5 (preset mode, the D3-layout scenarios):
  - extracts the skill scripts of commit 3e4f7eb (before the TOML job file and the generic array) with git archive;
  - runs them on each scenario with the D3 config (ref 5, TDOA channels 3 and 4, max TDOA 22.4, equilateral,
    5 clicks, timing threshold 3.0);
  - runs the current scripts with params_d3.toml and checks that both give the same label files (old = new).
  If they differ it stops and writes nothing: report it, do not adjust.
auto (params.toml, every scenario): runs the current scripts and stores the metrics.
  - floors = value - margin (right, pair_f1, click_precision, arrival_first);
  - ceilings = value (false_trains, fragmentation);
  - marked provisional unless --final.
--part keeps the other parts of an existing golden.json. Level C's null-test values (the light run on the real D3
recording) are fixed constants, kept as they are.
"""
import argparse, datetime, json, math, os, shutil, subprocess, sys, tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_regression as rr  # noqa: E402

OLD_COMMIT = "3e4f7eb"
SKILL_REL = "improvements/clicktrain_light_skill_20261210/clicktrain-annotation/scripts"
OLD_CONFIG = {"features_csv": "features.csv.gz", "labels_txt": "detections__audacity.txt", "out_dir": "out_old",
              "audio": None, "sample_rate_hz": 192000, "ref_channel": 5, "tdoa_channels": [3, 4],
              "max_tdoa_samples": 22.4, "equilateral_array": True, "min_train_clicks": 5,
              "accept_timing_threshold": 3.0, "decisions": {"arrival": "first", "bursts_are_trains": True, "close_copies": "both"}}
LEVEL_C = {"chance_chains_without_direction": 1200, "tsum_max": 3.27, "recommended_threshold": 3.0,
           "_note": "null test of the light run on the real D3 recording (d3_dolphin_pool preset)"}


def git_head():
    return subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()


def old_scripts(tmp):
    d = os.path.join(tmp, "old")
    os.makedirs(d)
    arch = subprocess.run(["git", "-C", rr.REPO, "archive", OLD_COMMIT, SKILL_REL], capture_output=True, check=True)
    subprocess.run(["tar", "-x", "-C", d], input=arch.stdout, check=True)
    return os.path.join(d, SKILL_REL)


def md5_part(tmp):
    old = old_scripts(tmp)
    names = [n for n in rr.scenarios() if os.path.isfile(os.path.join(rr.SCEN, n, "params_d3.toml"))]
    out, bad = {}, []
    for n in names:
        d = os.path.join(tmp, "md5", n)
        shutil.copytree(os.path.join(rr.SCEN, n), d)
        cfg = os.path.join(d, "config_old.json")
        with open(cfg, "w") as f:
            json.dump(OLD_CONFIG, f, indent=1)
        ok_old, s_old, tail_old = rr.run_pipeline(cfg, threads=4, scripts=old)
        ok_new, s_new, tail_new = rr.run_pipeline(os.path.join(d, "params_d3.toml"), threads=4)
        if not (ok_old and ok_new):
            sys.exit(f"make_golden: {n}: pipeline failed (old ok {ok_old}, new ok {ok_new})\n{tail_old}\n{tail_new}")
        new_out = rr.out_dir_of(os.path.join(d, "params_d3.toml"))
        m_old = {f: rr.md5(os.path.join(d, "out_old", f)) for f in rr.LABEL_FILES}
        m_new = {f: rr.md5(os.path.join(new_out, f)) for f in rr.LABEL_FILES}
        same = m_old == m_new
        print(f"  {n}: old {s_old:.0f} s, new {s_new:.0f} s, old = new: {same}")
        if not same:
            bad.append((n, m_old, m_new))
        out[n] = {"md5": m_old, "source": f"scripts of {OLD_COMMIT}, D3 config", "old_equals_new": same}
    if bad:
        for n, a, b in bad:
            print(f"OLD != NEW for {n}: old {a}, new {b}")
        sys.exit("make_golden: the current scripts do not reproduce the 3e4f7eb labels in preset mode; nothing written "
                 "(report this, do not adjust)")
    return out


def auto_part(tmp, margin, final, jobs):
    res = rr.run_set(rr.SCEN, os.path.join(tmp, "auto"), jobs)
    out = {}
    for n, modes in res.items():
        r = modes["auto"]
        if not r["ok"]:
            sys.exit(f"make_golden: {n}: the pipeline failed in auto mode\n{r.get('log_tail', '')}")
        m = r["metrics"]
        floor = lambda v: None if v is None else max(0.0, math.floor((v - margin) * 1000) / 1000)
        out[n] = {"floors": {k: floor(m[k]) for k in rr.FLOOR_METRICS},
                  "ceilings": {k: m[k] for k in rr.CEIL_METRICS},
                  "measured": m, "provisional": not final}
        print(f"  {n}: " + ", ".join(f"{k} {rr.fmt(m[k])}" for k in rr.FLOOR_METRICS + rr.CEIL_METRICS))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["all", "md5", "auto"], default="all")
    ap.add_argument("--margin", type=float, default=0.02, help="floors = measured value - margin")
    ap.add_argument("--final", action="store_true", help="mark the auto floors as final (not provisional)")
    ap.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    a = ap.parse_args()
    golden = {}
    if os.path.isfile(rr.GOLDEN):
        with open(rr.GOLDEN) as f:
            golden = json.load(f)
    tmp = tempfile.mkdtemp(prefix="clicktrain_golden_")
    try:
        if a.part in ("all", "md5"):
            print("preset mode: old (3e4f7eb) against new")
            golden["preset"] = md5_part(tmp)
        if a.part in ("all", "auto"):
            print("auto mode")
            golden["auto"] = auto_part(tmp, a.margin, a.final, a.jobs)
            golden["auto_margin"] = a.margin
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    golden["level_c"] = golden.get("level_c", LEVEL_C)
    golden["provisional"] = any(v.get("provisional", False) for v in golden.get("auto", {}).values())
    golden["made"] = {"date": datetime.date.today().isoformat(), "git_commit": git_head(),
                      "python": sys.version.split()[0], "part": a.part}
    with open(rr.GOLDEN, "w") as f:
        json.dump(golden, f, indent=1, sort_keys=True)
        f.write("\n")
    print(f"wrote {rr.GOLDEN}")


if __name__ == "__main__":
    main()
