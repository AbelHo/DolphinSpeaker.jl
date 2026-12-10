"""Regression of the click-train skill on synthetic scenarios with ground truth (and optionally on the real D3 data).

    python3 -I -B run_regression.py [--level A|B|C] [--report OUT.md] [--json OUT.json] [--keep DIR] [--jobs N]
    python3 -I -B run_regression.py --level C --features F --labels L --light-dir DIR [--null-test]

Level A (Python only, a few minutes at most): every cached scenario in scenarios/ is copied to a temporary folder
and run to stage3, then scored against its truth with score_truth.py. Two modes:
  - auto: params.toml (generic preset; cues fitted, null test). Every scenario. The metrics must stay within the
    floors and ceilings of golden.json.
  - preset: params_d3.toml (d3_dolphin_pool preset). Only the D3-layout scenarios, run through every step (review,
    readings and report included). The md5s of both label files must equal golden.json; those md5s are made with
    the scripts of commit 3e4f7eb (make_golden.py).
Level B (Julia + Python): regenerates the cached set with make_scenarios.jl into a temporary folder. It compares the
  new set with the cache statistically: detection counts, the shares of first / later / clutter, the scenario
  gates. Then it runs Level A's scoring on both sets and requires every metric within 0.05. Bytes are not compared:
  RNG and FFTW streams change across Julia versions.
Level C (real data, optional; paths only as arguments): runs the d3_dolphin_pool preset on a D3 feature table and
  its detection labels. The md5s of both label files must equal the light run's files in --light-dir. With
  --null-test it also runs null_test.py and compares its numbers with golden.json["level_c"].

Exit code 0 when every check passes, 1 otherwise. The cached scenario folders are never written to.
"""
import argparse, concurrent.futures as cf, hashlib, json, math, os, shutil, subprocess, sys, tempfile, time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, "..", "clicktrain-annotation", "scripts"))
SCEN = os.path.join(HERE, "scenarios")
GOLDEN = os.path.join(HERE, "golden.json")
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, SCRIPTS)
from score_truth import score_files  # noqa: E402

LABEL_FILES = ("clicktrains__audacity.txt", "impulses_relabeled__audacity.txt")
FLOOR_METRICS = ("right", "pair_f1", "click_precision", "arrival_first")      # value >= floor
CEIL_METRICS = ("false_trains", "fragmentation")                              # value <= ceiling
REPORT_METRICS = FLOOR_METRICS + CEIL_METRICS + ("n_pred_trains", "copy_trains")
B_METRIC_TOL = 0.05


# ---------------------------------------------------------------------------------------------------- running
def scenarios(root=SCEN):
    return sorted(d for d in os.listdir(root) if os.path.isfile(os.path.join(root, d, "scenario.json")))


def md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def job_env(threads):
    env = dict(os.environ, PYTHON=sys.executable)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[k] = str(threads)
    return env


def run_pipeline(params, to="stage3", threads=2, scripts=SCRIPTS):
    """bash run_pipeline.sh params --to stage3; returns (ok, seconds, log tail)."""
    t0 = time.time()
    p = subprocess.run(["bash", os.path.join(scripts, "run_pipeline.sh"), params, "--to", to], capture_output=True,
                       text=True, env=job_env(threads), cwd=os.path.dirname(params))
    tail = "\n".join((p.stdout + p.stderr).strip().splitlines()[-15:])
    return p.returncode == 0, time.time() - t0, tail


def out_dir_of(params):
    """The out_dir of a job file (relative to it), read without importing the method."""
    import tomllib
    with open(params, "rb") as f:
        d = tomllib.load(f).get("inputs", {}).get("out_dir", ".")
    return os.path.normpath(os.path.join(os.path.dirname(params), d))


def run_scenario(name, src_root, tmp_root, threads):
    """Copies one scenario and runs every mode it has; returns {mode: result}."""
    d = os.path.join(tmp_root, name)
    shutil.copytree(os.path.join(src_root, name), d)
    res = {}
    for mode, prm in (("auto", "params.toml"), ("preset", "params_d3.toml")):
        p = os.path.join(d, prm)
        if not os.path.isfile(p):
            continue
        # preset mode runs every step (review, readings, report too); auto mode stops after stage3
        ok, sec, tail = run_pipeline(p, to="report" if mode == "preset" else "stage3", threads=threads)
        r = dict(ok=ok, seconds=round(sec, 1))
        if ok:
            out = out_dir_of(p)
            s = score_files(os.path.join(out, "impulses_relabeled__audacity.txt"), os.path.join(d, "truth.csv.gz"))
            r["metrics"] = {k: _clean(s[k]) for k in REPORT_METRICS}
            r["md5"] = {f: md5(os.path.join(out, f)) for f in LABEL_FILES}
        else:
            r["log_tail"] = tail
        res[mode] = r
    return name, res


def run_set(src_root, tmp_root, jobs):
    names = scenarios(src_root)
    os.makedirs(tmp_root, exist_ok=True)
    threads = max(1, (os.cpu_count() or 2) // max(jobs, 1))
    out = {}
    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        for name, res in ex.map(lambda n: run_scenario(n, src_root, tmp_root, threads), names):
            out[name] = res
    return out


def _clean(v):
    if isinstance(v, float) and math.isnan(v):
        return None
    return v.item() if hasattr(v, "item") else v


# ---------------------------------------------------------------------------------------------------- checks
def check_level_a(results, golden):
    """Rows of (scenario, mode, check, value, limit, pass)."""
    rows = []
    for name, modes in results.items():
        for mode, r in modes.items():
            if not r["ok"]:
                rows.append((name, mode, "pipeline", "failed", "ok", False)); continue
            if mode == "auto":
                g = golden.get("auto", {}).get(name)
                if g is None:
                    rows.append((name, mode, "golden entry", "missing", "present", False)); continue
                for k in FLOOR_METRICS:
                    lim, v = g["floors"].get(k), r["metrics"][k]
                    if lim is None:
                        rows.append((name, mode, k, v, "-", v is None)); continue
                    rows.append((name, mode, k, v, f">= {lim}", v is not None and v >= lim - 1e-12))
                for k in CEIL_METRICS:
                    lim, v = g["ceilings"].get(k), r["metrics"][k]
                    if lim is None:
                        rows.append((name, mode, k, v, "-", v is None)); continue
                    rows.append((name, mode, k, v, f"<= {lim}", v is not None and v <= lim + 1e-12))
            else:
                g = golden.get("preset", {}).get(name)
                if g is None:
                    rows.append((name, mode, "golden entry", "missing", "present", False)); continue
                for f in LABEL_FILES:
                    rows.append((name, mode, "md5 " + f.split("__")[0], r["md5"][f][:8], g["md5"][f][:8], r["md5"][f] == g["md5"][f]))
    return rows


def _scen_json(root, name):
    with open(os.path.join(root, name, "scenario.json")) as f:
        return json.load(f)


def compare_generation(cache_root, new_root):
    """Level B: regenerated scenarios against the cache, statistically."""
    rows = []
    for name in scenarios(cache_root):
        if not os.path.isfile(os.path.join(new_root, name, "scenario.json")):
            rows.append((name, "gen", "regenerated", "missing", "present", False)); continue
        a, b = _scen_json(cache_root, name), _scen_json(new_root, name)
        na, nb = a["counts"]["detections"], b["counts"]["detections"]
        rel = abs(nb - na) / max(na, 1)
        rows.append((name, "gen", "detections", f"{nb} vs {na}", "within 10 %", rel <= 0.10))
        for k in ("first", "later", "clutter"):
            sa, sb = a["counts"]["kinds"][k] / max(na, 1), b["counts"]["kinds"][k] / max(nb, 1)
            rows.append((name, "gen", f"share {k}", f"{sb:.3f} vs {sa:.3f}", "within 0.05", abs(sb - sa) <= 0.05))
        for g, v in b["gates"].items():
            rows.append((name, "gen", f"gate {g}", "pass" if v["pass"] else "FAIL", "pass", bool(v["pass"])))
        if "d3_stats" in b["gates"] and "d3_stats" in a["gates"]:
            tol = {"det_per_s": ("ratio", 0.5, 2.0), "pp_db_median": ("abs", 6.0), "xcorr_reliable_share": ("abs", 0.2),
                   "follower_share": ("abs", 0.15)}
            for k, t in tol.items():
                va, vb = a["gates"]["d3_stats"]["table"][k]["synthetic"], b["gates"]["d3_stats"]["table"][k]["synthetic"]
                ok = (t[1] <= vb / va <= t[2]) if t[0] == "ratio" else abs(vb - va) <= t[1]
                rows.append((name, "gen", f"{k} vs cache", f"{vb:.3f} vs {va:.3f}", "d3 tolerance", ok))
    return rows


def compare_scores(cache_res, new_res):
    rows = []
    for name, modes in cache_res.items():
        for mode, r in modes.items():
            n = new_res.get(name, {}).get(mode)
            if n is None or not n["ok"] or not r["ok"]:
                rows.append((name, mode, "pipeline (regenerated)", "failed", "ok", False)); continue
            for k in FLOOR_METRICS + CEIL_METRICS:
                va, vb = r["metrics"][k], n["metrics"][k]
                if va is None or vb is None:
                    rows.append((name, mode, f"{k} vs cache", vb, va, va is None and vb is None)); continue
                tol = B_METRIC_TOL if k not in ("false_trains",) else 1     # counts: at most one more false train
                rows.append((name, mode, f"{k} vs cache", round(vb, 4), f"{va:.4f} ± {tol}", abs(vb - va) <= tol + 1e-12))
    return rows


# ---------------------------------------------------------------------------------------------------- report
def fmt(v):
    if v is None:
        return "-"
    if isinstance(v, float):
        return f"{v:.3f}"
    return str(v)


def table_a(results, rows):
    by = {}
    for name, mode, chk, v, lim, ok in rows:
        by.setdefault((name, mode), []).append((chk, ok))
    lines = ["| scenario | mode | right | pair F1 | click precision | arrival first | false trains | fragmentation | "
             "pred trains | md5 | checks | s |", "|" + "---|" * 12]
    for name in sorted(results):
        for mode in ("auto", "preset"):
            r = results[name].get(mode)
            if r is None:
                continue
            m = r.get("metrics", {})
            fails = [c for c, ok in by.get((name, mode), []) if not ok]
            md5s = "-" if mode == "auto" or not rows else ("same" if not any(c.startswith("md5") for c in fails) else "DIFFERENT")
            lines.append(f"| {name} | {mode} | " + " | ".join(fmt(m.get(k)) for k in
                         ("right", "pair_f1", "click_precision", "arrival_first", "false_trains", "fragmentation", "n_pred_trains")) +
                         f" | {md5s} | {'PASS' if not fails else 'FAIL: ' + ', '.join(fails)} | {r['seconds']} |")
    return lines


def table_rows(rows, only_fail=False):
    lines = ["| scenario | mode | check | value | limit | result |", "|---|---|---|---|---|---|"]
    for name, mode, chk, v, lim, ok in rows:
        if only_fail and ok:
            continue
        lines.append(f"| {name} | {mode} | {chk} | {fmt(v)} | {lim} | {'PASS' if ok else 'FAIL'} |")
    return lines


def finish(level, rows, lines, a):
    nfail = sum(1 for r in rows if not r[5])
    verdict = f"LEVEL {level}: PASS" if nfail == 0 else f"LEVEL {level}: FAIL ({nfail} checks)"
    lines += ["", verdict]
    text = "\n".join(lines) + "\n"
    print(text)
    if a.report:
        with open(a.report, "w") as f:
            f.write(text)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(dict(level=level, verdict=verdict, checks=[dict(scenario=r[0], mode=r[1], check=r[2], value=r[3],
                      limit=r[4], ok=r[5]) for r in rows], **getattr(a, "_extra", {})), f, indent=1, default=str)
    return 0 if nfail == 0 else 1


def load_golden():
    if not os.path.isfile(GOLDEN):
        sys.exit(f"run_regression: {GOLDEN} is missing; make it with make_golden.py")
    with open(GOLDEN) as f:
        return json.load(f)


# ---------------------------------------------------------------------------------------------------- levels
def level_a(a, tmp):
    golden = load_golden()
    t0 = time.time()
    res = run_set(SCEN, os.path.join(tmp, "A"), a.jobs)
    rows = check_level_a(res, golden)
    a._extra = dict(results=res, seconds=round(time.time() - t0, 1))
    prov = " (provisional floors)" if golden.get("provisional") else ""
    lines = [f"# Regression Level A{prov}", "",
             f"{len(res)} scenarios, {time.time() - t0:.0f} s; auto = params.toml (generic preset), "
             "preset = params_d3.toml (md5 against the 3e4f7eb scripts)", ""] + table_a(res, rows)
    bad = [r for r in rows if not r[5]]
    if bad:
        lines += ["", "## Failed checks", ""] + table_rows(bad)
    return finish("A", rows, lines, a)


def level_b(a, tmp):
    gen = os.path.join(tmp, "B", "scenarios")
    wav = os.path.join(tmp, "B", "wav")
    t0 = time.time()
    p = subprocess.run(["julia", "--project=.", "-t", "auto", os.path.join(HERE, "make_scenarios.jl"),
                        os.path.join(HERE, "material"), gen, wav], cwd=REPO, capture_output=True, text=True)
    t_gen = time.time() - t0
    shutil.rmtree(wav, ignore_errors=True)
    rows = []
    if p.returncode != 0:
        rows.append(("make_scenarios.jl", "gen", "run", "failed (exit %d)" % p.returncode, "ok", False))
        print("\n".join((p.stdout + p.stderr).strip().splitlines()[-20:]))
    rows += compare_generation(SCEN, gen)
    cache_res = run_set(SCEN, os.path.join(tmp, "B", "run_cache"), a.jobs)
    new_res = run_set(gen, os.path.join(tmp, "B", "run_new"), a.jobs)
    rows += compare_scores(cache_res, new_res)
    a._extra = dict(cache=cache_res, regenerated=new_res, seconds_generation=round(t_gen, 1))
    gen_rows = [r for r in rows if r[1] == "gen"]
    lines = ["# Regression Level B", "", f"regenerated in {t_gen:.0f} s; scores of the regenerated set against the "
             f"cached set (tolerance {B_METRIC_TOL}, false trains 1)", "", "## Generation", ""] + table_rows(gen_rows) + \
            ["", "## Scores (regenerated)", ""] + table_a(new_res, []) + \
            ["", "## Score differences beyond tolerance", ""] + table_rows([r for r in rows if r[1] != "gen"], only_fail=True)
    return finish("B", rows, lines, a)


def level_c(a, tmp):
    for k in ("features", "labels", "light_dir"):
        if not getattr(a, k):
            sys.exit(f"run_regression: --level C needs --features, --labels and --light-dir (missing --{k.replace('_', '-')})")
    golden = load_golden()
    d = os.path.join(tmp, "C"); os.makedirs(d, exist_ok=True)
    prm = os.path.join(d, "params.toml")
    with open(prm, "w") as f:
        f.write('preset = "d3_dolphin_pool"\n\n[inputs]\n'
                f'features_csv = {json.dumps(os.path.abspath(a.features))}\nlabels_txt = {json.dumps(os.path.abspath(a.labels))}\n'
                'out_dir = "out"\n')
    ok, sec, tail = run_pipeline(prm, threads=os.cpu_count() or 1)
    rows = [("D3", "preset", "pipeline", "ok" if ok else "failed", "ok", ok)]
    if ok:
        for f in LABEL_FILES:
            ref = os.path.join(a.light_dir, f)
            got = md5(os.path.join(d, "out", f))
            want = md5(ref) if os.path.isfile(ref) else "missing"
            rows.append(("D3", "preset", "md5 " + f.split("__")[0], got[:8], want[:8], got == want))
    else:
        print(tail)
    if a.null_test and ok:
        t1 = time.time()
        p = subprocess.run([sys.executable, "-I", "-B", os.path.join(SCRIPTS, "null_test.py"), "--params", prm],
                           capture_output=True, text=True, env=job_env(os.cpu_count() or 1))
        sec += time.time() - t1
        g = golden.get("level_c", {})
        try:
            with open(os.path.join(d, "out", "work", "null_test.json")) as f:
                nt = json.load(f)
            rows += [("D3", "null test", "chance chains without direction", nt["chance_chains_without_direction"],
                      g.get("chance_chains_without_direction"), nt["chance_chains_without_direction"] == g.get("chance_chains_without_direction")),
                     ("D3", "null test", "tsum max", nt["tsum_max"], g.get("tsum_max"), nt["tsum_max"] == g.get("tsum_max")),
                     ("D3", "null test", "recommended threshold", nt["recommended_threshold"], g.get("recommended_threshold"),
                      nt["recommended_threshold"] == g.get("recommended_threshold"))]
        except (OSError, KeyError) as e:
            rows.append(("D3", "null test", "run", f"failed ({e}; exit {p.returncode})", "ok", False))
    lines = ["# Regression Level C (real D3 data, d3_dolphin_pool preset)", "", f"{sec:.0f} s", ""] + table_rows(rows)
    return finish("C", rows, lines, a)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--level", choices=["A", "B", "C"], default="A")
    ap.add_argument("--report", help="write the markdown report here")
    ap.add_argument("--json", help="write the checks and raw results here")
    ap.add_argument("--keep", help="run in this folder and keep it (default: a temporary folder, removed)")
    ap.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1), help="scenarios run in parallel")
    ap.add_argument("--features", help="Level C: the D3 click feature table")
    ap.add_argument("--labels", help="Level C: its detection label file")
    ap.add_argument("--light-dir", dest="light_dir", help="Level C: folder of the light run's label files")
    ap.add_argument("--null-test", dest="null_test", action="store_true", help="Level C: also run the null test (+6 min)")
    a = ap.parse_args(argv)
    if a.keep:
        tmp = os.path.abspath(a.keep)
        if os.path.exists(tmp) and os.listdir(tmp):
            sys.exit(f"run_regression: --keep folder {tmp} is not empty")
        os.makedirs(tmp, exist_ok=True)
    else:
        tmp = tempfile.mkdtemp(prefix="clicktrain_regression_")
    try:
        return {"A": level_a, "B": level_b, "C": level_c}[a.level](a, tmp)
    finally:
        if not a.keep:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
