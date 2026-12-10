"""Level A of the click-train regression as a pytest test (about 10 s on 8+ cores, under a minute serially).

run: python3 -I -B -m pytest -q regression/tests/test_regression.py   (from the improvements folder)
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUNNER = os.path.normpath(os.path.join(HERE, "..", "run_regression.py"))


def test_level_a(tmp_path):
    out = tmp_path / "level_a.json"
    p = subprocess.run([sys.executable, "-I", "-B", RUNNER, "--level", "A", "--json", str(out)],
                       capture_output=True, text=True, timeout=600)
    res = json.loads(out.read_text()) if out.exists() else {}
    failed = [c for c in res.get("checks", []) if not c["ok"]]
    assert p.returncode == 0 and "LEVEL A: PASS" in p.stdout, (
        "\n".join(f"{c['scenario']} {c['mode']} {c['check']}: {c['value']} (limit {c['limit']})" for c in failed)
        or p.stdout[-3000:] + p.stderr[-3000:])


def test_golden_has_every_scenario():
    sys.path.insert(0, os.path.dirname(RUNNER))
    import run_regression as rr
    with open(rr.GOLDEN) as f:
        g = json.load(f)
    names = rr.scenarios()
    assert sorted(g["auto"]) == names
    d3 = [n for n in names if os.path.isfile(os.path.join(rr.SCEN, n, "params_d3.toml"))]
    assert sorted(g["preset"]) == d3 and all(v["old_equals_new"] for v in g["preset"].values())
