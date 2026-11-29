#!/usr/bin/env bash
# Python tests of the v2 calibration tools (synthetic data only). Run from anywhere:
#   test/clicker_calibration/run_v2_python_tests.sh [pytest options]
# Uses the repo uv environment (`uv sync`, docs/python_environment.md); falls back to unittest without pytest.
set -euo pipefail
cd "$(dirname "$0")/../.."
python=.venv/bin/python
[ -x "$python" ] || { echo "missing $python: run 'uv sync' first" >&2; exit 2; }
files=(
    tools/test_gpmf_lens_info.py
    tools/test_orientation_stats.py
    tools/test_checkerboard_intrinsics.py
    tools/test_image_circle.py
    test/clicker_calibration/test_clicker_session_v2.py
    test/clicker_calibration/test_v2_superview2d_reference.py
)
if "$python" -I -c 'import pytest' 2>/dev/null; then
    exec "$python" -I -m pytest -p no:cacheprovider -q "$@" "${files[@]}"
fi
# unittest fallback: -I hides the working directory, so each file is loaded by path.
"$python" -I - "${files[@]}" <<'PY'
import importlib.util, sys, unittest
from pathlib import Path
suite = unittest.TestSuite()
for name in sys.argv[1:]:
    spec = importlib.util.spec_from_file_location(Path(name).stem, name)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    suite.addTests(unittest.defaultTestLoader.loadTestsFromModule(module))
sys.exit(not unittest.TextTestRunner(verbosity=1).run(suite).wasSuccessful())
PY
