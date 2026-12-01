#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname -- "${BASH_SOURCE[0]}")"
dugong_python="${DUGONG_PYTHON:-python}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=1

"$dugong_python" ../run_job.py runs/audit.log "$dugong_python" -u audit.py
"$dugong_python" ../run_job.py runs/evidence.log "$dugong_python" -u evidence.py
"$dugong_python" ../run_job.py runs/ranker.log "$dugong_python" -u ranker.py
"$dugong_python" ../run_job.py runs/summary.log "$dugong_python" -u summarize.py
