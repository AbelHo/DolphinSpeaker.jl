#!/usr/bin/env bash
# Label click trains from a click feature table, end to end (the "light" method).
#
#   bash run_pipeline.sh <out_dir>/config.json                   # every step
#   bash run_pipeline.sh <out_dir>/config.json --from stage3     # e.g. after changing accept_timing_threshold
#   bash run_pipeline.sh <out_dir>/config.json --to validate     # stop after a step
#
# Steps, in order:
#   tracker   stage 1: chains of detections (dynamic programming)     -> work/chains_stage1.pkl
#   slowpass  stage 1b: slow trains among the unchained detections     -> work/chains_slow.pkl
#   stage3    echo families, acceptance, missed clicks, label files    -> clicktrains__audacity.txt,
#                                                                         impulses_relabeled__audacity.txt
#   validate  output checks (line count, columns 1-2, n per train)
#   review    review lists for a human listener                        -> review/
#   readings  the alternative readings the config's decisions ask for  -> reading_<name>/
#   report    notes.md with counts, decisions, method and caveats      -> notes.md
#
# Needs python3 with numpy, pandas and numba. Every step's output is appended to work/pipeline.log.
# Exits non-zero at the first failing step and names it.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
py="${PYTHON:-python3}"
[[ $# -ge 1 ]] || { echo "usage: bash run_pipeline.sh <out_dir>/config.json [--from STEP] [--to STEP]"; exit 2; }
cfg="$1"; shift
from=tracker; to=report
while [[ $# -gt 0 ]]; do
  case "$1" in
    --from) from="$2"; shift 2 ;;
    --to) to="$2"; shift 2 ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac
done
steps=(tracker slowpass stage3 validate review readings report)
idx() { local i; for i in "${!steps[@]}"; do [[ "${steps[$i]}" == "$1" ]] && { echo "$i"; return; }; done; echo "unknown step $1" >&2; exit 2; }
i0=$(idx "$from"); i1=$(idx "$to")
work="$("$py" -I -c 'import json,os,sys; c=json.load(open(sys.argv[1])); d=c["out_dir"]; d=d if os.path.isabs(d) else os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), d); print(os.path.join(os.path.normpath(d), "work"))' "$cfg")"
mkdir -p "$work"
log="$work/pipeline.log"
for ((i = i0; i <= i1; i++)); do
  s="${steps[$i]}"
  echo "== $(date '+%F %T') step $s" | tee -a "$log"
  t0=$(date +%s)
  cmd=("$py" -I -B "$here/$s.py" --config "$cfg")
  [[ "$s" == readings ]] && cmd=("$py" -I -B "$here/make_reading.py" --config "$cfg" --from-decisions)
  if ! "${cmd[@]}" 2>&1 | tee -a "$log"; then
    echo "PIPELINE FAILED at step '$s' (see $log)" | tee -a "$log"
    exit 1
  fi
  echo "== step $s done in $(( $(date +%s) - t0 )) s" | tee -a "$log"
done
echo "PIPELINE OK (steps ${steps[$i0]}..${steps[$i1]})" | tee -a "$log"
