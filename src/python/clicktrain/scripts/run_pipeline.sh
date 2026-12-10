#!/usr/bin/env bash
# Label click trains from a click feature table, end to end (the "light" method, any array of 2+ sensors).
#
#   bash run_pipeline.sh <out_dir>/params.toml                   # every step
#   bash run_pipeline.sh <out_dir>/params.toml --from stage3     # e.g. after changing an acceptance value
#   bash run_pipeline.sh <out_dir>/params.toml --to validate     # stop after a step
#
# Steps, in order:
#   profile   input and parameter check (stops on INPUT FAIL)       -> work/profile.md, work/params_resolved.json
#   calibrate cue statistics fitted to this recording                  -> work/calibration.json, work/calibration.md
#             (only when cues.mode = "auto"; otherwise skipped)
#   tracker   stage 1: chains of detections (dynamic programming)     -> work/chains_stage1.pkl
#   slowpass  stage 1b: slow trains among the unchained detections     -> work/chains_slow.pkl
#   nulltest  timing threshold from a time-jitter null test             -> work/null_test.json
#             (only when acceptance.timing_threshold = "auto"; otherwise skipped)
#   stage3    echo families, acceptance, missed clicks, label files    -> clicktrains__audacity.txt,
#                                                                         impulses_relabeled__audacity.txt
#   validate  output checks (line count, columns 1-2, n per train)
#   review    review lists for a human listener                        -> review/
#   readings  the alternative readings the decisions ask for           -> reading_<name>/
#   report    notes.md with counts, decisions, method and caveats      -> notes.md
#
# Needs python3 (3.11+) with numpy, pandas and numba. Every step's output is appended to work/pipeline.log.
# Exits non-zero at the first failing step and names it.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
py="${PYTHON:-python3}"
[[ $# -ge 1 ]] || { echo "usage: bash run_pipeline.sh <out_dir>/params.toml [--from STEP] [--to STEP]"; exit 2; }
prm="$1"; shift
from=profile; to=report
while [[ $# -gt 0 ]]; do
  case "$1" in
    --from) from="$2"; shift 2 ;;
    --to) to="$2"; shift 2 ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac
done
steps=(profile calibrate tracker slowpass nulltest stage3 validate review readings report)
idx() { local i; for i in "${!steps[@]}"; do [[ "${steps[$i]}" == "$1" ]] && { echo "$i"; return; }; done; echo "unknown step $1" >&2; exit 2; }
i0=$(idx "$from"); i1=$(idx "$to")
# work folder, whether the null test and the calibration are needed, from the parameter file (PARAMS FAIL if invalid)
info="$("$py" -I -B -c 'import sys; sys.path.insert(0, sys.argv[1]); from params import load_params
P = load_params(sys.argv[2], write_resolved=False, use_calibration=False); print(P["work_dir"]); print("auto" if P["_d"]["timing_threshold_source"] != "parameter file" else "fixed"); print(P["cues"]["mode"])' "$here" "$prm")"
work="$(echo "$info" | sed -n 1p)"; thr="$(echo "$info" | sed -n 2p)"; cues="$(echo "$info" | sed -n 3p)"
mkdir -p "$work"
log="$work/pipeline.log"
for ((i = i0; i <= i1; i++)); do
  s="${steps[$i]}"
  if [[ "$s" == nulltest && "$thr" != auto ]]; then
    echo "== step nulltest skipped (acceptance.timing_threshold is fixed in the parameter file)" | tee -a "$log"; continue
  fi
  if [[ "$s" == calibrate && "$cues" != auto ]]; then
    echo "== step calibrate skipped (cues.mode = $cues: the preset values are used)" | tee -a "$log"; continue
  fi
  echo "== $(date '+%F %T') step $s" | tee -a "$log"
  t0=$(date +%s)
  case "$s" in
    profile) cmd=("$py" -I -B "$here/profile_input.py" --params "$prm") ;;
    nulltest) cmd=("$py" -I -B "$here/null_test.py" --params "$prm") ;;
    readings) cmd=("$py" -I -B "$here/make_reading.py" --params "$prm" --from-decisions) ;;
    *) cmd=("$py" -I -B "$here/$s.py" --params "$prm") ;;
  esac
  if ! "${cmd[@]}" 2>&1 | tee -a "$log"; then
    echo "PIPELINE FAILED at step '$s' (see $log)" | tee -a "$log"
    exit 1
  fi
  echo "== step $s done in $(( $(date +%s) - t0 )) s" | tee -a "$log"
done
echo "PIPELINE OK (steps ${steps[$i0]}..${steps[$i1]})" | tee -a "$log"
