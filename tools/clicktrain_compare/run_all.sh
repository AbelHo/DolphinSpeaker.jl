#!/usr/bin/env bash
# Rebuild every table, label file, figure, case plot and the review packs of the click-train comparison
# (spec reviews/plans/clicktrain-comparison_2026-12-10.md) from the inputs. Deterministic (fixed seeds).
#
#   tools/clicktrain_compare/run_all.sh              # everything
#   tools/clicktrain_compare/run_all.sh --skip-core  # keep compare_core.py's tables, rebuild the rest
#
# Not rebuilt on purpose: data/md5_before_after.csv 'before' (recorded once, before any output existed) and
# data/eszter_label_mapping.csv (approved by lead1 on 2026-12-10; eszter.py segments reads it). Each step runs through
# run_logged.sh, so a failure lands in docs/error.log; the script stops at the first failure.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
log="$repo/tools/clicktrain_agent_template/tools/run_logged.sh"
step() { local name="$1"; shift; echo "== $name"; "$log" clicktrain-compare "run_all: $name" python3 -I "$@"; }

skip_core=0
[[ "${1:-}" == "--skip-core" ]] && skip_core=1

if (( ! skip_core )); then
  step "core tables, consensus labels, windows" "$here/compare_core.py"
fi
step "Eszter segments (approved mapping)" "$here/eszter.py" segments
step "Eszter gauge" "$here/eszter.py" evaluate
step "LESSONS claims" "$here/claims.py"
step "stratified tables, bootstrap intervals" "$here/strata.py"
out="$(python3 -I -c 'import sys; sys.path.insert(0, sys.argv[1]); from common import out_dir; print(out_dir())' "$here")"
if compgen -G "$out/review/user_assoc_*.json" > /dev/null || compgen -G "$out/review/user/user_assoc_*.json" > /dev/null; then
  step "association scores against the user's marks (spec 14.3)" "$here/assoc_score.py"
  step "association scores, echo reading (sensitivity)" "$here/assoc_score.py" --echo-reading
  step "REPORT section 5 tables" "$here/report_assoc.py"
else
  echo "== association scores: no review/user_assoc_*.json or review/user/user_assoc_*.json yet, skipped"
fi
step "figures 1-10" "$here/figures.py"
step "example cases" "$here/plot_case.py" --all
step "superseded presence-window pack" "$here/review_pack.py"
step "association review pack (spec 14.2)" "$here/review_pack_assoc.py"
step "md5 of the run label files (after)" "$here/md5_bookkeeping.py" after
echo "run_all.sh: done"
