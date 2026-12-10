#!/usr/bin/env bash
# usage: run_logged.sh WORKER "OPERATION" CMD [ARGS...]
# Runs CMD with output shown and kept in a temp file. A non-zero exit is appended to docs/error.log (with the last
# 200 output lines as traceback) and the original exit status is returned unchanged, even if logging fails.
worker="$1"; op="$2"; shift 2
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$(mktemp "${TMPDIR:-/tmp}/run_logged.XXXXXX")"
"$@" 2>&1 | tee "$out"
status=${PIPESTATUS[0]}
if (( status != 0 )); then
  tail -n 200 "$out" > "$out.tail"
  ctx="$(python3 -I -c 'import json,sys; print(json.dumps({"command": sys.argv[2:], "exit_code": int(sys.argv[1])}))' "$status" "$@" 2>/dev/null || echo '{}')"
  python3 -I "$here/log_error.py" --worker "$worker" --operation "$op" --exception-type "NonZeroExit" \
    --message "command exited with status $status: $*" --traceback-file "$out.tail" --context "$ctx" --pid $$ \
    || echo "run_logged.sh: WARNING could not write docs/error.log" >&2
  rm -f "$out.tail"
fi
rm -f "$out"
exit "$status"
