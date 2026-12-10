#!/usr/bin/env python3
"""Append one JSON-lines error record to DolphinSpeaker.jl/docs/error.log (append-only).

usage: python3 -I log_error.py --worker NAME --operation OP --exception-type TYPE --message MSG
                               [--traceback TEXT | --traceback-file PATH] [--context JSON]
Exit status is 0 when the record was written, 3 when writing failed (the caller must still report its own failure).
"""
import argparse, datetime, json, os, sys

LOG = "/home/spin/Documents/GitHub/DolphinSpeaker.jl/docs/error.log"

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--worker", required=True)
    p.add_argument("--operation", required=True)
    p.add_argument("--exception-type", required=True)
    p.add_argument("--message", required=True)
    p.add_argument("--traceback", default="")
    p.add_argument("--traceback-file", default=None)
    p.add_argument("--context", default="{}")
    p.add_argument("--pid", type=int, default=os.getppid())
    a = p.parse_args()
    tb = a.traceback
    if a.traceback_file:
        try:
            with open(a.traceback_file, errors="replace") as f:
                tb = f.read()[-20000:]
        except OSError as e:
            tb = f"(could not read traceback file {a.traceback_file}: {e})\n" + tb
    try:
        ctx = json.loads(a.context)
    except json.JSONDecodeError:
        ctx = {"raw_context": a.context}
    rec = {"timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(), "worker": a.worker, "pid": a.pid,
           "operation": a.operation, "exception_type": a.exception_type, "exception": a.message, "traceback": tb,
           "context": ctx}
    try:
        with open(LOG, "a") as f:
            f.write(json.dumps(rec) + "\n")
    except OSError as e:
        print(f"log_error.py: could not append to {LOG}: {e}", file=sys.stderr)
        return 3
    return 0

if __name__ == "__main__":
    sys.exit(main())
