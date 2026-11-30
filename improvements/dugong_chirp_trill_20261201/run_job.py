"""Run a research command with a transcript and record failures in the repository error log."""

import argparse
import json
import os
import subprocess
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def log_error(operation, error, **context):
    record = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "worker": "dugong-chirp-trill-20261201",
        "pid": os.getpid(),
        "operation": operation,
        "exception_type": type(error).__name__,
        "exception": str(error),
        "traceback": "".join(traceback.format_exception(error)),
        "context": context,
    }
    try:
        with (ROOT / "docs/error.log").open("a") as log:
            log.write(json.dumps(record) + "\n")
    except OSError as logging_error:
        print(f"Could not log {error!r}: {logging_error}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("transcript", type=Path)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not args.command:
        parser.error("provide a command")
    try:
        args.transcript.parent.mkdir(parents=True, exist_ok=True)
        with args.transcript.open("ab") as stream:
            subprocess.run(args.command, stdout=stream, stderr=subprocess.STDOUT, check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        tail = ""
        try:
            with args.transcript.open("rb") as stream:
                stream.seek(max(0, stream.seek(0, os.SEEK_END) - 8000))
                tail = stream.read().decode(errors="replace")
        except OSError:
            pass
        log_error(" ".join(args.command), error, transcript=str(args.transcript), tail=tail)
        raise


if __name__ == "__main__":
    main()
