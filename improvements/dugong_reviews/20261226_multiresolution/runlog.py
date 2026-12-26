"""Append-only failure records for detached scans and their supervisor."""

import datetime
import fcntl
import json
import os
from pathlib import Path
import sys
import threading
import traceback
import uuid

DOCS = Path(__file__).resolve().parents[3] / "docs"
LOG = DOCS / "error.log"
ARCHIVE = DOCS / "error_archive.log"
PREFIX = "dugong_20261226_multiresolution"


def append(path, line):
    with path.open("ab", buffering=0) as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.write(line)
        os.fsync(f.fileno())


def incident(stage, exc):
    try:
        entry = dict(
            timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            task=PREFIX,
            id=uuid.uuid4().hex,
            pid=os.getpid(),
            thread=threading.current_thread().name,
            operation=stage,
            exception=type(exc).__name__,
            message=str(exc),
            traceback="".join(traceback.format_exception(type(exc), exc, exc.__traceback__)),
        )
        line = json.dumps(entry, separators=(",", ":")).encode() + b"\n"
        append(LOG, line)
        return line
    except BaseException:
        traceback.print_exc(file=sys.stderr)


def resolve_tail(line, reason):
    """Archive only a verified trailing record of this job. Leave earlier bytes intact."""
    if not line or json.loads(line)["task"] != PREFIX:
        raise ValueError("Unexpected record")
    with LOG.open("r+b", buffering=0) as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        old = f.read()
        if not old.endswith(line):
            raise RuntimeError("Concurrent log append: inspect and archive the job record separately")
        obj = json.loads(line)
        obj["resolution"] = reason
        obj["resolved_at"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        append(ARCHIVE, json.dumps(obj, separators=(",", ":")).encode() + b"\n")
        f.truncate(len(old) - len(line))
        os.fsync(f.fileno())


def probe():
    before = LOG.read_bytes()
    try:
        raise ValueError("Expected test: invalid April waveform shape")
    except ValueError as exc:
        row = incident("preflight / simulated bad waveform", exc)
    assert row and LOG.read_bytes() == before + row and "Traceback" in json.loads(row)["traceback"]
    resolve_tail(
        row,
        "Deliberate preflight failure. Verified exception and full traceback in docs/error.log, then verified normal shape.",
    )
    assert LOG.read_bytes() == before
    print("Verified and archived test record", json.loads(row)["id"])


if __name__ == "__main__":
    probe()
