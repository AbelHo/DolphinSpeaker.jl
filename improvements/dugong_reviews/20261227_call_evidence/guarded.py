"""Durable failure reports for a running campaign. No sound or review rows in the log."""

from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / "20261226_multiresolution"))
import runlog  # noqa: E402

runlog.PREFIX = "dugong_20261227_call_evidence"


def main():
    stage = sys.argv[1]
    if stage == "--probe":
        before = runlog.LOG.read_bytes()
        try:
            raise ValueError("Intentional preflight test of missing stage")
        except ValueError as exc:
            record = runlog.incident("preflight", exc)
        assert record and runlog.LOG.read_bytes() == before + record and b"Traceback" in record
        runlog.resolve_tail(record, "Expected fault recorded with traceback. Verified valid preflight.")
        assert runlog.LOG.read_bytes() == before
        print("Append and scoped archival verified.")
        return
    if Path(stage).name != stage or not stage.endswith(".py"):
        raise ValueError("Use a sibling Python filename")
    try:
        sys.argv = sys.argv[1:]
        runpy.run_path(str(HERE / stage), run_name="__main__")
    except BaseException as exc:
        if not (isinstance(exc, SystemExit) and exc.code in (None, 0)):
            runlog.incident(stage, exc)
        raise


if __name__ == "__main__":
    main()
