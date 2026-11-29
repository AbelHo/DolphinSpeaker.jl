#!/usr/bin/env python3
"""Portable job runner for calibrate_rig (Linux, macOS, Windows). Same receipts as run_clicker_job.py.

Runs one explicit command with a persistent receipt (<job-dir>/result.json), a log (<job-dir>/process.log),
a timeout, an optional memory ceiling on the whole process tree, and failures appended as one JSON line to
docs/error.log. Heavy jobs are serialised by an OS file lock (calibration_runs/runtime/heavy_job.lock, the
same file run_clicker_job.py uses, so the two runners queue behind each other on POSIX).

Differences from tools/run_clicker_job.py (which stays as it is for its existing workflows):
- no fcntl/resource//proc/killpg/preexec_fn: process trees via psutil, locks via fcntl (POSIX) or msvcrt
  (Windows) behind one FileLock class, no rlimits;
- safe to call from any thread (signal handlers are installed only in the main thread);
- JULIA_DEPOT_PATH joined with os.pathsep; the venv python found per OS;
- no wake-on-exit (agent infrastructure; Linux only).

Python API:  run_job(command, job_dir, timeout_s=..., rss_limit_gib=None, error_log=..., serialize=True) -> receipt
CLI:         run_calibrate_job.py --job-dir DIR [--timeout-s S] [--rss-limit-gib G] [--lightweight]
                                  [--error-log PATH] -- COMMAND ...
"""
from __future__ import annotations

import argparse
import json
import os
import re
import signal
import subprocess
import sys
import threading
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

import psutil

REPO = Path(__file__).resolve().parents[1]
RUNTIME = REPO / "calibration_runs" / "runtime"


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


# ---------------------------------------------------------------- portable helpers

def venv_python(root: Path, os_name: str | None = None) -> Path:
    """The python of a venv at `root` (.venv/bin/python on POSIX, .venv/Scripts/python.exe on Windows)."""
    if (os_name or os.name) == "nt":
        return Path(root) / "Scripts" / "python.exe"
    return Path(root) / "bin" / "python"


class FileLock:
    """Exclusive, non-reentrant OS lock on a file; released automatically if the process dies.
    POSIX: fcntl.flock; Windows: msvcrt.locking on byte 0. try_acquire() never blocks."""

    def __init__(self, path, os_name: str | None = None):
        self.path = Path(path)
        self.os_name = os_name or os.name
        self._f = None

    def try_acquire(self) -> bool:
        if self._f is not None:
            raise RuntimeError("lock already held by this object")
        self.path.parent.mkdir(parents=True, exist_ok=True)
        f = open(self.path, "a+b")
        try:
            if self.os_name == "nt":
                import msvcrt
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:          # BlockingIOError (POSIX) / PermissionError, OSError (Windows)
            f.close()
            return False
        self._f = f
        return True

    def acquire(self, poll_s: float = 0.25, timeout_s: float | None = None) -> bool:
        t0 = time.monotonic()
        while not self.try_acquire():
            if timeout_s is not None and time.monotonic() - t0 > timeout_s:
                return False
            time.sleep(poll_s)
        return True

    def release(self) -> None:
        f, self._f = self._f, None
        if f is None:
            return
        try:
            if self.os_name == "nt":
                import msvcrt
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl
                fcntl.flock(f.fileno(), fcntl.LOCK_UN)
        finally:
            f.close()

    def held_elsewhere(self) -> bool:
        """True when another process (or another FileLock object) holds the lock."""
        if self._f is not None:
            return False
        if self.try_acquire():
            self.release()
            return False
        return True

    def __enter__(self):
        self.acquire()
        return self

    def __exit__(self, *exc):
        self.release()


def write_json(path: Path, value: dict, retries: int = 20) -> None:
    """Atomic JSON write; retries the rename on Windows while a reader has the file open."""
    path = Path(path)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}.{threading.get_ident()}")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(value, f, indent=2, allow_nan=False, default=str)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    for i in range(retries):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if i == retries - 1:
                raise
            time.sleep(0.05)


def log_error(path: Path, operation: str, error: BaseException, **context) -> None:
    record = dict(timestamp=now(), worker="calibrate-job-launcher", pid=os.getpid(), operation=operation,
                  exception_type=type(error).__name__, exception=str(error),
                  traceback="".join(traceback.format_exception(type(error), error, error.__traceback__)),
                  context=context)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a", encoding="utf-8") as f:
            f.write(json.dumps(record, default=str) + "\n")
            f.flush()
            os.fsync(f.fileno())
    except OSError as failure:
        print(f"Could not persist failure: {failure}; original: {record}", file=sys.stderr)


def tree_rss(proc: psutil.Process) -> int:
    total = 0
    try:
        procs = [proc] + proc.children(recursive=True)
    except psutil.Error:
        return 0
    for p in procs:
        try:
            total += p.memory_info().rss
        except psutil.Error:
            continue
    return total


def kill_tree(procs, grace_s: float = 5.0) -> list[int]:
    """Terminate, then kill, every process in `procs` (psutil.Process objects). Returns survivors' pids."""
    alive = []
    for p in procs:
        try:
            p.terminate()
            alive.append(p)
        except psutil.Error:
            continue
    _, alive = psutil.wait_procs(alive, timeout=grace_s)
    for p in alive:
        try:
            p.kill()
        except psutil.Error:
            continue
    _, alive = psutil.wait_procs(alive, timeout=grace_s)
    return [p.pid for p in alive]


def available_resources() -> tuple[int, float]:
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    return cpus, psutil.virtual_memory().available / 1024 ** 3


def job_env(scratch: Path, error_log: Path, cpu_count: int, base: dict | None = None) -> dict:
    env = dict(os.environ if base is None else base)
    depot = RUNTIME / "julia_depot"
    depot.mkdir(parents=True, exist_ok=True)
    tmp = str(scratch)
    env.update(TMPDIR=tmp, TEMP=tmp, TMP=tmp, PYTHONUTF8="1", PYTHONIOENCODING="utf-8",
               JULIA_DEPOT_PATH=os.pathsep.join([str(depot), str(Path.home() / ".julia")]),
               JULIA_NUM_THREADS=str(cpu_count), OPENBLAS_NUM_THREADS=str(cpu_count),
               OMP_NUM_THREADS=str(cpu_count), MKL_NUM_THREADS=str(cpu_count),
               CLICKER_ERROR_LOG=str(Path(error_log).resolve()))
    # the repo's own uv environment has every package the calibration tools need (matplotlib, opencv, ...);
    # dolphin-whisper/.venv (used by the older run_clicker_job) lacks matplotlib
    python = venv_python(REPO / ".venv")
    if python.is_file():
        env.setdefault("CLICKER_PYTHON", str(python))
    return env


class JobInterrupted(RuntimeError):
    pass


# ---------------------------------------------------------------- the runner

def run_job(command: list[str], job_dir, *, timeout_s: float = 7200, rss_limit_gib: float | None = None,
            error_log=REPO / "docs" / "error.log", serialize: bool = True, env: dict | None = None,
            lock_path=None, cwd=REPO, poll_s: float = 0.5) -> dict:
    """Run `command` to completion. Never raises for a failing command: the receipt says status failed."""
    job_dir = Path(job_dir).resolve()
    job_dir.mkdir(parents=True, exist_ok=False)
    scratch = job_dir / "scratch"
    scratch.mkdir()
    error_log = Path(error_log)
    cpu_count, memory_available = available_resources()
    full_env = job_env(scratch, error_log, cpu_count, env)
    receipt = dict(status="starting", command=[str(c) for c in command], started_utc=now(), job_dir=str(job_dir),
                   timeout_s=timeout_s, rss_limit_gib=rss_limit_gib, runner="run_calibrate_job.py",
                   platform=sys.platform, available_cpu_threads=cpu_count,
                   available_memory_gib_at_submission=memory_available, serialized_heavy_job=serialize,
                   peak_sampled_tree_rss_bytes=0)
    receipt_path = job_dir / "result.json"
    write_json(receipt_path, receipt)
    lock = FileLock(lock_path or RUNTIME / "heavy_job.lock") if serialize else None
    child = None
    seen: dict[int, psutil.Process] = {}
    submitted = started = time.monotonic()
    prior = {}

    def interrupted(signum, _frame):
        raise JobInterrupted(f"Launcher received signal {signum}")

    if threading.current_thread() is threading.main_thread():
        for signum in (signal.SIGTERM, signal.SIGINT):
            prior[signum] = signal.signal(signum, interrupted)
    try:
        if lock is not None:
            receipt.update(status="queued", queued_utc=now())
            write_json(receipt_path, receipt)
            lock.acquire()
        receipt["queue_wait_s"] = time.monotonic() - submitted
        started = time.monotonic()
        receipt["started_utc"] = now()
        if rss_limit_gib is None:
            rss_limit_gib = available_resources()[1]
            receipt["rss_limit_gib"] = rss_limit_gib
            receipt["memory_limit_basis"] = "available memory at actual launch; monitoring limit"
        flags = dict(creationflags=subprocess.CREATE_NEW_PROCESS_GROUP) if os.name == "nt" else dict(start_new_session=True)
        with (job_dir / "process.log").open("wb", buffering=0) as log:
            child = subprocess.Popen([str(c) for c in command], cwd=cwd, env=full_env, stdout=log,
                                     stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, **flags)
            proc = psutil.Process(child.pid)
            seen[child.pid] = proc
            receipt.update(status="running", child_pid=child.pid)
            write_json(receipt_path, receipt)
            next_checkpoint = 0.0
            while child.poll() is None:
                elapsed = time.monotonic() - started
                if elapsed > timeout_s:
                    raise TimeoutError(f"Calibration command exceeded {timeout_s}s")
                try:
                    for p in proc.children(recursive=True):
                        seen.setdefault(p.pid, p)
                except psutil.Error:
                    pass
                rss = tree_rss(proc)
                receipt["peak_sampled_tree_rss_bytes"] = max(rss, receipt["peak_sampled_tree_rss_bytes"])
                if rss > rss_limit_gib * 1024 ** 3:
                    raise MemoryError(f"Owned sampled RSS {rss} exceeds {rss_limit_gib}GiB")
                if elapsed >= next_checkpoint:
                    receipt["elapsed_s"] = elapsed
                    write_json(receipt_path, receipt)
                    next_checkpoint = elapsed + 15
                time.sleep(poll_s)
            receipt["exit_code"] = child.returncode
            leftovers = [p for pid, p in seen.items() if pid != child.pid and _alive(p)]
            if leftovers:
                kill_tree(leftovers)
                raise RuntimeError("Command exited while owned descendants were still running")
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
        receipt["status"] = "complete"
    except BaseException as error:  # noqa: BLE001  (the receipt must record every failure, incl. interrupts)
        if child is not None:
            try:
                procs = [p for p in seen.values() if _alive(p)]
                if child.poll() is None:
                    try:
                        procs = [psutil.Process(child.pid)] + psutil.Process(child.pid).children(recursive=True) + procs
                    except psutil.Error:
                        pass
                survivors = kill_tree(list({p.pid: p for p in procs}.values()))
                if survivors:
                    receipt["cleanup_survivors"] = survivors
            except BaseException as cleanup_error:  # noqa: BLE001
                receipt["cleanup_error"] = str(cleanup_error)
                log_error(error_log, "calibration subprocess cleanup", cleanup_error, child_pid=child.pid)
            receipt["exit_code"] = child.poll()
        receipt.update(status="failed", exception_type=type(error).__name__, exception=str(error))
        process_log = job_dir / "process.log"
        tail = ""
        if process_log.exists():
            with process_log.open("rb") as f:
                f.seek(max(0, process_log.stat().st_size - 131072))
                tail = f.read().decode(errors="replace")
            tail = re.sub(r"bot[0-9]+:[A-Za-z0-9_-]+", "bot[REDACTED]", tail)
        log_error(error_log, "calibration subprocess", error, command=receipt["command"],
                  process_log=str(process_log), child_output_tail=tail, exit_code=receipt.get("exit_code"))
    finally:
        receipt.update(completed_utc=now(), elapsed_s=time.monotonic() - started,
                       total_wall_s=time.monotonic() - submitted)
        write_json(receipt_path, receipt)
        if lock is not None:
            lock.release()
        for signum, handler in prior.items():
            signal.signal(signum, handler)
    return receipt


def _alive(p: psutil.Process) -> bool:
    try:
        return p.is_running() and p.status() != psutil.STATUS_ZOMBIE
    except psutil.Error:
        return False


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--job-dir", type=Path, required=True)
    parser.add_argument("--timeout-s", type=float, default=7200)
    parser.add_argument("--rss-limit-gib", type=float, default=None)
    parser.add_argument("--lightweight", action="store_true", help="do not wait for the heavy-job lock")
    parser.add_argument("--error-log", type=Path, default=REPO / "docs" / "error.log")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or args.timeout_s <= 0 or (args.rss_limit_gib is not None and args.rss_limit_gib <= 0):
        parser.error("An explicit command and positive limits are required")
    receipt = run_job(command, args.job_dir, timeout_s=args.timeout_s, rss_limit_gib=args.rss_limit_gib,
                      error_log=args.error_log, serialize=not args.lightweight)
    print(json.dumps(receipt, default=str), flush=True)
    return 0 if receipt["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
