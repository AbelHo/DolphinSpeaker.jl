"""Cross-OS and process-isolation tests of the calibrate_rig driver (T15) and tools/run_calibrate_job.py.

Synthetic only (no real data, no Julia, no AI). Windows-only branches are exercised by monkeypatching
os.name / a fake msvcrt module; the real Windows/macOS runs still need a machine of that OS.
    .venv/bin/python -I -m pytest -q test/calibrate_rig/driver
"""
import importlib
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import psutil
import pytest

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import calibrate_rig as cr  # noqa: E402
import run_calibrate_job as rcj  # noqa: E402

PY = sys.executable


# ---------------------------------------------------------------- per-OS paths and defaults

def test_venv_python_per_os(tmp_path):
    assert rcj.venv_python(tmp_path / ".venv", "nt") == tmp_path / ".venv" / "Scripts" / "python.exe"
    assert rcj.venv_python(tmp_path / ".venv", "posix") == tmp_path / ".venv" / "bin" / "python"
    assert Path(cr.python_exe()).exists()


def test_python_exe_falls_back_when_no_windows_venv(monkeypatch):
    # on this POSIX checkout there is no .venv/Scripts/python.exe: the running interpreter is used
    assert cr.python_exe("nt") == sys.executable


def test_forward_slashes_for_julia_on_windows():
    assert cr._fwd(r"C:\Users\bio\data\rig.json", "nt") == "C:/Users/bio/data/rig.json"
    assert cr._fwd("/home/bio/data/rig.json", "posix") == "/home/bio/data/rig.json"


def test_default_work_root_never_machine_specific(monkeypatch, tmp_path):
    monkeypatch.delenv("CALF_ROOT", raising=False)
    monkeypatch.delenv("CALIBRATE_RIG_WORK_ROOT", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("USERPROFILE", str(tmp_path / "home"))          # Windows' home variable
    assert cr.calf_root() is None
    assert cr.default_work_root() == tmp_path / "home" / "CalibrationAssistant" / "calibrations"
    monkeypatch.setenv("CALF_ROOT", str(tmp_path / "calf"))
    assert cr.default_work_root() == tmp_path / "calf" / "upload" / "results" / "calibrate_rig"
    monkeypatch.setenv("CALIBRATE_RIG_WORK_ROOT", str(tmp_path / "w"))
    assert cr.default_work_root() == tmp_path / "w"
    src = (REPO / "tools" / "calibrate_rig.py").read_text() + (REPO / "tools" / "run_calibrate_job.py").read_text()
    assert "/media/spin" not in src and "taskset" not in src


def test_modules_import_without_fcntl(monkeypatch):
    """Windows has no fcntl: both modules must import (the lock imports it lazily, POSIX only)."""
    monkeypatch.setitem(sys.modules, "fcntl", None)                   # import fcntl -> ImportError
    for name in ("run_calibrate_job", "calibrate_rig"):
        saved = sys.modules.pop(name)
        try:
            importlib.import_module(name)
        finally:
            sys.modules[name] = saved
    for name in ("calibrate_rig.py", "run_calibrate_job.py"):
        src = (REPO / "tools" / name).read_text()
        for bad in ("\nimport fcntl", "preexec_fn=", "os.killpg", 'Path("/proc', "import resource"):
            assert bad not in src, (name, bad)


# ---------------------------------------------------------------- portable lock

def test_file_lock_posix(tmp_path):
    a, b = rcj.FileLock(tmp_path / "x.lock"), rcj.FileLock(tmp_path / "x.lock")
    assert a.try_acquire()
    assert not b.try_acquire() and b.held_elsewhere()
    a.release()
    assert b.try_acquire() and not a.held_elsewhere() is False
    b.release()
    # held by ANOTHER process
    code = f"import sys,time; sys.path.insert(0,{str(REPO / 'tools')!r}); import run_calibrate_job as r; " \
           f"l=r.FileLock({str(tmp_path / 'x.lock')!r}); assert l.try_acquire(); print('held',flush=True); time.sleep(30)"
    p = subprocess.Popen([PY, "-I", "-c", code], stdout=subprocess.PIPE, text=True)
    try:
        assert p.stdout.readline().strip() == "held"
        assert rcj.FileLock(tmp_path / "x.lock").held_elsewhere()
    finally:
        p.kill()
        p.wait()
    assert not rcj.FileLock(tmp_path / "x.lock").held_elsewhere()          # released when the holder dies


class FakeMsvcrt:
    LK_NBLCK, LK_UNLCK = 2, 0
    held = {}

    @classmethod
    def locking(cls, fd, mode, n):
        key = os.path.realpath(f"/proc/self/fd/{fd}") if os.path.exists(f"/proc/self/fd/{fd}") else fd
        if mode == cls.LK_NBLCK:
            if cls.held.get(key):
                raise PermissionError(13, "Permission denied")
            cls.held[key] = True
        else:
            cls.held.pop(key, None)


def test_file_lock_windows_branch(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "msvcrt", FakeMsvcrt)
    monkeypatch.setitem(sys.modules, "fcntl", None)                   # prove the POSIX path is not used
    FakeMsvcrt.held.clear()
    a, b = rcj.FileLock(tmp_path / "w.lock", os_name="nt"), rcj.FileLock(tmp_path / "w.lock", os_name="nt")
    assert a.try_acquire()
    assert not b.try_acquire()
    a.release()
    assert b.try_acquire()
    b.release()


# ---------------------------------------------------------------- portable job runner

def test_run_job_complete_and_env(tmp_path):
    code = "import os,json; print(json.dumps({k: os.environ.get(k) for k in ('JULIA_DEPOT_PATH','TMPDIR','TEMP')}))"
    r = rcj.run_job([PY, "-I", "-c", code], tmp_path / "job", timeout_s=60, serialize=False,
                    error_log=tmp_path / "err.log")
    assert r["status"] == "complete" and r["exit_code"] == 0
    assert json.loads((tmp_path / "job" / "result.json").read_text())["status"] == "complete"
    env = json.loads((tmp_path / "job" / "process.log").read_text().strip().splitlines()[-1])
    assert env["JULIA_DEPOT_PATH"].split(os.pathsep)[0].endswith("julia_depot")
    assert env["TMPDIR"] == env["TEMP"] == str(tmp_path / "job" / "scratch")
    assert not (tmp_path / "err.log").exists()


def test_run_job_failure_is_logged(tmp_path):
    r = rcj.run_job([PY, "-I", "-c", "import sys; print('boom'); sys.exit(3)"], tmp_path / "job", timeout_s=60,
                    serialize=False, error_log=tmp_path / "err.log")
    assert r["status"] == "failed" and r["exit_code"] == 3
    rec = json.loads((tmp_path / "err.log").read_text().splitlines()[-1])
    assert rec["worker"] == "calibrate-job-launcher" and "boom" in rec["context"]["child_output_tail"]


def test_run_job_timeout_kills_the_whole_tree(tmp_path):
    code = ("import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']); "
            "print(p.pid,flush=True); time.sleep(60)")
    t0 = time.monotonic()
    r = rcj.run_job([PY, "-I", "-c", code], tmp_path / "job", timeout_s=2, serialize=False,
                    error_log=tmp_path / "err.log", poll_s=0.1)
    assert r["status"] == "failed" and r["exception_type"] == "TimeoutError"
    assert time.monotonic() - t0 < 30
    grandchild = int((tmp_path / "job" / "process.log").read_text().split()[0])
    assert not psutil.pid_exists(grandchild) or psutil.Process(grandchild).status() == psutil.STATUS_ZOMBIE


def test_run_job_from_a_worker_thread_and_serialised(tmp_path):
    lock = tmp_path / "heavy.lock"
    out = {}

    def go(k):
        out[k] = rcj.run_job([PY, "-I", "-c", "import time; time.sleep(0.5)"], tmp_path / f"job{k}", timeout_s=60,
                             error_log=tmp_path / "err.log", lock_path=lock, poll_s=0.05)

    ts = [threading.Thread(target=go, args=(k,)) for k in range(2)]
    [t.start() for t in ts]
    [t.join() for t in ts]
    assert all(r["status"] == "complete" for r in out.values())
    assert max(r["queue_wait_s"] for r in out.values()) > 0.3          # the second waited for the first


# ---------------------------------------------------------------- child-process calls and background runs

def sim_work(tmp_path):
    root = tmp_path / "rec" / "board"
    root.mkdir(parents=True)
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-f", "lavfi", "-i", "testsrc=size=160x120:rate=25:duration=1",
                    "-an", "-c:v", "libx264", "-pix_fmt", "yuv420p", str(root / "b.mp4")], check=True)
    c = cr.open_campaign(tmp_path / "work", paths=[tmp_path / "rec"], options={"simulate": True, "smoke": False})
    return c


def test_call_in_process_returns_json_and_progress(tmp_path):
    c = sim_work(tmp_path)
    seen = []
    res = c.call_in_process("calibrate_rig", "discover", {"paths": [str(tmp_path / "rec")]}, name="discover_child",
                            stage="S0_discover", on_progress=seen.append, progress_kw="on_progress",
                            timeout_s=120, lightweight=True)
    assert res["counts"]["video_files"] == 1
    assert any(p["stage"] == "S0_discover" for p in seen) or seen == []   # fast runs may finish between polls


def test_launch_runs_in_a_separate_process(tmp_path):
    c = sim_work(tmp_path)
    run = cr.launch(c.work_dir, "advance", until="S0_discover")
    st = run.wait(timeout=120)
    assert st["state"] == "done", st
    assert st["pid"] != os.getpid()
    assert st["result"]["stages"][0]["id"] == "S0_discover"
    assert cr.latest_run(c.work_dir).run_id == run.run_id
    assert cr.open_campaign(c.work_dir).stage("S0_discover")["runs"] == 1
    with pytest.raises(ValueError):
        cr.launch(c.work_dir, "fit")


def _fake_run(work, state, pid):
    run = cr.BackgroundRun(work, "20260101T000000000000_advance")
    run.status_path.parent.mkdir(parents=True, exist_ok=True)
    cr.write_json(run.status_path, {"schema": cr.RUN_SCHEMA, "run_id": run.run_id, "state": state, "pid": pid,
                                    "pid_create_time": psutil.Process(pid).create_time() if psutil.pid_exists(pid) else None})
    return run


def test_dead_worker_reads_as_failed(tmp_path):
    c = sim_work(tmp_path)
    p = subprocess.Popen([PY, "-c", "pass"])
    ct = psutil.Process(p.pid).create_time()
    p.wait()
    run = _fake_run(c.work_dir, "running", p.pid)
    st = json.loads(run.status_path.read_text())
    st["pid_create_time"] = ct
    cr.write_json(run.status_path, st)
    st = run.poll()
    assert st["state"] == "failed" and "Press Continue" in st["message"]


def test_cancel_kills_the_worker_tree(tmp_path):
    c = sim_work(tmp_path)
    code = ("import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']); "
            "print(p.pid,flush=True); time.sleep(60)")
    w = subprocess.Popen([PY, "-c", code], stdout=subprocess.PIPE, text=True)
    child = int(w.stdout.readline())
    run = _fake_run(c.work_dir, "running", w.pid)
    st = run.cancel()
    w.wait(timeout=20)
    assert st["state"] == "cancelled"
    assert not psutil.pid_exists(child) or psutil.Process(child).status() == psutil.STATUS_ZOMBIE


def test_smoke_script_has_no_pasted_paths(tmp_path, monkeypatch):
    c = sim_work(tmp_path)
    hooks = cr.Hooks(c)
    calls = []
    monkeypatch.setattr(c, "run_job", lambda name, cmd, **kw: calls.append(cmd))
    rig = cr.list_rig_presets()["gopro_d3_A"]
    hooks.smoke(str(tmp_path / "rig.json"), rig, str(tmp_path / "rec"), str(tmp_path / "smoke"), None)
    script = (tmp_path / "smoke" / "smoke_run.jl").read_text()
    assert str(tmp_path) not in script and str(REPO) not in script and "ARGS[1]" in script
    cfg = json.loads((tmp_path / "smoke" / "smoke_config.json").read_text())
    assert cfg["device"] == "A" and cfg["folder"] == str(tmp_path / "rec")
    assert calls[0][-1] == str(tmp_path / "smoke" / "smoke_config.json")
