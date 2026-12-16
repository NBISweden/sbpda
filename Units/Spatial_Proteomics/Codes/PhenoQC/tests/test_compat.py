import subprocess, sys, time
from pathlib import Path
import psutil, pytest
import phenocycler_qc.compat as compat
from phenocycler_qc.compat import lock_exclusive, terminate_tree, detached_popen_kwargs, replace, temp_dir

HOLD_LOCK = """
import sys, time
from phenocycler_qc.compat import lock_exclusive
f = open(sys.argv[1], "a"); lock_exclusive(f); print("locked", flush=True); time.sleep(60)
"""
TREE = """
import subprocess, sys, time
child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
print(child.pid, flush=True); time.sleep(60)
"""


def test_lock_is_exclusive_across_processes(tmp_path):
    lock = tmp_path / ".worker.lock"
    holder = subprocess.Popen([sys.executable, "-c", HOLD_LOCK, str(lock)], stdout=subprocess.PIPE, text=True)
    try:
        assert holder.stdout.readline().strip() == "locked"
        with open(lock, "a") as f, pytest.raises(RuntimeError, match="active worker"):
            lock_exclusive(f)
    finally:
        holder.kill()
        holder.wait()
    # Released when the holder exits; Windows frees a dead process's msvcrt locks asynchronously
    # (typically within ~50 ms of wait() returning), so allow a short grace period.
    deadline = time.time() + 5
    while True:
        try:
            with open(lock, "a") as f:
                lock_exclusive(f)
            break
        except RuntimeError:
            if time.time() > deadline:
                raise
            time.sleep(0.05)


def test_terminate_tree_stops_descendants():
    parent = subprocess.Popen(
        [sys.executable, "-c", TREE], stdout=subprocess.PIPE, text=True, **detached_popen_kwargs()
    )
    grandchild = int(parent.stdout.readline())
    started = psutil.Process(parent.pid).create_time()
    terminate_tree(parent.pid, started + 5)  # wrong start time: treated as a reused pid, left alone
    assert parent.poll() is None and psutil.pid_exists(grandchild)
    terminate_tree(parent.pid, started)
    parent.wait(timeout=10)
    deadline = time.time() + 10
    while psutil.pid_exists(grandchild) and time.time() < deadline:
        try:
            if psutil.Process(grandchild).status() == psutil.STATUS_ZOMBIE:
                break
        except psutil.NoSuchProcess:
            break
        time.sleep(0.1)
    assert not psutil.pid_exists(grandchild) or psutil.Process(grandchild).status() == psutil.STATUS_ZOMBIE
    terminate_tree(parent.pid)  # already gone: no error


def test_replace_and_temp_dir(tmp_path):
    (tmp_path / "a").write_text("new")
    (tmp_path / "b").write_text("old")
    replace(tmp_path / "a", tmp_path / "b")
    assert (tmp_path / "b").read_text(encoding="utf-8") == "new" and not (tmp_path / "a").exists()
    assert temp_dir("x").endswith("x")


def test_snakemake_path_overflow(tmp_path, monkeypatch):
    monkeypatch.setattr(compat, "long_paths_enabled", lambda: True)
    assert compat.snakemake_path_overflow(tmp_path / ("d" * 200)) is None
    monkeypatch.setattr(compat, "long_paths_enabled", lambda: False)
    assert compat.snakemake_path_overflow(Path("/r/0123456789ab")) is None
    deep = compat.snakemake_path_overflow(tmp_path / ("d" * 120) / "0123456789ab")
    assert deep is not None and deep >= 260
