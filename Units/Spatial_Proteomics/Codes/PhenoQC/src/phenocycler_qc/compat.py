"""Small POSIX/Windows differences in locking, temp paths, process control and file replacement."""

from __future__ import annotations
import os, subprocess, tempfile, time
from pathlib import Path
import psutil

WINDOWS = os.name == "nt"


def lock_exclusive(fh):
    """Take a non-blocking exclusive lock on an open file; RuntimeError if another process holds it."""
    try:
        if WINDOWS:
            import msvcrt

            fh.seek(0)
            msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        raise RuntimeError("This run already has an active worker.")


def temp_dir(name):
    return str(Path(tempfile.gettempdir()) / name)


def detached_popen_kwargs():
    """Start a worker that survives the web server and can be stopped as a process tree."""
    if WINDOWS:
        return {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
    return {"start_new_session": True}


def terminate_tree(pid, started=None, timeout=10):
    """Stop a worker and every descendant (Snakemake, stage scripts, PIPEX).

    `started` (psutil create_time) guards against signalling an unrelated process that reused the pid.
    """
    try:
        parent = psutil.Process(pid)
        if started is not None and abs(parent.create_time() - started) > 0.01:
            return
    except psutil.NoSuchProcess:
        return
    procs = parent.children(recursive=True) + [parent]
    # Parent last on POSIX so its SIGTERM handler can record cancellation after children stop.
    for p in procs:
        try:
            p.terminate()
        except psutil.NoSuchProcess:
            pass
    _, alive = psutil.wait_procs(procs, timeout=timeout)
    for p in alive:
        try:
            p.kill()
        except psutil.NoSuchProcess:
            pass


def replace(src, dst, attempts=50):
    """os.replace that tolerates a reader briefly holding dst open on Windows."""
    for i in range(attempts):
        try:
            return os.replace(src, dst)
        except PermissionError:
            if not WINDOWS or i == attempts - 1:
                raise
            time.sleep(0.1)


def long_paths_enabled():
    if not WINDOWS:
        return True
    try:
        import winreg

        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\FileSystem") as k:
            return bool(winreg.QueryValueEx(k, "LongPathsEnabled")[0])
    except OSError:
        return False


def snakemake_path_overflow(jobdir, longest_output="pipex_provenance.json"):
    """Projected Snakemake metadata path length if it exceeds the Windows 260-character limit, else None.

    Snakemake names .snakemake/metadata records by the base64 of each absolute output path, so a deep run
    directory roughly doubles in length there. Irrelevant on POSIX or when Windows long paths are enabled.
    """
    if long_paths_enabled():
        return None
    jobdir = Path(jobdir).resolve()
    output = len(str(jobdir / "output" / longest_output).encode())
    b64 = 4 * -(-output // 3)
    length = len(str(jobdir / ".snakemake" / "metadata")) + 1 + b64 + 2 * (b64 // 254)
    return length if length >= 260 else None
