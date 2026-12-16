from __future__ import annotations
import argparse, json, os, re, signal, subprocess, sys, traceback, hashlib, psutil
from pathlib import Path
from .compat import lock_exclusive, snakemake_path_overflow, temp_dir
from .common import normalized_config, atomic_json, read_json, fingerprint, now


def project_root():
    candidate = Path(__file__).resolve().parents[2]
    return candidate if (candidate / "pyproject.toml").exists() else Path.cwd()


def workflow_file(cell=False):
    return Path(__file__).parent / "workflow" / ("cell_snr.smk" if cell else "Snakefile")


def run_job(jobdir):
    jobdir = Path(jobdir).resolve()
    guard = open(jobdir / ".worker.lock", "a")
    lock_exclusive(guard)
    c = read_json(jobdir / "config.json")
    statusfile = jobdir / "job.json"
    job = (
        read_json(statusfile)
        if statusfile.exists()
        else {"id": jobdir.name, "sample": c["sample"], "created": now()}
    )

    def status(state, **kw):
        job.update(status=state, updated=now(), **kw)
        atomic_json(statusfile, job)

    status("RUNNING", pid=os.getpid(), process_started=psutil.Process().create_time(), error=None)

    def cancelled(signum, frame):
        status("CANCELLED", error="Cancelled by user")
        raise SystemExit(143)

    signal.signal(signal.SIGTERM, cancelled)
    try:
        current = fingerprint(c)
        if current != job.get("signature", current):
            raise ValueError(
                "Source or configuration changed. Create a new run instead of resuming this one."
            )
        job["signature"] = current
        overflow = snakemake_path_overflow(jobdir)
        if overflow:
            raise ValueError(
                f"Run directory is too deep for Windows paths (~{overflow} of 259 characters in Snakemake "
                "metadata). Use a shorter runs directory, e.g. D:\\phenoqc-runs, or enable Windows long paths."
            )
        status("RUNNING")
        env = os.environ.copy()
        env["PYTHONPATH"] = (
            str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
        )
        env["MPLCONFIGDIR"] = os.environ.get("MPLCONFIGDIR", temp_dir("phenocycler-qc-mpl"))
        env["OPENBLAS_NUM_THREADS"] = "2"
        cell_only = c.get("analysis_type") == "cell_snr"
        run_workflow(jobdir, jobdir / "config.json", jobdir / "output", c, cell_only, env)
        if fingerprint(c) != current:
            raise RuntimeError("Input changed during analysis; results are not accepted.")
        if c.get("analysis_type") == "full":
            cell_part(jobdir, c, env, job, status)
        status("COMPLETED", error=None, completed=now())
    except Exception as exc:
        with open(jobdir / "run.log", "a", encoding="utf-8") as f:
            traceback.print_exc(file=f)
        status("FAILED", error=str(exc))
        return 1
    return 0


def run_workflow(jobdir, config_path, out, c, cell, env):
    """Run one Snakemake workflow into `out` and verify its output manifest."""
    args = [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(workflow_file(cell)),
        "--directory",
        str(jobdir),
        "--cores",
        "2",
        "--resources",
        "io=1",
        "mem_mb=8192",
        "--shared-fs-usage",
        "persistence",
        "input-output",
        "software-deployment",
        "sources",
        "--scheduler",
        "greedy",
        "--rerun-incomplete",
        "--printshellcmds",
        "--config",
        f"run_config={config_path}",
        f"output={out}",
        f"source={c['input']}",
    ]
    if c.get("panel"):
        args.append(f"panel={c['panel']}")
    with open(jobdir / "run.log", "a", buffering=1, encoding="utf-8") as log:
        log.write("\n" + now() + f" Starting Snakemake ({'cell SNR' if cell else 'image QC'})\n")
        # The per-run worker lock is held: stale Snakemake locks can now be cleared safely.
        unlocked = subprocess.call(args + ["--unlock"], stdout=log, stderr=subprocess.STDOUT, env=env)
        if unlocked:
            raise RuntimeError("Could not clear the previous workflow lock; see run log.")
        code = subprocess.call(args, stdout=log, stderr=subprocess.STDOUT, env=env)
    if code:
        raise RuntimeError(last_error(jobdir) or f"Snakemake exited with code {code}. See run log.")
    if not (out / "manifest.json").exists():
        raise RuntimeError("Pipeline ended without a complete report manifest.")
    for name, digest in read_json(out / "manifest.json")["sha256"].items():
        if hashlib.sha256((out / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError("Output checksum mismatch: " + name)


def last_error(jobdir):
    """The most recent Python error message in the run log, for a readable failure reason."""
    try:
        text = (jobdir / "run.log").read_text(encoding="utf-8", errors="replace")[-20000:]
    except OSError:
        return None
    hits = [
        f"{kind}: {msg.strip()}" if kind not in ("ValueError", "RuntimeError") else msg.strip()
        for kind, msg in re.findall(r"^(\w+(?:Error|Exception)): (.+)$", text, flags=re.M)
        if kind != "WorkflowError" and not msg.startswith("Snakemake exited")
    ]
    return hits[-1] if hits else None


def cell_part(jobdir, c, env, job, status):
    """Full QC, second half. Image QC is already complete; a cell SNR problem never fails the run."""
    out = jobdir / "output" / "cell"
    if not c.get("cell"):
        status("RUNNING", cell_status="NOT ASSESSABLE", cell_error=c.get("cell_unavailable"))
    else:
        atomic_json(jobdir / "cell_config.json", c["cell"])
        status("RUNNING", cell_status="RUNNING", cell_error=None)
        try:
            if c["cell"].get("mode") == "table":
                from .cell_table import run as table_snr

                table_snr(c["cell"], out, jobdir / "output")
            else:
                run_workflow(jobdir, jobdir / "cell_config.json", out, c["cell"], True, env)
            status("RUNNING", cell_status="COMPLETED", cell_error=None)
        except Exception as exc:  # e.g. no DAPI, PIPEX failure: report it, keep the image QC
            with open(jobdir / "run.log", "a", encoding="utf-8") as f:
                traceback.print_exc(file=f)
            status("RUNNING", cell_status="FAILED", cell_error=str(exc))
    from .report import combined_report

    combined_report(jobdir / "output", job.get("cell_status"), job.get("cell_error"))


def main():
    p = argparse.ArgumentParser(prog="phenocycler-qc")
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("stage")
    s.add_argument("name", choices=["inspect", "overview", "metrics", "report"])
    s.add_argument("--config", required=True)
    s.add_argument("--output", required=True)
    r = sub.add_parser("run")
    r.add_argument("--config", required=True)
    r.add_argument("--output", required=True)
    w = sub.add_parser("worker")
    w.add_argument("jobdir")
    v = sub.add_parser("serve")
    v.add_argument("--port", type=int, default=8765)
    v.add_argument(
        "--root",
        action="append",
        help="Input root; repeat for several (each appears as a top-level folder). Default: parent of the app.",
    )
    v.add_argument("--runs", default=str(project_root() / "runs"))
    v.add_argument(
        "--public-name",
        help="Hostname colleagues use (e.g. qc.example.org). Binds all interfaces; "
        "without it the server listens on 127.0.0.1 only.",
    )
    v.add_argument("--users", help="JSON users file (see 'user add'); every request then needs a login.")
    v.add_argument(
        "--allow-anonymous",
        action="store_true",
        help="With --public-name, serve without --users (no login). Not recommended.",
    )
    u = sub.add_parser("user", help="Manage login accounts for 'serve --users'.")
    u.add_argument("action", choices=["add", "remove", "list", "set-shared", "remove-shared"])
    u.add_argument("name", nargs="?")
    u.add_argument("--file", required=True)
    a = p.parse_args()
    if a.command == "stage":
        if read_json(a.config).get("analysis_type") == "cell_snr":
            from . import cell_snr as pipeline
        else:
            from . import pipeline
        getattr(pipeline, a.name)(a.config, a.output)
        return
    if a.command == "worker":
        raise SystemExit(run_job(a.jobdir))
    if a.command == "run":
        c = normalized_config(read_json(a.config))
        out = Path(a.output).resolve()
        out.mkdir(parents=True, exist_ok=True)
        if (out / "config.json").exists() and read_json(out / "config.json") != c:
            raise SystemExit("Output already belongs to another configuration; use a new output directory.")
        if not (out / "config.json").exists():
            atomic_json(out / "config.json", c)
        raise SystemExit(run_job(out))
    if a.command == "user":
        from . import auth

        if a.action == "list":
            users = read_json(a.file) if Path(a.file).exists() else {}
            names = [("(shared password: any user name)" if n == auth.SHARED else n) for n in sorted(users)]
            print("\n".join(names) or "(no users)")
            return
        if a.action == "remove-shared":
            auth.remove_user(a.file, auth.SHARED)
            print("Removed the shared password.")
            return
        if a.action == "set-shared":
            a.name = auth.SHARED
        if not a.name:
            raise SystemExit("Give a user name.")
        if a.action == "remove":
            auth.remove_user(a.file, a.name)
            print(f"Removed {a.name}.")
            return
        import getpass

        label = "the shared password (any user name)" if a.name == auth.SHARED else a.name
        password = getpass.getpass(f"Password for {label}: ")
        if getpass.getpass("Repeat password: ") != password:
            raise SystemExit("Passwords do not match.")
        try:
            auth.set_user(a.file, a.name, password)
        except ValueError as e:
            raise SystemExit(str(e))
        print(f"Saved {label} in {Path(a.file).resolve()}. A running server picks this up automatically.")
        return
    if a.command == "serve":
        import uvicorn
        from .web import create_app

        if a.public_name and not a.users and not a.allow_anonymous:
            raise SystemExit(
                "--public-name needs --users (login), or --allow-anonymous to serve without one."
            )
        host = "0.0.0.0" if a.public_name else "127.0.0.1"
        roots = a.root or [str(project_root().parent)]
        uvicorn.run(create_app(roots, a.runs, a.port, a.public_name, a.users), host=host, port=a.port)


if __name__ == "__main__":
    main()
