"""Routes inherit the host app's local-origin/token protections."""

import json, os, subprocess, sys, threading, uuid, zipfile, io
from pathlib import Path
from fastapi import HTTPException
from fastapi.responses import FileResponse, Response
from .downstream import validate
from .compat import temp_dir


def register(app, root, runs):
    base = Path(runs).parent / "downstream_runs"
    base.mkdir(exist_ok=True)
    lock = threading.Lock()
    children = {}

    def within(p, b):
        try:
            Path(p).resolve().relative_to(b.resolve())
            return True
        except ValueError:
            return False

    def job(jid):
        if len(jid) != 12 or any(c not in "0123456789abcdef" for c in jid):
            raise HTTPException(404, "Unknown run")
        p = base / jid
        if not (p / "config.json").exists():
            raise HTTPException(404, "Unknown run")
        return p

    def state(p):
        child = children.get(p.name)
        s = (
            json.loads((p / "status.json").read_text(encoding="utf-8"))
            if (p / "status.json").exists()
            else {"status": "STARTING"}
        )
        if s["status"] in {"STARTING", "RUNNING"} and (child is None or child.poll() is not None):
            s = {"status": "FAILED", "error": "Worker stopped or server restarted; create a new run."}
        return {"id": p.name, **s}

    @app.get("/downstream")
    def page():
        return FileResponse(Path(__file__).parent / "static/downstream.html")

    @app.get("/api/downstream/runs")
    def listing():
        return [
            state(p)
            for p in sorted(base.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True)
            if p.is_dir() and (p / "config.json").exists()
        ]

    @app.post("/api/downstream/runs", status_code=201)
    def create(data: dict):
        with lock:
            if any(ch.poll() is None for ch in children.values()):
                raise HTTPException(409, "A downstream run is active.")
            try:
                paths = [data.get("panel", "")] + [f.get("csv", "") for f in data.get("fields", [])]
                roots = root if isinstance(root, (list, tuple)) else [root]
                if any(not any(within(p, Path(r)) for r in roots) for p in paths):
                    raise ValueError("All inputs must be inside the configured workspace.")
                c, _ = validate(data)
            except (ValueError, TypeError, KeyError, OSError, AttributeError) as e:
                raise HTTPException(400, str(e))
            jid = uuid.uuid4().hex[:12]
            p = base / jid
            p.mkdir()
            (p / "config.json").write_text(json.dumps(c, indent=2), encoding="utf-8")
            (p / "status.json").write_text(json.dumps({"status": "STARTING"}), encoding="utf-8")
            env = os.environ.copy()
            env["PYTHONPATH"] = (
                str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
            )
            env["MPLCONFIGDIR"] = temp_dir("phenocycler-qc-mpl")
            env["OPENBLAS_NUM_THREADS"] = "2"
            env["OMP_NUM_THREADS"] = "2"
            with (p / "run.log").open("w") as log:
                children[jid] = subprocess.Popen(
                    [
                        sys.executable,
                        "-m",
                        "phenocycler_qc.downstream",
                        "--config",
                        str(p / "config.json"),
                        "--output",
                        str(p / "output"),
                        "--status",
                        str(p / "status.json"),
                    ],
                    env=env,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            return {"id": jid, "status": "STARTING"}

    @app.get("/api/downstream/runs/{jid}")
    def detail(jid: str):
        return state(job(jid))

    @app.get("/api/downstream/runs/{jid}/artifacts/{name}")
    def artifact(jid: str, name: str):
        p = job(jid)
        out = p / "output"
        f = out / name
        if (
            state(p)["status"] != "COMPLETED"
            or not within(f, out)
            or not f.is_file()
            or f.suffix not in {".html", ".png", ".csv", ".json", ".npz"}
        ):
            raise HTTPException(404, "Completed artifact unavailable")
        return FileResponse(f)

    @app.get("/api/downstream/runs/{jid}/download")
    def download(jid: str):
        p = job(jid)
        if state(p)["status"] != "COMPLETED":
            raise HTTPException(409, "Not complete")
        data = io.BytesIO()
        with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as z:
            for f in (p / "output").iterdir():
                if f.is_file():
                    z.write(f, f.name)
        return Response(
            data.getvalue(),
            media_type="application/zip",
            headers={"Content-Disposition": f'attachment; filename="downstream-{jid}.zip"'},
        )
