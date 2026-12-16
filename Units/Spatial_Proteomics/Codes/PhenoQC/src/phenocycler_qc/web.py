from __future__ import annotations
import asyncio, os, re, secrets, shutil
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, subprocess, sys, threading, uuid, zipfile, io, psutil
from pathlib import Path
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, Response
from fastapi.middleware.trustedhost import TrustedHostMiddleware
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from typing import Literal
from .common import normalized_config, read_json, atomic_json, now, fingerprint, DEFAULTS
from .cli import project_root
from .compat import detached_popen_kwargs, terminate_tree
from . import __version__
from .auth import Users
from . import review


class CellROI(BaseModel):
    y: int = Field(ge=0, strict=True)
    x: int = Field(ge=0, strict=True)
    label: str = Field(default="", max_length=60)


class DrawnROI(BaseModel):
    x: int = Field(ge=0)
    y: int = Field(ge=0)
    width: int = Field(ge=64)
    height: int = Field(ge=64)


class Rename(BaseModel):
    sample: str = Field(min_length=1, max_length=120)


class ReviewInput(BaseModel):
    index: int | None = None  # None = sample-level note
    decision: Literal["PASS", "NEEDS OPTIMISATION", "NOT PASS", "NOTE"]
    comment: str = Field(default="", max_length=4000)
    reviewer: str = Field(min_length=1, max_length=40)


class RunInput(BaseModel):
    analysis_type: Literal["full", "basic", "cell_snr"] = "full"
    cell_rois: list[CellROI] | None = None
    nuclei_expansion: int | None = Field(default=None, ge=0, le=20)  # pixels (legacy)
    nuclei_expansion_um: float = Field(default=2.5, ge=0, le=10)
    snr_denominator_floor: float = Field(default=1.0, ge=0, le=1000)
    snr_method: Literal["top20pct", "top20cells"] = "top20pct"

    sample: str = Field(default="", max_length=120)  # empty -> file name
    input: str
    panel: str | None = None
    panel_text: str | None = Field(default=None, max_length=200000)  # table pasted from Excel
    cell_table: str | None = None  # AnnData .h5ad with an existing segmentation (Full QC)
    cell_table_scope: Literal["all", "rois"] = "all"  # all cells in the table, or only those in drawn ROIs
    roi_mode: Literal["auto", "whole", "drawn"] = "auto"
    drawn_rois: list[DrawnROI] | None = None
    roi_count: int = Field(default=6, ge=1, le=24)
    roi_size: int = Field(default=512, ge=64, le=2048)
    expected_channels: int | None = Field(default=None, ge=1, le=500)
    clip_fraction: float = Field(default=0.01, gt=0, le=1)
    weak_signal_delta: float = Field(default=5, ge=0, le=65535)
    pair_correlation: float = Field(default=0.8, ge=0, le=1)


def root_label(path):
    """Short display name for an input root: the folder name, or the share name of a UNC/drive root."""
    return path.name or path.drive.rstrip("\\/").replace("\\", "/").split("/")[-1] or str(path)


def create_app(root, runs, port=8765, public_name=None, users_file=None):
    # One root keeps the original relative paths; several roots appear as top-level folders by label.
    roots = {}
    for r in root if isinstance(root, (list, tuple)) else [root]:
        r = Path(r).resolve()
        label = name = root_label(r)
        n = 2
        while label in roots:
            label, n = f"{name}-{n}", n + 1
        roots[label] = r
    runs = Path(runs).resolve()
    runs.mkdir(parents=True, exist_ok=True)
    token = secrets.token_urlsafe(32)
    lock = threading.Lock()
    children = {}
    app = FastAPI(title="PhenoCycler QC", docs_url=None, redoc_url=None)
    hosts = ["127.0.0.1", "localhost", "testserver"] + ([public_name.lower()] if public_name else [])
    origins = {f"http://{h}:{port}" for h in hosts[:2]} | {"http://testserver"}
    if public_name:
        origins.add(f"http://{public_name.lower()}:{port}")

    @app.middleware("http")
    async def secure(request, call_next):
        if request.method in {"POST", "DELETE", "PUT", "PATCH"}:
            origin = request.headers.get("origin")
            if request.headers.get("x-qc-token") != token or (origin and origin.lower() not in origins):
                return Response("Invalid local session", 403)
        response = await call_next(request)
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["Referrer-Policy"] = "no-referrer"
        response.headers["Cache-Control"] = "no-store"
        return response

    users = Users(users_file) if users_file else None

    @app.middleware("http")
    async def login(request, call_next):
        # Every page, asset and API route needs a valid account when users are configured.
        if users is None:
            request.state.user = None
            return await call_next(request)
        user = await asyncio.to_thread(users.check, request.headers.get("authorization"))
        if user is None:
            if request.headers.get("authorization"):
                await asyncio.sleep(1)  # slow down password guessing
            return Response(
                "Login required", 401, headers={"WWW-Authenticate": 'Basic realm="PhenoQC", charset="UTF-8"'}
            )
        request.state.user = user
        return await call_next(request)

    # Added last so it runs first: a request to the wrong host (e.g. the raw IP) is rejected with 400
    # before any login challenge, so browsers never send the password to an unexpected address.
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=hosts)

    def under(p, base):
        try:
            Path(p).resolve().relative_to(base)
            return True
        except ValueError:
            return False

    def inside_roots(p):
        return any(under(p, base) for base in roots.values())

    def resolve_virtual(path):
        """Browser path -> (label, base, real directory); real is None for the multi-root top level."""
        parts = [x for x in path.replace("\\", "/").split("/") if x]
        if len(roots) == 1:
            label, base = next(iter(roots.items()))
        elif not parts:
            return None, None, None
        else:
            label = parts.pop(0)
            if label not in roots:
                raise HTTPException(400, "Choose a directory inside an input root.")
            base = roots[label]
        real = base.joinpath(*parts).resolve()
        if not under(real, base) or not real.is_dir():
            raise HTTPException(400, "Choose a directory inside the input root.")
        return label, base, real

    def virtual(label, base, real):
        rel = real.relative_to(base).as_posix()
        rel = "" if rel == "." else rel
        return rel if len(roots) == 1 else "/".join(x for x in [label, rel] if x)

    def job_path(jid):
        if not jid or not all(x.isalnum() or x in "-_" for x in jid):
            raise HTTPException(404, "Run not found")
        p = runs / jid
        if not (p / "job.json").is_file():
            raise HTTPException(404, "Run not found")
        return p

    def alive(pid, started=None):
        if not pid:
            return False
        try:
            process = psutil.Process(pid)
            if started is not None and abs(process.create_time() - started) > 0.01:
                return False
            return "phenocycler_qc.cli" in process.cmdline() and process.status() != psutil.STATUS_ZOMBIE
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            return False

    def state(p):
        j = read_json(p / "job.json")
        child = children.get(j["id"])
        if child:
            child.poll()
        if j["status"] == "RUNNING" and j.get("pid") and not alive(j["pid"], j.get("process_started")):
            j.update(status="INTERRUPTED", error="Worker is no longer running; resume is available.")
            atomic_json(p / "job.json", j)
        out = p / "output"
        progress = [
            (read_json(f), part)
            for part, f in enumerate([out / "progress.json", out / "cell/progress.json"])
            if f.exists()
        ]
        if progress:
            prog, part = max(progress, key=lambda t: t[0].get("updated", ""))
            if (p / "cell_config.json").exists() or part:  # full QC: image QC = first half, cell SNR = second
                prog = {
                    **prog,
                    "stage_number": prog.get("stage_number", 0) / 2 + 2 * part,
                    "message": ("Cell SNR · " if part else "Image QC · ") + prog.get("message", ""),
                }
            j["progress"] = prog
        if j["status"] == "COMPLETED" and (out / "result.json").exists():
            r = read_json(out / "result.json")
            j["qc_status"] = r["status"]
            j["counts"] = r["counts"]
            j["channels"] = len(r["channels"])
            j["roi_count"] = r["roi_count"]
            j["analysis_type"] = r.get("analysis_type", "basic")
        return j

    def all_jobs():
        return sorted(
            [state(p) for p in runs.iterdir() if p.is_dir() and (p / "job.json").exists()],
            key=lambda j: j["created"],
            reverse=True,
        )

    def launch(p):
        j = read_json(p / "job.json")
        j.update(status="RUNNING", error=None, pid=None, updated=now())
        atomic_json(p / "job.json", j)
        env = os.environ.copy()
        env["PYTHONPATH"] = (
            str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
        )
        with open(p / "worker.log", "a") as log:
            child = subprocess.Popen(
                [sys.executable, "-m", "phenocycler_qc.cli", "worker", str(p)],
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
                **detached_popen_kwargs(),
            )
        children[j["id"]] = child
        j["pid"] = child.pid
        j["process_started"] = psutil.Process(child.pid).create_time()
        atomic_json(p / "job.json", j)

    def require_idle():
        if any(j["status"] == "RUNNING" for j in all_jobs()):
            raise HTTPException(
                409,
                "One sample is already running. Finish or cancel it before starting another to limit disk I/O.",
            )

    @app.get("/api/config")
    def config(request: Request):
        try:
            from .cell_snr import runtime_settings

            runtime_settings()
            availability = {"available": True, "message": "PIPEX and local StarDist model found."}
        except (ValueError, ImportError) as exc:
            availability = {"available": False, "message": str(exc)}
        return {
            "token": token,
            "root": "; ".join(str(v) for v in roots.values()),
            "roots": {k: str(v) for k, v in roots.items()},
            "defaults": DEFAULTS,
            "version": __version__,
            "local_only": not public_name,
            "login": users is not None,
            "user": request.state.user,
            "cell_snr": availability,
        }

    @app.get("/api/files")
    def files(path: str = ""):
        label, base, p = resolve_virtual(path)
        if p is None:
            items = [{"name": k, "path": k, "absolute": str(v), "directory": True} for k, v in roots.items()]
            return {"path": "", "items": items}
        items = []
        for x in sorted(p.iterdir(), key=lambda x: (not x.is_dir(), x.name.lower())):
            if x.name.startswith(".") or not under(x, base):
                continue
            if x.is_dir() or x.suffix.lower() in {".qptiff", ".tif", ".tiff", ".csv", ".h5ad"}:
                items.append(
                    {
                        "name": x.name,
                        "path": virtual(label, base, x),
                        "absolute": str(x),
                        "directory": x.is_dir(),
                    }
                )
            if len(items) >= 300:
                break
        return {"path": virtual(label, base, p), "items": items}

    @app.get("/api/preview")
    def preview(path: str):
        """Low-resolution nuclear-stain image of a slide for drawing ROIs (cached per file version)."""
        import base64, hashlib, json
        from .common import identity
        from .reader import describe, overview_level, ImageReader

        f = Path(path)
        if not inside_roots(f) or not f.is_file() or f.suffix.lower() not in {".qptiff", ".tif", ".tiff"}:
            raise HTTPException(400, "Choose an image file inside an input root first.")
        key = hashlib.sha256(json.dumps(identity(f), sort_keys=True).encode()).hexdigest()[:20]
        cache = runs / ".previews" / f"{key}.json"
        if cache.is_file():
            return read_json(cache)
        try:
            d = describe(f)
            level = overview_level(d["levels"], 2_500_000)
            index = d["dapi_index"] if d["dapi_index"] is not None else 0
            with ImageReader(f) as r:
                a = r.overview(index, level["index"], level.get("downsample")).astype(float)
        except (ValueError, OSError) as e:
            raise HTTPException(400, f"Cannot read a preview: {e}")
        lo, hi = np.percentile(a, [0.5, 99.5]) if a.size else (0, 1)
        a = np.clip((a - lo) / max(hi - lo, 1e-9), 0, 1) ** 0.7
        buf = io.BytesIO()
        plt.imsave(buf, a, cmap="gray", vmin=0, vmax=1, format="png")
        res = {
            "width": d["width"],
            "height": d["height"],
            "pixel_um": d.get("pixel_um"),
            "channel": d["channels"][index]["marker"],
            "image": "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode(),
        }
        atomic_json(cache, res)
        return res

    @app.get("/api/runs")
    def jobs():
        return all_jobs()

    @app.post("/api/runs", status_code=201)
    def create(data: RunInput, request: Request):
        with lock:
            require_idle()
            for f in [data.input, data.panel, data.cell_table]:
                if f and not inside_roots(f):
                    raise HTTPException(
                        400, "Input, panel and cell table must be inside a configured input root."
                    )
            raw = data.model_dump()
            text = (raw.pop("panel_text", None) or "").strip()
            if text and raw.get("panel"):
                raise HTTPException(400, "Use either a panel CSV file or a pasted panel table, not both.")
            try:
                entries = review.parse_panel_text(text) if text else None
            except ValueError as e:
                raise HTTPException(400, "Pasted panel table: " + str(e))
            jid = uuid.uuid4().hex[:12]
            p = runs / jid
            p.mkdir()
            try:
                if entries:
                    # Stored with the run (and covered by its fingerprint like any panel CSV).
                    review.write_panel_csv(entries, p / "panel.csv")
                    raw["panel"] = str(p / "panel.csv")
                c = normalized_config(raw)
            except (ValueError, OSError) as e:
                shutil.rmtree(p, ignore_errors=True)
                raise HTTPException(400, str(e))
            atomic_json(p / "config.json", c)
            atomic_json(
                p / "job.json",
                {
                    "id": jid,
                    "sample": c["sample"],
                    "created": now(),
                    "status": "CREATED",
                    "signature": fingerprint(c),
                    "submitted_by": request.state.user,
                },
            )
            launch(p)
            return read_json(p / "job.json")

    @app.get("/api/runs/{jid}")
    def detail(jid: str):
        p = job_path(jid)
        j = state(p)
        j["config"] = read_json(p / "config.json")
        if j["status"] == "COMPLETED":
            j["result"] = read_json(p / "output/result.json")
            j["pairs"] = read_json(p / "output/pairs.json")
            cell = p / "output/cell"
            if j.get("cell_status") == "COMPLETED" and (cell / "result.json").exists():
                j["cell_result"] = read_json(cell / "result.json")
                j["cell_pairs"] = read_json(cell / "pairs.json")
            j["full_report"] = (p / "output/full_report.html").exists()
            j["review_log"] = review.review_log(p)
            j["reviews"] = review.current_reviews(j["review_log"])
            j["cycle_table"] = review.cycle_table(j["result"]["channels"], j["pairs"])
        return j

    @app.patch("/api/runs/{jid}")
    def rename(jid: str, data: Rename, request: Request):
        """Change the display name. The measured results and technical reports keep the run label."""
        with lock:
            p = job_path(jid)
            j = state(p)
            if j["status"] == "RUNNING":
                raise HTTPException(409, "Rename after the run has finished.")
            j = read_json(p / "job.json")
            name = data.sample.strip()
            if not name:
                raise HTTPException(400, "Enter a sample name.")
            if name != j["sample"]:
                j.setdefault("renames", []).append(
                    {"from": j["sample"], "to": name, "by": request.state.user, "time": now()}
                )
                j["sample"] = name
                atomic_json(p / "job.json", j)
            return {"sample": name}

    @app.post("/api/runs/{jid}/reviews", status_code=201)
    def add_review(jid: str, data: ReviewInput, request: Request):
        with lock:
            p = job_path(jid)
            j = state(p)
            if j["status"] != "COMPLETED":
                raise HTTPException(409, "Reviews can be added to completed runs only.")
            entry = data.model_dump()
            if entry["index"] is not None:
                channels = read_json(p / "output/result.json")["channels"]
                ch = next((c for c in channels if c["index"] == entry["index"]), None)
                if ch is None:
                    raise HTTPException(400, "Unknown channel.")
                entry["marker"] = ch["marker"]
            try:
                entries = review.add_review(p, entry, request.state.user)
            except ValueError as e:
                raise HTTPException(400, str(e))
            return {"review_log": entries, "reviews": review.current_reviews(entries)}

    @app.get("/api/runs/{jid}/summary")
    def summary(jid: str):
        p = job_path(jid)
        j = state(p)
        if j["status"] != "COMPLETED":
            raise HTTPException(409, "Run is not complete")
        return Response(review.summary_report(p, j), media_type="text/html; charset=utf-8")

    @app.get("/api/runs/{jid}/log")
    def log(jid: str):
        p = job_path(jid) / "run.log"
        if not p.exists():
            return {"text": "Waiting for worker…"}
        with p.open("rb") as f:
            f.seek(max(0, p.stat().st_size - 24000))
            text = f.read().decode(errors="replace")
        return {"text": text}

    @app.post("/api/runs/{jid}/resume")
    def resume(jid: str):
        with lock:
            require_idle()
            p = job_path(jid)
            j = state(p)
            if j["status"] not in {"FAILED", "CANCELLED", "INTERRUPTED", "COMPLETED"}:
                raise HTTPException(409, "Run cannot be resumed in its current state.")
            try:
                current = fingerprint(read_json(p / "config.json"))
            except (ValueError, OSError) as exc:
                raise HTTPException(409, str(exc))
            if current != j.get("signature"):
                raise HTTPException(409, "Source/configuration changed. Create a new run.")
            launch(p)
            return {"status": "RUNNING"}

    @app.post("/api/runs/{jid}/cancel")
    def cancel(jid: str):
        with lock:
            p = job_path(jid)
            j = state(p)
            if j["status"] != "RUNNING":
                raise HTTPException(409, "Run is not active.")
            if j.get("pid"):
                terminate_tree(j["pid"], j.get("process_started"))
            j.update(status="CANCELLED", error="Cancelled by user", updated=now())
            atomic_json(p / "job.json", j)
            return {"status": "CANCELLED"}

    allowed = {
        "report.html",
        "all_channels.png",
        "screening.png",
        "candidates.jpg",
        "correlation.png",
        "slide_maps.png",
        "roi_map.png",
        "channel_montage.jpg",
        "channels.csv",
        "native_fields.csv",
        "metadata.json",
        "regions.json",
        "result.json",
        "pairs.json",
        "manifest.json",
        "cell_snr.csv",
        "cell_counts.csv",
        "cell_measurements.zip",
        "pipex_provenance.json",
        "full_report.html",
    }

    @app.get("/api/runs/{jid}/artifacts/{name}")
    def artifact(jid: str, name: str):
        p = job_path(jid)
        j = state(p)
        if name not in allowed or j["status"] != "COMPLETED":
            raise HTTPException(404, "Completed artifact not available")
        f = p / "output" / name
        if not f.is_file() or not under(f, p / "output"):
            raise HTTPException(404, "Artifact not found")
        return FileResponse(f)

    @app.get("/api/runs/{jid}/artifacts/cell/{name}")
    def cell_artifact(jid: str, name: str):
        p = job_path(jid)
        j = state(p)
        if name not in allowed or j["status"] != "COMPLETED" or j.get("cell_status") != "COMPLETED":
            raise HTTPException(404, "Completed cell artifact not available")
        f = p / "output/cell" / name
        if not f.is_file() or not under(f, p / "output/cell"):
            raise HTTPException(404, "Artifact not found")
        return FileResponse(f)

    @app.get("/api/runs/{jid}/download")
    def download(jid: str):
        p = job_path(jid)
        if state(p)["status"] != "COMPLETED":
            raise HTTPException(409, "Run is not complete")
        data = io.BytesIO()
        with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as z:
            for name in sorted(allowed):
                for sub_dir, prefix in [("output", ""), ("output/cell", "cell/")]:
                    f = p / sub_dir / name
                    if f.is_file():
                        z.write(f, prefix + name)
            z.write(p / "config.json", "config.json")
            j = state(p)
            z.writestr("summary_report.html", review.summary_report(p, j))
            for name in ["review.json", "panel.csv"]:
                if (p / name).is_file():
                    z.write(p / name, name)
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", j["sample"]).strip("_") or "qc"
        return Response(
            data.getvalue(),
            media_type="application/zip",
            headers={"Content-Disposition": f'attachment; filename="{safe}_qc-{jid}.zip"'},
        )

    @app.get("/")
    def index():
        return FileResponse(Path(__file__).parent / "static/index.html")

    app.mount("/static", StaticFiles(directory=Path(__file__).parent / "static"), name="static")
    from .downstream_web import register

    register(app, list(roots.values()), runs)
    app.state.token = token
    app.state.runs = runs
    return app
