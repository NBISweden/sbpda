from __future__ import annotations
import hashlib, json, os, platform, re, sys, tempfile
from pathlib import Path
from datetime import datetime, timezone

from . import __version__
from .compat import replace

DEFAULTS = {
    "roi_count": 12,  # basic QC; cell SNR defaults to 6 (see normalized_config)
    "roi_size": 512,
    "overview_max_pixels": 6000000,
    "clip_fraction": 0.01,
    "weak_signal_delta": 5.0,
    "pair_correlation": 0.8,
    "min_tissue_fraction": 0.001,
    "expected_channels": None,
}
STAGES = ["inspect", "overview", "metrics", "report"]


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, allow_nan=False)
    fd, tmp = tempfile.mkstemp(prefix="." + path.name, dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(text + "\n")
        replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def read_json(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def identity(path):
    p = Path(path).resolve()
    s = p.stat()
    return {"path": str(p), "size": s.st_size, "mtime_ns": s.st_mtime_ns}


PROJECT_ID = re.compile(r"^([A-Z]{2,4}\d{3,4})(?=[_\-\s]|$)")


def default_sample(path):
    """File name without image extensions, prefixed with the project ID of the nearest enclosing folder
    (e.g. .../PRJ001_study/.../Slide5_Fat.qptiff -> PRJ001_Slide5_Fat)."""
    path = Path(path)
    stem = re.sub(r"(\.ome)*\.(qptiff|tiff?)$", "", path.name, flags=re.I)
    for parent in path.parents:
        m = PROJECT_ID.match(parent.name)
        if m:
            return stem if re.search(rf"(^|[_\-\s]){m.group(1)}([_\-\s]|$)", stem) else f"{m.group(1)}_{stem}"
    return stem


def normalized_config(data):
    path = Path(str(data.get("input", ""))).expanduser().resolve()
    if not path.is_file() or path.suffix.lower() not in {".qptiff", ".tif", ".tiff"}:
        raise ValueError("Select an existing QPTIFF/TIFF file.")
    c = {**DEFAULTS, **{k: v for k, v in data.items() if k in DEFAULTS}}
    c.update(
        input=str(path),
        sample=str(data.get("sample") or default_sample(path))[:120],
        panel=str(Path(data["panel"]).expanduser().resolve()) if data.get("panel") else None,
    )
    for name, lo, hi in [
        ("roi_count", 1, 24),
        ("roi_size", 64, 2048),
        ("overview_max_pixels", 10000, 16000000),
    ]:
        c[name] = int(c[name])
        if not lo <= c[name] <= hi:
            raise ValueError(f"{name} must be between {lo} and {hi}.")
    for name, lo, hi in [
        ("clip_fraction", 0.000001, 1),
        ("weak_signal_delta", 0, 65535),
        ("pair_correlation", 0, 1),
        ("min_tissue_fraction", 0, 1),
    ]:
        c[name] = float(c[name])
        if not lo <= c[name] <= hi:
            raise ValueError(f"Invalid {name}.")
    if c["expected_channels"] is not None:
        c["expected_channels"] = int(c["expected_channels"])
        if not 1 <= c["expected_channels"] <= 500:
            raise ValueError("Expected channels must be 1–500.")
    if c["panel"] and not Path(c["panel"]).is_file():
        raise ValueError("Panel CSV does not exist.")
    # Where to measure: automatic spread fields (default), the whole image, or rectangles drawn by the user.
    # Whole/drawn regions are tiled into fields of roi_size and summarised per region.
    c["roi_mode"] = data.get("roi_mode") or "auto"
    if c["roi_mode"] not in {"auto", "whole", "drawn"}:
        raise ValueError("Unknown ROI mode.")
    c["drawn_rois"] = None
    if c["roi_mode"] == "drawn":
        rects = data.get("drawn_rois") or []
        if not 1 <= len(rects) <= 30:
            raise ValueError("Draw 1–30 ROIs on the slide preview, or choose another ROI mode.")
        clean = []
        for k, r in enumerate(rects, 1):
            try:
                x, y, w, h = (int(r[key]) for key in ("x", "y", "width", "height"))
            except (KeyError, TypeError, ValueError):
                raise ValueError(f"ROI{k} needs integer x, y, width and height (full-resolution pixels).")
            if x < 0 or y < 0 or w < 64 or h < 64:
                raise ValueError(f"ROI{k} must lie inside the image and be at least 64 × 64 pixels.")
            clean.append({"id": f"ROI{k}", "label": f"ROI{k}", "x": x, "y": y, "width": w, "height": h})
        c["drawn_rois"] = clean
    if data.get("analysis_type", "basic") not in {"basic", "cell_snr", "full"}:
        raise ValueError("Unknown analysis type.")
    if data.get("analysis_type") == "full":
        # Full QC = image QC with this config + cell SNR with its own config (6 x 1024-px fields by default).
        c["analysis_type"] = "full"
        if data.get("cell_table"):
            # Existing segmentation (AnnData cell x marker table): no PIPEX, no image fields.
            table = Path(str(data["cell_table"])).expanduser().resolve()
            if not table.is_file() or table.suffix.lower() != ".h5ad":
                raise ValueError("Select an existing AnnData .h5ad file as the cell table.")
            method = data.get("snr_method") or "top20pct"
            if method not in {"top20pct", "top20cells"}:
                raise ValueError("Unknown cell SNR definition.")
            floor = 0.0 if method == "top20cells" else float(data.get("snr_denominator_floor", 1.0))
            if not 0 <= floor <= 1000:
                raise ValueError("SNR denominator floor must be 0–1000 stored units (0 = original tool).")
            c["cell"] = {
                "mode": "table",
                "cell_table": str(table),
                "sample": c["sample"],
                "snr_denominator_floor": floor,
                "snr_method": method,
                "pair_correlation": c["pair_correlation"],
                # Image QC follows "Where to measure"; the table's cells are independent of it: all cells
                # (whole slide) unless the user asks for the drawn ROIs only.
                "scope": "rois" if data.get("cell_table_scope") == "rois" and c["drawn_rois"] else "all",
                "drawn_rois": c["drawn_rois"] if data.get("cell_table_scope") == "rois" else None,
            }
            c["cell_unavailable"] = None
            return c
        rois = data.get("cell_rois")
        cell = {
            **data,
            "analysis_type": "cell_snr",
            "roi_count": len(rois) if rois else data.get("cell_roi_count", 6),
            "roi_size": data.get("cell_roi_size", 1024),
        }
        try:
            c["cell"], c["cell_unavailable"] = normalized_config(cell), None
        except ValueError as e:
            if not str(e).startswith("Cell SNR dependency unavailable"):
                raise  # an invalid cell setting is the user's to fix, not a reason to skip silently
            c["cell"], c["cell_unavailable"] = None, str(e)
        return c
    if data.get("analysis_type") == "cell_snr":
        from .cell_snr import runtime_settings

        c["analysis_type"] = "cell_snr"
        if "roi_count" not in data:
            c["roi_count"] = 6  # cell SNR ratios are stable across fields (±8 %); PIPEX time scales per field
        # Expansion in micrometres (converted with the file's pixel size at run time). An explicit pixel
        # value is kept as given for compatibility with earlier configurations.
        if data.get("nuclei_expansion") is not None:
            c["nuclei_expansion"] = int(data["nuclei_expansion"])
            if not 0 <= c["nuclei_expansion"] <= 20:
                raise ValueError("Nuclei expansion must be 0–20 pixels.")
        else:
            c["nuclei_expansion_um"] = float(data.get("nuclei_expansion_um", 2.5))
            if not 0 <= c["nuclei_expansion_um"] <= 10:
                raise ValueError("Nuclear expansion must be 0–10 µm.")
        c["snr_method"] = data.get("snr_method") or "top20pct"
        if c["snr_method"] not in {"top20pct", "top20cells"}:
            raise ValueError("Unknown cell SNR definition.")
        c["snr_denominator_floor"] = (
            0.0 if c["snr_method"] == "top20cells" else float(data.get("snr_denominator_floor", 1.0))
        )
        if not 0 <= c["snr_denominator_floor"] <= 1000:
            raise ValueError("SNR denominator floor must be 0–1000 stored units (0 = original tool).")
        rois = data.get("cell_rois")
        if rois is not None:
            if not isinstance(rois, list) or len(rois) != c["roi_count"]:
                raise ValueError(
                    f"Supply exactly {c['roi_count']} ROI coordinate rows or leave blank for automatic selection."
                )
            from .cell_snr import validate_rois

            rois = validate_rois(rois, 10**9, 10**9, c["roi_size"], c["roi_count"])
            rois = [{"y": r["y"], "x": r["x"], "label": r["label"]} for r in rois]
        c["cell_rois"] = rois
        c["cell_runtime"] = runtime_settings()
    return c


def fingerprint(c):
    obj = {"config": c, "input": identity(c["input"]), "panel": None, "code_version": __version__}
    if c.get("analysis_type") == "cell_snr" or (c.get("cell") and c["cell"].get("mode") != "table"):
        from .cell_snr import runtime_settings

        try:
            obj["cell_runtime_current"] = runtime_settings()
        except ValueError:
            if c.get("analysis_type") == "cell_snr":
                raise
            obj["cell_runtime_current"] = None  # full QC: only the cell part is affected
    if c.get("panel"):
        obj["panel"] = hashlib.sha256(Path(c["panel"]).read_bytes()).hexdigest()
    if (c.get("cell") or {}).get("mode") == "table":
        obj["cell_table"] = identity(c["cell"]["cell_table"])
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def stage_progress(out, stage, message):
    atomic_json(
        Path(out) / "progress.json",
        {
            "stage": stage,
            "message": message,
            "updated": now(),
            "stage_number": STAGES.index(stage) + 1,
            "stage_count": len(STAGES),
        },
    )


def environment():
    from importlib.metadata import version

    return {
        "python": sys.version,
        "platform": platform.platform(),
        "packages": {
            n: version(n)
            for n in ["numpy", "tifffile", "zarr", "scipy", "scikit-image", "snakemake", "fastapi"]
        },
    }
