"""PIPEX-backed, variable-field cellular contrast analysis. Independent of image CNR."""

from __future__ import annotations
import hashlib, html, json, os, re, subprocess, sys, base64, zipfile
from pathlib import Path
import numpy as np, pandas as pd, tifffile
from scipy import ndimage
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from skimage.segmentation import find_boundaries
from .common import read_json, atomic_json, stage_progress, now, fingerprint
from .reader import ImageReader, NUCLEAR, overview_level, ParallelReader
from .compat import WINDOWS, temp_dir
from .pipeline import (
    inspect as base_inspect,
    masks,
    choose_rois,
    save_csv,
    screening_checks,
    region_rects,
    tile_fields,
    draw_regions,
    region_map,
)

MAX_CELL_FIELDS = 150  # PIPEX runs per field; use an AnnData table for larger areas
# Whole image / drawn ROIs: large fields, so PIPEX (which loads TensorFlow and the model per call) runs
# tens of times instead of thousands; StarDist tiles internally. Channels are exported per field just
# before segmentation and deleted afterwards, so a whole slide is never copied to disk.
REGION_CELL_FIELD = 4096


def pipex_error(log):
    """The informative end of a failed PIPEX log: the exception and the code line that raised it.
    PIPEX also logs harmless lines such as "not a TIFF file" for non-image files in the folder."""
    lines = [x.rstrip() for x in log.read_text(encoding="utf-8", errors="replace").splitlines() if x.strip()]
    hits = [i for i, x in enumerate(lines) if re.match(r"^\w+(Error|Exception)\b", x)]
    if not hits:
        return " | ".join(lines[-3:]) + " (see pipex.log)"
    i = hits[-1]
    where = next((lines[k].strip() for k in range(i - 1, -1, -1) if not lines[k].startswith("  File")), "")
    return f"{lines[i]}" + (f" at `{where}`" if where and where != lines[i] else "") + " (see pipex.log)"


def export_field(reader, channels, r, dest):
    """Write one field's channels as single-channel TIFFs for PIPEX."""
    dest.mkdir(parents=True, exist_ok=True)
    tiles = reader.tiles([ch["index"] for ch in channels], r["y"], r["x"], r["height"], r["width"])
    for ch, tile in zip(channels, tiles):
        if tile.dtype.kind == "f" and not np.isfinite(tile).all():
            raise ValueError("Non-finite image values.")
        tifffile.imwrite(dest / f"CH{ch['index']:03d}.tif", tile, photometric="minisblack", metadata=None)


from . import screens

SOURCE = Path(__file__).parent / "vendor/pipex_segmentation.py"
ARTIFACTS = [
    "metadata.json",
    "regions.json",
    "roi_map.png",
    "result.json",
    "channels.csv",
    "native_fields.csv",
    "pairs.json",
    "all_channels.png",
    "channel_montage.jpg",
    "screening.png",
    "candidates.jpg",
    "correlation.png",
    "cell_snr.csv",
    "cell_counts.csv",
    "cell_measurements.zip",
    "pipex_provenance.json",
    "report.html",
]
COLORS = ["#f6b6ad", "#acdcbc", "#3274a1"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def runtime_settings():
    default_python = (
        Path.home() / "miniforge3/envs/pipex/python.exe"
        if WINDOWS
        else Path("/opt/homebrew/Caskroom/miniforge/base/envs/pipex/bin/python")
    )
    python = Path(os.environ.get("PHENOQC_PIPEX_PYTHON", default_python)).resolve()
    model = Path(
        os.environ.get(
            "PHENOQC_STARDIST_MODEL",
            Path.home() / ".keras/models/StarDist2D/2D_versatile_fluo/2D_versatile_fluo_extracted",
        )
    ).resolve()
    required = [python, model / "weights_best.h5", model / "config.json", model / "thresholds.json", SOURCE]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise ValueError("Cell SNR dependency unavailable: " + ", ".join(missing))
    return {
        "python": str(python),
        "model": str(model),
        "source_sha256": sha(SOURCE),
        "model_sha256": {p.name: sha(p) for p in required[1:4]},
    }


def validate_rois(rois, height, width, size, expected=None):
    if not 1 <= len(rois) <= 24:
        raise ValueError("Cell SNR supports 1–24 fields.")
    if expected is not None and len(rois) != expected:
        raise ValueError(f"Expected {expected} ROI coordinate rows; received {len(rois)}.")
    clean = []
    for i, r in enumerate(rois):
        y, x = r["y"], r["x"]
        if (
            isinstance(y, bool)
            or isinstance(x, bool)
            or int(y) != y
            or int(x) != x
            or y < 0
            or x < 0
            or y + size > height
            or x + size > width
        ):
            raise ValueError("ROI coordinates must be nonnegative integer top-left pixels inside the image.")
        if any(abs(y - q["y"]) < size and abs(x - q["x"]) < size for q in clean):
            raise ValueError("Cell SNR ROIs must not overlap.")
        clean.append(
            {
                "id": f"R{i + 1:02d}",
                "label": str(r.get("label") or f"ROI {i + 1}")[:60],
                "y": int(y),
                "x": int(x),
                "height": size,
                "width": size,
            }
        )
    return clean


def grade(value):
    return (
        "N/A"
        if value is None or not np.isfinite(value)
        else "Warning"
        if value < 3
        else "Pass"
        if value < 10
        else "Good"
    )


SNR_METHODS = {
    "top20pct": "Top 20% / bottom 10% of cells (facility SNR tool)",
    "top20cells": "Top 20 cells / bottom 10% of cells (top-20-cells definition)",
}


def snr_value(x):
    """Numeric ratio of one measure() record: math.inf for an infinite ratio, None when N/A."""
    return float("inf") if x.get("infinite") else x.get("snr")


def median_ratio(records):
    """(median, infinite, number of valid ratios) over records; an infinite median is returned as None."""
    valid = [snr_value(x) for x in records if snr_value(x) is not None]
    if not valid:
        return None, False, 0
    med = float(np.median(valid))
    return (None, True, len(valid)) if np.isinf(med) else (med, False, len(valid))


def measure(values, min_cells=200, floor=1.0, method="top20pct"):
    """Top / bottom-10% cell contrast.

    method "top20pct": numerator = mean of the brightest 20% of cells (facility SNR tool).
    method "top20cells": numerator = mean of the 20 brightest cells, divided directly by the bottom-10%
    mean (no bound, no constant). A bottom mean of 0 with signal
    in the top cells gives an infinite ratio: snr None with "infinite" True (JSON has no ∞), shown as ∞.
    This ratio grows with the number of cells.

    floor > 0 bounds the denominator below by `floor` stored intensity units (default one quantization
    step), so a sub-unit bottom mean cannot inflate the ratio; a floored value is a conservative lower
    bound. floor == 0 reproduces the original tool exactly (epsilon 1e-6, N/A when bottom <= 1e-5).
    """
    x = np.asarray(values, float)
    if not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Invalid native cell intensity values.")
    x = np.sort(x)
    n = len(x)
    tn = min(n, 20) if method == "top20cells" else max(1, int(np.floor(n * 0.2)))
    bn = max(1, int(np.floor(n * 0.1)))
    top = float(x[-tn:].mean()) if n else None
    bottom = float(x[:bn].mean()) if n else None
    raw = min(top / (bottom + 1e-6), 1e6) if n else None
    notes, infinite = [], False
    if n < min_cells:
        reason, v = "Fewer than 200 segmented cells", None
    elif floor > 0:
        reason, v = "", min(top / max(bottom, floor), 1e6)
        if bottom < floor:
            notes.append(f"Bottom mean {bottom:.3g} below floor {floor:g}; ratio is a lower bound")
        if top < floor:
            notes.append(f"Top mean {top:.3g} below {floor:g} stored unit(s): no measurable signal")
    elif method == "top20cells":
        if bottom > 0:
            reason, v = "", top / bottom
        elif top > 0:
            reason, v, infinite = "", None, True
            notes.append("Bottom 10% mean is 0: the ratio is infinite (∞)")
        else:
            reason, v = "No signal: top and bottom means are both 0", None
    elif bottom <= 1e-5:
        reason, v = "Bottom 10% mean is zero or unstable (≤1e-5)", None
    else:
        reason, v = "", raw
    return {
        "n_cells": n,
        "top_n": min(n, tn),
        "bottom_n": min(n, bn),
        "top_mean": top,
        "bottom_mean": bottom,
        "snr": v,
        "infinite": infinite,
        "tool_regularized_capped_snr": raw,
        "denominator_floor": floor,
        "denominator_floored": bool(n and floor > 0 and bottom < floor),
        "grade": "Good" if infinite else grade(v),
        "reason": reason,
        "denominator_note": "; ".join(notes)
        or "Interpret cautiously: small denominators may inflate ratios; no additional cutoff has been applied.",
    }


def inspect(config, out):
    c = read_json(config)
    if runtime_settings() != c["cell_runtime"]:
        raise ValueError("PIPEX source/model/runtime settings changed. Create a new run.")
    base_inspect(config, out)
    m = read_json(Path(out) / "metadata.json")
    if m["dapi_index"] is None:
        raise ValueError("Cell SNR requires an identified DAPI/Hoechst channel; supply a panel CSV.")
    if m["dtype"] not in ["uint8", "uint16"]:
        raise ValueError("PIPEX cell SNR currently supports uint8/uint16 native images.")
    if c.get("cell_rois"):
        validate_rois(c["cell_rois"], m["height"], m["width"], c["roi_size"], c["roi_count"])
    env = os.environ.copy()
    env.update(
        MPLCONFIGDIR=temp_dir("pipex-mpl"),
        XDG_CACHE_HOME=temp_dir("pipex-cache"),
        TF_CPP_MIN_LOG_LEVEL="2",
    )
    cmd = [
        c["cell_runtime"]["python"],
        "-c",
        'import json,importlib.metadata as m; import stardist,tensorflow,cv2; print(json.dumps({n:m.version(n) for n in ["stardist","tensorflow","keras","numpy","pandas","scikit-image","tifffile"]}))',
    ]
    p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
    if p.returncode:
        raise RuntimeError("PIPEX environment cannot import required packages: " + p.stderr[-1500:])
    m["cell_runtime"] = c["cell_runtime"]
    m["pipex_packages"] = json.loads(p.stdout.strip().splitlines()[-1])
    atomic_json(Path(out) / "metadata.json", m)


def overview(config, out):
    c = read_json(config)
    out = Path(out)
    m = read_json(out / "metadata.json")
    stage_progress(out, "overview", f"Selecting {c['roi_count']} native fields")
    level = overview_level(m["levels"], c["overview_max_pixels"])
    with ImageReader(c["input"]) as reader:
        image = reader.overview(m["dapi_index"], level["index"], level.get("downsample"))
        mask, _, method = masks(image[None], 0, m.get("ome_metadata", False))
        regions = None if c.get("cell_rois") else region_rects(c, m["height"], m["width"])
        if c.get("cell_rois"):
            rois = validate_rois(c["cell_rois"], m["height"], m["width"], c["roi_size"], c["roi_count"])
            selection = "Manual top-left coordinates"
        elif regions:
            # Clipped tiles: the whole region is segmented and nothing outside it (edge fields are smaller).
            rois = tile_fields(
                mask, m["height"], m["width"], regions, max(c["roi_size"], REGION_CELL_FIELD), 0.05
            )
            labels_ = {g["id"]: g["label"] for g in regions}
            for r in rois:
                r["label"] = labels_[r["group"]]
            empty = [g["label"] for g in regions if not any(r["group"] == g["id"] for r in rois)]
            if empty:
                raise ValueError(
                    f"No cell SNR field with tissue fits inside {', '.join(empty)}. "
                    "Draw a larger ROI over tissue."
                )
            if len(rois) > MAX_CELL_FIELDS:
                raise ValueError(
                    f"The selected area needs {len(rois)} cell SNR fields (limit {MAX_CELL_FIELDS}; each is "
                    "segmented separately). Draw smaller ROIs, or supply an AnnData table of an existing "
                    "segmentation to measure all cells."
                )
            selection = "Selected regions tiled into fields; one value per region"
        else:
            selected = choose_rois(mask, m["height"], m["width"], c["roi_count"], c["roi_size"])
            if not selected:
                raise ValueError(
                    "No tissue field of the cell SNR field size fits this image. Reduce the field size or supply coordinates."
                )
            # Small images (e.g. cut-outs) may hold fewer non-overlapping fields than requested: measure
            # those that fit and report the shortfall, as image QC does.
            rois = validate_rois(selected, m["height"], m["width"], c["roi_size"], len(selected))
            selection = "Automatic spatial coverage; tissue identities unassigned"
        channel_reader = ParallelReader(c["input"])
        for r in rois:
            dest = out / "rois" / r["id"]
            dest.mkdir(parents=True, exist_ok=True)
            if not regions:  # region fields are exported one at a time during segmentation
                stage_progress(out, "overview", f"Exporting {r['id']} ({len(m['channels'])} channels)")
                export_field(channel_reader, m["channels"], r, dest)
            yy = np.minimum(
                mask.shape[0] - 1,
                (np.arange(r["y"], r["y"] + r["height"]) * mask.shape[0] / m["height"]).astype(int),
            )
            xx = np.minimum(
                mask.shape[1] - 1,
                (np.arange(r["x"], r["x"] + r["width"]) * mask.shape[1] / m["width"]).astype(int),
            )
            r["tissue_fraction"] = float(mask[yy[:, None], xx].mean())
    if regions:
        region_map(
            out / "roi_map.png",
            image,
            m["height"],
            m["width"],
            rois,
            regions,
            f"{c['sample']} · {len(rois)} cell SNR fields in the selected regions",
            c["input"],
            m["dapi_index"],
        )
    else:
        fig, ax = plt.subplots(figsize=(7, 10))
        ax.imshow(image, cmap="gray", vmin=0, vmax=max(1, np.percentile(image, 99.5)))
        sy = m["height"] / image.shape[0]
        sx = m["width"] / image.shape[1]
        for r in rois:
            ax.add_patch(
                plt.Rectangle(
                    (r["x"] / sx, r["y"] / sy),
                    r["width"] / sx,
                    r["height"] / sy,
                    fill=False,
                    color="#f3b44e",
                    lw=1.5,
                )
            )
            ax.text(r["x"] / sx, r["y"] / sy, r["id"], color="#52d6dc", fontsize=9)
        draw_regions(ax, regions, sx, sy)
        ax.axis("off")
        ax.set_title(c["sample"] + " · cell SNR fields")
        fig.tight_layout()
        fig.savefig(out / "roi_map.png", dpi=150)
        plt.close(fig)
    channel_reader.__exit__()
    atomic_json(
        out / "regions.json",
        {
            "rois": rois,
            "selection": selection,
            "mask_method": method,
            "tissue_fraction": float(mask.mean()),
            "level": level,
            "requested_rois": len(rois) if regions else c["roi_count"],
            "groups": regions,
        },
    )


def metrics(config, out):
    c = read_json(config)
    out = Path(out)
    m = read_json(out / "metadata.json")
    reg = read_json(out / "regions.json")
    runtime = c["cell_runtime"]
    records = []
    cell_tables = []
    field_sharp, nuclear_tiles = {}, {}
    counts = []
    commands = []
    if runtime_settings() != runtime:
        raise ValueError("PIPEX dependencies changed during run.")
    env = os.environ.copy()
    env.update(
        MPLCONFIGDIR=temp_dir("pipex-mpl"),
        XDG_CACHE_HOME=temp_dir("pipex-cache"),
        STARDIST_MODEL_DIR=runtime["model"],
        TF_CPP_MIN_LOG_LEVEL="2",
        TF_NUM_INTRAOP_THREADS="2",
        TF_NUM_INTEROP_THREADS="2",
        OMP_NUM_THREADS="2",
    )
    env.pop("PIPEX_WORK", None)
    field_count = len(reg["rois"])
    shown = min(field_count, 12)  # segmentation montage panels
    columns = min(4, shown)
    grid_rows = int(np.ceil(shown / columns))
    fig, axes = plt.subplots(
        grid_rows, columns, figsize=(4.7 * columns, 4.7 * grid_rows), squeeze=False, layout="constrained"
    )
    axs = axes.ravel()
    for ax in axs:
        ax.axis("off")
    for ri, r in enumerate(reg["rois"]):
        stage_progress(
            out, "metrics", f"PIPEX segmentation and cell quantification: {r['id']} ({ri + 1}/{field_count})"
        )
        dest = out / "rois" / r["id"]
        args = [
            runtime["python"],
            "-u",
            str(SOURCE),
            f"-data={dest}",
            f"-nuclei_marker=CH{m['dapi_index']:03d}",
            f"-nuclei_expansion={expansion_px(c, m)[0]}",
            "-measure_markers=" + ",".join(f"CH{ch['index']:03d}" for ch in m["channels"]),
        ]
        commands.append(args)
        if not (dest / f"CH{m['dapi_index']:03d}.tif").exists():  # region fields: export just in time
            stage_progress(out, "metrics", f"Reading {r['id']} at full resolution ({ri + 1}/{field_count})")
            with ParallelReader(c["input"]) as channel_reader:
                export_field(channel_reader, m["channels"], r, dest)
        checkpoint = dest / "complete.json"
        signature = hashlib.sha256(
            json.dumps({"config": c, "roi": r, "source": sha(SOURCE)}, sort_keys=True).encode()
        ).hexdigest()
        reusable = checkpoint.exists() and read_json(checkpoint).get("signature") == signature
        if reusable:
            reusable = all(
                (dest / name).exists() and sha(dest / name) == digest
                for name, digest in read_json(checkpoint)["sha256"].items()
            )
        if not reusable:
            with (dest / "pipex.log").open("w") as log:
                p = subprocess.run(args, env=env, cwd=dest, stdout=log, stderr=subprocess.STDOUT)
            if p.returncode:
                raise RuntimeError(r["id"] + " PIPEX failed: " + pipex_error((dest / "pipex.log")))
        df = pd.read_csv(dest / "analysis/cell_data.csv")
        labels = np.load(dest / "analysis/segmentation_data.npy")
        ids = np.unique(labels)
        ids = ids[ids > 0]
        if set(df.cell_id) != set(ids):
            raise ValueError(r["id"] + " has inconsistent segmentation (cell table and labels differ).")
        # A field with no nuclei (e.g. glass between cores) is reported, not fatal: its ratios are N/A.
        if labels.shape != (r["height"], r["width"]):
            raise ValueError("Segmentation shape mismatch.")
        cell_tables.append(df[[f"CH{ch['index']:03d}" for ch in m["channels"]]])
        dapi = tifffile.imread(dest / f"CH{m['dapi_index']:03d}.tif")
        edge = set(np.unique(np.r_[labels[0], labels[-1], labels[:, 0], labels[:, -1]]))
        edge.discard(0)
        counts.append(
            {
                **r,
                "cells": len(df),
                "edge_touching_cells": len(edge),
                "mask_fraction": float((labels > 0).mean()),
                "dapi_mean_median": float(df[f"CH{m['dapi_index']:03d}"].median()) if len(df) else None,
                "status": "REVIEW" if len(df) < 200 else "SAMPLED",
            }
        )
        lookup = np.bincount(labels.ravel())
        used = ids[: min(3, len(ids))]
        for ch in m["channels"]:
            key = f"CH{ch['index']:03d}"
            values = df[key].to_numpy()
            measurements = measure(
                values, floor=c.get("snr_denominator_floor", 0.0), method=c.get("snr_method", "top20pct")
            )
            image = tifffile.imread(dest / f"{key}.tif")
            field_sharp.setdefault(r["id"], {})[ch["index"]] = screens.sharpness(image)
            if str(ch.get("original_marker", ch["marker"])).upper() in NUCLEAR and ri < 12:
                cy, cx = max(0, (image.shape[0] - 1024) // 2), max(0, (image.shape[1] - 1024) // 2)
                nuclear_tiles.setdefault(r["id"], []).append(image[cy : cy + 1024, cx : cx + 1024].copy())
            independent = np.bincount(labels.ravel(), weights=image.ravel())
            for ident in used:
                if not np.isclose(
                    independent[ident] / lookup[ident],
                    df.loc[df.cell_id == ident, key].iloc[0],
                    rtol=1e-6,
                    atol=1e-6,
                ):
                    raise ValueError("PIPEX cell means disagree with source pixels.")
            records.append(
                {
                    "index": ch["index"],
                    "marker": ch["marker"],
                    "roi": r["id"],
                    "region": r["label"],
                    **measurements,
                    "cell_pixel_clip_fraction": float((image[labels > 0] == m["ceiling"]).mean())
                    if len(df)
                    else None,
                }
            )
        if not reusable:
            atomic_json(
                checkpoint,
                {
                    "signature": signature,
                    "sha256": {
                        name: sha(dest / name)
                        for name in ["analysis/cell_data.csv", "analysis/segmentation_data.npy"]
                    },
                },
            )
        if reg.get("groups"):  # region fields: keep segmentation and cell table, drop the channel copies
            for f in dest.glob("CH*.tif"):
                f.unlink()
        if ri >= shown:
            continue
        vis = np.clip(dapi.astype(float) / max(1, np.percentile(dapi, 99.5)), 0, 1)
        rgb = np.repeat(vis[:, :, None], 3, axis=2)
        rgb[find_boundaries(labels, mode="inner")] = [0, 1, 0.5]
        axs[ri].imshow(rgb)
        axs[ri].axis("off")
        axs[ri].set_title(
            f"{r['id']} · {r['label']}\n{len(df):,} objects · nuclei + {expansion_px(c, m)[0]} px",
            fontsize=10,
        )
    fig.savefig(out / "channel_montage.jpg", dpi=150)
    plt.close(fig)
    save_csv(out / "cell_counts.csv", counts)
    save_csv(out / "native_fields.csv", records)
    field_records, units, tile_counts = records, reg["rois"], None
    if reg.get("groups"):
        # Whole image / drawn ROIs: cells of all fields of a region pooled into one ratio per region.
        units = [{"id": g["id"], "label": g["label"]} for g in reg["groups"]]
        records, group_counts = [], []
        for g in units:
            sel = [k for k, r in enumerate(reg["rois"]) if r["group"] == g["id"]]
            pooled = pd.concat([cell_tables[k] for k in sel], ignore_index=True)
            group_counts.append(
                {"id": g["id"], "label": g["label"], "cells": len(pooled), "fields": len(sel)}
            )
            for ch in m["channels"]:
                records.append(
                    {
                        "index": ch["index"],
                        "marker": ch["marker"],
                        "roi": g["id"],
                        "region": g["label"],
                        **measure(
                            pooled[f"CH{ch['index']:03d}"].to_numpy(),
                            floor=c.get("snr_denominator_floor", 0.0),
                            method=c.get("snr_method", "top20pct"),
                        ),
                    }
                )
        tile_counts, counts, field_count = counts, group_counts, len(units)
    save_csv(out / "cell_snr.csv", records)
    rows = []
    for ch in m["channels"]:
        rr = [x for x in records if x["index"] == ch["index"]]
        median, median_inf, n_valid = median_ratio(rr)
        valid = [None] * n_valid
        status = (
            "NOT ASSESSABLE"
            if median is None and not median_inf
            else "REVIEW"
            if (median is not None and median < 3) or len(valid) < field_count
            else "PASS"
        )
        reasons = []
        nuclear = ch["index"] == m["dapi_index"] or str(ch.get("original_marker", "")).upper() in NUCLEAR
        reference = nuclear or screens.is_background(ch)
        if nuclear:
            # Nuclear stain is near-universally positive and defines the segmentation; top/bottom
            # contrast does not measure its staining quality. Values are kept for information only.
            status = "NOT ASSESSABLE"
            reasons.append("Nuclear stain (segmentation reference); top/bottom contrast is not graded")
        elif reference:
            status = "NOT ASSESSABLE"
            reasons.append("Background / autofluorescence acquisition, not a stain; shown, not graded")
        elif len(valid) < field_count:
            reasons.append(
                f"{len(valid)}/{field_count} valid ROI ratios; inspect denominator and cell counts"
            )
        if not reference and median is not None and median < 3:
            reasons.append("Median below the original tool threshold of 3")
        rows.append(
            {
                **ch,
                "median_snr": median,
                "median_infinite": median_inf,
                "valid_rois": len(valid),
                "grade": "N/A" if reference else "Good" if median_inf else grade(median),
                "reference_channel": reference,
                "status": status,
                "reasons": reasons,
                "roi_values": rr,
            }
        )
    pairs, eligible, screen, eligible_r, null = cell_pair_screen(
        m["channels"], cell_tables, c.get("pair_correlation", 0.8)
    )
    atomic_json(out / "pairs.json", pairs)
    graded = [r for r in rows if not r["reference_channel"] and not screens.is_background(r)]
    background = [r["marker"] for r in rows if screens.is_background(r)]
    weak = [r["marker"] for r in graded if r["median_snr"] is not None and r["median_snr"] < 3]
    ranked = sorted(
        ((r["marker"], r["median_snr"]) for r in graded if r["median_snr"] is not None), key=lambda t: t[1]
    )
    checks = screening_checks(
        weak, ranked, pairs, eligible, "median cell SNR", screen["cutoff"], screen["null_p99"]
    )
    for chk in checks:
        if chk["name"] == "Potential marker loss":
            chk["detail"] = (
                chk["detail"].replace("Weak signal:", "Median cell SNR below 3:")
                + " Non-autofluorescence-subtracted exports lower all ratios."
                + (f" Background channels not listed: {', '.join(background)}." if background else "")
            )
    focus = screens.focus_screen(
        {f: v[m["dapi_index"]] for f, v in field_sharp.items() if m["dapi_index"] in v},
        {f: float(np.median(list(v.values()))) for f, v in field_sharp.items()},
    )
    nuclear = [ch for ch in m["channels"] if str(ch.get("original_marker", ch["marker"])).upper() in NUCLEAR]
    registration = (
        screens.registration_screen(nuclear_tiles, [ch["marker"] for ch in nuclear], m.get("pixel_um"))
        if len(nuclear) > 1
        else None
    )
    checks.append(screens.focus_check(focus))
    if registration is not None:  # only shown when the file has a nuclear stain in several cycles
        checks.append(screens.registration_check(registration, len(nuclear)))
    draw_cell_screens(
        out, m, reg["rois"], rows, field_records, weak, ranked, eligible_r, null, pairs, screen, focus
    )
    heat = [ch for ch in m["channels"] if str(ch.get("original_marker", ch["marker"])).upper() not in NUCLEAR]
    if cell_tables and len(heat) > 1:
        with np.errstate(divide="ignore", invalid="ignore"):
            cells = pd.concat(cell_tables, ignore_index=True)[[f"CH{h['index']:03d}" for h in heat]]
            rho = screens.spearman_matrix(cells)
    else:
        rho = np.full((len(heat), len(heat)), np.nan)
    screens.plot_correlation_heatmap(
        out / "correlation.png", heat, rho, pairs, screen["cutoff"], "cell Spearman correlation (rho)"
    )
    atomic_json(
        out / "pipex_provenance.json",
        {
            "runtime": runtime,
            "packages": m["pipex_packages"],
            "commands": commands,
            "source_note": "Bundled local PIPEX segmentation with guard for optional Otsu features on constant images; native means and segmentation unchanged.",
            "method": method_text(c, m),
            "source_signature": fingerprint(c),
        },
    )
    with zipfile.ZipFile(out / "cell_measurements.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for r in reg["rois"]:
            for name in ["analysis/cell_data.csv", "analysis/segmentation_data.npy", "pipex.log"]:
                z.write(out / "rois" / r["id"] / name, r["id"] + "/" + name)
        z.writestr("channel_mapping.json", json.dumps(m["channels"], indent=2))
    result = {
        "analysis_type": "cell_snr",
        "sample": c["sample"],
        "created": now(),
        "status": "REVIEW",
        "status_scope": "Cell-based top-20% / bottom-10% contrast; distinct from image CNR. Threshold grades are not validated staining acceptance. Segmentation review is required.",
        "counts": {s: sum(x["status"] == s for x in rows) for s in ["PASS", "REVIEW", "NOT ASSESSABLE"]},
        "channels": rows,
        "warnings": [
            "Review all segmentation overlays."
            + ("" if reg.get("groups") else " Automatic ROI selection does not assign tissue identity."),
            "A small denominator can inflate ratios even when not marked N/A.",
        ]
        + (
            [
                f"Only {field_count} of {reg['requested_rois']} non-overlapping tissue fields fit this image; "
                "the medians use the fields that fit."
            ]
            if not reg.get("groups") and field_count < reg.get("requested_rois", field_count)
            else []
        )
        + (
            ["At least four fields are recommended; this run has three or fewer."]
            if field_count <= 3 and not reg.get("groups")
            else []
        )
        + (
            [
                f"Cells pooled per selected region ({len(reg['rois'])} fields of {c['roi_size']} px); the "
                "segmentation montage shows the first 12 fields."
            ]
            if reg.get("groups")
            else []
        )
        + [
            f"{x['id']} has {x['cells']} segmented cells (<200); its ratios are N/A. Check that the field "
            "lies on tissue (see ROI map) or supply coordinates."
            for x in counts
            if x["cells"] < 200
        ],
        "checks": checks,
        "pair_screen": screen,
        "focus": focus,
        "registration": registration,
        "pair_count": len(pairs),
        "roi_count": field_count,
        "cell_count": sum(x["cells"] for x in counts),
        "roi_counts": counts,
        "field_counts": tile_counts if reg.get("groups") else None,
        "groups": reg.get("groups"),
        "coverage": {"tissue_fraction": reg["tissue_fraction"]},
        "config": c,
        "method": method_text(c, m),
    }
    atomic_json(out / "result.json", result)
    save_csv(
        out / "channels.csv",
        [
            {k: v for k, v in r.items() if k not in ["roi_values", "reasons"]}
            | {"reasons": "; ".join(r["reasons"])}
            for r in rows
        ],
    )
    plot_heatmap(rows, units, out, c.get("snr_method", "top20pct"))


def denominator_text(c):
    floor = c.get("snr_denominator_floor", 0.0)
    if c.get("snr_method") == "top20cells":
        return (
            "Top 20 cells / bottom 10% (top-20-cells definition): divided directly, no constant; a bottom "
            "mean of 0 gives ∞. The ratio grows with the number of cells, so compare equal areas only. The colour "
            "grades (<3, ≥10) were defined for the top-20% ratio and are not calibrated for this one."
        )
    if floor > 0:
        return (
            f"Denominator bounded below by {floor:g} stored intensity unit(s), so sub-unit bottom means "
            "give conservative lower-bound ratios; fewer than 200 cells gives N/A."
        )
    return "Original tool: epsilon 1e-6; fewer than 200 cells or bottom mean ≤1e-5 gives N/A."


def cell_pair_screen(channels, tables, threshold):
    """Cell-level Spearman correlation for pairs where spillover/carryover is physically possible:
    same cycle with different dyes, or adjacent cycles with the same dye. A pair is flagged only
    above the threshold and above 99% of pairs that cannot spill over (see pipeline.null_threshold).
    Returns (pairs, eligible count, summary, all eligible (a, b, r), non-spilling r values)."""
    from .pipeline import null_threshold

    summary = {"eligible_pairs": 0, "null_pairs": 0, "null_p99": None, "cutoff": threshold}
    known = [c for c in channels if c.get("cycle") is not None and not screens.is_nuclear(c)]
    if not tables or len(known) < 2:
        return [], 0, summary, [], []
    cells = pd.concat(tables, ignore_index=True)
    if len(cells) < 200:
        return [], 0, summary, [], []
    values = cells[[f"CH{c['index']:03d}" for c in known]]
    usable = values.nunique().to_numpy() > 1
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = screens.spearman_matrix(values)
    candidates, null, eligible = [], [], 0
    for i, x in enumerate(known):
        for j in range(i + 1, len(known)):
            y = known[j]
            if screens.is_background(x) and screens.is_background(y):
                continue  # two background images share autofluorescence; uninformative
            same = x["cycle"] == y["cycle"] and x["dye"] != y["dye"]
            adj = abs(x["cycle"] - y["cycle"]) == 1 and x["dye"] == y["dye"]
            r = float(rho[i, j]) if usable[i] and usable[j] else float("nan")
            if not (same or adj):
                null.append(r)
                continue
            eligible += 1
            if np.isfinite(r):
                candidates.append((r, x, y, same))
    cutoff, level = null_threshold(null, threshold)
    pairs = [
        {
            "marker_a": x["marker"],
            "marker_b": y["marker"],
            "index_a": x["index"],
            "index_b": y["index"],
            "relation": screens.pair_relation(x, y, same)
            + (" (inferred cycles)" if "inferred" in str(x.get("mapping_source", "")) else ""),
            "correlation": r,
            "method": "Spearman correlation of cell mean intensities, all fields pooled",
            "status": "REVIEW",
        }
        for r, x, y, same in sorted(candidates, key=lambda t: -t[0])
        if r >= cutoff
    ]
    summary.update(eligible_pairs=eligible, null_pairs=len(null), null_p99=level, cutoff=cutoff)
    eligible_r = [(x["marker"], y["marker"], r) for r, x, y, _ in candidates]
    return pairs, eligible, summary, eligible_r, [v for v in null if np.isfinite(v)]


def draw_cell_screens(out, m, rois, rows, records, weak, ranked, eligible_r, null, pairs, screen, focus):
    """screening.png and candidates.jpg for cell SNR, using the exported native field tiles."""
    screens.plot_screening(
        out / "screening.png",
        ranked,
        weak,
        "median cell SNR (top 20% / bottom 10%)",
        eligible_r,
        null,
        pairs,
        screen["cutoff"] if eligible_r else None,
        focus,
    )
    top = {(x["index"], x["roi"]): x["top_mean"] or 0 for x in records}
    fields = [r["id"] for r in rois]
    index = {r["marker"]: r["index"] for r in rows}

    by_id = {r["id"]: r for r in rois}

    def tile(i, f):
        p = out / "rois" / f / f"CH{i:03d}.tif"
        if p.exists():
            z = tifffile.imread(p)
        else:  # region fields delete their exports after segmentation
            r = by_id[f]
            with ImageReader(m["source"]["path"]) as reader:
                z = reader.roi(i, r["y"], r["x"], r["height"], r["width"])
        return z[:: max(1, z.shape[0] // 512), :: max(1, z.shape[1] // 512)]

    weak_items = []
    for name in weak[:6]:
        i = index[name]
        f = max(fields, key=lambda f: top.get((i, f), 0))
        weak_items.append((name, tile(i, f), tile(m["dapi_index"], f), f, f"top20% {top.get((i, f), 0):.1f}"))
    pair_items = []
    for pr in pairs[:6]:
        a, b = pr["index_a"], pr["index_b"]
        ta = max(top.get((a, f), 0) for f in fields) or 1
        tb = max(top.get((b, f), 0) for f in fields) or 1
        f = max(fields, key=lambda f: min(top.get((a, f), 0) / ta, top.get((b, f), 0) / tb))
        pair_items.append((pr["marker_a"], pr["marker_b"], tile(a, f), tile(b, f), pr["correlation"], f))
    screens.plot_candidates(out / "candidates.jpg", weak_items, pair_items)


def expansion_px(c, m):
    """Nuclear expansion in pixels and how it was obtained."""
    if c.get("nuclei_expansion") is not None:
        return int(c["nuclei_expansion"]), f"{c['nuclei_expansion']} px as configured"
    um = c.get("nuclei_expansion_um", 2.5)
    if m.get("pixel_um"):
        px = int(min(40, max(0, round(um / m["pixel_um"]))))
        return px, f"{um:g} µm = {px} px at {m['pixel_um']:.3f} µm/pixel"
    return 5, f"5 px (pixel size unknown; {um:g} µm requested)"


def method_text(c, m=None):
    return f"PIPEX StarDist 2D_versatile_fluo, model default thresholds; DAPI nuclei expanded {expansion_px(c, m or {})[1]} without overlap. Raw native cell-mean intensities; {'top 20 cells' if c.get('snr_method') == 'top20cells' else 'top floor(20% × N)'} / bottom floor(10% × N), cap 1e6. {denominator_text(c)} Median of valid ROI ratios, not pooled cells; valid count shown out of the fields measured. Red <3; green 3–<10 (Pass); blue ≥10 (Good). Edge-touching cells retained. The DAPI/Hoechst segmentation channel is shown but not graded. Different tissues are not biological replicates."


def display(v):
    if v is None:
        return "N/A"
    if np.isinf(v):
        return "∞"
    if v >= 1000:
        return f"{v / 1000:.1f}k"
    text = f"{v:.2f}" if v < 10 else f"{v:.1f}"
    for digits in range(3, 9):
        if grade(float(text)) == grade(v):
            break
        text = f"{v:.{digits}f}"
    return text


def plot_heatmap(rows, rois, out, method="top20pct"):
    field_count = len(rois)
    n = len(rows)
    blocks = 2 if n > 35 and field_count <= 8 else 1
    nr = int(np.ceil(n / blocks))
    fig, axs = plt.subplots(
        1,
        blocks,
        figsize=(max(7, 3 + (field_count + 1) * 0.65) * blocks, max(5, nr * 0.32 + 2)),
        squeeze=False,
    )
    fig.subplots_adjust(left=0.17, right=0.97, top=0.87, bottom=0.12, wspace=0.7)
    vals = np.array(
        [
            [np.nan if snr_value(x) is None else snr_value(x) for x in r["roi_values"]]
            + [np.inf if r.get("median_infinite") else np.nan if r["median_snr"] is None else r["median_snr"]]
            for r in rows
        ]
    )
    cmap = ListedColormap(COLORS)
    cmap.set_bad("#e1e5e9")
    finite = vals[np.isfinite(vals)]
    upper = max(11, float(finite.max()) * 1.01) if finite.size else 11
    norm = BoundaryNorm([0, 3, 10, upper], 3)
    colour_vals = np.where(np.isposinf(vals), upper * 0.99, vals)  # ∞ in the top (blue) class
    for k, ax in enumerate(axs.flat):
        rr = rows[k * nr : (k + 1) * nr]
        v = vals[k * nr : (k + 1) * nr]
        cv = colour_vals[k * nr : (k + 1) * nr]
        graded = np.array([[not r.get("reference_channel")] for r in rr])
        ax.imshow(np.ma.masked_where(np.isnan(v) | ~graded, cv), cmap=cmap, norm=norm, aspect="auto")
        ax.set_yticks(range(len(rr)), [r["marker"] for r in rr], fontsize=8)
        ax.set_xticks(range(field_count + 1), [r["id"] for r in rois] + ["Median"])
        ax.xaxis.tick_top()
        ax.axvline(field_count - 0.5, color="white", ls="--")
        ax.tick_params(length=0)
        for i, r in enumerate(rr):
            for j in range(field_count + 1):
                x = None if np.isnan(v[i, j]) else float(v[i, j])
                text = display(x) + (
                    "\n(ref)"
                    if j == field_count and r.get("reference_channel")
                    else f"\n({r['valid_rois']}/{field_count})"
                    if j == field_count
                    else ""
                )
                if r.get("reference_channel"):
                    x = None  # grey cell, dark text: shown but not graded
                ax.text(
                    j,
                    i,
                    text,
                    ha="center",
                    va="center",
                    fontsize=7.5,
                    color="white" if x is not None and x >= 10 else "#243c45",
                    fontweight="bold" if j == field_count else "normal",
                )
    fig.suptitle(
        "Cell-based SNR · "
        + ("top 20 cells / bottom 10%" if method == "top20cells" else "top 20% / bottom 10%"),
        fontsize=15,
    )
    fig.legend(
        handles=[
            Patch(facecolor=c, label=l)
            for c, l in zip(COLORS + ["#e1e5e9"], ["Warning <3", "Pass 3–<10", "Good ≥10", "N/A"])
        ],
        loc="lower center",
        ncol=4,
        frameon=False,
    )
    fig.savefig(Path(out) / "all_channels.png", dpi=170)
    plt.close(fig)


def report(config, out):
    out = Path(out)
    r = read_json(out / "result.json")
    reg = read_json(out / "regions.json")
    stage_progress(out, "report", "Writing cell SNR report and output checksums")
    e = html.escape

    def img(name):
        return (
            '<img style="max-width:100%" src="data:image/'
            + ("jpeg" if name.endswith("jpg") else "png")
            + ";base64,"
            + base64.b64encode((out / name).read_bytes()).decode()
            + '">'
        )

    content = (
        f"<h1>{e(r['sample'])} · Cell-based SNR</h1><p>{e(r['status_scope'])}</p><p>{e(r['method'])}</p><p>{r['cell_count']:,} segmented objects across {r['roi_count']} native fields.</p>"
        + img("all_channels.png")
        + "<h2>ROI values and median</h2><table><tr><th>Marker</th>"
        + "".join(
            "<th>" + e(x["id"] + " " + x["label"]) + "</th>" for x in (reg.get("groups") or reg["rois"])
        )
        + "<th>Median</th><th>Valid ROI</th></tr>"
    )
    for row in r["channels"]:
        content += "<tr><td>" + e(row["marker"]) + "</td>"
        for value in [snr_value(x) for x in row["roi_values"]] + [
            float("inf") if row.get("median_infinite") else row["median_snr"]
        ]:
            color = (
                "#e1e5e9"
                if value is None or row.get("reference_channel")
                else COLORS[0]
                if value < 3
                else COLORS[1]
                if value < 10
                else COLORS[2]
            )
            content += f'<td style="background:{color};color:{"white" if value is not None and value >= 10 and not row.get("reference_channel") else "#243c45"}">{display(value)}</td>'
        content += f"<td>{row['valid_rois']}/{r['roi_count']}</td></tr>"
    content += (
        "</table><h2>Sampling and segmentation</h2>"
        + img("roi_map.png")
        + img("channel_montage.jpg")
        + pd.DataFrame(r["roi_counts"]).to_html(index=False)
        + "<h2>Screening checks</h2>"
        + img("screening.png")
        + img("candidates.jpg")
        + img("correlation.png")
        + "".join(
            f"<p><b>{e(ch['name'])} — {e(ch['status'])}.</b> {e(ch['detail'])}</p>"
            for ch in r.get("checks", [])
        )
        + "".join(
            f"<p>{e(x['marker_a'])} / {e(x['marker_b'])}: r={x['correlation']:.3f}; {e(x['relation'])}.</p>"
            for x in read_json(out / "pairs.json")[:40]
        )
        + "<h2>Per-ROI numerators and denominators</h2>"
        + pd.read_csv(out / "cell_snr.csv").to_html(index=False, na_rep="N/A")
        + "<h2>Provenance</h2><pre>"
        + e(json.dumps(read_json(out / "pipex_provenance.json"), indent=2))
        + "</pre>"
    )
    (out / "report.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Cell-based SNR</title><style>body{font:14px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px}table{border-collapse:collapse;font-size:12px}td,th{padding:5px;border:1px solid #ddd}pre{white-space:pre-wrap;overflow-wrap:anywhere}</style></head><body>'
        + content
        + "</body></html>",
        encoding="utf-8",
    )
    atomic_json(out / "manifest.json", {"created": now(), "sha256": {n: sha(out / n) for n in ARTIFACTS}})
