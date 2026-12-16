"""Cell SNR from an existing segmentation: an AnnData (.h5ad) cell x marker table.

No image is read and PIPEX is not run. The same top-20% / bottom-10% contrast as the PIPEX path is
computed on the table's per-cell intensities, pooled over all cells (or per drawn ROI when the table has
cell coordinates and the run has drawn ROIs). Output files follow the cell SNR layout in output/cell so
the web page, combined report and QC summary show them like a PIPEX result.
"""

from __future__ import annotations
import html, re
from pathlib import Path
import numpy as np, pandas as pd
from .common import read_json, atomic_json, now
from .cell_snr import measure, grade, cell_pair_screen, plot_heatmap, median_ratio, display, snr_value
from .pipeline import screening_checks, save_csv
from .reader import NUCLEAR
from . import screens

LAYER_PREFERENCE = ["raw", "intensity", "intensities", "mean_intensity", "mean", "counts", "X_raw"]
NAME_NOISE = {"cell", "cells", "mean", "intensity", "intensities", "avg", "average", "whole", "total"}
COORDS = [
    ("X_centroid", "Y_centroid"),
    ("x", "y"),
    ("centroid_x", "centroid_y"),
    ("centroid-1", "centroid-0"),
    ("X", "Y"),
]


def _key(text):
    return re.sub(r"[^a-z0-9]", "", str(text).lower())


def _stripped(text):
    words = [w for w in re.split(r"[^a-z0-9]+", str(text).lower()) if w and w not in NAME_NOISE]
    return "".join(words)


def load(path):
    """-> (values DataFrame cells x var names, matrix description, coordinates array or None)."""
    import anndata

    a = anndata.read_h5ad(path)
    layer = next((k for k in LAYER_PREFERENCE if k in a.layers), None)
    m = a.layers[layer] if layer else a.X
    if m is None:
        raise ValueError("The AnnData file has no intensity matrix (X is empty).")
    m = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    values = pd.DataFrame(np.asarray(m, dtype=float), columns=[str(v) for v in a.var_names])
    coords = None
    if "spatial" in a.obsm:
        coords = np.asarray(a.obsm["spatial"], dtype=float)[:, :2]
    else:
        for cx, cy in COORDS:
            if cx in a.obs and cy in a.obs:
                coords = np.c_[a.obs[cx].to_numpy(float), a.obs[cy].to_numpy(float)]
                break
    return values, (f"layer '{layer}'" if layer else "X"), coords


def match(columns, channels):
    """Channel index -> table column, by marker name (exact first, then ignoring words like 'mean')."""
    out, used = {}, set()
    for strip in (_key, _stripped):
        lookup = {}
        for col in columns:
            lookup.setdefault(strip(col), []).append(col)
        for ch in channels:
            if ch["index"] in out:
                continue
            hits = [c for c in lookup.get(strip(ch["marker"]), []) if c not in used]
            if len(hits) == 1:
                out[ch["index"]] = hits[0]
                used.add(hits[0])
    return out


def groups_for(coords, rois):
    """[(id, label, boolean cell mask)]: all cells, or one group per drawn ROI when coordinates exist."""
    n = None if coords is None else len(coords)
    if rois and coords is not None:
        out = []
        for r in rois:
            inside = (
                (coords[:, 0] >= r["x"])
                & (coords[:, 0] < r["x"] + r["width"])
                & (coords[:, 1] >= r["y"])
                & (coords[:, 1] < r["y"] + r["height"])
            )
            out.append((r["id"], r.get("label") or r["id"], inside))
        return out
    return [("ALL", "All cells", None if n is None else np.ones(n, bool))]


def run(c, out, image_out):
    """c: cell part config (mode 'table'); out: output/cell; image_out: output of the image QC part."""
    out, image_out = Path(out), Path(image_out)
    out.mkdir(parents=True, exist_ok=True)
    m = read_json(image_out / "metadata.json")
    values, matrix, coords = load(c["cell_table"])
    if len(values) == 0:
        raise ValueError("The AnnData table has no cells.")
    if (values.to_numpy() < 0).any():
        raise ValueError(
            f"The AnnData {matrix} has negative values, so it is transformed (scaled/centred); supply raw "
            "per-cell mean intensities (e.g. in X or a layer named 'raw')."
        )
    mapping = match(values.columns, m["channels"])
    if not mapping:
        raise ValueError(
            "No AnnData variable matches a marker name in the image. Variables start with: "
            + ", ".join(list(values.columns)[:8])
        )
    rois = c.get("drawn_rois") or []
    groups = groups_for(coords, rois)
    if groups[0][2] is None:
        groups = [("ALL", "All cells", np.ones(len(values), bool))]
    floor = c.get("snr_denominator_floor", 1.0)
    table = pd.DataFrame({f"CH{i:03d}": values[col].to_numpy() for i, col in mapping.items()})
    records, counts = [], []
    for gid, label, sel in groups:
        counts.append({"id": gid, "label": label, "cells": int(sel.sum())})
        for ch in m["channels"]:
            if ch["index"] not in mapping:
                continue
            x = table[f"CH{ch['index']:03d}"].to_numpy()[sel]
            records.append(
                {
                    "index": ch["index"],
                    "marker": ch["marker"],
                    "roi": gid,
                    "region": label,
                    **measure(x, floor=floor, method=c.get("snr_method", "top20pct")),
                }
            )
    save_csv(out / "cell_snr.csv", records)
    rows = []
    n_groups = len(groups)
    for ch in m["channels"]:
        rr = [x for x in records if x["index"] == ch["index"]]
        median, median_inf, n_valid = median_ratio(rr)
        valid = [None] * n_valid
        nuclear = (
            ch["index"] == m["dapi_index"] or str(ch.get("original_marker", ch["marker"])).upper() in NUCLEAR
        )
        reference = nuclear or screens.is_background(ch)
        reasons = []
        if ch["index"] not in mapping:
            status = "NOT ASSESSABLE"
            reasons.append("Marker not found in the AnnData table")
        elif reference:
            status = "NOT ASSESSABLE"
            reasons.append(
                "Nuclear stain (segmentation reference); top/bottom contrast is not graded"
                if nuclear
                else "Background / autofluorescence acquisition, not a stain; shown, not graded"
            )
        else:
            status = (
                "NOT ASSESSABLE"
                if median is None and not median_inf
                else "REVIEW"
                if (median is not None and median < 3) or len(valid) < n_groups
                else "PASS"
            )
            if median is not None and median < 3:
                reasons.append("Median below the original tool threshold of 3")
        rows.append(
            {
                **ch,
                "table_column": mapping.get(ch["index"]),
                "median_snr": median,
                "median_infinite": median_inf,
                "valid_rois": len(valid),
                "grade": "N/A" if reference else "Good" if median_inf else grade(median),
                "reference_channel": reference,
                "status": status,
                "reasons": reasons,
                "roi_values": rr
                or [
                    {
                        "roi": g[0],
                        "snr": None,
                        "n_cells": 0,
                        "top_n": 0,
                        "bottom_n": 0,
                        "top_mean": None,
                        "bottom_mean": None,
                        "reason": "not in table",
                        "denominator_note": "",
                    }
                    for g in groups
                ],
            }
        )
    tables = [table]
    # Only channels present in the table can be compared (e.g. channels absent from the table).
    pairs, eligible, screen, eligible_r, null = cell_pair_screen(
        [ch for ch in m["channels"] if ch["index"] in mapping], tables, c.get("pair_correlation", 0.8)
    )
    atomic_json(out / "pairs.json", pairs)
    graded = [r for r in rows if not r["reference_channel"] and r["median_snr"] is not None]
    weak = [r["marker"] for r in graded if r["median_snr"] < 3]
    ranked = sorted(((r["marker"], r["median_snr"]) for r in graded), key=lambda t: t[1])
    checks = screening_checks(
        weak, ranked, pairs, eligible, "median cell SNR", screen["cutoff"], screen["null_p99"]
    )
    for chk in checks:
        if chk["name"] == "Potential marker loss":
            chk["detail"] = chk["detail"].replace("Weak signal:", "Cell SNR below 3:")
    screens.plot_screening(
        out / "screening.png",
        ranked,
        weak,
        "cell SNR (top 20% / bottom 10%)",
        eligible_r,
        null,
        pairs,
        screen["cutoff"] if eligible_r else None,
        {},
    )
    heat = [
        ch
        for ch in m["channels"]
        if ch["index"] in mapping and str(ch.get("original_marker", ch["marker"])).upper() not in NUCLEAR
    ]
    rho = (
        screens.spearman_matrix(table[[f"CH{h['index']:03d}" for h in heat]])
        if len(heat) > 1
        else np.full((len(heat), len(heat)), np.nan)
    )
    screens.plot_correlation_heatmap(
        out / "correlation.png", heat, rho, pairs, screen["cutoff"], "cell Spearman correlation (rho)"
    )
    plot_heatmap(rows, [{"id": g[0], "label": g[1]} for g in groups], out, c.get("snr_method", "top20pct"))
    unmatched = [col for col in values.columns if col not in mapping.values()]
    missing = [ch["marker"] for ch in m["channels"] if ch["index"] not in mapping]
    method = (
        f"Existing segmentation: {len(values):,} cells from {Path(c['cell_table']).name} ({matrix}). "
        + (
            "Top 20 cells / bottom floor(10% × N) of per-cell intensities (top-20-cells definition), "
            "divided directly (no constant; a bottom mean of 0 gives ∞); the ratio grows with the number of cells; colour "
            "grades are not calibrated for it; "
            if c.get("snr_method") == "top20cells"
            else f"Top floor(20% × N) / bottom floor(10% × N) of per-cell intensities, denominator floor {floor:g}, cap 1e6; "
        )
        + (
            "one value per drawn ROI (cells assigned by centroid), median across ROIs. "
            if len(groups) > 1
            else "all cells pooled. "
        )
        + "Red <3; green 3–<10 (Pass); blue ≥10 (Good). The table's intensities are used as supplied "
        "(they should be raw per-cell means); segmentation quality is the table's."
    )
    warnings = [
        "Cell SNR computed from the supplied AnnData table; no segmentation was run, so there are no overlays.",
        "Cells used: "
        + (
            "only cells inside the drawn ROIs, one value per ROI."
            if len(groups) > 1 or groups[0][0] != "ALL"
            else "all cells in the table (whole slide), independent of the image-QC area."
        ),
    ]
    if rois and coords is None:
        warnings.append(
            "The table has no cell coordinates (obsm['spatial'] or X_centroid/Y_centroid), so drawn ROIs could not be applied; all cells are pooled."
        )
    if missing:
        warnings.append(
            f"{len(missing)} image channel(s) not in the table: {', '.join(missing[:12])}{'…' if len(missing) > 12 else ''}."
        )
    if unmatched:
        warnings.append(
            f"{len(unmatched)} table variable(s) not matched to an image channel: {', '.join(unmatched[:12])}{'…' if len(unmatched) > 12 else ''}."
        )
    if np.nanmax(table.to_numpy()) <= 20 and str(m.get("dtype")) != "float32":
        warnings.append(
            "All table intensities are ≤20: the matrix may be log-transformed; ratios of transformed values are not comparable with raw-intensity SNR."
        )
    warnings += [
        f"{x['id']} has {x['cells']} cells (<200); its ratios are N/A." for x in counts if x["cells"] < 200
    ]
    result = {
        "analysis_type": "cell_snr",
        "source": "anndata",
        "sample": c.get("sample"),
        "created": now(),
        "status": "REVIEW",
        "status_scope": "Cell-based top-20% / bottom-10% contrast from a supplied segmentation table; distinct from image CNR. Threshold grades are not validated staining acceptance.",
        "counts": {s: sum(x["status"] == s for x in rows) for s in ["PASS", "REVIEW", "NOT ASSESSABLE"]},
        "channels": rows,
        "warnings": warnings,
        "checks": checks,
        "pair_screen": screen,
        "focus": None,
        "registration": None,
        "pair_count": len(pairs),
        "roi_count": len(groups),
        "cell_count": int(len(values)),
        "roi_counts": counts,
        "config": c,
        "method": method,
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
    report(out, result, pairs)
    return result


def report(out, r, pairs):
    import base64

    e = html.escape

    def img(name):
        f = out / name
        return (
            f'<img style="max-width:100%" src="data:image/png;base64,{base64.b64encode(f.read_bytes()).decode()}">'
            if f.exists()
            else ""
        )

    head = "".join(f"<th>{e(x['id'])}</th>" for x in r["roi_counts"]) if len(r["roi_counts"]) > 1 else ""
    body = ""
    for row in r["channels"]:
        cells = "".join(f"<td>{display(snr_value(x))}</td>" for x in row["roi_values"]) if head else ""
        med = "∞" if row.get("median_infinite") else display(row["median_snr"])
        body += f"<tr><td>{e(row['marker'])}</td><td>{e(str(row.get('table_column') or '–'))}</td>{cells}<td>{med}</td><td>{e(row['grade'])}</td><td>{e('; '.join(row['reasons']))}</td></tr>"
    content = (
        f"<h1>{e(str(r['sample']))} · Cell-based SNR (supplied segmentation)</h1><p>{e(r['status_scope'])}</p><p>{e(r['method'])}</p>"
        + "".join(f"<p class='warning'>{e(w)}</p>" for w in r["warnings"])
        + img("all_channels.png")
        + f"<h2>Values</h2><table><tr><th>Marker</th><th>Table column</th>{head}<th>SNR</th><th>Grade</th><th>Notes</th></tr>{body}</table>"
        + "<h2>Screening checks</h2>"
        + img("screening.png")
        + img("correlation.png")
        + "".join(
            f"<p><b>{e(ch['name'])} — {e(ch['status'])}.</b> {e(ch['detail'])}</p>" for ch in r["checks"]
        )
        + "".join(
            f"<p>{e(x['marker_a'])} / {e(x['marker_b'])}: r={x['correlation']:.3f}; {e(x['relation'])}.</p>"
            for x in pairs[:40]
        )
    )
    (out / "report.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Cell-based SNR</title><style>body{font:14px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px}table{border-collapse:collapse;font-size:12px}td,th{padding:5px;border:1px solid #ddd}.warning{background:#fff3d8;padding:10px}</style></head><body>'
        + content
        + "</body></html>",
        encoding="utf-8",
    )
