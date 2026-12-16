"""Reproducible, local PIPEX cell-table exploration. No implicit tissue annotation."""

from __future__ import annotations
import argparse, hashlib, html, json, re, sys, traceback, platform
from pathlib import Path
import numpy as np
import pandas as pd


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def validate(config):
    c = dict(config)
    if not c.get("fields"):
        raise ValueError("At least one field CSV is required.")
    keys, paths = set(), set()
    for f in c["fields"]:
        for key in ("sample", "field", "csv"):
            if not isinstance(f.get(key), str) or not f[key].strip():
                raise ValueError(f"Each field needs {key}.")
        pair = (f["sample"], f["field"])
        p = Path(f["csv"]).resolve()
        if pair in keys or str(p) in paths:
            raise ValueError("Duplicate sample/field or CSV path.")
        if not p.is_file() or p.suffix.lower() != ".csv":
            raise ValueError(f"CSV not found: {p}")
        keys.add(pair)
        paths.add(str(p))
        f = dict(f)
    c.setdefault("cofactor", 5.0)
    c.setdefault("clusters", 12)
    c.setdefault("seed", 42)
    c.setdefault("min_size", 0)
    c.setdefault("max_size", None)
    c.setdefault("min_solidity", 0)
    c.setdefault("markers", [])
    c.setdefault("exclude", ["DAPI", "CD38"])
    c.setdefault("annotations", {})
    c.setdefault("max_cells", 1000000)
    if not np.isfinite(c["cofactor"]) or c["cofactor"] <= 0:
        raise ValueError("Cofactor must be finite and > 0.")
    if not isinstance(c["clusters"], int) or not 2 <= c["clusters"] <= 50:
        raise ValueError("Clusters must be an integer from 2 to 50.")
    if not np.isfinite(c["min_size"]) or c["min_size"] < 0:
        raise ValueError("Minimum size must be >= 0.")
    if c["max_size"] is not None and (not np.isfinite(c["max_size"]) or c["max_size"] <= c["min_size"]):
        raise ValueError("Maximum size must exceed minimum size.")
    if not 0 <= c["min_solidity"] <= 1:
        raise ValueError("Solidity must be between 0 and 1.")
    if not isinstance(c["max_cells"], int) or not 10 <= c["max_cells"] <= 1000000:
        raise ValueError("Cell limit must be between 10 and 1,000,000.")
    if not c.get("panel") or not Path(c["panel"]).is_file():
        raise ValueError("Panel CSV with zero-based index and marker is required for CH columns.")
    panel = pd.read_csv(c["panel"])
    if not {"index", "marker"} <= set(panel.columns):
        raise ValueError("Panel needs index and marker columns.")
    if (
        panel["index"].duplicated().any()
        or panel["marker"].duplicated().any()
        or panel[["index", "marker"]].isna().any().any()
    ):
        raise ValueError("Panel index/marker must be unique and nonempty.")
    idx = pd.to_numeric(panel["index"], errors="raise")
    if ((idx < 0) | (idx % 1 != 0)).any():
        raise ValueError("Panel indices must be zero-based nonnegative integers.")
    if not all(isinstance(m, str) and m.strip() for m in panel.marker):
        raise ValueError("Marker names must be nonempty strings.")
    mapping = {f"CH{int(i):03d}": m for i, m in zip(idx, panel.marker)}
    chosen = c["markers"] or list(mapping.values())
    if not isinstance(chosen, list) or len(set(chosen)) != len(chosen):
        raise ValueError("Markers must be a unique list.")
    unknown = set(chosen) - set(mapping.values())
    if unknown:
        raise ValueError("Unknown markers: " + ", ".join(sorted(unknown)))
    chosen = [
        m for m in chosen if m not in c["exclude"] and not re.search(r"dapi|blank|empty|isotype", m, re.I)
    ]
    if len(chosen) < 2:
        raise ValueError("Select at least two biological markers.")
    c["markers"] = chosen
    if any(
        not re.fullmatch(r"C\d{2}", k) or not isinstance(v, str) or not v.strip()
        for k, v in c["annotations"].items()
    ):
        raise ValueError("Annotations must map cluster IDs such as C01 to nonempty labels.")
    from .spatial import validate_spatial

    c = validate_spatial(c)
    return c, mapping


def run(config, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.preprocessing import StandardScaler
    from sklearn.decomposition import PCA
    from sklearn.cluster import MiniBatchKMeans
    from scipy.spatial import cKDTree
    import sklearn, scipy

    c, mapping = validate(config)
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)  # never silently overwrite a previous analysis
    (out / "config.json").write_text(json.dumps(c, indent=2), encoding="utf-8")
    source_hashes = {
        str(Path(p).resolve()): digest(p) for p in [c["panel"]] + [f["csv"] for f in c["fields"]]
    }
    tables, audits = [], []
    total = 0
    for n, f in enumerate(c["fields"]):
        d = pd.read_csv(f["csv"], nrows=c["max_cells"] - total + 1)
        total += len(d)
        if total > c["max_cells"]:
            raise ValueError("Cell limit exceeded; split the project or use a larger-memory implementation.")
        if d.empty:
            raise ValueError(f"Empty field: {f['field']}")
        if "cell_id" not in d or d.cell_id.isna().any() or d.cell_id.duplicated().any():
            raise ValueError("cell_id must be present, nonempty and unique within each field.")
        renamed = d.rename(columns=mapping)
        if renamed.columns.duplicated().any():
            raise ValueError("Ambiguous marker columns after panel mapping.")
        missing = set(c["markers"]) - set(renamed)
        if missing:
            raise ValueError(f"{f['field']}: missing markers {sorted(missing)}")
        x = renamed[c["markers"]].apply(pd.to_numeric, errors="coerce")
        reasons = np.full(len(d), "", dtype=object)

        def flag(mask, reason):
            reasons[mask] = [s + (";" if s else "") + reason for s in reasons[mask]]

        flag(~np.isfinite(x.to_numpy()).all(axis=1), "nonfinite_marker")
        flag((x.to_numpy() < 0).any(axis=1), "negative_marker")
        if c["min_size"] > 0 or c["max_size"] is not None:
            if "size" not in d:
                raise ValueError("Size filter requested but size is absent.")
            size = pd.to_numeric(d["size"], errors="coerce").to_numpy()
            flag(
                ~np.isfinite(size)
                | (size < c["min_size"])
                | (size > (c["max_size"] if c["max_size"] is not None else np.inf)),
                "size",
            )
        if c["min_solidity"] > 0:
            if "solidity" not in d:
                raise ValueError("Solidity filter requested but solidity is absent.")
            sol = pd.to_numeric(d.solidity, errors="coerce").to_numpy()
            flag(~np.isfinite(sol) | (sol < c["min_solidity"]), "solidity")
        meta = pd.DataFrame(
            {
                "uid": [f"F{n + 1:04d}:{i}" for i in d.cell_id],
                "sample": f["sample"],
                "field": f["field"],
                "tissue": f.get("tissue", "Unspecified"),
                "cell_id": d.cell_id,
            }
        )
        for col in ["x", "y", "size", "solidity", "eccentricity"]:
            meta[col] = pd.to_numeric(d[col], errors="coerce") if col in d else np.nan
        audits.append(meta[["uid", "sample", "field", "cell_id"]].assign(kept=reasons == "", reason=reasons))
        tables.append(pd.concat([meta, x.add_prefix("raw:")], axis=1).loc[reasons == ""])
    qc = pd.concat(audits, ignore_index=True)
    qc.to_csv(out / "cell_qc.csv", index=False)
    qc_summary = (
        qc.groupby(["sample", "field"], sort=False)
        .agg(input_cells=("kept", "size"), kept_cells=("kept", "sum"))
        .reset_index()
    )
    qc_summary["excluded_cells"] = qc_summary.input_cells - qc_summary.kept_cells
    qc_summary.to_csv(out / "qc_summary.csv", index=False)
    cells = pd.concat(tables, ignore_index=True)
    if len(cells) < max(10, c["clusters"]):
        raise ValueError("Too few retained cells for requested clusters.")
    raw = cells[["raw:" + m for m in c["markers"]]].to_numpy()
    transformed = np.arcsinh(raw / c["cofactor"])
    variable = np.std(transformed, axis=0) > 1e-10
    if variable.sum() < 2:
        raise ValueError("Fewer than two variable markers.")
    active = np.array(c["markers"])[variable].tolist()
    scaler = StandardScaler()
    z = scaler.fit_transform(transformed[:, variable])
    pca = PCA(n_components=min(20, z.shape[1], len(z) - 1), svd_solver="full")
    embedding = pca.fit_transform(z)
    model = MiniBatchKMeans(n_clusters=c["clusters"], random_state=c["seed"], n_init=10, batch_size=4096)
    labels = model.fit_predict(embedding)
    cells["cluster"] = [f"C{i + 1:02d}" for i in labels]
    if set(c["annotations"]) - set(cells.cluster):
        raise ValueError("Annotation references an unobserved cluster.")
    cells["cell_type"] = cells.cluster.map(c["annotations"]).fillna("Unannotated")
    cells["PC1"] = embedding[:, 0]
    cells["PC2"] = embedding[:, 1]
    cells.to_csv(out / "cells.csv", index=False)
    transformed_df = pd.DataFrame(transformed, columns=c["markers"])
    medians = transformed_df.groupby(cells.cluster).median()
    medians.to_csv(out / "cluster_marker_medians_arcsinh.csv")
    pd.DataFrame(raw, columns=c["markers"]).groupby(cells.cluster).median().to_csv(
        out / "cluster_marker_medians_raw.csv"
    )
    composition = (
        cells.groupby(["sample", "field", "tissue", "cluster", "cell_type"], dropna=False)
        .size()
        .rename("cells")
        .reset_index()
    )
    composition["fraction"] = composition.cells / composition.groupby(["sample", "field"]).cells.transform(
        "sum"
    )
    composition.to_csv(out / "composition.csv", index=False)
    pd.DataFrame({"cluster": sorted(cells.cluster.unique())}).assign(
        cell_type=lambda d: d.cluster.map(c["annotations"]).fillna("Unannotated")
    ).to_csv(out / "annotation_template.csv", index=False)
    np.savez_compressed(
        out / "model_parameters.npz",
        mean=scaler.mean_,
        scale=scaler.scale_,
        pca_mean=pca.mean_,
        pca_components=pca.components_,
        centers=model.cluster_centers_,
        explained_variance_ratio=pca.explained_variance_ratio_,
    )
    (out / "model_markers.json").write_text(json.dumps(active, indent=2), encoding="utf-8")
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    colors = plt.get_cmap("tab20", c["clusters"])
    figs = []

    def save(fig, name):
        fig.savefig(out / name, dpi=150, bbox_inches="tight")
        plt.close(fig)
        figs.append(name)

    rng = np.random.default_rng(c["seed"])
    take = rng.choice(len(cells), min(30000, len(cells)), replace=False)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.scatter(
        embedding[take, 0],
        embedding[take, 1],
        c=labels[take],
        s=3,
        cmap=colors,
        vmin=0,
        vmax=c["clusters"] - 1,
        rasterized=True,
    )
    for k in sorted(set(labels)):
        center = np.median(embedding[labels == k, :2], axis=0)
        ax.text(
            *center, f"C{k + 1:02d}", fontsize=10, bbox=dict(facecolor="white", alpha=0.8, edgecolor="none")
        )
    ax.set(
        xlabel=f"PC1 ({pca.explained_variance_ratio_[0]:.1%})",
        ylabel=f"PC2 ({pca.explained_variance_ratio_[1]:.1%})",
        title="Exploratory clusters · PCA (not UMAP)",
    )
    save(fig, "pca.png")
    heat = (medians - medians.mean()) / medians.std(ddof=0).replace(0, 1)
    fig, ax = plt.subplots(figsize=(max(9, len(c["markers"]) * 0.2), max(4, len(medians) * 0.28)))
    im = ax.imshow(heat, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    ax.set_xticks(range(len(heat.columns)), heat.columns, rotation=90)
    ax.set_yticks(range(len(heat)), heat.index)
    ax.set_title("Cluster marker profiles · standardized across cluster medians")
    fig.colorbar(im, ax=ax, label="Relative marker signal (not positivity)")
    save(fig, "marker_heatmap.png")
    comp = (
        cells.groupby(["sample", "field", "cluster"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=sorted(cells.cluster.unique()), fill_value=0)
    )
    fig, ax = plt.subplots(figsize=(10, max(4, len(comp) * 0.4)))
    comp.div(comp.sum(axis=1), axis=0).plot.barh(
        stacked=True, ax=ax, color=[colors(int(k[1:]) - 1) for k in comp.columns]
    )
    ax.set(xlabel="Fraction of retained cells", ylabel="Sample / field")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left")
    save(fig, "composition.png")
    spatial_stats = []
    neighbor_rows = []
    for n, ((sample, field), d) in enumerate(cells.groupby(["sample", "field"], sort=False)):
        valid = np.isfinite(d[["x", "y"]].to_numpy()).all(axis=1)
        v = d.loc[valid]
        spatial_stats.append(
            {
                "sample": sample,
                "field": field,
                "retained_cells": len(d),
                "valid_coordinates": len(v),
                "omitted_coordinates": int((~valid).sum()),
            }
        )
        if len(v) < 2:
            continue
        xy = v[["x", "y"]].to_numpy()
        dist, indices = cKDTree(xy).query(xy, k=2)
        # Duplicate coordinates: explicitly exclude self rather than assuming query order.
        neighbor = np.where(indices[:, 0] != np.arange(len(v)), indices[:, 0], indices[:, 1])
        distance = np.linalg.norm(xy - xy[neighbor], axis=1)
        for uid, a, b, dd in zip(v.uid, v.cluster, v.cluster.to_numpy()[neighbor], distance):
            neighbor_rows.append((sample, field, uid, a, b, float(dd)))
        fig, ax = plt.subplots(figsize=(7, 6))
        sel = rng.choice(len(v), min(30000, len(v)), replace=False)
        w = v.iloc[sel]
        ax.scatter(
            w.x, w.y, c=w.cluster.str[1:].astype(int) - 1, cmap=colors, vmin=0, vmax=c["clusters"] - 1, s=2
        )
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set(
            title=f"{sample} · {field}",
            xlabel="x (PIPEX coordinate units)",
            ylabel="y (PIPEX coordinate units)",
        )
        save(fig, f"spatial_{n + 1:03d}.png")
    pd.DataFrame(spatial_stats).to_csv(out / "spatial_qc.csv", index=False)
    pd.DataFrame(
        neighbor_rows,
        columns=["sample", "field", "uid", "source_cluster", "nearest_cluster", "distance_coordinate_units"],
    ).to_csv(out / "nearest_neighbors.csv", index=False)
    from . import spatial

    spatial_status, spatial_figures = spatial.analyze(cells, c, out)
    figs.extend(spatial_figures)
    notes = [
        "Exploratory clusters require marker and image review before cell-type annotation.",
        "arcsinh(x/cofactor), pooled marker z-scaling, PCA then MiniBatchKMeans; no batch correction. Scaling uses all retained cells, so larger fields contribute more.",
        "Raw means and raw cluster medians are preserved. DAPI/blank/isotype and configured excluded markers do not drive clustering.",
        "No positivity gates or group significance tests are inferred. Optional spatial enrichment tests a within-field random-label null only. Fields are nested within specimens, not biological replicates.",
        "Nearest neighbors are descriptive and calculated within each CSV field only. Distances retain PIPEX units; ROI edges and missing coordinates can bias them.",
        "Default size/solidity filters are off. Review segmentation overlays and configure assay-specific cell QC before biological interpretation.",
        "This CSV workflow cannot establish marker loss, spillover, segmentation correctness or whole-tissue composition from selected fields.",
        "Constant markers excluded from clustering: "
        + (", ".join(np.array(c["markers"])[~variable]) or "none"),
    ]
    notes.extend(
        [
            "Optional radius modules use reviewed cell types; unannotated cells are excluded from centers and neighbors. Self is excluded; isolated-cell fractions are NA.",
            "Spatial enrichment permutes labels within each field, keeping coordinates and type counts fixed. Two-sided Monte Carlo p-values and BH q-values across unique pairs within each field are exported; no across-field or group inference. Zero null variance has NA z-score and p=q=1.",
            "Radius analyses use supplied micrometers per coordinate unit. Field-edge flags are descriptive, not an edge correction. Unknown bounds remain unknown. Global label permutation does not control tissue compartments.",
            "Tumor distance uses one reviewed simple polygon per field (no holes): negative inside, positive outside. A cropped contour is not necessarily a biological tumor boundary.",
        ]
    )
    if c["spatial"]["niches"]:
        from .niche import METHOD

        notes.append("Cell niche analysis: " + METHOD)
    summary = {
        "input_cells": len(qc),
        "retained_cells": len(cells),
        "fields": len(c["fields"]),
        "samples": cells["sample"].nunique(),
        "observed_clusters": cells.cluster.nunique(),
        "markers": active,
        "notes": notes,
        "spatial": spatial_status,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    parts = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>PIPEX downstream report</title><style>body{font:16px system-ui;max-width:1200px;margin:40px auto;padding:20px;color:#183238}img{width:100%;margin:20px 0}table{border-collapse:collapse}th,td{padding:7px;border:1px solid #ddd}li{margin:9px 0}</style><h1>PIPEX downstream analysis</h1>',
        f"<p>{len(cells):,} / {len(qc):,} cells retained · {len(c['fields'])} fields · {summary['samples']} samples · {summary['observed_clusters']} exploratory clusters</p>",
        "<h2>Methods and interpretation</h2><ul>"
        + "".join("<li>" + html.escape(s) + "</li>" for s in notes)
        + "</ul>",
        "<h2>Cell QC</h2>",
        qc_summary.to_html(index=False),
        "<h2>Spatial module availability</h2>",
        pd.DataFrame(spatial_status).to_html(index=False),
        "<h2>Results</h2>",
    ]
    parts.extend(f'<img src="{name}" alt="{name}">' for name in figs)
    parts.append(
        "<h2>Data and reproducibility</h2><ul>"
        + "".join(
            f'<li><a href="{p.name}">{p.name}</a></li>'
            for p in sorted(out.iterdir())
            if p.suffix in {".csv", ".json", ".npz"}
        )
        + "</ul></html>"
    )
    (out / "report.html").write_text("".join(parts), encoding="utf-8")
    if any(digest(p) != sha for p, sha in source_hashes.items()):
        raise ValueError("Input changed during analysis; output must not be used.")
    manifest = {
        "inputs_sha256": source_hashes,
        "python": platform.python_version(),
        "versions": {
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "sklearn": sklearn.__version__,
            "scipy": scipy.__version__,
        },
        "source_sha256": digest(__file__),
        "spatial_source_sha256": digest(spatial.__file__),
        "outputs_sha256": {p.name: digest(p) for p in out.iterdir() if p.is_file()},
    }
    if c["spatial"]["niches"]:
        from . import niche

        manifest["niche_source_sha256"] = digest(niche.__file__)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return summary


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--status")
    a = p.parse_args()

    def status(value, **kw):
        if a.status:
            path = Path(a.status)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps({"status": value, **kw}), encoding="utf-8")
            tmp.replace(path)

    try:
        status("RUNNING")
        result = run(json.loads(Path(a.config).read_text(encoding="utf-8")), a.output)
        status("COMPLETED", summary=result)
    except Exception as e:
        status("FAILED", error=str(e))
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
