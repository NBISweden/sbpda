"""Field-restricted, annotation-dependent spatial analysis; no inferred tumor masks."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def polygon(value):
    p = np.asarray(value, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or len(p) > 2000 or not np.isfinite(p).all():
        raise ValueError("Tumor polygon requires 3–2000 finite [x,y] vertices.")
    if np.array_equal(p[0], p[-1]):
        p = p[:-1]
    if len(p) < 3 or len(np.unique(p, axis=0)) != len(p):
        raise ValueError("Polygon vertices must be distinct.")

    def cross(a, b, c):
        u = b - a
        v = c - a
        return u[0] * v[1] - u[1] * v[0]

    def intersects(a, b, c, d):
        if np.any(
            np.maximum(np.minimum(a, b), np.minimum(c, d)) > np.minimum(np.maximum(a, b), np.maximum(c, d))
        ):
            return False
        return cross(a, b, c) * cross(a, b, d) <= 0 and cross(c, d, a) * cross(c, d, b) <= 0

    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if j == i + 1 or (i == 0 and j == len(p) - 1):
                continue
            if intersects(p[i], p[(i + 1) % len(p)], p[j], p[(j + 1) % len(p)]):
                raise ValueError("Tumor polygon must be simple, without crossings or holes.")
    area = abs(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - p[:, 1] * np.roll(p[:, 0], -1))) / 2
    if area <= 1e-10:
        raise ValueError("Tumor polygon has zero area.")
    return p


def validate_spatial(c):
    s = dict(c.get("spatial") or {})
    for k in ["neighborhoods", "enrichment", "tumor_distance", "niches"]:
        s.setdefault(k, False)
        if not isinstance(s[k], bool):
            raise ValueError(f"Spatial {k} must be boolean.")
    s.setdefault("niche_clusters", 5)
    s.setdefault("niche_min_neighbors", 5)
    s.setdefault("niche_exclude_edges", False)
    s.setdefault("niche_annotations", {})
    for key, lo, hi in [("niche_clusters", 2, 50), ("niche_min_neighbors", 1, 10000)]:
        if type(s[key]) is not int or not lo <= s[key] <= hi:
            raise ValueError(f"{key} must be an integer from {lo} to {hi}.")
    if not isinstance(s["niche_exclude_edges"], bool):
        raise ValueError("niche_exclude_edges must be boolean.")
    allowed = {f"N{i + 1:02d}" for i in range(s["niche_clusters"])}
    if not isinstance(s["niche_annotations"], dict) or any(
        k not in allowed or not isinstance(v, str) or not v.strip() for k, v in s["niche_annotations"].items()
    ):
        raise ValueError("Niche annotations must map configured N01-style IDs to nonempty reviewed labels.")
    s.setdefault("radius_um", 30.0)
    s.setdefault("um_per_coordinate", None)
    s.setdefault("permutations", 199)
    s.setdefault("fields", [])
    if any(s[k] for k in ["neighborhoods", "enrichment", "tumor_distance", "niches"]):
        if (
            s["um_per_coordinate"] is None
            or not np.isfinite(s["um_per_coordinate"])
            or s["um_per_coordinate"] <= 0
        ):
            raise ValueError(
                "Spatial modules require confirmed micrometers per coordinate unit (1 for coordinates already in µm)."
            )
        if not np.isfinite(s["radius_um"]) or s["radius_um"] <= 0:
            raise ValueError("Spatial radius must be positive and finite.")
        if not isinstance(s["permutations"], int) or not 99 <= s["permutations"] <= 9999:
            raise ValueError("Permutations must be an integer from 99 to 9999.")
    known = {(f["sample"], f["field"]) for f in c["fields"]}
    seen = set()
    for f in s["fields"]:
        key = (f["sample"], f["field"])
        if key not in known or key in seen:
            raise ValueError("Spatial field metadata must reference unique manifest sample/field pairs.")
        seen.add(key)
        if f.get("bounds") is not None:
            b = np.asarray(f["bounds"], dtype=float)
            if b.shape != (4,) or not np.isfinite(b).all() or b[2] <= b[0] or b[3] <= b[1]:
                raise ValueError("Field bounds must be [xmin,ymin,xmax,ymax].")
        if f.get("tumor_polygon") is not None:
            polygon(f["tumor_polygon"])
    c["spatial"] = s
    return c


def signed_distance(xy, p):
    from matplotlib.path import Path as MPath

    xy = np.asarray(xy, dtype=float)
    p = polygon(p)
    distance = np.full(len(xy), np.inf)
    for a, b in zip(p, np.roll(p, -1, axis=0)):
        v = b - a
        t = np.clip(((xy - a) @ v) / (v @ v), 0, 1)
        distance = np.minimum(distance, np.linalg.norm(xy - (a + t[:, None] * v), axis=1))
    inside = MPath(np.vstack([p, p[0]])).contains_points(xy)
    return np.where(inside, -distance, distance)


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    q = np.empty(len(p))
    q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def pair_counts(labels, edges, k):
    a = labels[edges[:, 0]]
    b = labels[edges[:, 1]]
    return np.bincount(np.minimum(a, b) * k + np.maximum(a, b), minlength=k * k).reshape(k, k)


def analyze(cells, c, out):
    import matplotlib.pyplot as plt

    s = c["spatial"]
    out = Path(out)
    statuses = []
    figures = []
    neighbors = []
    enrichment = []
    distances = []
    metadata = {(f["sample"], f["field"]): f for f in s["fields"]}
    rng = np.random.default_rng(c.get("seed", 42))

    def status(sample, field, module, state, reason, **kw):
        statuses.append(dict(sample=sample, field=field, module=module, status=state, reason=reason, **kw))

    for n, ((sample, field), allcells) in enumerate(cells.groupby(["sample", "field"], sort=False)):
        meta = metadata.get((sample, field), {})
        valid = np.isfinite(allcells[["x", "y"]].to_numpy()).all(axis=1)
        v = allcells.loc[valid].copy()
        scale = s["um_per_coordinate"]
        radius = s["radius_um"]
        if not any(s[k] for k in ["neighborhoods", "enrichment", "tumor_distance", "niches"]):
            for module in ["neighborhoods", "enrichment", "tumor_distance", "niches"]:
                status(sample, field, module, "DISABLED", "Not selected")
            continue
        xy = v[["x", "y"]].to_numpy() * scale
        bounds = meta.get("bounds")
        edge = np.full(len(v), "unknown", dtype=object)
        if bounds is not None:
            x0, y0, x1, y1 = np.asarray(bounds) * scale
            if ((xy[:, 0] < x0) | (xy[:, 0] > x1) | (xy[:, 1] < y0) | (xy[:, 1] > y1)).any():
                raise ValueError(f"{sample}/{field}: coordinates fall outside supplied bounds.")
            margin = np.minimum.reduce([xy[:, 0] - x0, x1 - xy[:, 0], xy[:, 1] - y0, y1 - xy[:, 1]])
            edge = np.where(margin < radius, "within_radius_of_field_edge", "interior")
        annotated = v.cell_type.notna() & ~v.cell_type.isin(["", "Unannotated"])
        a = v.loc[annotated]
        axy = a[["x", "y"]].to_numpy() * scale
        types = sorted(a.cell_type.unique())
        k = len(types)
        labels = pd.Categorical(a.cell_type, categories=types).codes.astype(int)
        edges = None
        if (s["neighborhoods"] or s["enrichment"] or s["niches"]) and len(a):
            tree = cKDTree(axy)
            edge_count = (tree.count_neighbors(tree, radius) - len(a)) // 2
            if edge_count > 2000000:
                raise ValueError(
                    f"{sample}/{field}: radius graph exceeds 2 million edges; reduce radius or field size."
                )
            if len(a) * max(1, k) > 10000000:
                raise ValueError(
                    "Neighborhood table is too large; reduce field size or annotation categories."
                )
            edges = tree.query_pairs(radius, output_type="ndarray")
        common = dict(
            valid_coordinates=len(v),
            excluded_coordinates=int((~valid).sum()),
            annotated_cells=len(a),
            unannotated_cells=int((~annotated).sum()),
            edge_control="flag_only" if bounds is not None else "unknown_bounds",
        )
        for module in ["neighborhoods", "enrichment"]:
            if not s[module] and not (module == "neighborhoods" and s["niches"]):
                status(sample, field, module, "DISABLED", "Not selected")
                continue
            if not len(a):
                status(
                    sample,
                    field,
                    module,
                    "NOT_ASSESSABLE",
                    "No annotated cells with finite coordinates",
                    **common,
                )
                continue
            if module == "neighborhoods":
                counts = np.zeros((len(a), k), dtype=int)
                if len(edges):
                    np.add.at(counts, (edges[:, 0], labels[edges[:, 1]]), 1)
                    np.add.at(counts, (edges[:, 1], labels[edges[:, 0]]), 1)
                totals = counts.sum(axis=1)
                table = a[["uid", "sample", "field", "cell_type"]].copy()
                table["radius_um"] = radius
                table["total_annotated_neighbors"] = totals
                table["edge_status"] = edge[annotated.to_numpy()]
                for j, t in enumerate(types):
                    table["count:" + t] = counts[:, j]
                    table["fraction:" + t] = np.divide(
                        counts[:, j], totals, out=np.full(len(a), np.nan), where=totals > 0
                    )
                neighbors.append(table)
                avg = (
                    pd.DataFrame(
                        np.divide(
                            counts,
                            totals[:, None],
                            out=np.full(counts.shape, np.nan),
                            where=totals[:, None] > 0,
                        ),
                        columns=types,
                    )
                    .groupby(a.cell_type.to_numpy())
                    .mean()
                )
                fig, ax = plt.subplots(figsize=(max(6, k * 0.6), max(4, k * 0.5)))
                im = ax.imshow(avg.to_numpy(), vmin=0, vmax=1, cmap="viridis")
                ax.set_xticks(range(k), types, rotation=60, ha="right")
                ax.set_yticks(range(len(avg)), avg.index)
                ax.set_title(f"{sample} / {field}\nMean neighbor composition ≤ {radius:g} µm")
                ax.set_xlabel("Neighbor cell type")
                ax.set_ylabel("Central cell type")
                fig.colorbar(im, ax=ax, label="Mean per-cell fraction; isolated cells omitted")
                name = f"neighborhood_{n + 1:03d}.png"
                fig.savefig(out / name, dpi=150, bbox_inches="tight")
                plt.close(fig)
                figures.append(name)
                status(
                    sample,
                    field,
                    module,
                    "COMPLETED",
                    "Self excluded; unannotated cells excluded from centers and neighbors; isolated fractions are NA",
                    **common,
                )
            else:
                if k < 2 or len(edges) == 0:
                    status(
                        sample,
                        field,
                        module,
                        "NOT_ASSESSABLE",
                        "Requires ≥2 annotated types and at least one radius edge",
                        **common,
                    )
                    continue
                observed = pair_counts(labels, edges, k)
                ij = np.triu_indices(k)
                obs = observed[ij]
                null = np.empty((s["permutations"], len(obs)))
                for b in range(s["permutations"]):
                    null[b] = pair_counts(rng.permutation(labels), edges, k)[ij]
                mean = null.mean(axis=0)
                sd = null.std(axis=0, ddof=1)
                z = np.divide(obs - mean, sd, out=np.full(len(obs), np.nan), where=sd > 0)
                p = np.minimum(
                    1,
                    2
                    * np.minimum(
                        (1 + (null >= obs).sum(axis=0)) / (len(null) + 1),
                        (1 + (null <= obs).sum(axis=0)) / (len(null) + 1),
                    ),
                )
                p[sd == 0] = 1
                q = bh(p)
                matrix = np.full((k, k), np.nan)
                for j, (u, w) in enumerate(zip(*ij)):
                    matrix[u, w] = matrix[w, u] = z[j]
                    enrichment.append(
                        dict(
                            sample=sample,
                            field=field,
                            type_a=types[u],
                            type_b=types[w],
                            radius_um=radius,
                            observed_edges=int(obs[j]),
                            null_mean=mean[j],
                            null_sd=sd[j],
                            z_score=z[j],
                            log2_observed_expected_pseudocount_0_5=np.log2((obs[j] + 0.5) / (mean[j] + 0.5)),
                            p_two_sided=p[j],
                            q_bh_within_field=q[j],
                            permutations=len(null),
                            status="ZERO_NULL_VARIANCE" if sd[j] == 0 else "ASSESSABLE",
                        )
                    )
                fig, ax = plt.subplots(figsize=(max(6, k * 0.6), max(4, k * 0.5)))
                im = ax.imshow(matrix, cmap="RdBu_r", vmin=-5, vmax=5)
                ax.set_xticks(range(k), types, rotation=60, ha="right")
                ax.set_yticks(range(k), types)
                ax.set_title(f"{sample} / {field}\nRadius-neighbor enrichment ≤ {radius:g} µm")
                fig.colorbar(im, ax=ax, label="Permutation z-score (color clipped ±5; NA = gray)")
                im.cmap.set_bad("#ddd")
                name = f"enrichment_{n + 1:03d}.png"
                fig.savefig(out / name, dpi=150, bbox_inches="tight")
                plt.close(fig)
                figures.append(name)
                status(
                    sample,
                    field,
                    module,
                    "COMPLETED",
                    "Undirected edges counted once; type labels permuted only within this field; BH across unique pairs in this field",
                    **common,
                )
        if not s["tumor_distance"]:
            status(sample, field, "tumor_distance", "DISABLED", "Not selected")
            continue
        if not len(v) or meta.get("tumor_polygon") is None:
            status(
                sample,
                field,
                "tumor_distance",
                "NOT_ASSESSABLE",
                "Requires finite coordinates and a reviewed tumor polygon",
                **common,
            )
            continue
        poly = polygon(meta["tumor_polygon"]) * scale
        dd = signed_distance(xy, poly)
        table = v[["uid", "sample", "field", "cell_type"]].copy()
        table["signed_distance_um"] = dd
        table["location"] = np.where(
            np.isclose(dd, 0, atol=1e-8), "boundary", np.where(dd < 0, "inside", "outside")
        )
        table["edge_status"] = edge
        distances.append(table)
        fig, axes = plt.subplots(1, 2, figsize=(12, 5))
        ax = axes[0]
        im = ax.scatter(
            xy[:, 0],
            xy[:, 1],
            c=dd,
            cmap="RdBu_r",
            vmin=-max(float(np.max(np.abs(dd))), 1e-8),
            vmax=max(float(np.max(np.abs(dd))), 1e-8),
            s=3,
        )
        closed = np.vstack([poly, poly[0]])
        ax.plot(closed[:, 0], closed[:, 1], color="black", lw=1)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set(xlabel="x (µm)", ylabel="y (µm)", title="Reviewed tumor region")
        fig.colorbar(im, ax=ax, label="Signed distance (µm)")
        axes[1].hist(dd, bins=40, color="#247b85")
        axes[1].axvline(0, color="black")
        axes[1].set(
            xlabel="Signed distance (µm): inside < 0; outside > 0",
            ylabel="Cells",
            title="All coordinate-valid cells",
        )
        fig.suptitle(f"{sample} / {field}")
        name = f"tumor_distance_{n + 1:03d}.png"
        fig.savefig(out / name, dpi=150, bbox_inches="tight")
        plt.close(fig)
        figures.append(name)
        status(
            sample,
            field,
            "tumor_distance",
            "COMPLETED",
            "Distances to supplied polygon; contour clipping is not corrected; no automatic tumor identity inference",
            **common,
        )
    combined = pd.DataFrame()
    if neighbors:
        combined = pd.concat(neighbors, ignore_index=True)
        for column in combined:
            if column.startswith("count:"):
                combined[column] = combined[column].fillna(0).astype(int)
            if column.startswith("fraction:"):
                mask = combined.total_annotated_neighbors > 0
                combined.loc[mask, column] = combined.loc[mask, column].fillna(0)
        combined.to_csv(out / "neighborhood_composition.csv", index=False)
    if s["niches"]:
        from . import niche

        ns, nf = niche.analyze(cells, combined, c, out)
        statuses.extend(ns)
        figures.extend(nf)
    elif any(s[k] for k in ["neighborhoods", "enrichment", "tumor_distance"]):
        for sample, field in cells.groupby(["sample", "field"]).groups:
            status(sample, field, "niches", "DISABLED", "Not selected")
    if enrichment:
        pd.DataFrame(enrichment).to_csv(out / "spatial_enrichment.csv", index=False)
    if distances:
        d = pd.concat(distances, ignore_index=True)
        d.to_csv(out / "tumor_boundary_distances.csv", index=False)
        d.groupby(["sample", "field", "cell_type", "location"]).agg(
            cells=("uid", "size"), median_signed_distance_um=("signed_distance_um", "median")
        ).reset_index().to_csv(out / "tumor_distance_summary.csv", index=False)
    pd.DataFrame(statuses).to_csv(out / "spatial_module_status.csv", index=False)
    (out / "spatial_summary.json").write_text(json.dumps(statuses, indent=2), encoding="utf-8")
    return statuses, figures
