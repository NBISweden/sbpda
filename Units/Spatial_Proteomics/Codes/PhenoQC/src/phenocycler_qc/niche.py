"""Exploratory clustering of field-restricted, annotated radius neighborhoods."""

from pathlib import Path
import json
import numpy as np
import pandas as pd

METHOD = (
    "MiniBatchKMeans on unscaled neighbor cell-type fractions, excluding self and "
    "unannotated neighbors. Joint model across fields with equal total fitting weight "
    "per eligible field. Fixed seed, n_init=10, reassignment_ratio=0. "
    "Niche IDs and optional reviewed names apply only to this exact run. "
    "Fractions describe eligible cell neighborhoods, not tissue area. "
    "Missing bounds leave edge effects unknown. No interaction or group inference. "
    "Analyze comparable tissues together and check sensitivity to radius and cluster count."
)


def analyze(cells, neighborhoods, c, out):
    from sklearn.cluster import MiniBatchKMeans
    import matplotlib.pyplot as plt

    out = Path(out)
    s = c["spatial"]
    k = s["niche_clusters"]
    figures = []
    statuses = []
    keys = ["uid", "sample", "field"]
    base = cells[keys + ["cell_type", "x", "y"]].copy()
    if base.uid.duplicated().any():
        raise ValueError("Niche analysis requires unique cell UIDs.")
    columns = sorted(x for x in neighborhoods.columns if x.startswith("fraction:"))
    keep = keys + ["total_annotated_neighbors", "edge_status"] + columns
    if len(neighborhoods):
        base = base.merge(neighborhoods[keep], on=keys, how="left", validate="one_to_one")
    else:
        base["total_annotated_neighbors"] = np.nan
        base["edge_status"] = "unknown"
    base["edge_status"] = base.edge_status.fillna("unknown")
    base["niche"] = ""
    base["reviewed_niche_label"] = ""
    base["niche_status"] = "ELIGIBLE"
    valid = np.isfinite(base[["x", "y"]].to_numpy()).all(axis=1)
    annotated = base.cell_type.notna() & ~base.cell_type.isin(["", "Unannotated"])
    base.loc[~valid, "niche_status"] = "MISSING_COORDINATES"
    base.loc[valid & ~annotated, "niche_status"] = "UNANNOTATED"
    eligible = valid & annotated
    low = base.total_annotated_neighbors.fillna(0) < s["niche_min_neighbors"]
    base.loc[eligible & low, "niche_status"] = "INSUFFICIENT_NEIGHBORS"
    if s["niche_exclude_edges"]:
        base.loc[eligible & ~low & (base.edge_status != "interior"), "niche_status"] = (
            "EDGE_OR_UNKNOWN_BOUNDS"
        )
    eligible = base.niche_status.eq("ELIGIBLE")
    x = base.loc[eligible, columns].to_numpy(dtype=float)
    failure = None
    if not len(x):
        failure = "No eligible annotated neighborhoods"
    elif not columns or not np.isfinite(x).all() or not np.allclose(x.sum(axis=1), 1):
        raise ValueError("Niche fractions must be finite and sum to one for each eligible cell.")
    elif len(x) < k or len(np.unique(x, axis=0)) < k:
        failure = "Fewer eligible cells or distinct composition profiles than requested niches"
    details = {
        "method": METHOD,
        "requested_clusters": k,
        "eligible_cells": int(eligible.sum()),
        "radius_um": s["radius_um"],
        "min_neighbors": s["niche_min_neighbors"],
        "exclude_edges": s["niche_exclude_edges"],
        "seed": c.get("seed", 42),
        "features": columns,
        "reviewed_labels": s["niche_annotations"],
    }
    if failure is None:
        fitting = base.loc[eligible]
        sizes = fitting.groupby(["sample", "field"]).uid.transform("size").to_numpy()
        weights = 1 / sizes
        weights *= len(weights) / weights.sum()
        model = MiniBatchKMeans(
            n_clusters=k,
            random_state=c.get("seed", 42),
            n_init=10,
            batch_size=min(4096, len(x)),
            reassignment_ratio=0,
        )
        # Ensure small fields are represented in initialization as well as in fitting.
        from threadpoolctl import threadpool_limits

        with threadpool_limits(limits=2):
            model.fit(x, sample_weight=weights)
            labels = model.predict(x)
        if len(np.unique(labels)) != k:
            failure = "Fitted model has fewer occupied niches than requested; reduce niche count"
        else:
            order = sorted(range(k), key=lambda j: tuple(model.cluster_centers_[j]))
            names = {j: f"N{i + 1:02d}" for i, j in enumerate(order)}
            base.loc[eligible, "niche"] = [names[int(j)] for j in labels]
            base.loc[eligible, "niche_status"] = "ASSIGNED"
            base.loc[eligible, "reviewed_niche_label"] = (
                base.loc[eligible, "niche"].map(s["niche_annotations"]).fillna("Unreviewed")
            )
            centers = pd.DataFrame(model.cluster_centers_[order], columns=columns)
            centers.insert(0, "niche", [f"N{i + 1:02d}" for i in range(k)])
            centers.to_csv(out / "niche_model_centers.csv", index=False)
            np.savez_compressed(
                out / "niche_model.npz", centers=model.cluster_centers_[order], features=np.array(columns)
            )
            profiles = base.loc[eligible].groupby("niche")[columns].mean()
            profiles.to_csv(out / "niche_composition.csv")
            fig, ax = plt.subplots(figsize=(max(6, len(columns) * 0.65), max(4, k * 0.45)))
            im = ax.imshow(profiles.to_numpy(), vmin=0, vmax=1, cmap="viridis")
            ax.set_xticks(range(len(columns)), [x[9:] for x in columns], rotation=50, ha="right")
            ax.set_yticks(range(k), profiles.index)
            ax.set(
                xlabel="Neighbor cell type",
                ylabel="Candidate niche",
                title="Mean neighborhood composition\nDescriptive cell-weighted means of assigned neighborhoods",
            )
            fig.colorbar(im, ax=ax, label="Mean fraction")
            fig.tight_layout()
            fig.savefig(out / "niche_composition.png", dpi=150)
            plt.close(fig)
            figures.append("niche_composition.png")
            details["observed_clusters"] = k
    if failure:
        base.loc[eligible, "niche_status"] = "NOT_ASSESSABLE"
        details["reason"] = failure
        details["status"] = "NOT_ASSESSABLE"
    else:
        details["status"] = "COMPLETED"
    field_rows = []
    coverage = []
    allnames = [f"N{i + 1:02d}" for i in range(k)] if failure is None else []
    for n, ((sample, field), d) in enumerate(base.groupby(["sample", "field"], sort=False)):
        assigned = d.niche_status.eq("ASSIGNED")
        num = int(assigned.sum())
        counts = d.niche_status.value_counts().to_dict()
        coverage.append(
            dict(
                sample=sample,
                field=field,
                retained_cells=len(d),
                assigned_cells=num,
                unassigned_cells=len(d) - num,
                unknown_edge_cells=int(d.edge_status.eq("unknown").sum()),
                **{"status_" + a: int(b) for a, b in counts.items()},
            )
        )
        statuses.append(
            dict(
                sample=sample,
                field=field,
                module="niches",
                status="COMPLETED" if num else "NOT_ASSESSABLE",
                reason=METHOD if num else (failure or "No eligible neighborhoods in this field"),
                assigned_cells=num,
                unassigned_cells=len(d) - num,
            )
        )
        for name in allnames:
            count = int(d.niche.eq(name).sum())
            field_rows.append(
                dict(
                    sample=sample,
                    field=field,
                    niche=name,
                    cells=count,
                    assigned_cells=num,
                    fraction_of_assigned=count / num if num else np.nan,
                    retained_cells=len(d),
                    fraction_of_retained=count / len(d),
                )
            )
        if num:
            fig, ax = plt.subplots(figsize=(7, 6))
            v = np.isfinite(d[["x", "y"]]).all(axis=1)
            scale = s["um_per_coordinate"]
            ax.scatter(
                d.loc[v & ~assigned, "x"] * scale,
                d.loc[v & ~assigned, "y"] * scale,
                c="#cccccc",
                s=4,
                label="Unassigned",
            )
            cmap = plt.get_cmap("tab20", max(k, 2))
            for j, name in enumerate(allnames):
                a = d.loc[d.niche.eq(name)]
                if len(a):
                    ax.scatter(a.x * scale, a.y * scale, c=[cmap(j)], s=5, label=name)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set(
                xlabel="x (µm)",
                ylabel="y (µm)",
                title=f"{sample} / {field}\nCandidate niches, radius {s['radius_um']:g} µm",
            )
            ax.legend(markerscale=2, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
            fig.tight_layout()
            name = f"niche_map_{n + 1:03d}.png"
            fig.savefig(out / name, dpi=150, bbox_inches="tight")
            plt.close(fig)
            figures.append(name)
    base.to_csv(out / "niche_cells.csv", index=False)
    pd.DataFrame(coverage).fillna(0).to_csv(out / "niche_coverage.csv", index=False)
    pd.DataFrame(
        field_rows,
        columns=[
            "sample",
            "field",
            "niche",
            "cells",
            "assigned_cells",
            "fraction_of_assigned",
            "retained_cells",
            "fraction_of_retained",
        ],
    ).to_csv(out / "niche_field_composition.csv", index=False)
    (out / "niche_summary.json").write_text(json.dumps(details, indent=2), encoding="utf-8")
    return statuses, figures
