import json
from pathlib import Path
import numpy as np
import pandas as pd
import unittest
from tempfile import TemporaryDirectory
from phenocycler_qc.downstream import run, validate


def fixture(tmp_path):
    panel = tmp_path / "panel.csv"
    pd.DataFrame({"index": [0, 1, 2], "marker": ["DAPI", "CD3", "CD20"]}).to_csv(panel, index=False)
    fields = []
    for k in range(2):
        rng = np.random.default_rng(k)
        d = pd.DataFrame(
            {
                "cell_id": range(30),
                "x": np.arange(30) * 10,
                "y": rng.uniform(0, 2, 30),
                "size": 100,
                "CH000": 100,
                "CH001": np.r_[rng.uniform(1, 3, 15), rng.uniform(50, 60, 15)],
                "CH002": np.r_[rng.uniform(50, 60, 15), rng.uniform(1, 3, 15)],
            }
        )
        if k == 0:
            d.loc[0, "CH001"] = np.nan
        p = tmp_path / f"f{k}.csv"
        d.to_csv(p, index=False)
        fields.append({"sample": "sample", "field": f"F{k}", "csv": str(p)})
    return {"panel": str(panel), "fields": fields, "clusters": 2, "cofactor": 5}


def test_pipeline_and_field_isolation(tmp_path):
    c = fixture(tmp_path)
    o = tmp_path / "out"
    s = run(c, o)
    assert s["input_cells"] == 60 and s["retained_cells"] == 59
    assert s["markers"] == ["CD3", "CD20"]
    cells = pd.read_csv(o / "cells.csv")
    assert cells.uid.is_unique
    assert set(cells.cell_type) == {"Unannotated"}
    qc = pd.read_csv(o / "cell_qc.csv")
    assert (qc.reason == "nonfinite_marker").sum() == 1
    neighbors = pd.read_csv(o / "nearest_neighbors.csv")
    # Identical coordinate systems in two fields must never generate zero-distance cross-field edges.
    assert (neighbors.distance_coordinate_units >= 10).all()
    comp = pd.read_csv(o / "composition.csv")
    assert np.allclose(comp.groupby(["sample", "field"]).fraction.sum(), 1)
    c["annotations"] = {"C01": "Reviewed type"}
    run(c, tmp_path / "again")
    assert (cells.cluster == pd.read_csv(tmp_path / "again/cells.csv").cluster).all()
    with unittest.TestCase().assertRaises(FileExistsError):
        run(c, o)


def test_reject_ambiguous_inputs(tmp_path):
    c = fixture(tmp_path)
    c["fields"].append(c["fields"][0])
    with unittest.TestCase().assertRaisesRegex(ValueError, "Duplicate"):
        validate(c)
    c = fixture(tmp_path)
    c["markers"] = ["CH001"]
    with unittest.TestCase().assertRaisesRegex(ValueError, "Unknown"):
        validate(c)


def test_local_api(tmp_path):
    from phenocycler_qc.web import create_app
    from fastapi.testclient import TestClient

    app = create_app(tmp_path, tmp_path / "runs")
    client = TestClient(app)
    assert client.get("/downstream").status_code == 200
    assert client.get("/static/downstream.js").status_code == 200
    assert client.post("/api/downstream/runs", json={}).status_code == 403
    token = client.get("/api/config").json()["token"]
    assert (
        client.post(
            "/api/downstream/runs", headers={"x-qc-token": token}, json={"panel": "/outside/panel.csv"}
        ).status_code
        == 400
    )
    assert client.get("/api/downstream/runs/invalid/artifacts/report.html").status_code == 404
    import time

    config = fixture(tmp_path)
    config["annotations"] = {"C01": "Synthetic A", "C02": "Synthetic B"}
    config["spatial"] = {
        "niches": True,
        "niche_clusters": 2,
        "niche_min_neighbors": 1,
        "neighborhoods": True,
        "enrichment": True,
        "tumor_distance": True,
        "um_per_coordinate": 1,
        "radius_um": 20,
        "permutations": 99,
        "fields": [
            {
                "sample": "sample",
                "field": "F0",
                "bounds": [0, 0, 300, 3],
                "tumor_polygon": [[0, 0], [100, 0], [100, 3], [0, 3]],
            }
        ],
    }
    response = client.post("/api/downstream/runs", headers={"x-qc-token": token}, json=config)
    assert response.status_code == 201, response.text
    jid = response.json()["id"]
    for _ in range(100):
        result = client.get("/api/downstream/runs/" + jid).json()
        if result["status"] in {"COMPLETED", "FAILED"}:
            break
        time.sleep(0.2)
    assert result["status"] == "COMPLETED", result
    assert client.get(f"/api/downstream/runs/{jid}/artifacts/report.html").status_code == 200
    assert client.get(f"/api/downstream/runs/{jid}/download").status_code == 200
    assert client.get(f"/api/downstream/runs/{jid}/artifacts/spatial_enrichment.csv").status_code == 200
    assert client.get(f"/api/downstream/runs/{jid}/artifacts/tumor_boundary_distances.csv").status_code == 200
    assert client.get(f"/api/downstream/runs/{jid}/artifacts/niche_composition.png").status_code == 200
    import io, zipfile

    bundle = zipfile.ZipFile(io.BytesIO(client.get(f"/api/downstream/runs/{jid}/download").content))
    assert {"niche_cells.csv", "niche_coverage.csv", "niche_summary.json", "niche_model.npz"} <= set(
        bundle.namelist()
    )
    assert "niche_source_sha256" in json.loads(bundle.read("manifest.json"))
    assert "Cell niche analysis" in bundle.read("report.html").decode()
    assert "sp-niches" in client.get("/downstream").text


if __name__ == "__main__":
    for test in [test_pipeline_and_field_isolation, test_reject_ambiguous_inputs, test_local_api]:
        with TemporaryDirectory() as tmp:
            test(Path(tmp))
        print(test.__name__ + ": PASS")
