import time
import numpy as np, pytest
from fastapi.testclient import TestClient
from phenocycler_qc.cell_table import match, groups_for
from phenocycler_qc.web import create_app
from test_pipeline import fixture_image


def write_h5ad(path, n=1000, negative=False, coords=True, drop=None):
    import anndata, pandas as pd

    rng = np.random.default_rng(0)
    cd3 = np.where(rng.random(n) < 0.3, rng.normal(120, 10, n), rng.normal(6, 1, n)).clip(0)
    x = np.c_[rng.normal(80, 5, n).clip(0), cd3, rng.normal(3, 0.5, n).clip(0), rng.normal(5, 1, n).clip(0)]
    if negative:
        x = x - x.mean(axis=0)
    names = ["DAPI", "CD3: Cell: Mean", "GP100", "CD99"]
    keep = [i for i, v in enumerate(names) if v != drop]
    a = anndata.AnnData(x[:, keep], var=pd.DataFrame(index=[names[i] for i in keep]))
    if coords:
        a.obsm["spatial"] = np.c_[rng.uniform(0, 512, n), rng.uniform(0, 512, n)]
    a.write_h5ad(path)


def test_match_ignores_measurement_words():
    channels = [
        {"index": 0, "marker": "DAPI"},
        {"index": 1, "marker": "CD3"},
        {"index": 2, "marker": "Ki-67"},
    ]
    assert match(["DAPI", "CD3: Cell: Mean", "Ki67_intensity_mean"], channels) == {
        0: "DAPI",
        1: "CD3: Cell: Mean",
        2: "Ki67_intensity_mean",
    }


def test_groups_by_drawn_roi():
    coords = np.array([[10.0, 10.0], [300.0, 300.0], [20.0, 400.0]])
    g = groups_for(coords, [{"id": "ROI1", "label": "ROI1", "x": 0, "y": 0, "width": 100, "height": 100}])
    assert g[0][0] == "ROI1" and g[0][2].tolist() == [True, False, False]
    assert groups_for(None, [])[0][0] == "ALL"


def test_full_qc_with_anndata(tmp_path):
    f = tmp_path / "s.tif"
    fixture_image(f)
    write_h5ad(tmp_path / "cells.h5ad")
    write_h5ad(tmp_path / "scaled.h5ad", negative=True)
    client = TestClient(create_app(tmp_path, tmp_path / "runs"))
    h = {"X-QC-Token": client.get("/api/config").json()["token"]}
    body = {
        "analysis_type": "full",
        "input": str(f),
        "roi_count": 2,
        "roi_size": 128,
        "cell_table": str(tmp_path / "cells.h5ad"),
    }
    assert client.post("/api/runs", headers=h, json={**body, "cell_table": str(f)}).status_code == 400

    def finish(rid):
        deadline = time.time() + 120
        while time.time() < deadline and (j := client.get("/api/runs/" + rid).json())["status"] == "RUNNING":
            time.sleep(0.25)
        return j

    j = finish(client.post("/api/runs", headers=h, json=body).json()["id"])
    assert j["status"] == "COMPLETED" and j["cell_status"] == "COMPLETED", j.get("cell_error")
    cr = j["cell_result"]
    by = {c["marker"]: c for c in cr["channels"]}
    assert cr["source"] == "anndata" and cr["cell_count"] == 1000
    assert by["CD3"]["median_snr"] > 10 and by["CD3"]["table_column"] == "CD3: Cell: Mean"
    assert by["DAPI"]["reference_channel"] and by["DAPI"]["grade"] == "N/A"
    assert any("CD99" in w for w in cr["warnings"])
    assert by["GP100"]["status"] == "NOT ASSESSABLE" or by["GP100"]["table_column"] == "GP100"
    assert client.get(f"/api/runs/{j['id']}/artifacts/cell/report.html").status_code == 200
    j = finish(
        client.post(
            "/api/runs", headers=h, json={**body, "cell_table": str(tmp_path / "scaled.h5ad")}
        ).json()["id"]
    )
    assert (
        j["status"] == "COMPLETED" and j["cell_status"] == "FAILED" and "negative values" in j["cell_error"]
    )


def test_table_missing_image_channels(tmp_path):
    """Image channels without a table column must not break the pair screen."""
    import json
    from phenocycler_qc.cell_table import run
    from phenocycler_qc.reader import describe

    f = tmp_path / "s.tif"
    fixture_image(f)
    write_h5ad(tmp_path / "cells.h5ad", drop="GP100")
    out = tmp_path / "out"
    out.mkdir()
    m = describe(f)
    for ch, cyc in zip(m["channels"], [None, 1, 1]):
        ch["cycle"] = cyc  # CD3 and GP100 in one cycle: an eligible pair if both were in the table
    (out / "metadata.json").write_text(json.dumps(m))
    r = run({"cell_table": str(tmp_path / "cells.h5ad"), "sample": "x"}, out / "cell", out)
    by = {c["marker"]: c for c in r["channels"]}
    assert by["GP100"]["status"] == "NOT ASSESSABLE" and "not found" in by["GP100"]["reasons"][0]
    assert by["CD3"]["median_snr"] > 10


@pytest.mark.parametrize("scope", ["all", "rois"])
def test_table_scope_independent_of_image_area(tmp_path, scope):
    """Drawn ROIs set the image-QC area; with a table, cell SNR uses all cells unless asked for the ROIs."""
    import json
    from phenocycler_qc.cell_table import run
    from phenocycler_qc.common import normalized_config
    from phenocycler_qc.reader import describe

    f = tmp_path / "s.tif"
    fixture_image(f)
    write_h5ad(tmp_path / "cells.h5ad")
    rois = [{"x": 0, "y": 0, "width": 256, "height": 512}, {"x": 256, "y": 0, "width": 256, "height": 512}]
    c = normalized_config(
        {
            "analysis_type": "full",
            "input": str(f),
            "roi_mode": "drawn",
            "drawn_rois": rois,
            "cell_table": str(tmp_path / "cells.h5ad"),
            "cell_table_scope": scope,
        }
    )
    assert c["drawn_rois"] and c["cell"]["scope"] == scope
    out = tmp_path / "out"
    out.mkdir()
    (out / "metadata.json").write_text(json.dumps(describe(f)))
    r = run(c["cell"], out / "cell", out)
    if scope == "all":
        assert [g["id"] for g in r["roi_counts"]] == ["ALL"] and r["roi_counts"][0]["cells"] == 1000
        assert any("whole slide" in w for w in r["warnings"])
    else:
        assert [g["id"] for g in r["roi_counts"]] == ["ROI1", "ROI2"] and sum(
            g["cells"] for g in r["roi_counts"]
        ) == 1000


def test_top20_cells_definition():
    """top-20-cells definition: 20 brightest cells / dimmest 10%, no floor, ~0 bottom -> capped 1e6."""
    from phenocycler_qc.cell_snr import measure
    from phenocycler_qc.common import normalized_config

    x = np.r_[np.full(900, 0.5), np.full(80, 10.0), np.full(20, 100.0)]
    r = measure(x, floor=0.0, method="top20cells")
    assert r["top_n"] == 20 and r["top_mean"] == 100.0 and r["snr"] == 200.0  # divided directly
    assert measure(x, floor=1.0)["top_n"] == 200  # default: top 20 %
    z = measure(np.r_[np.zeros(900), np.full(100, 50.0)], floor=0.0, method="top20cells")
    assert z["snr"] is None and z["infinite"] and z["grade"] == "Good" and "∞" in z["denominator_note"]
    empty = measure(np.zeros(1000), floor=0.0, method="top20cells")
    assert empty["snr"] is None and not empty["infinite"]


def test_top20_cells_config_disables_floor(tmp_path):
    from phenocycler_qc.common import normalized_config

    f = tmp_path / "s.tif"
    fixture_image(f)
    write_h5ad(tmp_path / "cells.h5ad")
    c = normalized_config(
        {
            "analysis_type": "full",
            "input": str(f),
            "cell_table": str(tmp_path / "cells.h5ad"),
            "snr_method": "top20cells",
            "snr_denominator_floor": 1,
        }
    )
    assert c["cell"]["snr_method"] == "top20cells" and c["cell"]["snr_denominator_floor"] == 0.0
    with pytest.raises(ValueError, match="Unknown cell SNR"):
        normalized_config(
            {
                "analysis_type": "full",
                "input": str(f),
                "cell_table": str(tmp_path / "cells.h5ad"),
                "snr_method": "max",
            }
        )


def test_infinite_ratio_through_table_results(tmp_path):
    """A marker whose dimmest 10 % of cells are all 0 is ∞ in results, heatmap and report (JSON-safe)."""
    import json, anndata, pandas as pd
    from phenocycler_qc.cell_table import run
    from phenocycler_qc.reader import describe

    f = tmp_path / "s.tif"
    fixture_image(f)
    rng = np.random.default_rng(1)
    gp100 = np.r_[np.zeros(900), rng.uniform(5, 50, 100)]  # dimmest 10 % exactly 0
    x = np.c_[rng.normal(80, 5, 1000).clip(0), rng.uniform(1, 100, 1000), gp100]
    anndata.AnnData(x, var=pd.DataFrame(index=["DAPI", "CD3", "GP100"])).write_h5ad(tmp_path / "c.h5ad")
    out = tmp_path / "out"
    out.mkdir()
    (out / "metadata.json").write_text(json.dumps(describe(f)))
    r = run(
        {
            "cell_table": str(tmp_path / "c.h5ad"),
            "sample": "x",
            "snr_method": "top20cells",
            "snr_denominator_floor": 0.0,
        },
        out / "cell",
        out,
    )
    gp = next(c for c in r["channels"] if c["marker"] == "GP100")
    assert (
        gp["median_snr"] is None
        and gp["median_infinite"]
        and gp["status"] == "PASS"
        and gp["grade"] == "Good"
    )
    json.loads((out / "cell" / "result.json").read_text())  # strict JSON, no Infinity token
    assert "∞" in (out / "cell" / "report.html").read_text(encoding="utf-8")
    assert (out / "cell" / "all_channels.png").stat().st_size > 0
