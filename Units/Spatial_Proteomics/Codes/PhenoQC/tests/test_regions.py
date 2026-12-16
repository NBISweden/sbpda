import numpy as np, pytest
from fastapi.testclient import TestClient
from phenocycler_qc.common import normalized_config, atomic_json, read_json
from phenocycler_qc.pipeline import tile_fields, region_rects
from phenocycler_qc.web import create_app
from phenocycler_qc import pipeline
from test_pipeline import fixture_image


def test_tiles_cover_region_exactly_or_with_full_fields():
    mask = np.ones((100, 100), bool)
    g = [{"id": "ROI1", "label": "ROI1", "x": 100, "y": 50, "width": 300, "height": 130}]
    clipped = tile_fields(mask, 1000, 1000, g, 128, 0.05)
    assert sum(r["width"] * r["height"] for r in clipped) == 300 * 130
    assert {r["group"] for r in clipped} == {"ROI1"} and clipped[0]["id"] == "ROI1-001"
    full = tile_fields(mask, 1000, 1000, g, 128, 0.05, full_size=True)
    assert (
        all(r["width"] == r["height"] == 128 for r in full) and len(full) == 2
    )  # third field would be centred outside the region
    empty = np.zeros((100, 100), bool)
    assert tile_fields(empty, 1000, 1000, g, 128, 0.05) == []


def test_drawn_rois_validated_and_clipped(tmp_path):
    f = tmp_path / "s.tif"
    fixture_image(f)
    with pytest.raises(ValueError, match="Draw 1–30"):
        normalized_config({"input": str(f), "roi_mode": "drawn", "drawn_rois": []})
    with pytest.raises(ValueError, match="at least 64"):
        normalized_config(
            {
                "input": str(f),
                "roi_mode": "drawn",
                "drawn_rois": [{"x": 0, "y": 0, "width": 10, "height": 100}],
            }
        )
    c = normalized_config(
        {
            "input": str(f),
            "roi_mode": "drawn",
            "drawn_rois": [{"x": 400, "y": 0, "width": 300, "height": 100}],
        }
    )
    assert c["drawn_rois"][0]["id"] == "ROI1"
    assert region_rects(c, 512, 512)[0]["width"] == 112  # clipped to the image


@pytest.mark.parametrize("mode", ["drawn", "whole"])
def test_image_qc_on_regions(tmp_path, mode):
    f = tmp_path / "s.tif"
    fixture_image(f)
    rois = [
        {"x": 150, "y": 150, "width": 100, "height": 100},
        {"x": 250, "y": 250, "width": 130, "height": 90},
    ]
    c = normalized_config(
        {"input": str(f), "roi_mode": mode, "drawn_rois": rois if mode == "drawn" else None, "roi_size": 64}
    )
    atomic_json(tmp_path / "c.json", c)
    out = tmp_path / "out"
    pipeline.inspect(tmp_path / "c.json", out)
    pipeline.overview(tmp_path / "c.json", out)
    reg = read_json(out / "regions.json")
    pipeline.metrics(tmp_path / "c.json", out)
    r = read_json(out / "result.json")
    if mode == "drawn":
        assert [g["id"] for g in reg["groups"]] == ["ROI1", "ROI2"] and len(reg["rois"]) == 4 + 4
        cd3 = r["channels"][1]["group_values"]
        assert [g["label"] for g in cd3] == ["ROI1", "ROI2"] and cd3[0]["tissue_pixels"] == 100 * 100
        assert cd3[0]["mean"] == 255.0
    else:
        assert reg["groups"][0]["label"] == "Whole image" and len(reg["rois"]) > 24  # lazy gallery path
        assert r["channels"][1]["group_values"][0]["tissue_pixels"] > 0.8 * np.pi * 180**2
    assert r["roi_mode"] == mode and not any("non-overlapping" in w for w in r["warnings"])
    pipeline.report(tmp_path / "c.json", out)


def test_preview_endpoint(tmp_path):
    f = tmp_path / "s.tif"
    fixture_image(f)
    client = TestClient(create_app(tmp_path, tmp_path / "runs"))
    p = client.get("/api/preview", params={"path": str(f)}).json()
    assert (p["width"], p["height"], p["channel"]) == (512, 512, "DAPI") and p["image"].startswith(
        "data:image/png"
    )
    assert (tmp_path / "runs" / ".previews").is_dir() and client.get("/api/runs").json() == []
    assert client.get("/api/preview", params={"path": "/etc/hosts"}).status_code == 400


def test_whole_image_grows_field_size_on_large_areas(tmp_path, monkeypatch):
    """A large whole slide needed thousands of 512-px fields and failed; fields now grow until the count fits."""
    f = tmp_path / "s.tif"
    fixture_image(f)
    monkeypatch.setattr(pipeline, "MAX_TILED_FIELDS", 10)
    c = normalized_config({"input": str(f), "roi_mode": "whole", "roi_size": 64})
    atomic_json(tmp_path / "c.json", c)
    out = tmp_path / "out"
    pipeline.inspect(tmp_path / "c.json", out)
    pipeline.overview(tmp_path / "c.json", out)
    reg = read_json(out / "regions.json")
    assert reg["field_size"] == 256 and len(reg["rois"]) <= 10
    assert sum(r["width"] * r["height"] for r in reg["rois"]) == 512 * 512  # still covers everything
