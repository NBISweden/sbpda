import numpy as np, pytest
from fastapi.testclient import TestClient
from phenocycler_qc.cell_snr import measure, grade, validate_rois
from phenocycler_qc.web import create_app


def test_original_percent_metric_and_boundaries():
    x = np.arange(1, 1001, dtype=float)
    r = measure(x, floor=0.0)
    assert r["top_n"] == 200 and r["bottom_n"] == 100
    assert r["snr"] == pytest.approx(900.5 / (50.5 + 1e-6))
    assert [grade(x) for x in [2.999, 3, 9.999, 10, None]] == ["Warning", "Pass", "Pass", "Good", "N/A"]
    assert measure(np.zeros(300), floor=0.0)["snr"] is None
    assert measure(np.ones(199))["snr"] is None
    assert measure(np.ones(200))["grade"] == "Warning"
    with pytest.raises(ValueError):
        measure([np.nan] * 300)
    with pytest.raises(ValueError):
        measure([-1] * 300)


def test_denominator_floor():
    # 8-bit-like case: bottom cells at 0.01, top cells at 0.3 stored units (no real signal).
    x = np.r_[np.full(100, 0.01), np.full(700, 0.1), np.full(200, 0.3)]
    legacy, floored = measure(x, floor=0.0), measure(x, floor=1.0)
    assert legacy["snr"] == pytest.approx(0.3 / (0.01 + 1e-6)) and legacy["grade"] == "Good"
    assert floored["snr"] == pytest.approx(0.3) and floored["grade"] == "Warning"
    assert floored["denominator_floored"] and "no measurable signal" in floored["denominator_note"]
    assert floored["tool_regularized_capped_snr"] == pytest.approx(legacy["snr"])
    # Exactly-zero bottom is no longer N/A with a floor: the value is a lower bound.
    z = measure(np.r_[np.zeros(100), np.full(900, 50.0)], floor=1.0)
    assert z["snr"] == pytest.approx(50.0) and z["reason"] == ""
    # Denominators above the floor are unaffected.
    assert measure(np.arange(1, 1001, dtype=float), floor=1.0)["snr"] == pytest.approx(900.5 / 50.5)


def test_coordinate_validation():
    good = [{"y": 0, "x": 0}, {"y": 0, "x": 256}, {"y": 256, "x": 0}]
    assert len(validate_rois(good, 512, 512, 256)) == 3
    for bad in [[], [good[0]] * 3, [{"y": -1, "x": 0}, *good[1:]], [{"y": 400, "x": 0}, *good[1:]]]:
        with pytest.raises(ValueError):
            validate_rois(bad, 512, 512, 256)


def test_cell_api_validation(tmp_path):
    c = TestClient(create_app(tmp_path, tmp_path / "runs"))
    h = {"X-QC-Token": c.get("/api/config").json()["token"]}
    for extra in [
        {"analysis_type": "shell"},
        {"analysis_type": "cell_snr", "nuclei_expansion": 99},
        {"analysis_type": "cell_snr", "snr_denominator_floor": -1},
        {"analysis_type": "cell_snr", "cell_rois": [{"y": 1.5, "x": 0}]},
    ]:
        assert (
            c.post("/api/runs", headers=h, json={"sample": "x", "input": "missing", **extra}).status_code
            == 422
        )
    assert "cell_snr" in c.get("/api/config").json()


@pytest.mark.parametrize("count", [1, 3, 4, 6, 24])
def test_configurable_field_count(tmp_path, monkeypatch, count):
    from phenocycler_qc.common import normalized_config
    import phenocycler_qc.cell_snr as cs

    monkeypatch.setattr(cs, "runtime_settings", lambda: {})
    image = tmp_path / "image.tif"
    image.touch()
    data = {"input": str(image), "analysis_type": "cell_snr", "roi_count": count, "roi_size": 64}
    rois = [{"y": 0, "x": 64 * i} for i in range(count)]
    assert len(validate_rois(rois, 64, 64 * count, 64, count)) == count
    assert normalized_config(data)["roi_count"] == count
    assert len(normalized_config({**data, "cell_rois": rois})["cell_rois"]) == count
    with pytest.raises(ValueError):
        normalized_config({**data, "cell_rois": rois + [{"y": 64, "x": 0}]})
    assert normalized_config({"input": str(image), "analysis_type": "cell_snr"})["roi_count"] == 6
    for invalid in [0, 25]:
        with pytest.raises(ValueError):
            normalized_config({**data, "roi_count": invalid})


@pytest.mark.parametrize("count", [1, 4, 6, 24])
def test_variable_field_metrics_and_report(tmp_path, monkeypatch, count):
    # Known labels/intensities isolate aggregation and rendering from model inference.
    import phenocycler_qc.cell_snr as cs
    from phenocycler_qc.common import atomic_json, read_json
    import pandas as pd, tifffile
    from types import SimpleNamespace

    monkeypatch.setattr(cs, "runtime_settings", lambda: {"python": "fixture", "model": "fixture"})
    monkeypatch.setattr(cs, "fingerprint", lambda c: "fixture")
    rois = validate_rois([{"y": 0, "x": 64 * i} for i in range(count)], 64, 64 * count, 64, count)
    c = {
        "sample": "Variable fields fixture",
        "roi_count": count,
        "nuclei_expansion": 5,
        "cell_runtime": cs.runtime_settings(),
    }
    config = tmp_path / "config.json"
    atomic_json(config, c)
    atomic_json(
        tmp_path / "metadata.json",
        {
            "dapi_index": 0,
            "ceiling": 65535,
            "pipex_packages": {},
            "channels": [{"index": 0, "marker": "DAPI"}, {"index": 1, "marker": "CD3"}],
        },
    )
    atomic_json(tmp_path / "regions.json", {"rois": rois, "tissue_fraction": 1})
    labels = np.repeat(np.repeat(np.arange(1, 257).reshape(16, 16), 4, axis=0), 4, axis=1)
    expected = []
    for i, r in enumerate(rois):
        dest = tmp_path / "rois" / r["id"]
        (dest / "analysis").mkdir(parents=True)
        values = np.arange(1, 257, dtype=np.uint16) + i * 10
        if i == count - 1 and count > 1:
            values[:] = 0
        expected.append(cs.measure(values, floor=0.0)["snr"])  # config has no floor: legacy behavior
        tifffile.imwrite(dest / "CH000.tif", values[labels - 1])
        tifffile.imwrite(dest / "CH001.tif", values[labels - 1])
        np.save(dest / "analysis/segmentation_data.npy", labels)
        pd.DataFrame({"cell_id": np.arange(1, 257), "CH000": values, "CH001": values}).to_csv(
            dest / "analysis/cell_data.csv", index=False
        )
    monkeypatch.setattr(cs.subprocess, "run", lambda *a, **k: SimpleNamespace(returncode=0))
    cs.metrics(config, tmp_path)
    result = read_json(tmp_path / "result.json")
    dapi, row = result["channels"]
    assert dapi["reference_channel"] and dapi["status"] == "NOT ASSESSABLE" and dapi["grade"] == "N/A"
    valid = [v for v in expected if v is not None]
    assert result["roi_count"] == count and len(row["roi_values"]) == count
    assert row["valid_rois"] == len(valid)
    assert row["median_snr"] == pytest.approx(np.median(valid))
    if count > 1:
        assert f"{count - 1}/{count} valid ROI" in row["reasons"][0]
    assert (tmp_path / "channel_montage.jpg").stat().st_size > 1000
    (tmp_path / "roi_map.png").write_bytes((tmp_path / "all_channels.png").read_bytes())
    cs.report(config, tmp_path)
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert f"across {count} native fields" in html
    assert f"{len(valid)}/{count}</td>" in html
    assert f"R{count:02d}" in html


@pytest.mark.parametrize("count", [4, 6, 24])
def test_automatic_field_count(tmp_path, monkeypatch, count):
    from test_pipeline import fixture_image
    import phenocycler_qc.cell_snr as cs
    from phenocycler_qc.reader import describe
    from phenocycler_qc.common import atomic_json, read_json

    image = tmp_path / "input.tif"
    fixture_image(image)
    import tifffile

    with tifffile.TiffFile(image) as tf:
        pages = [(p.asarray(), p.description) for p in tf.pages]
    with tifffile.TiffWriter(image) as tf:
        for a, description in pages:
            tf.write(
                np.repeat(np.repeat(a, 2, axis=0), 2, axis=1),
                photometric="minisblack",
                description=description,
                metadata=None,
            )
    config = tmp_path / "config.json"
    atomic_json(
        config,
        {
            "input": str(image),
            "sample": "Auto fixture",
            "roi_count": count,
            "roi_size": 64,
            "overview_max_pixels": 6000000,
        },
    )
    atomic_json(tmp_path / "metadata.json", describe(image))
    cs.overview(config, tmp_path)
    assert len(read_json(tmp_path / "regions.json")["rois"]) == count
    assert len(list((tmp_path / "rois").glob("R*/CH000.tif"))) == count
    # An underfilled selection (small cut-out) measures the fields that fit and records the shortfall,
    # which metrics turns into a warning; no field at all is an error.
    monkeypatch.setattr(cs, "choose_rois", lambda *args: [{"y": 0, "x": 0}])
    cs.overview(config, tmp_path)
    reg = read_json(tmp_path / "regions.json")
    assert len(reg["rois"]) == 1 and reg["requested_rois"] == count
    monkeypatch.setattr(cs, "choose_rois", lambda *args: [])
    with pytest.raises(ValueError, match="No tissue field"):
        cs.overview(config, tmp_path)


def test_empty_field_is_not_fatal(tmp_path, monkeypatch):
    import phenocycler_qc.cell_snr as cs
    from phenocycler_qc.common import atomic_json, read_json
    import pandas as pd, tifffile
    from types import SimpleNamespace

    monkeypatch.setattr(cs, "runtime_settings", lambda: {"python": "fixture", "model": "fixture"})
    monkeypatch.setattr(cs, "fingerprint", lambda c: "fixture")
    rois = validate_rois([{"y": 0, "x": 0}, {"y": 0, "x": 64}], 64, 128, 64, 2)
    c = {"sample": "empty field", "roi_count": 2, "nuclei_expansion": 5, "snr_denominator_floor": 1.0}
    c["cell_runtime"] = cs.runtime_settings()
    atomic_json(tmp_path / "config.json", c)
    channels = [{"index": 0, "marker": "DAPI", "original_marker": "DAPI"}, {"index": 1, "marker": "CD3"}]
    meta = {"dapi_index": 0, "ceiling": 4095, "pipex_packages": {}, "channels": channels}
    atomic_json(tmp_path / "metadata.json", meta)
    atomic_json(tmp_path / "regions.json", {"rois": rois, "tissue_fraction": 1})
    full = np.repeat(np.repeat(np.arange(1, 257).reshape(16, 16), 4, axis=0), 4, axis=1)
    for r, labels in zip(rois, [full, np.zeros((64, 64), int)]):
        dest = tmp_path / "rois" / r["id"]
        (dest / "analysis").mkdir(parents=True)
        ids = np.unique(labels[labels > 0])
        values = (ids * 3).astype(np.uint16)
        image = np.zeros((64, 64), np.uint16) + 34
        image[labels > 0] = values[labels[labels > 0] - 1]
        for ch in ("CH000", "CH001"):
            tifffile.imwrite(dest / f"{ch}.tif", image)
        np.save(dest / "analysis/segmentation_data.npy", labels)
        pd.DataFrame({"cell_id": ids, "CH000": values, "CH001": values}).to_csv(
            dest / "analysis/cell_data.csv", index=False
        )
    monkeypatch.setattr(cs.subprocess, "run", lambda *a, **k: SimpleNamespace(returncode=0))
    cs.metrics(tmp_path / "config.json", tmp_path)
    result = read_json(tmp_path / "result.json")
    assert [x["cells"] for x in result["roi_counts"]] == [256, 0]
    cd3 = result["channels"][1]
    assert cd3["valid_rois"] == 1 and cd3["roi_values"][1]["snr"] is None
    assert any("R02 has 0 segmented cells" in w for w in result["warnings"])


def test_cell_pair_screen():
    import pandas as pd
    from phenocycler_qc.cell_snr import cell_pair_screen

    rng = np.random.default_rng(0)
    a = rng.gamma(2, 50, 500)
    t = pd.DataFrame({"CH001": a, "CH002": a * 0.3 + rng.normal(0, 1, 500), "CH003": rng.gamma(2, 50, 500)})
    ch = [
        {"index": 1, "marker": "CD4", "dye": "ATTO550", "cycle": 1},
        {"index": 2, "marker": "CD8", "dye": "CY5", "cycle": 1},  # same cycle, tracks CD4 -> candidate
        {
            "index": 3,
            "marker": "CD20",
            "dye": "CY5",
            "cycle": 2,
        },  # adjacent cycle same dye as CD8, independent
    ]
    pairs, eligible, screen, eligible_r, null = cell_pair_screen(ch, [t], 0.8)
    assert eligible == 2 and [(p["marker_a"], p["marker_b"]) for p in pairs] == [("CD4", "CD8")]
    assert pairs[0]["correlation"] > 0.9 and pairs[0]["relation"] == "same-cycle cross-channel"
    assert screen["null_p99"] is None  # too few non-spilling pairs for a background level
    assert cell_pair_screen([dict(x, cycle=None) for x in ch], [t], 0.8)[:2] == ([], 0)


def test_background_pairs_are_not_screened():
    import pandas as pd
    from phenocycler_qc.cell_snr import cell_pair_screen

    rng = np.random.default_rng(1)
    af = rng.gamma(2, 50, 400)
    t = pd.DataFrame({"CH001": af, "CH002": af * 1.01, "CH003": rng.gamma(2, 50, 400)})
    ch = [
        {"index": 1, "marker": "TRITC", "dye": "TRITC", "cycle": 1, "signal_type": "Background"},
        {"index": 2, "marker": "TRITC (2)", "dye": "TRITC", "cycle": 2, "signal_type": "Background"},
        {"index": 3, "marker": "CD3", "dye": "TRITC", "cycle": 3, "signal_type": "Signal"},
    ]
    pairs, eligible, *_ = cell_pair_screen(ch, [t], 0.8)
    assert eligible == 1 and pairs == []  # only TRITC (2) / CD3 is compared; the identical AF pair is skipped


def test_nuclear_expansion_in_micrometres():
    from phenocycler_qc.cell_snr import expansion_px

    assert expansion_px({"nuclei_expansion_um": 2.5}, {"pixel_um": 0.5})[0] == 5  # PhenoCycler
    assert expansion_px({"nuclei_expansion_um": 2.5}, {"pixel_um": 0.28})[0] == 9  # COMET
    assert expansion_px({"nuclei_expansion": 5}, {"pixel_um": 0.28})[0] == 5  # explicit pixels kept
    px, how = expansion_px({"nuclei_expansion_um": 2.5}, {"pixel_um": None})
    assert px == 5 and "unknown" in how


def test_pipex_error_reports_the_exception(tmp_path):
    from phenocycler_qc.cell_snr import pipex_error

    log = tmp_path / "pipex.log"
    log.write_text(
        ">>> checking type of x\\pipex.log, not QPTIFF\n>>>  not a TIFF file b'>>> '\n"
        'Traceback (most recent call last):\n  File "big.py", line 186, in cover\n'
        "    assert 0 <= min_overlap+2*context < block_size <= size\nAssertionError\n"
    )
    msg = pipex_error(log)
    assert msg.startswith("AssertionError at `assert 0 <= min_overlap") and "not a TIFF" not in msg
