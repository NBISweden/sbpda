import json, os, subprocess, sys, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np, pytest, tifffile
from fastapi.testclient import TestClient
from phenocycler_qc.reader import describe, ImageReader
from phenocycler_qc.common import normalized_config, atomic_json, read_json
from phenocycler_qc.pipeline import channel_status, masks, choose_rois
from phenocycler_qc.web import create_app


def fixture_image(path):
    y, x = np.indices((512, 512))
    tissue = ((x - 250) ** 2 + (y - 250) ** 2) < 180**2
    rng = np.random.default_rng(43)
    dapi = np.where(tissue, rng.integers(30, 130, (512, 512)), 0).astype("uint8")
    strong = np.where(tissue, 255, 0).astype("uint8")
    weak = np.zeros((512, 512), dtype="uint8")
    a = np.array([dapi, strong, weak])
    with tifffile.TiffWriter(path) as t:
        for i, marker in enumerate(["DAPI", "CD3", "GP100"]):
            r = ET.Element("Image")
            ET.SubElement(r, "Biomarker").text = marker
            ET.SubElement(r, "Name").text = ["DAPI", "CY5", "ATTO550"][i]
            t.write(
                a[i],
                tile=(64, 64),
                photometric="minisblack",
                description=ET.tostring(r, encoding="unicode"),
                metadata=None,
            )
    return a


def test_reader_and_metadata(tmp_path):
    f = tmp_path / "test.tif"
    a = fixture_image(f)
    m = describe(f, expected=3)
    assert len(m["channels"]) == 3 and m["dapi_index"] == 0
    with ImageReader(f) as r:
        np.testing.assert_array_equal(r.roi(1, 100, 110, 64, 80), a[1, 100:164, 110:190])
    with pytest.raises(ValueError, match="Expected"):
        describe(f, expected=4)
    p = tmp_path / "panel.csv"
    p.write_text("index,marker\n1,T cells\n1,Other\n")
    with pytest.raises(ValueError, match="duplicate"):
        describe(f, p)


def test_qc_edge_cases():
    assert channel_status(255, 0, 0.2, 0.01, 5)[0] == "REVIEW"
    assert channel_status(2, 2, 0, 0.01, 5)[0] == "REVIEW"
    assert channel_status(50, 1, 0, 0.01, 5)[0] == "PASS"
    m, b, method = masks(np.zeros((3, 100, 100), np.uint8), 0)
    assert not m.any()
    assert choose_rois(m, 100, 100, 6, 64) == []
    mask = np.zeros((100, 100), bool)
    mask[10:40, 10:40] = 1
    mask[60:90, 60:90] = 1
    r = choose_rois(mask, 1000, 1000, 4, 128)
    assert len(r) >= 2
    assert len({x["component"] for x in r}) == 2


def test_pipeline_and_resume(tmp_path):
    f = tmp_path / "fixture.tif"
    fixture_image(f)
    c = normalized_config(
        {
            "input": str(f),
            "sample": "Synthetic validation",
            "roi_count": 2,
            "roi_size": 128,
            "expected_channels": 3,
        }
    )
    atomic_json(tmp_path / "input.json", c)
    out = tmp_path / "run"
    cmd = [
        sys.executable,
        "-m",
        "phenocycler_qc.cli",
        "run",
        "--config",
        str(tmp_path / "input.json"),
        "--output",
        str(out),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, (p.stdout, p.stderr, (out / "run.log").read_text(encoding="utf-8"))
    r = read_json(out / "output/result.json")
    assert r["channels"][1]["native_clip_fraction"] == 1
    assert r["channels"][2]["status"] == "REVIEW"
    checks = {c["name"]: c for c in r["checks"]}
    loss = checks["Potential marker loss"]
    assert loss["status"] == "1 CANDIDATE" and loss["candidates"] == ["GP100"]  # the empty channel
    assert "GP100" in loss["detail"] and "Weakest by" in loss["detail"]
    assert checks["Potential spillover / carryover"]["status"] == "NOT SCREENED"
    assert checks["Potential focus problems"]["status"] == "NOT SCREENED"  # 2 fields: too few to compare
    assert "Potential registration problems" not in checks  # single DAPI: card hidden
    for name in ["screening.png", "candidates.jpg", "correlation.png", "slide_maps.png"]:
        assert (out / "output" / name).stat().st_size > 1000
    assert (out / "output/report.html").exists()
    assert "snr_proxy" in r["channels"][0]
    assert r["channels"][2]["snr_proxy"] is None
    # Weak-contrast screen compares native tissue p99 with native (not pyramid) background p99.
    assert all(ch["contrast_background"] == "native" for ch in r["channels"])
    assert r["channels"][1]["native_background_p99"] == 0
    assert r["snr_method"]["background_rois"]
    assert "SNR estimation" in (out / "output/report.html").read_text(encoding="utf-8")
    # No cycle metadata: the pair screen cannot run, and the result must say so rather than imply "0 found".
    assert r["pair_screen"] == {
        "eligible_pairs": 0,
        "channels_with_cycle": 2,
        "null_pairs": 0,
        "null_p99": None,
        "cutoff": 0.8,
    }  # cycles inferred, no comparable pair
    assert any(w.startswith("Spillover/carryover screen not run") for w in r["warnings"])
    assert "Screen not run" in (out / "output/report.html").read_text(encoding="utf-8")
    before = (
        (out / "output/metrics.json").stat().st_mtime_ns
        if (out / "output/metrics.json").exists()
        else (out / "output/result.json").stat().st_mtime_ns
    )
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    assert p.returncode == 0
    assert (out / "output/result.json").stat().st_mtime_ns == before
    # Incomplete downstream output triggers only downstream recovery.
    (out / "output/report.html").unlink()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    assert p.returncode == 0
    assert (out / "output/report.html").exists()
    assert (out / "output/result.json").stat().st_mtime_ns == before
    # Changed source must never silently resume a previous analysis.
    with f.open("ab") as fp:
        fp.write(b"changed")
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    assert p.returncode != 0
    assert "Source or configuration changed" in read_json(out / "job.json")["error"]


def test_web_security_and_validation(tmp_path):
    app = create_app(tmp_path, tmp_path / "runs")
    client = TestClient(app)
    token = client.get("/api/config").json()["token"]
    assert client.get("/").status_code == 200
    assert client.post("/api/runs", json={}).status_code == 403
    assert client.get("/api/files?path=..").status_code == 400
    h = {"X-QC-Token": token}
    assert (
        client.post("/api/runs", headers=h, json={"sample": "x", "input": "/etc/passwd"}).status_code == 400
    )
    assert (
        client.post("/api/runs", headers={**h, "Origin": "https://elsewhere.example"}, json={}).status_code
        == 403
    )
    assert client.get("/api/runs/not-a-run/artifacts/config.json").status_code == 404
    assert (
        client.post(
            "/api/runs", headers=h, json={"sample": "x", "input": "missing", "roi_count": 0}
        ).status_code
        == 422
    )


def test_web_public_name(tmp_path):
    name = "qc.example.org"
    app = create_app(tmp_path, tmp_path / "runs", 8765, name)
    public = TestClient(app, base_url=f"http://{name}:8765")
    cfg = public.get("/api/config").json()
    assert cfg["local_only"] is False
    h = {"X-QC-Token": cfg["token"], "Origin": f"http://{name}:8765"}
    # Reaches validation (422) rather than the origin guard (403).
    assert public.post("/api/runs", headers=h, json={"roi_count": 0}).status_code == 422
    bad = {**h, "Origin": "http://other.example:8765"}
    assert public.post("/api/runs", headers=bad, json={}).status_code == 403
    assert TestClient(app, base_url="http://192.0.2.10:8765").get("/api/config").status_code == 400
    local = TestClient(create_app(tmp_path, tmp_path / "runs2"), base_url=f"http://{name}:8765")
    assert local.get("/api/config").status_code == 400  # loopback-only by default


def test_web_job_lifecycle(tmp_path):
    import time, zipfile, io

    f = tmp_path / "web.tif"
    fixture_image(f)
    app = create_app(tmp_path, tmp_path / "web-runs")
    client = TestClient(app)
    token = client.get("/api/config").json()["token"]
    h = {"X-QC-Token": token}
    body = {
        "analysis_type": "basic",
        "sample": "Web lifecycle",
        "input": str(f),
        "roi_count": 1,
        "roi_size": 128,
        "expected_channels": 3,
    }
    res = client.post("/api/runs", headers=h, json=body)
    assert res.status_code == 201
    run = res.json()["id"]
    assert client.post("/api/runs", headers=h, json=body).status_code == 409
    deadline = time.time() + 120
    while time.time() < deadline:
        j = client.get("/api/runs/" + run).json()
        if j["status"] != "RUNNING":
            break
        time.sleep(0.25)
    assert j["status"] == "COMPLETED", client.get("/api/runs/" + run + "/log").json()
    assert len(j["result"]["channels"]) == 3
    report = client.get("/api/runs/" + run + "/artifacts/report.html")
    assert report.status_code == 200 and "Screening checks" in report.text
    assert client.get("/api/runs/" + run + "/artifacts/screening.png").status_code == 200
    z = zipfile.ZipFile(io.BytesIO(client.get("/api/runs/" + run + "/download").content))
    assert z.testzip() is None and "channels.csv" in z.namelist()
    assert client.get("/api/runs/" + run + "/artifacts/config.json").status_code == 404
    # Cancel immediately, even before the worker has installed its signal handler.
    res = client.post("/api/runs", headers=h, json={**body, "sample": "Cancel lifecycle"})
    rid = res.json()["id"]
    assert client.post("/api/runs/" + rid + "/cancel", headers=h).status_code == 200
    time.sleep(0.4)
    assert client.get("/api/runs/" + rid).json()["status"] == "CANCELLED"


def test_background_snr():
    from phenocycler_qc.pipeline import background_snr

    b = np.tile([8.0, 12.0], 1024)
    sd = b.std(ddof=1)
    r = background_snr(30, 50, b, 255)
    assert r["snr_status"] == "ESTIMATED"
    assert r["snr_proxy"] == pytest.approx(20 / sd)
    assert r["p99_cnr"] == pytest.approx(40 / sd)
    # Multiplicative scaling does not change CNR; negative contrast is retained.
    assert background_snr(300, 500, b * 10)["snr_proxy"] == pytest.approx(r["snr_proxy"])
    assert background_snr(5, 7, b)["snr_proxy"] < 0
    for invalid in [
        [],
        np.ones(2048),
        np.zeros(2048),
        np.r_[np.zeros(2000), np.ones(48)],
        np.full(2048, 255),
    ]:
        r = background_snr(30, 50, invalid, 255)
        assert r["snr_proxy"] is None and r["snr_status"] == "NOT ASSESSABLE"
    assert background_snr(None, None, b)["snr_proxy"] is None
    assert background_snr(30, 50, np.tile([254, 255], 1024), 255)["snr_proxy"] is None


def test_multiple_input_roots(tmp_path):
    a, b, other = tmp_path / "sp", tmp_path / "sp-archive", tmp_path / "private"
    for d in [a / "PRJ001" / "Scan1", b / "old", other]:
        d.mkdir(parents=True)
    (a / "PRJ001" / "Scan1" / "slide.qptiff").write_bytes(b"")
    (other / "secret.qptiff").write_bytes(b"")
    client = TestClient(create_app([a, b], tmp_path / "runs"))
    cfg = client.get("/api/config").json()
    assert set(cfg["roots"]) == {"sp", "sp-archive"}
    top = client.get("/api/files").json()
    assert top["path"] == "" and [x["name"] for x in top["items"]] == ["sp", "sp-archive"]
    sub = client.get("/api/files?path=sp/PRJ001").json()
    assert sub["path"] == "sp/PRJ001" and sub["items"][0]["path"] == "sp/PRJ001/Scan1"
    leaf = client.get("/api/files?path=sp/PRJ001/Scan1").json()
    assert leaf["items"][0]["absolute"] == str((a / "PRJ001/Scan1/slide.qptiff").resolve())
    assert client.get("/api/files?path=sp-archive/old").status_code == 200
    for bad in ["private", "sp/..", "sp/../private", "nope/x"]:
        assert client.get("/api/files?path=" + bad).status_code == 400, bad
    h = {"X-QC-Token": cfg["token"]}
    r = client.post("/api/runs", headers=h, json={"sample": "x", "input": str(other / "secret.qptiff")})
    assert r.status_code == 400 and "input root" in r.text
    # A single root keeps root-relative paths, always with forward slashes.
    one = TestClient(create_app(a, tmp_path / "runs1")).get("/api/files?path=PRJ001").json()
    assert one["path"] == "PRJ001" and one["items"][0]["path"] == "PRJ001/Scan1"


def test_ome_channel_metadata(tmp_path):
    from phenocycler_qc.reader import ome_channels

    xml = (
        '<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06"><Image ID="Image:0">'
        '<Pixels ID="Pixels:0" DimensionOrder="XYCZT" Type="uint16" SizeC="3" SizeX="8" SizeY="8" SizeZ="1" '
        'SizeT="1" PhysicalSizeX="280" PhysicalSizeXUnit="nm" SignificantBits="12">'
        '<Channel ID="Channel:0" Name="DAPI"/><Channel ID="Channel:1" Name="DAPI"/><Channel ID="Channel:2" Name="CD8"/>'
        '<Plane TheC="0" TheT="0" TheZ="0" ExposureTime="25" ExposureTimeUnit="ms"/>'
        '<Plane TheC="2" TheT="0" TheZ="0" ExposureTime="0.1" ExposureTimeUnit="s"/>'
        "</Pixels></Image></OME>"
    )
    o = ome_channels(xml, 3)
    assert o["names"] == ["DAPI", "DAPI", "CD8"] and o["significant_bits"] == 12
    assert o["exposure_ms"] == [25.0, None, 100.0] and abs(o["pixel_um"] - 0.28) < 1e-12
    assert ome_channels(xml, 4) is None  # channel count mismatch: never assign names by position
    assert ome_channels("<not xml", 3) is None

    # Real multi-page OME-TIFF: later pages are TiffFrames without a description attribute.
    f = tmp_path / "comet.ome.tiff"
    data = np.zeros((3, 64, 64), np.uint16)
    data[0, 10:20, 10:20] = 4095
    tifffile.imwrite(
        f,
        data,
        ome=True,
        photometric="minisblack",
        metadata={"axes": "CYX", "Channel": {"Name": ["DAPI", "DAPI", "CD8"]}, "PhysicalSizeX": 0.28},
    )
    m = describe(f)
    assert [c["marker"] for c in m["channels"]] == ["DAPI", "DAPI (2)", "CD8"]
    assert [c["original_marker"] for c in m["channels"]] == ["DAPI", "DAPI", "CD8"]
    assert m["dapi_index"] == 0 and m["ome_metadata"] and abs(m["pixel_um"] - 0.28) < 1e-9
    assert not any("Duplicate marker labels" in w for w in m["warnings"])


def test_raw_scan_padding_mask():
    rng = np.random.default_rng(1)
    a = np.zeros((300, 300), np.uint16)  # canvas padding
    a[20:280, 20:280] = 34 + rng.integers(0, 6, (260, 260))  # scanned glass at camera offset
    y, x = np.indices(a.shape)
    core = (y - 150) ** 2 + (x - 150) ** 2 < 100**2
    lumen = (y - 150) ** 2 + (x - 150) ** 2 < 35**2  # large gap inside the core
    a[core & ~lumen] = 300 + rng.integers(0, 200, (core & ~lumen).sum())
    raw, bg, method = masks(a[None], 0, raw_scan=True)
    assert "padding excluded" in method
    assert raw[150, 150] == False and raw[150, 90] and raw[30, 30] == False  # lumen, tissue, glass
    assert bg[30, 30] and bg[5, 5] == False  # background is scanned glass, never padding
    # Since 0.8.1 the same glass-versus-canvas situation is recognised without the OME flag.
    generic, _, method = masks(a[None], 0)
    assert "padding excluded" in method and not generic[30, 30] and generic[150, 90]


def test_infer_cycles_from_channel_order():
    from phenocycler_qc.reader import infer_cycles

    def chans(*dyes):
        return [
            {"index": i, "marker": f"M{i}" if d != "DAPI" else "DAPI", "dye": d, "cycle": None}
            for i, d in enumerate(dyes)
        ]

    c = chans("DAPI", "ATTO550", "AF750", "CY5", "ATTO550", "CY5", "AF750", "CY5", "CY5")
    assert infer_cycles(c)
    assert [x["cycle"] for x in c] == [None, 1, 1, 1, 2, 2, 3, 3, 4]
    assert c[1]["mapping_source"] == "cycle inferred from channel order"
    unknown = chans("DAPI", "ATTO550", "UNKNOWN", "CY5")  # never guess with an unrecognised dye
    assert not infer_cycles(unknown) and all(x["cycle"] is None for x in unknown)


def test_sample_name_defaults_to_file_name(tmp_path):
    f = tmp_path / "PRJ001_1_Scan1.qptiff"
    fixture_image(f)
    assert (
        normalized_config({"input": str(f), "sample": ""})["sample"] == "PRJ001_1_Scan1"
    )  # ID already in name


def test_comet_private_metadata():
    from phenocycler_qc.reader import comet_channels
    from phenocycler_qc import screens

    head = '<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06"><StructuredAnnotations>'
    v15 = (
        head + "<XMLAnnotation><Value><PrivateFields>"
        '<ChannelPriv ChannelID="Channel:0" CyclePrivID="CyclePriv:0" FluorescenceChannel="DAPI"/>'
        '<ChannelPriv ChannelID="Channel:1" CyclePrivID="CyclePriv:0" FluorescenceChannel="TRITC"/>'
        '<ChannelPriv ChannelID="Channel:2" CyclePrivID="CyclePriv:1" FluorescenceChannel="TRITC"/>'
        "</PrivateFields></Value></XMLAnnotation><XMLAnnotation><Value><PrivateFields>"
        '<CyclePriv ID="CyclePriv:0" Name="Staining CD3" Type="StainingCycle" SignalType="Signal"/>'
        '<CyclePriv ID="CyclePriv:1" Name="Elution" Type="SingleElutionCycle" SignalType="Background"/>'
        "</PrivateFields></Value></XMLAnnotation></StructuredAnnotations></OME>"
    )
    c = comet_channels(v15, 3)
    assert [(x["cycle"], x["dye"], x["signal_type"]) for x in c] == [
        (0, "DAPI", "Signal"),
        (0, "TRITC", "Signal"),
        (1, "TRITC", "Background"),
    ]
    v14 = (
        v15.replace('ChannelID="Channel:', 'ID="Channel:')
        .replace('ID="CyclePriv:0"', 'ID="0"')
        .replace('ID="CyclePriv:1"', 'ID="1"')
    )
    assert comet_channels(v14, 3) == c  # software 1.4 layout
    assert comet_channels(v15, 4) is None  # not every channel mapped
    marker = {"marker": "CD3", **c[1]}
    elution = {"marker": "TRITC_CD3", **c[2]}
    assert screens.is_background(elution) and not screens.is_background(marker)
    assert screens.pair_relation(marker, elution, False).startswith("marker vs next-cycle background")


def test_unnamed_channels_use_dye_names(tmp_path):
    from phenocycler_qc import screens

    f = tmp_path / "opal.qptiff"
    a = np.zeros((3, 64, 64), np.uint8)
    with tifffile.TiffWriter(f) as t:
        for i, dye in enumerate(["DAPI", "Opal 570", "Sample AF"]):
            r = ET.Element("Image")
            ET.SubElement(r, "Name").text = dye  # no Biomarker element
            t.write(
                a[i], photometric="minisblack", description=ET.tostring(r, encoding="unicode"), metadata=None
            )
    m = describe(f)
    assert [c["marker"] for c in m["channels"]] == ["DAPI", "Opal 570", "Sample AF"]
    assert m["dapi_index"] == 0 and screens.is_background(m["channels"][2])
    assert [c["cycle"] for c in m["channels"]] == [None, 1, 1]  # one multispectral acquisition


def test_full_qc_keeps_image_qc_when_cell_snr_is_unavailable(tmp_path):
    # PIPEX deliberately missing: the image QC must complete and the cell part must say why it is absent.
    f = tmp_path / "fixture.tif"
    fixture_image(f)
    env = {**os.environ, "PHENOQC_PIPEX_PYTHON": str(tmp_path / "no-pipex" / "python")}
    cfg = {"input": str(f), "sample": "Full", "analysis_type": "full", "roi_count": 2, "roi_size": 128}
    atomic_json(tmp_path / "in.json", cfg)
    out = tmp_path / "run"
    cmd = [
        sys.executable,
        "-m",
        "phenocycler_qc.cli",
        "run",
        "--config",
        str(tmp_path / "in.json"),
        "--output",
        str(out),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=180, env=env)
    assert p.returncode == 0, (p.stdout, p.stderr, (out / "run.log").read_text(encoding="utf-8"))
    job = read_json(out / "job.json")
    assert job["status"] == "COMPLETED" and job["cell_status"] == "NOT ASSESSABLE"
    assert "Cell SNR dependency unavailable" in job["cell_error"]
    assert read_json(out / "config.json")["cell"] is None
    report = (out / "output/full_report.html").read_text(encoding="utf-8")
    assert "PART 1 · IMAGE QC" in report and "Cell SNR dependency unavailable" in report


def test_combined_report_includes_both_parts(tmp_path):
    from phenocycler_qc.report import combined_report

    (tmp_path / "cell").mkdir()
    (tmp_path / "report.html").write_text("<html><body><h1>Image part</h1></body></html>")
    (tmp_path / "cell/report.html").write_text("<html><body><h1>Cell part</h1></body></html>")
    combined_report(tmp_path, "COMPLETED", None)
    text = (tmp_path / "full_report.html").read_text(encoding="utf-8")
    assert text.index("Image part") < text.index("Cell part")
    combined_report(tmp_path, "FAILED", "No DAPI channel")
    assert "No DAPI channel" in (tmp_path / "full_report.html").read_text(encoding="utf-8")


def test_padding_detected_when_threshold_falls_below_glass():
    # 8-bit export, no OME flag: zero canvas, scanned glass at ~4, a thin tissue strip.
    rng = np.random.default_rng(3)
    a = np.zeros((300, 300), np.uint8)
    a[40:260, 40:260] = 4 + rng.integers(0, 2, (220, 220))
    a[140:160, 60:240] = 40 + rng.integers(0, 60, (20, 180))
    mask, bg, method = masks(a[None], 0)
    assert "padding excluded" in method
    assert mask[150, 150] and not mask[80, 80] and not mask[10, 10]  # strip yes; glass and canvas no
    assert bg[80, 80] and not bg[10, 10]  # background is glass, not canvas


def test_regional_markers_are_reported_separately():
    from phenocycler_qc.pipeline import screening_checks

    loss = screening_checks(
        ["GP100"], [("GP100", 1.0)], [], 0, "x", regional=[("Keratin 5", 2)], n_fields=12
    )[0]
    assert loss["candidates"] == ["GP100"] and loss["status"] == "1 CANDIDATE"
    assert "regional or sparse" in loss["detail"] and "Keratin 5 (2/12)" in loss["detail"]


def test_filter_named_channels_are_stains_when_nothing_else_is_named(tmp_path):
    from phenocycler_qc import screens

    def write(names, f):
        a = np.zeros((len(names), 32, 32), np.uint8)
        tifffile.imwrite(
            f, a, ome=True, photometric="minisblack", metadata={"axes": "CYX", "Channel": {"Name": names}}
        )
        return describe(f)

    only_filters = write(["DAPI", "FITC", "Cy5"], tmp_path / "a.ome.tiff")
    assert not any(screens.is_background(c) for c in only_filters["channels"][1:])
    mixed = write(["DAPI", "TRITC", "CD4"], tmp_path / "b.ome.tiff")
    assert screens.is_background(mixed["channels"][1]) and not screens.is_background(mixed["channels"][2])


def test_last_error_reports_any_exception(tmp_path):
    from phenocycler_qc.cli import last_error

    (tmp_path / "run.log").write_text(
        "IndexError: index 1 is out of bounds\nWorkflowError:\nRuntimeError: Snakemake exited with code 1.\n",
        encoding="utf-8",
    )
    assert last_error(tmp_path) == "IndexError: index 1 is out of bounds"


def test_non_pyramidal_image_gets_block_mean_overview(tmp_path):
    """Cut-outs without a pyramid (e.g. QuPath region exports) larger than the overview budget."""
    from phenocycler_qc.reader import overview_level

    f = tmp_path / "cutout.tif"
    a = fixture_image(f)
    levels = describe(f)["levels"]
    assert len(levels) == 1
    level = overview_level(levels, 10000)
    assert level == {"index": 0, "height": 86, "width": 86, "downsample": 6}
    assert overview_level(levels, 6000000)["index"] == 0 and "downsample" not in overview_level(
        levels, 6000000
    )
    with ImageReader(f) as r:
        small = r.overview(0, 0, 6)
    expected = a[0, :6, :6].mean(), a[0, 510:, 510:].mean()  # full block and partial edge block
    assert small.shape == (86, 86) and small.dtype == np.uint8
    assert small[0, 0] == round(expected[0]) and small[-1, -1] == round(expected[1])
    c = normalized_config({"input": str(f), "roi_count": 2, "roi_size": 64, "overview_max_pixels": 10000})
    atomic_json(tmp_path / "c.json", c)
    out = tmp_path / "out"
    from phenocycler_qc import pipeline

    pipeline.inspect(tmp_path / "c.json", out)
    pipeline.overview(tmp_path / "c.json", out)
    reg = read_json(out / "regions.json")
    assert reg["level"]["downsample"] == 6 and len(reg["rois"]) == 2 and 0.3 < reg["tissue_fraction"] < 0.5


def test_weak_and_regional_marker_needs_review(tmp_path):
    """Signal in one field, barely above threshold (a keratin on a background-subtracted export: brightest field p99 8)."""
    f = tmp_path / "s.tif"
    y, x = np.indices((512, 512))
    tissue = ((x - 256) ** 2 + (y - 256) ** 2) < 180**2
    rng = np.random.default_rng(1)
    glass = lambda: (rng.random((512, 512)) < 0.02).astype(
        "uint8"
    )  # ~98 % zero, as in background-subtracted exports
    dapi = np.where(tissue, rng.integers(40, 120, (512, 512)), glass()).astype("uint8")
    weak = glass()
    weak[200:230, 200:230] = 8  # one small patch
    strong = glass()
    strong[200:230, 200:230] = 240  # same patch, bright: regional but strong
    with tifffile.TiffWriter(f) as t:
        for marker, dye, plane in [("DAPI", "DAPI", dapi), ("K14", "CY5", weak), ("K5", "ATTO550", strong)]:
            r = ET.Element("Image")
            ET.SubElement(r, "Biomarker").text = marker
            ET.SubElement(r, "Name").text = dye
            t.write(
                plane,
                tile=(64, 64),
                photometric="minisblack",
                description=ET.tostring(r, encoding="unicode"),
                metadata=None,
            )
    c = normalized_config({"input": str(f), "roi_count": 6, "roi_size": 64})
    atomic_json(tmp_path / "c.json", c)
    from phenocycler_qc import pipeline

    out = tmp_path / "out"
    pipeline.inspect(tmp_path / "c.json", out)
    pipeline.overview(tmp_path / "c.json", out)
    reg = read_json(out / "regions.json")
    reg["rois"][0].update(y=192, x=192)  # put one field on the patch
    atomic_json(out / "regions.json", reg)
    pipeline.metrics(tmp_path / "c.json", out)
    r = read_json(out / "result.json")
    k14, k5 = r["channels"][1], r["channels"][2]
    assert k14["status"] == "REVIEW" and any("Weak and regional" in x for x in k14["reasons"]), (
        k14["reasons"],
        k14["max_field_p99"],
        k14["fields_with_signal"],
        k14["contrast_margin"],
    )
    assert k5["status"] == "PASS"
    assert any("background-subtracted" in w for w in r["warnings"])


def test_reader_retries_transient_read_errors(tmp_path, monkeypatch):
    import phenocycler_qc.reader as rd

    f = tmp_path / "s.tif"
    a = fixture_image(f)
    monkeypatch.setattr(rd.time, "sleep", lambda s: None)
    with ImageReader(f) as r:
        r.roi(1, 0, 0, 8, 8)
        real, calls = r.z, {"n": 0}

        class Flaky:
            ndim = real.ndim

            def __getitem__(self, key):
                calls["n"] += 1
                raise OSError(5, "Input/output error")

        r.z = Flaky()
        assert (r.roi(1, 100, 100, 32, 32) == a[1, 100:132, 100:132]).all()  # reopened, then read
        assert calls["n"] == 1
