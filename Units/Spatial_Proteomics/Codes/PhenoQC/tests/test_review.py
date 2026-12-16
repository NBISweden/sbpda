import io, time, zipfile
from fastapi.testclient import TestClient
from phenocycler_qc.common import default_sample
from phenocycler_qc.reader import describe
from phenocycler_qc.review import parse_panel_text, write_panel_csv, cycle_table
from phenocycler_qc.web import create_app
from test_pipeline import fixture_image


def test_default_sample_takes_project_id_from_folder(tmp_path):
    assert default_sample("/sp/PRJ001_study/Slide5/Slide5_Fat.qptiff") == "PRJ001_Slide5_Fat"
    assert default_sample("/sp/PRJ002_multiomics/ROI1_PRJ002_A_Scan1.ome.ome.tif") == "ROI1_PRJ002_A_Scan1"
    assert default_sample("/data/slides/s1.qptiff") == "s1"


def test_parse_long_table_from_excel():
    text = "Antibody\tCycle\tFluorophore\tExposure time\tDilution\tExtra\nCD3e - BX045\t11\tCy5\t200 ms\t1:200\tx\nKi67\t5\tAtto550\t150\t1:100\t\n"
    rows = parse_panel_text(text)
    assert rows[0] == {
        "marker": "CD3e",
        "barcode": "BX045",
        "concentration": "1:200",
        "cycle": 11,
        "dye": "CY5",
        "exposure_ms": 200.0,
    }
    assert rows[1]["dye"] == "ATTO550" and rows[1]["exposure_ms"] == 150.0
    rows = parse_panel_text(
        "Marker,Barcode,Exposure\nHistone H3 (p Ser28),BX030,100 ms\nDAPI,None,1 ms\nCD8 (200 ms),,\n"
    )
    assert [r["marker"] for r in rows] == ["Histone H3 (p Ser28)", "DAPI", "CD8"]
    assert "barcode" not in rows[1] and rows[2]["exposure_ms"] == 200.0


def test_parse_facility_cycle_grid():
    text = (
        "Cycle\tAtto550 (exp time)\tCy5 or AF647 (exp time)\tAF750 (exp time)\n1\t-\t-\t-\n"
        "2\tCD57-BX028 (200 ms)\tCD66-BX016 (200 ms)\t\n10\tT-bet/TBX21-BX052 (200 ms)\tHLA-DR- BX033 (150 ms)\t\n"
    )
    rows = parse_panel_text(text)
    assert [(r["marker"], r["cycle"], r["dye"], r["exposure_ms"]) for r in rows] == [
        ("CD57", 2, "ATTO550", 200.0),
        ("CD66", 2, "CY5", 200.0),
        ("T-bet/TBX21", 10, "ATTO550", 200.0),
        ("HLA-DR", 10, "CY5", 150.0),
    ]


def test_pasted_panel_matches_markers_by_name(tmp_path):
    f = tmp_path / "s.qptiff"
    fixture_image(f)
    rows = parse_panel_text(
        "marker,cycle,dye,exposure,concentration\ncd-3,4,Cy5,250,1:300\nCD99,5,AF750,100,1:50\n"
    )
    write_panel_csv(rows, tmp_path / "panel.csv")
    d = describe(f, tmp_path / "panel.csv")
    cd3 = d["channels"][1]
    assert (cd3["cycle"], cd3["exposure_ms"], cd3["concentration"]) == (4, 250.0, "1:300")
    assert any("CD99" in w for w in d["warnings"])
    t = cycle_table(d["channels"])
    assert [r["cycle"] for r in t["rows"]] == [1, 2, 3, 4] and t["rows"][3]["cells"]["CY5"][0][
        "label"
    ] == "cd-3 (250 ms, 1:300)"
    assert [x["marker"] for x in t["unknown"]] == ["GP100"] and t["nuclear"][0]["marker"] == "DAPI"


def test_rename_review_and_summary(tmp_path):
    f = tmp_path / "PRJ001_x" / "web.tif"
    f.parent.mkdir()
    fixture_image(f)
    client = TestClient(create_app(tmp_path, tmp_path / "runs"))
    h = {"X-QC-Token": client.get("/api/config").json()["token"]}
    body = {
        "analysis_type": "basic",
        "input": str(f),
        "roi_count": 1,
        "roi_size": 128,
        "panel_text": "Marker\tCycle\tDye\tExposure\tConcentration\nCD3\t2\tCy5\t200 ms\t1:200\nGP100\t2\tAtto550\t150 ms\t1:100",
    }
    assert client.post("/api/runs", headers=h, json={**body, "panel_text": "nothing"}).status_code == 400
    assert client.post("/api/runs", headers=h, json={**body, "panel": str(f)}).status_code == 400
    run = client.post("/api/runs", headers=h, json=body).json()["id"]
    deadline = time.time() + 120
    while time.time() < deadline and (j := client.get("/api/runs/" + run).json())["status"] == "RUNNING":
        time.sleep(0.25)
    assert j["status"] == "COMPLETED", client.get("/api/runs/" + run + "/log").json()
    assert j["sample"] == "PRJ001_web"
    assert j["result"]["pair_screen"]["eligible_pairs"] == 1  # same cycle, different dyes
    assert j["cycle_table"]["rows"][1]["cells"]["CY5"][0]["label"] == "CD3 (200 ms, 1:200)"
    assert (
        client.patch("/api/runs/" + run, headers=h, json={"sample": "PRJ001_Slide5_Fat"}).status_code == 200
    )
    res = client.post(
        "/api/runs/" + run + "/reviews",
        headers=h,
        json={"index": 1, "decision": "NOT PASS", "comment": "Border only", "reviewer": "COS"},
    )
    assert res.status_code == 201
    client.post(
        "/api/runs/" + run + "/reviews",
        headers=h,
        json={"index": 1, "decision": "NEEDS OPTIMISATION", "reviewer": "COS"},
    )
    client.post(
        "/api/runs/" + run + "/reviews",
        headers=h,
        json={"index": None, "decision": "NOTE", "comment": "Tissue intact.", "reviewer": "YG"},
    )
    assert (
        client.post(
            "/api/runs/" + run + "/reviews", headers=h, json={"index": 9, "decision": "PASS", "reviewer": "x"}
        ).status_code
        == 400
    )
    j = client.get("/api/runs/" + run).json()
    assert j["sample"] == "PRJ001_Slide5_Fat" and len(j["review_log"]) == 3
    assert (
        j["reviews"]["1"]["decision"] == "NEEDS OPTIMISATION"
        and j["reviews"]["sample"]["comment"] == "Tissue intact."
    )
    s = client.get("/api/runs/" + run + "/summary").text
    assert "PRJ001_Slide5_Fat" in s and "Tissue intact." in s and "NEEDS OPTIMISATION" in s and "1:200" in s
    d = client.get("/api/runs/" + run + "/download")
    assert "PRJ001_Slide5_Fat_qc-" in d.headers["content-disposition"]
    names = zipfile.ZipFile(io.BytesIO(d.content)).namelist()
    assert {"summary_report.html", "review.json", "panel.csv", "report.html"} <= set(names)
    # The technical report keeps the label the measurements were made under.
    assert "PRJ001_web" in client.get("/api/runs/" + run + "/artifacts/report.html").text
