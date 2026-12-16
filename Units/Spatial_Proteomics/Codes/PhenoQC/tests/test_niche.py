import json
import numpy as np
import pandas as pd
import pytest
from phenocycler_qc.spatial import validate_spatial, analyze


def fixture():
    rows = []
    for f in ["F1", "F2"]:
        for i in range(12):
            rows.append(
                dict(
                    uid=f"{f}:{i}",
                    sample="S",
                    field=f,
                    cell_type="A" if i < 6 else "B",
                    x=float(i if i < 6 else i + 50),
                    y=5.0,
                )
            )
        rows += [
            dict(uid=f"{f}:isolated", sample="S", field=f, cell_type="A", x=1000.0, y=5.0),
            dict(uid=f"{f}:unknown", sample="S", field=f, cell_type="Unannotated", x=1.0, y=5.0),
            dict(uid=f"{f}:missing", sample="S", field=f, cell_type="A", x=np.nan, y=5.0),
        ]
    c = {
        "fields": [dict(sample="S", field=f) for f in ["F1", "F2"]],
        "spatial": dict(
            niches=True, niche_clusters=2, niche_min_neighbors=3, radius_um=10, um_per_coordinate=1
        ),
    }
    return pd.DataFrame(rows), validate_spatial(c)


def test_known_niches_isolation_and_exports(tmp_path):
    cells, c = fixture()
    status, figures = analyze(cells, c, tmp_path)
    d = pd.read_csv(tmp_path / "niche_cells.csv")
    assigned = d.loc[d.niche_status.eq("ASSIGNED")]
    assert len(assigned) == 24
    assert assigned.groupby("cell_type").niche.nunique().eq(1).all()
    assert assigned.niche.nunique() == 2
    assert assigned.total_annotated_neighbors.eq(5).all()  # no self, unannotated or cross-field neighbors
    assert d.loc[d.uid.str.endswith("isolated"), "niche_status"].eq("INSUFFICIENT_NEIGHBORS").all()
    assert d.loc[d.uid.str.endswith("missing"), "niche_status"].eq("MISSING_COORDINATES").all()
    assert d.loc[d.uid.str.endswith("unknown"), "niche_status"].eq("UNANNOTATED").all()
    composition = pd.read_csv(tmp_path / "niche_field_composition.csv")
    assert np.allclose(composition.groupby(["sample", "field"]).fraction_of_assigned.sum(), 1)
    assert np.allclose(composition.groupby(["sample", "field"]).fraction_of_retained.sum(), 0.8)
    assert {"niche_composition.png", "niche_map_001.png", "niche_map_002.png"} <= set(figures)
    assert all(s["status"] == "COMPLETED" for s in status if s["module"] == "niches")
    repeat = tmp_path / "repeat"
    repeat.mkdir()
    analyze(cells, c, repeat)
    pd.testing.assert_frame_equal(d, pd.read_csv(repeat / "niche_cells.csv"))


def test_missing_types_and_degenerate_profiles(tmp_path):
    cells, c = fixture()
    cells.loc[cells.field.eq("F2"), "cell_type"] = "A"
    analyze(cells, c, tmp_path)
    d = pd.read_csv(tmp_path / "niche_cells.csv")
    assert d.loc[d.field.eq("F2") & d.niche_status.eq("ASSIGNED"), "fraction:B"].eq(0).all()
    c["spatial"]["niche_clusters"] = 5
    o = tmp_path / "degenerate"
    o.mkdir()
    analyze(cells, c, o)
    assert json.loads((o / "niche_summary.json").read_text(encoding="utf-8"))["status"] == "NOT_ASSESSABLE"
    assert not (o / "niche_model.npz").exists()


def test_no_annotation_or_unknown_bounds(tmp_path):
    cells, c = fixture()
    c["spatial"]["niche_exclude_edges"] = True
    analyze(cells, c, tmp_path)
    d = pd.read_csv(tmp_path / "niche_cells.csv")
    assert d.niche_status.eq("EDGE_OR_UNKNOWN_BOUNDS").sum() == 24
    cells.cell_type = "Unannotated"
    o = tmp_path / "unannotated"
    o.mkdir()
    analyze(cells, c, o)
    d = pd.read_csv(o / "niche_cells.csv")
    assert len(d) == 30 and d.niche.dropna().empty
    assert json.loads((o / "niche_summary.json").read_text(encoding="utf-8"))["status"] == "NOT_ASSESSABLE"


@pytest.mark.parametrize(
    "key,value",
    [
        ("niche_clusters", True),
        ("niche_clusters", 1),
        ("niche_min_neighbors", 0),
        ("niche_exclude_edges", "yes"),
        ("niche_annotations", {"X": "bad"}),
    ],
)
def test_invalid_config(key, value):
    _, c = fixture()
    c["spatial"][key] = value
    with pytest.raises(ValueError):
        validate_spatial(c)
