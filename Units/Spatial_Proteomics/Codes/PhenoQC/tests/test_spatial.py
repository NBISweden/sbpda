import numpy as np
import pandas as pd
import pytest
from phenocycler_qc.spatial import signed_distance, polygon, analyze, validate_spatial, bh


def test_polygon_distance_and_validation():
    poly = [[0, 0], [10, 0], [10, 10], [0, 10]]
    assert np.allclose(signed_distance([[5, 5], [15, 5], [0, 3]], poly), [-5, 5, 0])
    assert np.allclose(signed_distance([[5, 5], [15, 5], [0, 3]], poly[::-1]), [-5, 5, 0])
    with pytest.raises(ValueError):
        polygon([[0, 0], [10, 10], [0, 10], [10, 0]])
    with pytest.raises(ValueError):
        validate_spatial({"fields": [], "spatial": {"enrichment": True}})
    assert np.allclose(bh([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])


def fixture():
    rows = []
    for field in ["F1", "F2"]:
        for i, (x, t) in enumerate(
            [(1, "A"), (2, "A"), (3, "A"), (20, "B"), (21, "B"), (22, "B"), (100, "A"), (1.5, "Unannotated")]
        ):
            rows.append(dict(uid=f"{field}:{i}", sample="S", field=field, x=x, y=5, cell_type=t))
    c = {
        "seed": 42,
        "fields": [{"sample": "S", "field": "F1"}, {"sample": "S", "field": "F2"}],
        "spatial": {
            "neighborhoods": True,
            "enrichment": True,
            "tumor_distance": True,
            "radius_um": 3,
            "um_per_coordinate": 2,
            "permutations": 199,
            "fields": [
                {
                    "sample": "S",
                    "field": "F1",
                    "bounds": [0, 0, 110, 10],
                    "tumor_polygon": [[0, 0], [10, 0], [10, 10], [0, 10]],
                }
            ],
        },
    }
    return pd.DataFrame(rows), validate_spatial(c)


def test_isolation_denominators_null_and_boundaries(tmp_path):
    d, c = fixture()
    statuses, _ = analyze(d, c, tmp_path)
    n = pd.read_csv(tmp_path / "neighborhood_composition.csv")
    assert len(n) == 14 and set(n.cell_type) == {"A", "B"}
    assert n.loc[n.uid == "F1:0", "total_annotated_neighbors"].item() == 1
    isolated = n.loc[n.uid == "F1:6"]
    assert isolated.total_annotated_neighbors.item() == 0
    assert isolated["fraction:A"].isna().all()
    assert n.loc[n.total_annotated_neighbors > 0, ["fraction:A", "fraction:B"]].sum(axis=1).eq(1).all()
    e = pd.read_csv(tmp_path / "spatial_enrichment.csv")
    assert len(e) == 6
    assert e.observed_edges.sum() == 8  # four unique edges in each field, no cross-field edges
    assert (e.q_bh_within_field >= e.p_two_sided - 1e-10).all()
    assert (e.p_two_sided > 0).all()
    distance = pd.read_csv(tmp_path / "tumor_boundary_distances.csv")
    assert len(distance) == 8
    assert distance.loc[distance.uid == "F1:0", "signed_distance_um"].item() == -2
    assert any(
        s["field"] == "F2" and s["module"] == "tumor_distance" and s["status"] == "NOT_ASSESSABLE"
        for s in statuses
    )
    again = tmp_path / "again"
    again.mkdir()
    analyze(d, c, again)
    pd.testing.assert_frame_equal(e, pd.read_csv(again / "spatial_enrichment.csv"))


def test_unannotated_and_zero_variance(tmp_path):
    d, c = fixture()
    d.cell_type = "Unannotated"
    status, _ = analyze(d, c, tmp_path)
    assert all(s["status"] == "NOT_ASSESSABLE" for s in status if s["module"] == "enrichment")
    d, c = fixture()
    c["spatial"]["radius_um"] = 1000
    c["spatial"]["fields"] = []
    o = tmp_path / "complete"
    o.mkdir()
    analyze(d, c, o)
    e = pd.read_csv(o / "spatial_enrichment.csv")
    assert e.z_score.isna().all() and e.p_two_sided.eq(1).all()
