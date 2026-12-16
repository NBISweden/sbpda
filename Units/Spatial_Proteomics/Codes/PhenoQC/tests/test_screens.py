import numpy as np
from scipy import ndimage as ndi
from phenocycler_qc import screens


def nuclei(seed, n=256):
    rng = np.random.default_rng(seed)
    img = np.zeros((n, n), np.float32)
    img[rng.integers(8, n - 8, 300), rng.integers(8, n - 8, 300)] = 1000
    return ndi.gaussian_filter(img, 2) + rng.normal(30, 2, (n, n)).astype(np.float32)


def test_focus_screen_flags_blurred_field():
    fields = {f"R0{k}": nuclei(k) for k in range(1, 6)}
    fields["R03"] = ndi.gaussian_filter(fields["R03"], 4)  # defocused
    sharp = {f: screens.sharpness(z) for f, z in fields.items()}
    out = screens.focus_screen(sharp, sharp)
    assert out["candidates"] == ["R03"] and out["fields"]["R03"]["dapi_relative"] < screens.FOCUS_RATIO
    assert screens.focus_check(out)["status"] == "1 CANDIDATE"
    assert not screens.focus_screen({"R01": 1.0, "R02": 0.1})["screened"]  # too few fields


def test_registration_screen_finds_real_shift_only():
    ref = nuclei(7)
    tiles = {"R01": [ref, ref.copy(), ndi.shift(ref, (6, 0), order=1)]}
    out = screens.registration_screen(tiles, ["DAPI", "DAPI (2)", "DAPI (3)"], pixel_um=0.5)  # limit 2 px
    shifts = {r["cycle"]: r["shift_px"] for r in out["rows"]}
    assert shifts["DAPI (2)"] == 0.0 and abs(shifts["DAPI (3)"] - 6) < 0.5
    assert [r["cycle"] for r in out["candidates"]] == ["DAPI (3)"]
    # An unrelated image gives no improving shift, so it is not reported as misregistration.
    noise = {"R01": [ref, nuclei(99)]}
    assert screens.registration_screen(noise, ["DAPI", "DAPI (2)"], 0.5)["candidates"] == []
    assert screens.registration_check(None, 1)["status"] == "NOT SCREENED"


def test_severe_blur_flags_on_dapi_alone_and_background_names():
    dapi = {"R01": 1.0, "R02": 1.1, "R03": 0.9, "R04": 0.2, "R05": 0.46}
    chans = {"R01": 1.0, "R02": 1.0, "R03": 1.0, "R04": 0.6, "R05": 0.7}  # other channels do not agree
    assert screens.focus_screen(dapi, chans)["candidates"] == ["R04"]  # severe drop only
    assert screens.is_background({"marker": "Cy5"}) and screens.is_background({"original_marker": "TRITC"})
    assert not screens.is_background({"marker": "CD8"})


def test_spearman_matrix_any_width():
    t = np.array([[1, 2, 3], [2, 4, 1], [3, 6, 2], [4, 8, 5]], float)
    assert screens.spearman_matrix(t[:, :1]).shape == (1, 1)
    two = screens.spearman_matrix(t[:, :2])  # scipy alone returns a scalar here
    assert two.shape == (2, 2) and abs(two[0, 1] - 1) < 1e-9
    assert screens.spearman_matrix(t).shape == (3, 3)
