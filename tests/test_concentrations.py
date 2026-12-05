import numpy as np
import pytest
import cyanospectra as cs


def test_chl_car_known_values():
    r = cs.chl_car_methanol(a470=0.5, a665=0.4, a720=0.0)
    assert r["chl"] == pytest.approx(12.9447 * 0.4)
    assert r["car"] == pytest.approx((1000 * 0.5 - 2.86 * 12.9447 * 0.4) / 221)


def test_baseline_a720_is_subtracted():
    a = cs.chl_car_methanol(0.6, 0.5, 0.1)
    b = cs.chl_car_methanol(0.5, 0.4, 0.0)
    assert a["chl"] == pytest.approx(b["chl"]) and a["car"] == pytest.approx(b["car"])


def test_phycobiliproteins_and_dilution():
    r1 = cs.phycobiliproteins_pbs(1.0, 0.5, 0.0)
    r10 = cs.phycobiliproteins_pbs(1.0, 0.5, 0.0, dilution=10)
    assert r1["pc"] == pytest.approx((1.0 - 0.474 * 0.5) / 5.34 * 1000)
    assert r1["apc"] == pytest.approx((0.5 - 0.208 * 1.0) / 5.09 * 1000)
    assert r10["pc"] == pytest.approx(10 * r1["pc"])


def test_arrays_supported():
    r = cs.chl_car_methanol(np.array([0.5, 0.6]), np.array([0.4, 0.5]))
    assert r["chl"].shape == (2,)


def test_beer_lambert():
    assert cs.concentration_from_extinction(0.5, 25.0, path_length=1, dilution=2) == pytest.approx(0.04)
    with pytest.raises(ValueError):
        cs.concentration_from_extinction(0.5, 0.0)


def test_linear_range_per_extract():
    assert cs.check_linear_range("methanol", {470: 0.5, 665: 0.5})
    assert not cs.check_linear_range("methanol", {470: 2.6, 665: 0.5})      # above 2.5
    assert not cs.check_linear_range("pbs", {615: 0.05, 652: 0.5})          # below 0.1
    assert not cs.check_linear_range("pbs", {615: np.nan, 652: 0.5})        # missing
    assert cs.check_linear_range("MeOH", {470: 0.5, 665: 0.5})              # alias
    with pytest.raises(ValueError):
        cs.check_linear_range("acetone", {})


def _spectra(values):
    wl = np.arange(400.0, 751.0)
    s = {}
    for name, d in values.items():
        y = np.full_like(wl, d.get("base", 0.0))
        for nm, v in d.items():
            if nm != "base":
                y[wl == nm] = v
        s[name] = y
    return {"wavelength": wl, "samples": s}


def test_extract_concentrations_methanol_and_pbs():
    sp = _spectra({"A": {470: 0.5, 665: 0.4, 720: 0.0}, "B": {470: 3.0, 665: 0.4, 720: 0.0}})
    r = cs.extract_concentrations(sp, "methanol")
    assert r["A"]["chl"] == pytest.approx(12.9447 * 0.4) and r["A"]["in_linear_range"]
    assert not r["B"]["in_linear_range"]
    sp = _spectra({"A": {615: 1.0, 652: 0.5, 720: 0.0}})
    r = cs.extract_concentrations(sp, "pbs", dilution={"A": 10})
    assert r["A"]["pc"] == pytest.approx(10 * (1.0 - 0.474 * 0.5) / 5.34 * 1000)
    assert r["A"]["dilution"] == 10


def test_missing_wavelength_gives_nan_and_out_of_range():
    sp = {"wavelength": np.arange(500.0, 600.0), "samples": {"A": np.full(100, 0.5)}}
    r = cs.extract_concentrations(sp, "methanol")
    assert np.isnan(r["A"]["chl"]) and not r["A"]["in_linear_range"]
