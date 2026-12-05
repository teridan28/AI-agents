"""Organism presets, name-pattern grouping and session serialisation (added together; defaults must not change)."""
import numpy as np
import pytest
import cyanospectra as cs
from cyanospectra.pigments import nominal_bands, get_preset
from cyanospectra.classification import FEATURE_BANDS, features_from_result


def _one(wl, y, **payload):
    return cs.analyze({"spectra": {"wavelength": wl, "samples": {"x": y}}, "uncertainty": {"n": 0}, **payload})


# ---------------------------------------------------------------- defaults must stay exactly as before
def test_default_bands_and_library_unchanged():
    g = {b["name"]: b["centre"] for b in nominal_bands()}
    assert g["APC_650"] == 650.0 and g["Chl_678"] == 678.0 and g["PC_620"] == 620.0
    lib = cs.default_library()
    apc = lib.select("APC")["bands"][0]
    assert apc["centre"] == 650.0 and lib.version == "0.1.0"


def test_default_analysis_numbers_pinned():
    # re-pinned after merging v0.2.1: separable NNLS scattering exponent and the PE threshold change default numbers
    s = cs.generate_spectrum(seed=0, noise_sd=0.002, centre_jitter=1.0, fwhm_jitter=0.04)
    r = _one(s["wavelength"], s["absorbance"], deconvolution={"method": "both"})
    nn, ga = r["ratios_by_method"]["x"]["nnls"], r["ratios_by_method"]["x"]["gaussian"]
    assert nn["PC/Chl"] == pytest.approx(0.5484722571, abs=1e-6)
    assert nn["APC/PC"] == pytest.approx(0.2919412698, abs=1e-6)
    assert ga["Car/Chl"] == pytest.approx(0.5165323289, abs=1e-6)


# ---------------------------------------------------------------- presets
def test_preset_changes_only_apc_and_keeps_names():
    g = {b["name"]: b["centre"] for b in nominal_bands()}
    p = {b["name"]: b["centre"] for b in nominal_bands("synechocystis")}
    assert set(g) == set(p)
    assert {k for k in g if g[k] != p[k]} == {"APC_650"} and p["APC_650"] == 660.0


def test_unknown_preset_raises_helpfully():
    with pytest.raises(KeyError, match="unknown organism preset"):
        get_preset("nonexistent")
    with pytest.raises(KeyError):
        nominal_bands("nonexistent")


def test_preset_library_is_separate_and_cached():
    lib = cs.default_library("synechocystis")
    assert lib.select("APC")["bands"][0]["centre"] == 660.0
    assert lib.version == "0.1.0+synechocystis"
    assert cs.default_library("synechocystis") is lib
    assert cs.default_library().select("APC")["bands"][0]["centre"] == 650.0   # generic one untouched
    assert lib.select("APC")["source"]                                       # origin is documented


def test_preset_excludes_pe_and_keeps_feature_bands():
    s = cs.generate_spectrum(seed=3, noise_sd=0.002, centre_jitter=1.0, preset="synechocystis")
    r = _one(s["wavelength"], s["absorbance"], organism="synechocystis", deconvolution={"method": "both"})
    d = r["deconvolution"]["x"]
    assert "PE" not in d["nnls"]["model"]["pigments"]
    assert not any(n.startswith("PE") for n in d["gaussian"]["model"]["bands"])
    f = features_from_result(d["gaussian"])
    names = cs.classification.feature_names()
    for b in FEATURE_BANDS:
        for k in ("centre", "fwhm"):
            assert np.isfinite(f[names.index(f"{k}:{b}")]), f"{k}:{b} missing"


def test_explicit_options_override_preset():
    s = cs.generate_spectrum(seed=3, noise_sd=0.002, preset="synechocystis")
    r = _one(s["wavelength"], s["absorbance"], organism="synechocystis",
             deconvolution={"method": "nnls", "include_pe": "auto"})
    assert len(r["deconvolution"]["x"]["nnls"]["model_selection"]) == 2    # PE and no-PE candidates compared


def _median_error(truth_preset, organism, ratio, n=15):
    errs = []
    for seed in range(n):
        s = cs.generate_spectrum(seed=seed, noise_sd=0.002, centre_jitter=0.5, fwhm_jitter=0.03, preset=truth_preset)
        kw = {"organism": organism} if organism else {}
        r = _one(s["wavelength"], s["absorbance"], deconvolution={"method": "nnls", "include_pe": False}, **kw)
        t = s["truth"]["ratios"][ratio]
        errs.append(abs(r["ratios"]["x"][ratio] - t) / t)
    return float(np.median(errs))


@pytest.mark.parametrize("ratio", ["PC/Chl", "PBS/Chl"])
def test_apc_position_mismatch_costs_accuracy(ratio):
    """A 10 nm error in the APC reference position (650 vs 660 nm) costs ~10 % in PC/Chl and PBS/Chl
    (measured: ~2 % matched vs ~11 % mismatched). APC/PC itself stays uncertain either way (7-10 %)."""
    assert _median_error("synechocystis", "synechocystis", ratio) < _median_error("synechocystis", None, ratio)
    assert _median_error(None, None, ratio) < _median_error(None, "synechocystis", ratio)


# ---------------------------------------------------------------- grouping by name pattern
PATTERN = {"pattern": r"^(?P<condition>[A-Z]{2}) (?P<replicate>\d)_(?P<phase>\d)$", "by": ["condition", "phase"]}


def test_metadata_from_pattern():
    m = cs.metadata_from_pattern(["LL 2_3", "bad name"], **PATTERN)
    assert m["LL 2_3"] == {"condition": "LL", "replicate": "2", "phase": "3", "group": "LL_3"}
    assert "bad name" not in m


def _phase_dataset():
    wl, S = cs.generate_spectrum(seed=0)["wavelength"], {}
    for rep in (1, 2, 3):
        for ph, k in ((1, 0.3), (2, 0.8), (3, 1.4)):
            comp = {"Chl": 20 * k, "Car": 11.8 * k, "PC": 10.4 * k, "APC": 2.7 * k, "PE": 0.0}
            S[f"LL {rep}_{ph}"] = cs.generate_spectrum(comp, noise_sd=0.0005, seed=rep * 10 + ph)["absorbance"]
    return {"wavelength": wl, "samples": S}


def test_pattern_grouping_averages_replicates_not_phases():
    """Names 'LL 1_2' = condition, replicate culture, growth phase. Since v0.2.0 the name-derived default no longer
    treats a trailing number as a replicate index (so it never merges phases of one culture); only the pattern
    groups the replicate cultures of one phase."""
    sp = _phase_dataset()
    run = lambda **kw: cs.analyze({"spectra": sp, "uncertainty": {"n": 0}, "deconvolution": {"method": "nnls"},
                                   "preprocessing": {"average_replicates": True}, **kw})
    default = run()["preprocessing_log"][0]["details"]
    fixed = run(grouping=PATTERN)["preprocessing_log"][0]["details"]
    assert set(default) == set(sp["samples"])                                # no replicate grouping: nothing merged
    assert set(fixed) == {"LL_1", "LL_2", "LL_3"}                            # one group per phase
    assert sorted(fixed["LL_2"]) == ["LL 1_2", "LL 2_2", "LL 3_2"]           # the three replicate cultures of phase 2


def test_explicit_metadata_wins_over_pattern():
    sp = _phase_dataset()
    meta = {n: {"group": "all"} for n in sp["samples"]}
    r = cs.analyze({"spectra": sp, "uncertainty": {"n": 0}, "deconvolution": {"method": "nnls"}, "metadata": meta,
                    "grouping": PATTERN, "preprocessing": {"average_replicates": True}})
    assert set(r["preprocessing_log"][0]["details"]) == {"all"}


# ---------------------------------------------------------------- serialisable session with a custom library
def test_session_json_with_custom_library():
    s = cs.generate_spectrum(seed=1, noise_sd=0.002)
    lib = cs.ReferenceLibrary.from_json(cs.default_library().to_json())
    r = _one(s["wavelength"], s["absorbance"], deconvolution={"method": "nnls", "nnls": {"library": lib}})
    back = cs.from_json(cs.to_json(r))            # used to raise TypeError: ReferenceLibrary is not JSON serializable
    assert back["ratios"]["x"]["PC/Chl"] == pytest.approx(r["ratios"]["x"]["PC/Chl"])
