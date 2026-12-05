"""Pigment concentrations from absorbance of extracts (not from whole-cell spectra).

Methanol extract -> chlorophyll a and carotenoids; PBS extract -> phycocyanin and allophycocyanin.
All results are in ug/ml of the measured extract (multiplied by the dilution factor where given).

Equations:
  Chl a  = 12.9447 (A665 - A720)                                  Ritchie 2006, methanol
  Car    = (1000 (A470 - A720) - 2.86 Chl) / 221                  Wellburn 1994
  PC     = ((A615 - A720) - 0.474 (A652 - A720)) / 5.34 * 1000    Bennett & Bogorad 1973
  APC    = ((A652 - A720) - 0.208 (A615 - A720)) / 5.09 * 1000    Bennett & Bogorad 1973
A720 is subtracted as the baseline (scattering / cuvette). Other solvents or coefficients are not
built in: use concentration_from_extinction with your own extinction coefficient.
"""
import numpy as np

# Linear range of the spectrophotometer, checked on the raw absorbances used by each extract.
LINEAR_RANGE = {"methanol": (0.01, 2.5), "pbs": (0.1, 3.0)}
_CHECKED = {"methanol": (470, 665), "pbs": (615, 652)}
_ALIASES = {"meoh": "methanol", "methanol": "methanol", "pbs": "pbs", "chl_car": "methanol", "pbs_extract": "pbs"}


def _kind(kind):
    try:
        return _ALIASES[str(kind).lower()]
    except KeyError:
        raise ValueError(f"unknown extract type '{kind}', use 'methanol' or 'pbs'") from None


def chl_car_methanol(a470, a665, a720=0.0, dilution=1.0):
    """Chlorophyll a and total carotenoids (ug/ml) from a methanol extract. Accepts floats or arrays."""
    a470, a665, a720 = (np.asarray(x, float) for x in (a470, a665, a720))
    chl = 12.9447 * (a665 - a720)
    car = (1000 * (a470 - a720) - 2.86 * chl) / 221
    return {"chl": chl * dilution, "car": car * dilution}


def phycobiliproteins_pbs(a615, a652, a720=0.0, dilution=1.0):
    """Phycocyanin and allophycocyanin (ug/ml) from a PBS extract, multiplied by the dilution factor."""
    a615, a652, a720 = (np.asarray(x, float) for x in (a615, a652, a720))
    x615, x652 = a615 - a720, a652 - a720
    return {"pc": (x615 - 0.474 * x652) / 5.34 * 1000 * dilution,
            "apc": (x652 - 0.208 * x615) / 5.09 * 1000 * dilution}


def concentration_from_extinction(absorbance, extinction, path_length=1.0, baseline=0.0, dilution=1.0):
    """Beer-Lambert: c = (A - baseline) / (extinction * path_length) * dilution.

    The unit of c follows the unit of the extinction coefficient (e.g. L g-1 cm-1 -> g/L).
    """
    if extinction == 0 or path_length == 0:
        raise ValueError("extinction and path_length must be non-zero")
    return (np.asarray(absorbance, float) - baseline) / (extinction * path_length) * dilution


def check_linear_range(kind, absorbances, linear_range=None):
    """True where all absorbances used for this extract type lie inside the linear range.

    absorbances: dict {nm: value or array} with the raw absorbance at the wavelengths of the extract
    (methanol: 470 and 665, PBS: 615 and 652). NaN counts as outside.
    """
    kind = _kind(kind)
    lo, hi = linear_range or LINEAR_RANGE[kind]
    ok = True
    for nm in _CHECKED[kind]:
        v = np.asarray(absorbances[nm], float)
        ok = ok & (v >= lo) & (v <= hi)       # NaN compares False
    return ok


def _at(wl, y, nm):
    """Absorbance at nm: exact point when present, otherwise linear interpolation (never extrapolates)."""
    if nm < wl.min() or nm > wl.max():
        return np.nan
    return float(np.interp(nm, wl, y))


def extract_concentrations(spectra, kind, dilution=None, linear_range=None, baseline_nm=720):
    """Concentrations for every sample of a spectra dict ({'wavelength', 'samples': {name: array}}).

    kind      'methanol' (Chl, Car) or 'pbs' (PC, APC)
    dilution  None, one number, or {sample: factor} (PBS extracts are sometimes diluted before measuring)
    Returns {sample: {..., 'in_linear_range': bool, 'dilution': factor}}; the ratios PC/Chl etc. need both
    extracts and are left to the caller. Samples without the required wavelengths get NaN.
    """
    kind = _kind(kind)
    wl = np.asarray(spectra["wavelength"], float)
    out = {}
    for name, y in spectra["samples"].items():
        y = np.asarray(y, float)
        f = dilution.get(name, 1.0) if isinstance(dilution, dict) else (1.0 if dilution is None else float(dilution))
        raw = {nm: _at(wl, y, nm) for nm in _CHECKED[kind] + (baseline_nm,)}
        a720 = raw[baseline_nm]
        if kind == "methanol":
            res = chl_car_methanol(raw[470], raw[665], a720, f)
        else:
            res = phycobiliproteins_pbs(raw[615], raw[652], a720, f)
        res = {k: float(v) for k, v in res.items()}
        res.update(dilution=f, in_linear_range=bool(check_linear_range(kind, raw, linear_range)))
        out[str(name)] = res
    return out
