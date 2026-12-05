from __future__ import annotations
import math, re
from pathlib import Path
import numpy as np

K_FWHM = 2.0 * math.sqrt(2.0 * math.log(2.0))  # FWHM = K_FWHM * sigma


def fwhm_to_sigma(f):
    return np.asarray(f, float) / K_FWHM


def gaussian(x, h, c, sigma):
    return h * np.exp(-((x - c) ** 2) / (2.0 * sigma ** 2))


def gaussian_area(h, sigma):
    return h * sigma * math.sqrt(2.0 * math.pi)


def trapz(y, x) -> float:
    f = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    return float(f(y, x))


def estimate_noise_sd(y, stride: int = 1) -> float:
    """Robust white-noise estimate from the THIRD difference: var(d3) = (1+9+9+1) sigma^2 = 20 sigma^2.

    Why d3 and not d2: a k-th difference cancels any polynomial of degree < k, so the third difference
    also removes the local curvature of the true spectrum, which leaks into d2 when points are far apart.
    The median absolute deviation (MAD) makes the estimate insensitive to the few places where a
    real band edge is sharp.

    stride: use every `stride`-th point. Needed when the spectrum was resampled onto a finer grid than the
    instrument measured: linear interpolation makes neighbouring points almost perfectly correlated, the
    difference then sees almost no noise and the estimate collapses to ~0.
    With stride = round(instrument step / grid step) only independently measured points are used.
    """
    y = np.asarray(y, float)
    y = y[np.isfinite(y)]
    y = y[:: max(int(stride), 1)]
    if y.size < 6:
        return float("nan")
    d3 = y[3:] - 3 * y[2:-1] + 3 * y[1:-2] - y[:-3]
    mad = np.median(np.abs(d3 - np.median(d3)))
    return float(1.4826 * mad / math.sqrt(20))


# A trailing number is a replicate index ONLY if it is introduced by an explicit replicate token
# ('rep', 'replicate', or a separated 'r'). A bare trailing number ('WT_24', 'WT_48', 'Syn_OD0.5')
# is usually a time point or a dose and must NOT be merged with its neighbours.
_REP = re.compile(r"(?:[_\-\s.]*rep(?:licate)?[_\-\s.]*|[_\-\s.]+r[_\-\s.]*)\d+$", re.I)


def group_of(name: str) -> str:
    """Replicate group of a sample name: 'WT_LL_rep2' -> 'WT_LL'. 'WT_24' stays 'WT_24'.

    For anything unusual, give the groups explicitly via metadata (field 'group').
    """
    g = _REP.sub("", str(name))
    return g if g else str(name)


def to_jsonable(o):
    if isinstance(o, dict):
        return {str(k): to_jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return to_jsonable(o.tolist())
    if isinstance(o, np.generic):
        return to_jsonable(o.item())
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, Path):
        return str(o)
    if hasattr(o, "to_dict"):  # e.g. a ReferenceLibrary passed as an option: keep the session file serialisable
        return to_jsonable(o.to_dict())
    return o


def as_spectra(obj) -> dict:
    """Normalise a spectra container: {'wavelength': array, 'samples': {name: array}}."""
    wl = np.asarray(obj["wavelength"], float)
    samples = {str(k): np.asarray(v, float) for k, v in obj["samples"].items()}
    for k, v in samples.items():
        if v.shape != wl.shape:
            raise ValueError(f"sample '{k}' has {v.size} points, wavelength has {wl.size}")
    out = dict(obj)
    out["wavelength"], out["samples"] = wl, samples
    return out
