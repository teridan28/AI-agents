"""Single entry point: analyze(payload: dict) -> dict (JSON-serializable, no file I/O, no global state)."""
from __future__ import annotations
import io, json
import numpy as np
import pandas as pd
from ._utils import as_spectra, to_jsonable
from .classification import interpret_ratios
from .deconvolution import deconvolve
from .parsing import parse_table, parse_metadata, metadata_from_pattern
from .pigments import get_preset
from .preprocessing import preprocess, has_nir_window, _opt
from .qc import run_qc, has_errors, noise_stride

VERSION = "0.2.1"
# Benchmark result (README, "Benchmark"): NO method dominates. NNLS (fixed template shapes: low variance, bias
# grows with template mismatch) wins when the references fit well or the noise is high; the Gaussian fit
# (free shapes: low bias, higher variance) wins for modest noise and band positions >= ~3 nm off the template.
# NNLS is kept as the primary method, but both are always run (method="both") and a METHODS_DISAGREE finding
# is raised when they differ. Revisit once MEASURED reference spectra replace the parametric placeholders.
DEFAULT_METHOD = "nnls"
# Relative difference between the two methods that triggers METHODS_DISAGREE, per ratio. Calibrated on
# synthetic data (README): Car/Chl differs between methods by ~20 % even when NNLS is right (the free Gaussian
# Soret band is collinear with the carotenoid bands), so it needs a looser tolerance; APC/PC is hard for both.
DISAGREE_TOL = {"PC/Chl": 0.25, "PBS/Chl": 0.25, "Car/Chl": 0.50, "APC/PC": 0.50}
DEFAULT_UNCERTAINTY = {"method": "bootstrap", "n": 30, "seed": 0}
_RESERVED = {"method", "range", "options", "uncertainty", "gaussian", "nnls"}


def _methods(spec):
    if spec in (None, "both"):
        return [DEFAULT_METHOD] + [m for m in ("gaussian", "nnls") if m != DEFAULT_METHOD]
    return [spec] if isinstance(spec, str) else list(spec)


def analyze(payload: dict) -> dict:
    """Run the full chain: parsing -> QC -> preprocessing -> deconvolution -> derived parameters -> interpretation.

    payload keys (all but 'spectra' optional):
      spectra        parsed spectra dict, or pasted text / bytes / path (parsed with parse_table)
      metadata       {sample: {...}} or table; a 'group' field defines replicate groups
      grouping       {'pattern': regex with named groups, 'by': [group names]}: derives metadata and replicate groups
                     from sample names when no metadata is given (see parsing.metadata_from_pattern)
      organism       name of a preset (pigments.PRESETS, e.g. 'synechocystis'): band positions of the reference
                     spectra / Gaussian bands and pigments to exclude (e.g. no phycoerythrin); explicit options win
      qc             kwargs of run_qc
      preprocessing  {'scattering': 'power_law'|'offset'|None, 'smoothing': 'savgol', 'normalise': ..,
                      'average_replicates': bool, 'drop': [names]}
      deconvolution  {'method': 'nnls'|'gaussian'|'both'|[..], 'range': [lo, hi], 'baseline': ..,
                      'gaussian': {..}, 'nnls': {..}}  (default baseline: joint 'power_law' unless a
                      scattering correction is requested in preprocessing)
      uncertainty    {'method': 'bootstrap'|'monte_carlo', 'n': 30, 'seed': 0}; n=0 disables
      interpret      bool (default True) - rule-based interpretation of the ratios
    """
    p = dict(payload)
    spectra = p["spectra"]
    spectra = as_spectra(spectra if isinstance(spectra, dict) else parse_table(spectra))
    meta = parse_metadata(p["metadata"]) if p.get("metadata") is not None else spectra.get("metadata") or {}
    if p.get("grouping") and not meta:
        meta = metadata_from_pattern(list(spectra["samples"]), **p["grouping"])
    groups = {n: m.get("group") for n, m in meta.items() if isinstance(m, dict) and m.get("group")}
    qc = run_qc(spectra, groups=groups, **(p.get("qc") or {}))
    pre_cfg = dict(p.get("preprocessing") or {})
    skipped = None
    sc_opt = _opt(pre_cfg.get("scattering"))
    if sc_opt is not None and sc_opt.get("method", "power_law") == "power_law" \
            and not has_nir_window(spectra["wavelength"], sc_opt.get("window", (710.0, None))):
        skipped = ("Separate power-law scattering correction needs >= 15 points at >= 710 nm, but the spectrum "
                   f"ends at {float(spectra['wavelength'].max()):.0f} nm. The scattering is fitted jointly with the "
                   "pigment bands instead.")
        qc.append({"code": "SCATTERING_FALLBACK", "severity": "warning", "message": skipped, "sample": None, "value": None})
        pre_cfg["scattering"] = None
    pre, log = preprocess(spectra, pre_cfg, groups)
    if skipped:
        log.append({"step": "scattering", "params": {"skipped": True, "reason": skipped}})
    dcfg = p.get("deconvolution") or {}
    methods = _methods(dcfg.get("method"))
    shared = {**{k: v for k, v in dcfg.items() if k not in _RESERVED}, **(dcfg.get("options") or {})}
    shared.setdefault("baseline", "none" if pre_cfg.get("scattering") else "power_law")
    if p.get("organism"):
        preset = get_preset(p["organism"])
        shared.setdefault("preset", p["organism"])
        if "PE" in preset.get("exclude_pigments", ()):
            shared.setdefault("include_pe", False)
    unc = p.get("uncertainty", DEFAULT_UNCERTAINTY)
    stride = noise_stride(spectra)
    if unc and stride > 1 and unc.get("method") == "monte_carlo":
        unc = {**unc, "noise_stride": stride}
    wl, S = pre["wavelength"], pre["samples"]
    if dcfg.get("range"):
        m = (wl >= dcfg["range"][0]) & (wl <= dcfg["range"][1])
        wl, S = wl[m], {n: y[m] for n, y in S.items()}
    out = {"version": VERSION, "qc": qc, "qc_has_errors": has_errors(qc), "preprocessing_log": log,
           "default_method": methods[0], "methods": methods, "wavelength": wl, "deconvolution": {},
           "ratios": {}, "ratios_by_method": {}, "pigments": {}, "interpretation": {}, "metadata": meta,
           "settings": to_jsonable({k: v for k, v in p.items() if k not in ("spectra", "metadata")})}
    for name, y in S.items():
        out["deconvolution"][name], out["ratios_by_method"][name] = {}, {}
        for m in methods:
            opts = {**shared, **(dcfg.get(m) or {})}
            try:
                res = deconvolve(wl, y, m, uncertainty=unc if unc else None, **opts)
            except Exception as e:  # keep going; report structured failure
                out["qc"].append({"code": "FIT_FAILED", "severity": "error", "sample": name,
                                  "message": f"{m} fit failed: {e}", "value": None})
                continue
            out["deconvolution"][name][m] = res
            out["ratios_by_method"][name][m] = res["ratios"]
        both = out["ratios_by_method"][name]
        if len(both) >= 2:
            (m1, r1), (m2, r2) = list(both.items())[:2]
            diffs = {}
            for k, tol in DISAGREE_TOL.items():
                a, b = r1.get(k), r2.get(k)
                if a is not None and b is not None and np.isfinite(a) and np.isfinite(b) and (a + b) > 0:
                    d = abs(a - b) / ((a + b) / 2)
                    if d > tol:
                        diffs[k] = round(float(d), 3)
            if diffs:
                out["qc"].append({"code": "METHODS_DISAGREE", "severity": "warning", "sample": name, "value": diffs,
                                  "message": f"{name}: {m1} and {m2} disagree in {', '.join(diffs)} "
                                             f"(relative difference {', '.join(f'{v:.0%}' for v in diffs.values())}). "
                                             "Treat these ratios as unreliable (template mismatch, "
                                             "scattering or overlapping bands) and inspect the residuals."})
        first = next((m for m in methods if m in out["deconvolution"][name]), None)
        if first:
            r = out["deconvolution"][name][first]
            out["ratios"][name] = r["ratios"]
            out["pigments"][name] = r["pigments"]
            if p.get("interpret", True):
                out["interpretation"][name] = interpret_ratios(r["ratios"], p.get("thresholds"))
    return to_jsonable(out)


def to_json(result: dict) -> str:
    """Session file: the full result (incl. settings and preprocessing log) as JSON text."""
    return json.dumps(to_jsonable(result))


def from_json(text: str) -> dict:
    return json.loads(text)


def export_excel(result: dict) -> bytes:
    """Excel workbook as bytes (ratios, pigments, bands, fit quality, QC). Nothing is written to disk."""
    rat, pig, bands, fit = [], [], [], []
    for n, by in result["deconvolution"].items():
        for m, r in by.items():
            unc = (r.get("uncertainty") or {}).get("metrics", {})
            rat.append({"sample": n, "method": m, **{k: v for k, v in r["ratios"].items()},
                        **{f"{k} sd": unc[f"ratio:{k}"]["sd"] for k in r["ratios"] if f"ratio:{k}" in unc}})
            pig.append({"sample": n, "method": m, **{f"{k} area": v["area"] for k, v in r["pigments"].items()},
                        **{f"{k} share": v["share"] for k, v in r["pigments"].items()}})
            bands += [{"sample": n, "method": m, **b} for b in r["bands"]]
            fit.append({"sample": n, "method": m, **r["fit"]})
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as xw:
        for name, rows in (("Ratios", rat), ("Pigments", pig), ("Bands", bands), ("Fit", fit),
                           ("QC", [{k: v for k, v in f.items()} for f in result["qc"]])):
            pd.DataFrame(rows if rows else [{}]).to_excel(xw, sheet_name=name, index=False)
    return buf.getvalue()
