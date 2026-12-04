"""Does the 'synechocystis' preset (APC band at 660 nm, no PE) change the agreement with extracts? Only the APC centre varies.

    python apc_centre_scan.py --data <folder with the 3 xlsx>

Reference run (NNLS, PE excluded, joint power-law baseline, n about 30; differences of 0.03-0.07 are inside the sampling
error, confidence intervals were NOT computed):
    650 nm (generic):  Car/Chl 0.92  PC/Chl 0.59  PBS/Chl 0.56  APC/PC 0.72
    660 nm (preset)  :  Car/Chl 0.93  PC/Chl 0.59  PBS/Chl 0.53  APC/PC 0.79      (residual RMSE 0.0043 in both)
"""
import argparse, warnings
import numpy as np
from scipy.stats import spearmanr
from cyanospectra.reference import ReferenceLibrary
from cyanospectra.pigments import PIGMENT_BANDS
from cyanospectra.deconvolution import NNLSDeconvolver
from analyze_izrael import load, at

warnings.filterwarnings("ignore")
ap = argparse.ArgumentParser(); ap.add_argument("--data", default="."); a = ap.parse_args()
D = a.data.rstrip("/") + "/"
wl, wc, _ = load(D + "Whole_cell_spectra_Izrael.xlsx", 1, 2)
wlp, pb, dil = load(D + "Phycobilisomes_izrael.xlsx", 2, 3)
wlc, ch, _ = load(D + "Chl__car_Izrael.xlsx", 1, 2)
S = {k.replace(" ", "_", 1): y for k, y in wc.items() if k not in ("Blank", "HH 3_2") and not np.isnan(y).all()}
PIGS = ["Chl", "Car", "PC", "APC"]


def ext(n):
    k = n.replace("_", " ", 1); y = ch[k]
    a470, a665, a720 = at(wlc, y, 470), at(wlc, y, 665), at(wlc, y, 720)
    chl = 12.9447 * (a665 - a720); car = (1000 * (a470 - a720) - 2.86 * chl) / 221
    okc = 0.01 <= min(a470, a665) and max(a470, a665) <= 2.5
    e = {"car": car / chl if okc else np.nan, "apc": np.nan, "pc": np.nan, "pbs": np.nan}
    yp = pb.get(k)
    if yp is not None and not np.isnan(at(wlp, yp, 615)):
        a615, a652, p720 = at(wlp, yp, 615), at(wlp, yp, 652), at(wlp, yp, 720)
        if 0.1 <= min(a615, a652) and max(a615, a652) <= 3.0:
            pc = (((a615 - p720) - 0.474 * (a652 - p720)) / 5.34) * dil[k]
            apc = (((a652 - p720) - 0.208 * (a615 - p720)) / 5.09) * dil[k]
            e["apc"] = apc / pc
            if okc:
                e["pc"] = pc / (chl / 1000); e["pbs"] = (pc + apc) / (chl / 1000)
    return e


E = {n: ext(n) for n in S}


def lib_with(apc_centre):
    lib = ReferenceLibrary(version="t", description="APC centre scan")
    for p in PIGS:
        bands = [{"centre": (apc_centre if p == "APC" else c), "fwhm": f, "height": h} for (c, f, h) in PIGMENT_BANDS[p]]
        lib.add({"id": f"{p}_x", "pigment": p, "origin": "in vivo", "method": "scan", "source": "scan", "bands": bands})
    return lib


print(f"{'APC centre':>10} {'RMSE':>7} | {'Car/Chl':>8} {'PC/Chl':>8} {'PBS/Chl':>8} {'APC/PC':>8}   (Spearman vs extract)")
for c in (645, 650, 655, 660, 665, 670):
    d = NNLSDeconvolver(library=lib_with(c), baseline="power_law", include_pe=False, select_model=False)
    R, rm = {}, []
    for n, y in S.items():
        s = d._solve(wl, y, PIGS); w = dict(zip(PIGS, s["w"])); rm.append(np.sqrt(np.mean((y - s["fitted"]) ** 2)))
        R[n] = {"car": w["Car"] / w["Chl"], "pc": w["PC"] / w["Chl"], "pbs": (w["PC"] + w["APC"]) / w["Chl"],
                "apc": w["APC"] / w["PC"] if w["PC"] > 0 else np.nan}
    r = []
    for k in ("car", "pc", "pbs", "apc"):
        x = np.array([R[n][k] for n in S]); y = np.array([E[n][k] for n in S]); m = ~np.isnan(x) & ~np.isnan(y)
        r.append(spearmanr(x[m], y[m])[0])
    print(f"{c:>8} nm {np.median(rm):7.4f} | {r[0]:8.2f} {r[1]:8.2f} {r[2]:8.2f} {r[3]:8.2f}" + ("   <- generic" if c == 650 else "   <- preset" if c == 660 else ""))
