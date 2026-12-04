"""Analysis of the 'Izrael' dataset: whole-cell spectra + independent extraction measurements.

    python analyze_izrael.py --data folder_with_the_three_xlsx --out izrael_results

Inputs (names as received):
    Whole_cell_spectra_Izrael.xlsx   whole cells, 400-750 nm, header in row 1
    Phycobilisomes_izrael.xlsx       PBS extract (PBS blank), 500-750 nm, notes in row 1, header in row 2
    Chl__car_Izrael.xlsx             methanol extract, 400-750 nm, header in row 1
Needs cyanospectra >= 0.2.0 (pip install -e <cyanospectra folder>).

What it does and why (see the Word document / chat for the theory):
  1. whole-cell spectra -> cyanospectra.analyze (NNLS and Gaussian, scattering fitted jointly)
  2. extracts -> concentrations with the published equations
       Chl a, Car : Ritchie 2006 / Wellburn 1994   (Zavrel et al. 2015, Bio-protocol e1467)
       PC, APC    : Bennett & Bogorad 1973          (Zavrel et al. 2018, JoVE 58076)
  3. compare ONLY ratios that do not depend on the sample volume: Car/Chl (one methanol extract) and
     APC/PC (one PBS extract). PC/Chl would mix two different extractions and is not validated.
Facts confirmed by the person who measured, and what is still open: see ASSUMPTIONS below.
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import pearsonr, spearmanr

import cyanospectra as cs
from cyanospectra import viz

warnings.filterwarnings("ignore")

ASSUMPTIONS = [
    "CONFIRMED by the person who measured: LL/LH/HL/HH = light x CO2 (L = low, H = high, in this order).",
    "CONFIRMED: 1st number = independent culture (biological replicate), 2nd number = growth phase (1 exponential, 2 early linear, 3 linear).",
    "CONFIRMED: 'LL 1_2' is the same sample in all three files.",
    "CONFIRMED: extracts = 1 ml culture + 1 ml solvent (methanol for Chl/Car, PBS for PC/APC); whole cells are measured directly.",
    "CONFIRMED: HL has only two biological replicates (no HL 3_x).",
    "STILL OPEN: why HH 3_2 has its Qy maximum at ~697 nm; whether whole-cell samples were diluted to a similar density; which blank was used.",
    "From the source paper (Zavrel et al. 2021, Algal Research 56:102328): whole-cell spectra were recorded with a Shimadzu UV-2450 + integrating sphere ISR-240A.",
]
LIN_CHL = (0.01, 2.5)    # linear range of the Shimadzu UV-2600 in the Chl/Car protocol (note 5)
LIN_PBS = (0.10, 3.0)    # linear range in the JoVE phycobiliprotein protocol


def load(path, header_row, first_row):
    ws = openpyxl.load_workbook(path, data_only=True)["Sheet1"]
    hdr = [c.value for c in ws[header_row]]
    notes = [c.value for c in ws[1]] if header_row == 2 else [None] * len(hdr)
    df = pd.DataFrame([[c.value for c in r] for r in ws.iter_rows(min_row=first_row, max_row=ws.max_row)])
    wl = df[0].astype(float).values
    cols, dil = {}, {}
    for j, h in enumerate(hdr):
        if j == 0 or h is None:
            continue
        key = str(h).strip()
        cols[key] = df[j].astype(float).values
        n = str(notes[j]) if notes[j] else ""
        dil[key] = 10 if "10x" in n else 2 if "2x" in n else 1
    return wl, cols, dil


def at(wl, y, w):
    return float(y[int(np.argmin(abs(wl - w)))])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=".")
    ap.add_argument("--out", default="izrael_results")
    ap.add_argument("--boot", type=int, default=20, help="bootstrap repetitions (0 = off)")
    a = ap.parse_args(argv)
    d, out = Path(a.data), Path(a.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    wl, wc, _ = load(d / "Whole_cell_spectra_Izrael.xlsx", 1, 2)
    wlp, pb, dil = load(d / "Phycobilisomes_izrael.xlsx", 2, 3)
    wlc, ch, _ = load(d / "Chl__car_Izrael.xlsx", 1, 2)

    # ---- 1. whole cells ---------------------------------------------------------------------
    samples = {k.replace(" ", "_", 1): y for k, y in wc.items() if k != "Blank" and not np.isnan(y).all()}
    sp = {"wavelength": wl, "samples": samples, "metadata": {}, "source": {"step_raw": 1.0, "step": 1.0}}
    # replicate groups = same condition and same 2nd index (1st index = biological replicate, 2nd = growth phase; confirmed)
    meta = {n: {"group": f"{n.split('_')[0]}_t{n.split('_')[2]}"} for n in samples}
    res = cs.analyze({"spectra": sp, "metadata": meta, "deconvolution": {"method": "both"},
                      "uncertainty": {"method": "bootstrap", "n": a.boot, "seed": 0}})
    names = list(samples)

    # ---- 2. extracts ---------------------------------------------------------------------------
    rows = []
    for n in names:
        k = n.replace("_", " ", 1)
        r = {"sample": n, "condition": n.split("_")[0], "bio_rep": n.split("_")[1], "series": n.split("_")[2]}
        y = ch[k]
        a470, a665, a720 = at(wlc, y, 470), at(wlc, y, 665), at(wlc, y, 720)
        chl = 12.9447 * (a665 - a720)
        car = (1000 * (a470 - a720) - 2.86 * chl) / 221
        r.update(chl_ug_ml=chl, car_ug_ml=car, A470=a470, A665=a665,
                 chlcar_in_linear_range=bool(LIN_CHL[0] <= min(a470, a665) and max(a470, a665) <= LIN_CHL[1]))
        r["car_chl_extract"] = car / chl if r["chlcar_in_linear_range"] else np.nan
        yp = pb.get(k)
        if yp is not None and not np.isnan(at(wlp, yp, 615)):
            a615, a652, p720 = at(wlp, yp, 615), at(wlp, yp, 652), at(wlp, yp, 720)
            pc = ((a615 - p720) - 0.474 * (a652 - p720)) / 5.34
            apc = ((a652 - p720) - 0.208 * (a615 - p720)) / 5.09
            r.update(dilution=dil[k], PC_mg_ml=pc * dil[k], APC_mg_ml=apc * dil[k], A615=a615, A652=a652,
                     pbs_in_linear_range=bool(LIN_PBS[0] <= min(a615, a652) and max(a615, a652) <= LIN_PBS[1]))
            r["apc_pc_extract"] = apc / pc if r["pbs_in_linear_range"] else np.nan
        else:
            r.update(pbs_in_linear_range=False, apc_pc_extract=np.nan)
        for m in ("nnls", "gaussian"):
            rb = res["ratios_by_method"][n][m]
            r.update({f"{m}_{q}": rb[q] for q in ("PC/Chl", "APC/PC", "Car/Chl", "PBS/Chl")})
            r[f"{m}_R2"] = res["deconvolution"][n][m]["fit"]["r2"]
            r[f"{m}_RMSE"] = res["deconvolution"][n][m]["fit"]["rmse"]
        r["methods_disagree"] = any(f["code"] == "METHODS_DISAGREE" and f["sample"] == n for f in res["qc"])
        rows.append(r)
    T = pd.DataFrame(rows)

    # ---- 3. validation --------------------------------------------------------------------------
    val = []
    bad = set(T.loc[T["nnls_R2"] < 0.90, "sample"])          # fits that failed (e.g. HH_3_2, R2 0.78)
    for subset, excl in (("all samples", set()), ("without failed fits", bad)):
        for m in ("nnls", "gaussian"):
            for ratio, ext in (("Car/Chl", "car_chl_extract"), ("APC/PC", "apc_pc_extract")):
                s = T[~T["sample"].isin(excl)].dropna(subset=[ext])
                x, y = s[f"{m}_{ratio}"].values, s[ext].values
                rx, ry = x.copy(), y.copy()
                for c in s["condition"].unique():
                    mk = (s["condition"] == c).values
                    rx[mk] -= x[mk].mean(); ry[mk] -= y[mk].mean()
                val.append({"subset": subset, "method": m, "ratio": ratio, "n": len(s),
                            "spearman_all": spearmanr(x, y)[0], "pearson_all": pearsonr(x, y)[0],
                            "spearman_within_condition": spearmanr(rx, ry)[0], "p_within": spearmanr(rx, ry)[1]})
    V = pd.DataFrame(val)

    cols = ["nnls_Car/Chl", "gaussian_Car/Chl", "car_chl_extract", "nnls_APC/PC", "gaussian_APC/PC", "apc_pc_extract",
            "nnls_PC/Chl", "gaussian_PC/Chl", "nnls_R2", "gaussian_R2"]
    M = T.groupby("condition")[cols].agg(["mean", "std"]).reindex(["LL", "LH", "HL", "HH"])
    M.columns = [f"{a}_{b}" for a, b in M.columns]

    qc = pd.DataFrame([{"code": f["code"], "severity": f["severity"], "sample": f.get("sample"), "message": f["message"]}
                       for f in res["qc"]])
    with pd.ExcelWriter(out / "izrael_results.xlsx") as xw:
        T.to_excel(xw, sheet_name="samples", index=False)
        V.to_excel(xw, sheet_name="validation", index=False)
        M.to_excel(xw, sheet_name="condition_means")
        qc.to_excel(xw, sheet_name="qc_findings", index=False)
        pd.DataFrame({"facts_and_open_points": ASSUMPTIONS}).to_excel(xw, sheet_name="assumptions", index=False)

    # ---- 4. figures -------------------------------------------------------------------------------
    from matplotlib.figure import Figure
    colors = {"LL": "#2a9d8f", "LH": "#8ab17d", "HL": "#e76f51", "HH": "#9d0208"}
    fig = Figure(figsize=(11, 4.6)); ax = fig.subplots(1, 2)
    for axx, ratio, ext, lab in ((ax[0], "Car/Chl", "car_chl_extract", "Car/Chl from methanol extract (mass ratio)"),
                                 (ax[1], "APC/PC", "apc_pc_extract", "APC/PC from PBS extract (mass ratio)")):
        s = T.dropna(subset=[ext])
        for c, g in s.groupby("condition"):
            axx.scatter(g[ext], g[f"nnls_{ratio}"], c=colors[c], label=c, s=36, edgecolor="k", lw=0.4)
        rho = V[(V.subset == "all samples") & (V.method == "nnls") & (V.ratio == ratio)].iloc[0]
        axx.set(xlabel=lab, ylabel=f"{ratio} fitted from whole-cell spectrum (NNLS, band-area ratio)",
                title=f"{ratio}: Spearman {rho.spearman_all:.2f} (all), {rho.spearman_within_condition:.2f} (within condition), n={int(rho.n)}")
        axx.title.set_fontsize(9)
    ax[0].legend(title="condition")
    fig.tight_layout(); fig.savefig(out / "figures" / "validation_vs_extraction.png", dpi=150)

    fig = Figure(figsize=(11, 4.2)); ax = fig.subplots(1, 2); x = np.arange(4); w = 0.38
    for axx, ratio, ext in ((ax[0], "Car/Chl", "car_chl_extract"), (ax[1], "APC/PC", "apc_pc_extract")):
        axx.bar(x - w / 2, M[f"{ext}_mean"], w, yerr=M[f"{ext}_std"], label="extraction (mass ratio)", color="#457b9d", capsize=3)
        axx.bar(x + w / 2, M[f"nnls_{ratio}_mean"], w, yerr=M[f"nnls_{ratio}_std"], label="NNLS fit (area ratio)", color="#e9c46a", capsize=3)
        axx.set_xticks(x); axx.set_xticklabels(M.index); axx.set(title=ratio, ylabel="ratio (mean +- SD)")
    ax[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out / "figures" / "condition_means.png", dpi=150)

    for n in ("LL_1_2", "HH_1_2"):
        for m in ("nnls", "gaussian"):
            viz.plot_deconvolution(res["deconvolution"][n][m], title=f"{n} - {m}").savefig(
                out / "figures" / f"fit_{n}_{m}.png", dpi=130)
    viz.plot_deconvolution(res["deconvolution"]["HH_3_2"]["nnls"], title="HH_3_2 - nnls (flagged outlier)").savefig(
        out / "figures" / "fit_HH_3_2_nnls_outlier.png", dpi=130)

    print(V.round(2).to_string(index=False))
    print("\nWritten to", out.resolve())


if __name__ == "__main__":
    main()
