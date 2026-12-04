"""Analyse YOUR spectra file end to end.

    python examples/analyze_my_data.py data/spectra.xlsx
    python examples/analyze_my_data.py data/spectra.csv --metadata data/meta.csv --out results
    python examples/analyze_my_data.py data/spectra.xlsx --method nnls --uncertainty 0 --figures none

Input : first column = wavelength (nm), every other column = one sample (header row = sample names).
Output: <out>/qc_report.txt, summary.txt, results.json (session file), results.xlsx, figures/*.png

The library itself never touches the disk (pure functions); all file input/output lives here.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

import cyanospectra as cs
from cyanospectra import agent, viz


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("spectra", help="Excel (.xlsx/.xls) or delimited text file with the spectra")
    ap.add_argument("--sheet", default=0, help="Excel sheet name or index (default 0)")
    ap.add_argument("--metadata", help="optional metadata table (first column = sample name; a 'group' column "
                                       "defines replicate groups)")
    ap.add_argument("--out", default="results", help="output folder (default: results)")
    ap.add_argument("--method", choices=["both", "nnls", "gaussian"], default="both",
                    help="deconvolution method; 'both' also enables the METHODS_DISAGREE check (default)")
    ap.add_argument("--scattering", choices=["joint", "power_law", "offset"], default="joint",
                    help="'joint' = fit scattering together with the bands (recommended, default); "
                         "'power_law' = separate NIR fit (needs data to >= 750 nm); 'offset' = subtract NIR mean")
    ap.add_argument("--smooth", action="store_true", help="apply Savitzky-Golay smoothing before fitting")
    ap.add_argument("--average-replicates", action="store_true", help="average replicates (group_of / metadata)")
    ap.add_argument("--uncertainty", type=int, default=30, help="bootstrap repetitions, 0 = off (default 30)")
    ap.add_argument("--figures", choices=["all", "none"], default="all")
    a = ap.parse_args(argv)

    out = Path(a.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    sheet = int(a.sheet) if str(a.sheet).isdigit() else a.sheet

    # 1. parse ---------------------------------------------------------------------------------------
    sp = cs.parse_table(Path(a.spectra), sheet_name=sheet)
    src = sp["source"]
    print(f"Parsed {len(sp['samples'])} samples, {sp['wavelength'][0]:.0f}-{sp['wavelength'][-1]:.0f} nm "
          f"(instrument step ~{src['step_raw']:g} nm, resampled to {src['step']:g} nm)")

    # 2. analyse -------------------------------------------------------------------------------------
    pre = {}
    if a.scattering != "joint":
        pre["scattering"] = a.scattering
    if a.smooth:
        pre["smoothing"] = "savgol"
    if a.average_replicates:
        pre["average_replicates"] = True
    payload = {"spectra": sp, "preprocessing": pre, "deconvolution": {"method": a.method},
               "uncertainty": {"method": "bootstrap", "n": a.uncertainty, "seed": 0}}
    if a.metadata:
        payload["metadata"] = cs.parse_metadata(a.metadata)
    res = cs.analyze(payload)

    # 3. report --------------------------------------------------------------------------------------
    qc_lines = [f"[{f['severity'].upper():7s}] {f['code']}: {f['message']}" for f in res["qc"]] or ["no findings"]
    (out / "qc_report.txt").write_text("\n".join(qc_lines) + "\n", encoding="utf-8")
    summary = agent.offline_summary(res)
    (out / "summary.txt").write_text(summary + "\n", encoding="utf-8")
    (out / "results.json").write_text(cs.to_json(res), encoding="utf-8")
    (out / "results.xlsx").write_bytes(cs.export_excel(res))
    print("\n=== QC ===\n" + "\n".join(qc_lines))
    print("\n=== RESULTS (ratios of integrated band areas, NOT concentrations) ===\n" + summary)

    # 4. figures -------------------------------------------------------------------------------------
    if a.figures == "all":
        viz.plot_spectra(sp).savefig(out / "figures" / "_all_spectra.png", dpi=150)
        for name, by in res["deconvolution"].items():
            for m, r in by.items():
                viz.plot_deconvolution(r, title=f"{name} - {m}").savefig(
                    out / "figures" / f"{_safe(name)}_{m}.png", dpi=130)
    print(f"\nWritten to: {out.resolve()}")
    if res["qc_has_errors"]:
        print("WARNING: QC reported errors - do not interpret the numbers before reading qc_report.txt",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
