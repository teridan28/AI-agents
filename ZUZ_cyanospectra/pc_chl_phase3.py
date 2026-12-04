"""PC/Chl and PBS/Chl from whole-cell spectra vs. extracts, and the growth-phase-3 extraction efficiency of PC.

    python pc_chl_phase3.py --data <folder with the 3 xlsx>

Why this is allowed: all extracts were made from 1 ml culture in 1 ml solvent (confirmed), so PC (PBS extract) and
Chl (methanol extract) can be compared as mass ratios. Each extract is checked against its linear range
(methanol 0.01-2.5, PBS 0.1-3.0). HH 3_2 (failed fit) is excluded.
Phase-3 'relative efficiency' = (extract PC/Chl divided by fitted PC/Chl) in phase 3, relative to the median of phases 1+2.
Reference run (NNLS, generic templates): PC/Chl Spearman 0.59 (n=27), PBS/Chl 0.56 (n=27), phase-3 median 0.52, p = 0.016.
"""
import argparse, warnings
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, mannwhitneyu
import cyanospectra as cs
from analyze_izrael import load, at

warnings.filterwarnings("ignore")
ap = argparse.ArgumentParser(); ap.add_argument("--data", default="."); a = ap.parse_args()
D = a.data.rstrip("/") + "/"
wl, wc, _ = load(D + "Whole_cell_spectra_Izrael.xlsx", 1, 2)
wlp, pb, dil = load(D + "Phycobilisomes_izrael.xlsx", 2, 3)
wlc, ch, _ = load(D + "Chl__car_Izrael.xlsx", 1, 2)
S = {k.replace(" ", "_", 1): y for k, y in wc.items() if k != "Blank" and not np.isnan(y).all()}
sp = {"wavelength": wl, "samples": S, "metadata": {}, "source": {"step_raw": 1.0, "step": 1.0}}
meta = {n: {"group": f"{n.split('_')[0]}_p{n.split('_')[2]}"} for n in S}
res = cs.analyze({"spectra": sp, "metadata": meta, "deconvolution": {"method": "both"}, "uncertainty": {"method": "bootstrap", "n": 0}})

rows = []
for n in S:
    if n == "HH_3_2":
        continue
    k = n.replace("_", " ", 1)
    y = ch[k]; a470, a665, a720 = at(wlc, y, 470), at(wlc, y, 665), at(wlc, y, 720)
    chl = 12.9447 * (a665 - a720)
    yp = pb.get(k)
    if yp is None or np.isnan(at(wlp, yp, 615)):
        continue
    a615, a652, p720 = at(wlp, yp, 615), at(wlp, yp, 652), at(wlp, yp, 720)
    if not (0.1 <= min(a615, a652) and max(a615, a652) <= 3.0 and 0.01 <= min(a470, a665) and max(a470, a665) <= 2.5):
        continue
    pc = (((a615 - p720) - 0.474 * (a652 - p720)) / 5.34) * dil[k]
    apc = (((a652 - p720) - 0.208 * (a615 - p720)) / 5.09) * dil[k]
    r = res["ratios_by_method"][n]["nnls"]
    rows.append(dict(n=n, cond=n.split("_")[0], phase=int(n.split("_")[2]), co2="high" if n[1] == "H" else "low",
                     pc_ext=pc / (chl / 1000), pbs_ext=(pc + apc) / (chl / 1000), pc_fit=r["PC/Chl"], pbs_fit=r["PBS/Chl"]))
V = pd.DataFrame(rows)
print(f"PC/Chl, PBS/Chl: extract (mass ratio) vs NNLS fit, n = {len(V)}")
for lab, col_e, col_f in (("PC/Chl", "pc_ext", "pc_fit"), ("PBS/Chl", "pbs_ext", "pbs_fit")):
    for sub_lab, sub in (("all phases", V), ("phases 1+2", V[V.phase < 3]), ("phase 3", V[V.phase == 3])):
        if len(sub) > 4:
            print(f"  {lab:8s} {sub_lab:11s} n={len(sub):2d}  Spearman {spearmanr(sub[col_f], sub[col_e])[0]:5.2f}  Pearson {pearsonr(sub[col_f], sub[col_e])[0]:5.2f}")
V["eff"] = V.pc_ext / V.pc_fit
V["rel"] = V.eff / V[V.phase < 3].eff.median()
p3 = V[V.phase == 3]; h = p3[p3.co2 == "high"].rel; l = p3[p3.co2 == "low"].rel
print(f"\nPhase-3 relative efficiency of PC extraction: median {p3.rel.median():.2f} (n={len(p3)}); "
      f"high CO2 {h.median():.2f} (n={len(h)}), low CO2 {l.median():.2f} (n={len(l)}); Mann-Whitney p = {mannwhitneyu(h, l).pvalue:.3f}")
