# Real-data validation: the "Izrael" batch-cultivation dataset

Scripts that compare the whole-cell deconvolution with independent extraction measurements. The data are **not part of
this repository** (batch-cultivation experiment of Zavřel et al. 2021, *Algal Research* 56:102328,
https://doi.org/10.1016/j.algal.2021.102328; `.gitignore` excludes `*.xlsx` and result folders). Put the three files in a
folder of your choice and pass it with `--data`.

## Input
| File | Content |
|---|---|
| `Whole_cell_spectra_Izrael.xlsx` | whole cells, 400-750 nm, header in row 1 (`Blank` column is ignored) |
| `Phycobilisomes_izrael.xlsx` | PBS extract (PC, APC), 500-750 nm, dilution notes in row 1 (`10x dilluted`), header in row 2 |
| `Chl__car_Izrael.xlsx` | methanol extract (Chl a, carotenoids), 400-750 nm, header in row 1 |

Sample names: `<light><CO2> <culture>_<phase>`, e.g. `LH 2_3`. L/H = low/high; culture = independent biological replicate;
phase 1 = exponential, 2 = early linear, 3 = linear (confirmed by the person who measured). HL has only two cultures.
Extracts: 1 ml culture + 1 ml solvent. Extract equations: Ritchie 2006 and Wellburn 1994 (Chl, Car; Zavřel et al. 2015),
Bennett & Bogorad 1973 (PC, APC; Zavřel et al. 2018). Extracts outside the linear range of the protocol are excluded.

## Run (needs `pip install -e .` in the repository root; run from this folder)
```bash
python analyze_izrael.py   --data <data folder> --out results   # whole-cell analysis, validation of Car/Chl and APC/PC, figures
python pc_chl_phase3.py    --data <data folder>                 # PC/Chl, PBS/Chl, phase-3 extraction efficiency
python apc_centre_scan.py  --data <data folder>                 # does the 'synechocystis' preset (APC 660 nm) matter?
cd experiments && IZRAEL_DATA=<data folder> python calib_cv.py  # calibrated templates: better fit, better ratios? (about 1 min)
```

## Numbers to check a run against (NNLS, generic templates, joint scattering fit)
| Check | Expected |
|---|---|
| `analyze_izrael.py`: Car/Chl vs methanol extract | n = 30, Spearman 0.92, Pearson 0.95 |
| `analyze_izrael.py`: APC/PC vs PBS extract | n = 29, Pearson 0.67, within-condition Spearman 0.71 |
| `pc_chl_phase3.py`: PC/Chl and PBS/Chl | n = 27, Spearman 0.59 and 0.56 |
| `pc_chl_phase3.py`: phase-3 relative efficiency of PC extraction | median 0.52, Mann-Whitney p = 0.016 (high vs low CO2) |
| `apc_centre_scan.py`: APC 650 nm vs 660 nm | Car/Chl 0.92 vs 0.93, PC/Chl 0.59 vs 0.59, PBS/Chl 0.56 vs 0.53, APC/PC 0.72 vs 0.79; RMSE 0.0043 in both |
| `calib_cv.py`: held-out residual RMSE | 0.00465 (nominal) -> 0.00276 (calibrated +-5 nm) -> 0.00231 (+-12 nm); Car/Chl Pearson stays 0.95, APC/PC 0.67 -> 0.64 -> 0.56 |
| QC | 33 usable whole-cell spectra, `PEAK_SHIFTED` only for `HH_3_2` (Qy maximum at 697 nm), `METHODS_DISAGREE` for all |

## What the results mean (and do not mean)
* Car/Chl from the whole-cell spectrum follows the extract well; PC/Chl and PBS/Chl only moderately; APC/PC is weak.
* Agreement is for the **ranking of samples**, not for absolute values (a band-area ratio is not a mass ratio).
* A better fit is not a better ratio: calibrating band shapes halves the residual but does not improve the ratios.
* In phase 3 the PBS extract gives about half of the PC expected from the spectrum, mainly at high CO2. The protocols warn
  that dense cultures leave pigment in the cells; this data cannot separate extraction from spectrum effects.
* Open points: why `HH_3_2` is shifted; whether whole-cell samples were diluted to similar density; which blank was used.
  The whole-cell spectra were recorded with an integrating sphere, so the scattering term of the model has no simple
  physical meaning here.
