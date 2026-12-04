# Changelog

## 0.2.1 — first real-data check

* `validation/izrael/`: scripts for the real-data validation (whole cells vs extracts), GitHub Actions workflow (`.github/workflows/tests.yml`).

* New QC finding `PEAK_SHIFTED` (chlorophyll Qy maximum outside 670-690 nm). On the Izrael data it flags exactly one of 33
  spectra (697 nm); on synthetic data it stays silent until the band shift exceeds ~5 nm.
* README: results of the comparison with independent extractions and what they do and do not show.
* Tested and deliberately NOT added: calibration of band shapes on the data (better fit, no better ratios).

## 0.2.0 — review fixes

Found by probing v0.1 with realistic inputs; each fix has a regression test that fails on v0.1.

| # | Defect in v0.1 | Effect | Fix |
|---|---|---|---|
| 1 | `group_of` treated any trailing number as a replicate index | `WT_24/WT_48/WT_72` silently merged into one spectrum by `average_replicates`; false replicate QC | only `rep`/`replicate`/separated `r` + number count as replicates |
| 2 | `analyze()` with `scattering='power_law'` on a 400–700 nm spectrum raised `ValueError` | crash instead of a structured finding | `SCATTERING_FALLBACK` finding + joint fit |
| 3 | noise estimator on data resampled from a 2 or 5 nm grid returned ≈ 0 | QC noise check blind; Monte-Carlo uncertainty 0 | parser records instrument step; stride-aware third-difference estimator; `RESAMPLED` finding |
| 4 | NNLS fitted the scattering exponent `b` on a 0.25 grid | misfit as large as the noise; false PE in 25 % of spectra even with perfect templates | separable least squares: NNLS for weights, bounded 1-D optimiser for `b` |
| 5 | BIC model selection invented PE under template mismatch | false PE in 12–25 % (NNLS) | `pe_min_fraction` = 10 % of phycobiliprotein area, calibrated on the benchmark |
| 6 | benchmark never varied template mismatch while NNLS library = generator templates ("inverse crime") | "NNLS most robust" was an artefact; no method dominates | `mismatch` sweep; README states the real trade-off |
| 7 | no way to see when the two methods disagree | silent unreliable ratios | `METHODS_DISAGREE` with per-ratio tolerances, validated against truth |

Added: `examples/analyze_my_data.py`, CI workflow, `.gitignore`, 8 regression test cases (39 total).
Unchanged on purpose: `DEFAULT_METHOD = "nnls"` (evidence does not justify a switch), the Gaussian model structure
(constraining Soret/Q<sub>y</sub> heights to fix Car/Chl is a modelling decision left to the authors).
