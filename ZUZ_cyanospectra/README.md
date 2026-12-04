# cyanospectra

Open-source Python library for analysing and deconvoluting *in vivo* absorption spectra of cyanobacteria
(parsing → QC → preprocessing → deconvolution → derived parameters → visualisation / classification).

**Version 0.2.1.** See `CHANGELOG.md` for what changed after the first review and why.

## Repository layout

```
cyanospectra/            the library (parsing, QC, preprocessing, deconvolution, derived parameters, viz, classification)
tests/test_all.py        test-suite (pytest)
examples/                demo.py (synthetic data) and analyze_my_data.py (command-line analysis of your own file)
validation/izrael/       real-data validation scripts (data NOT included, see its README)
.github/workflows/      tests on Python 3.9-3.12 for every push (GitHub Actions)
CHANGELOG.md             what changed and why
```

## Install and run

```bash
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -e ".[dev]"      # core + pytest
pytest                       # 40 tests, ~15 s
python examples/demo.py      # synthetic example -> deconvolution.png, result.xlsx
```

Optional extras: `pip install -e ".[agent]"` (Anthropic SDK), `pip install -e ".[cnn]"` (PyTorch, only to *train* the 1D CNN).

## Analyse your own spectra

```bash
python examples/analyze_my_data.py data/spectra.xlsx --metadata data/meta.csv --out results
```

Input: first column = wavelength (nm), one column per sample, header row = sample names. Output in `results/`:
`qc_report.txt`, `summary.txt`, `results.json` (session file), `results.xlsx`, `figures/*.png`.
**Read `qc_report.txt` first.** Use `python examples/analyze_my_data.py --help` for all options.

From Python:

```python
import cyanospectra as cs

spectra = cs.parse_table("data/spectra.xlsx")             # or cs.parse_pasted(clipboard_text)
result = cs.analyze({
    "spectra": spectra,
    "deconvolution": {"method": "both"},                  # 'nnls' | 'gaussian' | 'both' (default)
    "uncertainty": {"method": "bootstrap", "n": 30, "seed": 0},
})
result["qc"]                         # structured findings: code, severity, message
result["ratios"]["WT_LL_rep1"]       # {"PC/Chl": .., "APC/PC": .., "Car/Chl": .., "PBS/Chl": ..}
result["ratios_by_method"]           # per-method values, to compare nnls vs gaussian
cs.viz.plot_deconvolution(result["deconvolution"]["WT_LL_rep1"]["nnls"])   # returns a Matplotlib Figure
```

Ratios are ratios of **integrated band areas** of the fitted pigment contributions, **not concentrations**
(extinction coefficients and the package effect are not corrected).

### Scattering: use the joint fit

By default the power-law scattering `A = a500·(λ/500 nm)^-b` is fitted **together** with the pigment bands.
Do **not** combine `"preprocessing": {"scattering": "power_law"}` with the Gaussian method unless you must:
extrapolating the scattering from the short 710–750 nm window gave 44 % median error for Gaussian in the benchmark
(6 % with the joint fit). If the spectrum ends below ~725 nm, `analyze()` falls back to the joint fit automatically
and reports `SCATTERING_FALLBACK`.

## Modules

| Step | Module | Notes |
|---|---|---|
| Synthetic generator | `synthetic` | seeded; known areas/centres/ratios; noise, power-law scattering, band jitter, overlap |
| Parsing | `parsing` | xlsx / delimited text / pasted text / bytes; delimiter + decimal comma auto-detected; 1 nm grid; remembers the instrument step |
| QC | `qc` | saturation, negatives, NaN, narrow range, noise (resampling-aware), low signal, outlier replicates, `RESAMPLED`, `PEAK_SHIFTED` (chlorophyll Qy maximum outside 670–690 nm) |
| Preprocessing | `preprocessing` | scattering (power law or offset), Savitzky–Golay, normalisation, replicate averaging; logged |
| Reference library | `reference`, `data/reference_library.json` | versioned; every record documents origin/solvent/method/source; add own spectra (JSON/CSV) |
| Deconvolution | `deconvolution` | `GaussianDeconvolver` (bounded LSQ, centre ±5 nm, FWHM bounds, AIC/BIC band selection) and `NNLSDeconvolver` (separable least squares for the scattering exponent), one interface |
| Uncertainty | `uncertainty` | residual bootstrap or Monte Carlo, seeded |
| Derived parameters | `derived` | band area/centre/FWHM/share, PC/Chl, APC/PC, Car/Chl, PBS/Chl (PE/PC if PE present) |
| Visualisation | `viz` | spectra, overlay, difference, 2nd/4th derivative, deconvolution + residuals, benchmark |
| Classification | `classification` | rule-based interpreter; PLS-DA/logreg on raw spectrum vs. mechanistic features; grouped CV; NumPy CNN inference |
| Benchmark | `benchmark` | error vs noise, overlap, scattering error **and template mismatch** |
| Entry point | `pipeline.analyze` | pure function: dict in, dict out |
| AI agent (optional) | `agent` | Claude tool-use definitions + loop; offline summary without any model |

## Benchmark (synthetic data; median relative error of the 4 ratios; 20 spectra per condition, seed 0)

| condition | Gaussian | NNLS |
|---|---|---|
| noise sd 0.001 / 0.003 / 0.01 | 4.2 / 9.2 / 15.3 % | 3.4 / 3.4 / 3.6 % |
| band widening ×1.0 / 1.15 / 1.3 | 7.4 / 10.7 / 15.2 % | 3.4 / 7.1 / 12.4 % |
| scattering removed with error 0 / +10 % / −10 % / +30 % | 7.4 / 47.0 / 23.5 / 44.8 % | 3.4 / 5.3 / 4.2 / 12.6 % |
| scattering fitted in NIR (710–750 nm) only | 43.6 % | 6.7 % |
| scattering fitted **jointly** with the bands | **6.2 %** | **3.6 %** |
| **template mismatch** (band centre ± nm / FWHM ± %): 0/0, 1/4, 3/8, 5/12 | 10.0 / 6.2 / 7.3 / 11.6 % | 0.1 / 3.6 / 8.8 / 14.1 % |

The first three sweeps keep the mismatch at the friendly 1 nm / 4 %. The last row is the one that decides which
method to trust on real data, because real bands never match a template exactly.

### Which method wins? Neither — it depends on noise and template mismatch

Joint baseline (= the `analyze()` default), 30 spectra × 3 seeds per cell, `*` = better method:

| mismatch | noise 0.001 (Gauss / NNLS) | noise 0.003 | noise 0.01 |
|---|---|---|---|
| 1 nm / 4 % | 5.0 / **4.4*** | 11.3 / **4.4*** | 18.0 / **4.3*** |
| 3 nm / 8 % | **5.3*** / 10.6 | **9.3*** / 10.5 | 15.4 / **10.6*** |
| 5 nm / 12 % | **12.8*** / 17.2 | **14.1*** / 17.3 | 17.6 / **17.3*** |

This is a bias–variance trade-off. NNLS (fixed template shapes) has low variance, so its error does not depend on
noise, but its bias grows with template mismatch. The Gaussian fit (free centres and widths) has low bias, but a
higher variance, so its error grows with noise.

The methods are also **complementary per ratio** (noise 0.002, joint baseline, 40 spectra):

| mismatch | PC/Chl (G / N) | APC/PC | Car/Chl | PBS/Chl |
|---|---|---|---|---|
| 0 nm / 0 % | 9.5 / 0.2 % | 8.3 / 0.3 % | 22.5 / 0.1 % | 7.7 / 0.1 % |
| 1 nm / 4 % | 7.6 / 2.5 % | 5.9 / 13.1 % | 21.0 / 4.4 % | 7.5 / 2.4 % |
| 3 nm / 8 % | 4.6 / 5.1 % | 13.2 / 35.1 % | 16.3 / 13.2 % | 7.1 / 7.0 % |

The Gaussian fit is structurally weak on **Car/Chl** (16–23 % at every mismatch): the free Chl Soret band is
collinear with the carotenoid bands. NNLS is weak on **APC/PC** once templates are off. `DEFAULT_METHOD` stays
`"nnls"`, but both methods always run and `METHODS_DISAGREE` is reported when they differ (see below).

### Safeguards calibrated on the benchmark

* **PE is only reported if it is ≥ 10 % of the phycobiliprotein area** (`pe_min_fraction`). Without it BIC reported
  a non-existent PE in 12–25 % of NNLS spectra, because the extra band absorbs template misfit. With it (fresh seed,
  3 nm / 8 % mismatch): false PE 2 % (NNLS) / 0 % (Gaussian); real PE at PE/PC = 0.2 found in 87 % / 98 %, at
  PE/PC ≥ 0.4 in 100 %. **Very faint PE (PE/PC ≈ 0.1) is deliberately suppressed.**
* **`METHODS_DISAGREE`** is raised per sample when the two methods differ by more than 25 % (PC/Chl, PBS/Chl) or
  50 % (Car/Chl, APC/PC). When templates fit (1 nm) it fires on 1–4 % of ratios; at 3 nm mismatch it fires on 34 % of
  APC/PC values, and 94 % of those are wrong by >25 %. It marks *disagreement*, not which method is wrong, and its
  absence is **not** proof of correctness (48 % of unflagged APC/PC values were still wrong at 3 nm).

## First check on real data (Izrael dataset: 4 conditions, whole cells + independent extractions)

Whole-cell spectra (33 usable) were compared with **independent** extraction measurements of the same samples:
Car/Chl from the methanol extract (Ritchie 2006, Wellburn 1994) and APC/PC from the PBS extract (Bennett & Bogorad
1973). Only ratios that do not depend on the sample volume were compared; extracts outside the spectrophotometer's
linear range were excluded. Script and results: `izrael_analysis.zip` (separate deliverable).

| ratio (NNLS, joint scattering, one failed spectrum excluded) | n | Pearson | Spearman within a condition |
|---|---|---|---|
| Car/Chl vs methanol extract | 30 | 0.95 | 0.86 |
| APC/PC vs PBS extract | 29 | 0.67 | 0.71 |

* The fitted Car/Chl follows the extract well; **absolute values do not agree** (band-area ratio is not a mass ratio).
* APC/PC is flat (~0.2) for most samples and separates only the highest values: **not validated**. PC/Chl was not
  validated at all (it would mix two different extractions).
* The built-in templates **do not fit real spectra**: NNLS R² 0.96-0.98, `METHODS_DISAGREE` on 33/33 spectra, four of
  seven Gaussian bands at the ±5 nm limit. Widening the Gaussian limits changes APC/PC from ~0 to 0.3-0.4 and PC/Chl by
  ~40 %: **Gaussian ratios depend on the limits you choose**.
* **A better fit is not a better ratio.** Calibrating the band shapes on two cultures and testing on the third halves
  the residual (0.0047 -> 0.0028 at ±5 nm, 0.0023 at ±12 nm), but agreement with the extractions does not improve
  (Car/Chl Pearson 0.95 -> 0.95; APC/PC 0.67 -> 0.64 -> 0.56). Extra freedom absorbs structure that is not a pigment.
  Calibration was therefore *not* added to the library.
* One spectrum (`HH 3_2`) had its Qy maximum at 697 nm: a bad measurement that no fit can repair. `PEAK_SHIFTED` flags it.
* Systematic residuals near 415, 575-590 and 690-705 nm suggest components missing from the model (e.g. the red tail of
  Qy); this is a hypothesis, not a result.

## Known limitations (please read)

* **The built-in reference library is a parametric placeholder** built from the same band templates as the
  synthetic generator. NNLS accuracy on real data depends entirely on measured references: add them
  (`ReferenceLibrary.add` / `add_csv`) and re-run `cs.run_benchmark()`.
* The two-band Chl model has no vibronic/Q<sub>x</sub> features in the 580–630 nm region, which overlaps PC. If your
  measured Chl reference shows such a shoulder, it will be attributed to PC and bias PC/Chl upwards (to be checked
  with real references).
* All benchmark numbers are for synthetic data. Validate on real cultures (e.g. extracted pigments).
* Bootstrap/Monte-Carlo uncertainty captures **noise only**, not systematic error. For spectra resampled from a
  coarse instrument grid (`RESAMPLED`), it is underestimated further, by at least ~√step.
* Replicate groups are recognised only from explicit tokens (`rep1`, `r2`, `replicate3`). `WT_24` is *not* a replicate.
  For other naming schemes pass a `group` column in the metadata.
* Rule-based thresholds and the synthetic LL/HL/N_lim classes are illustrative, not calibrated; because the classes
  are defined through the same ratios, "features beat raw spectrum" on synthetic data is **not** yet evidence.
* `train_cnn1d` (PyTorch) and the live agent loop were **not run** here (no torch / no API access).
* The test suite was run on Python 3.12 only; `pyproject.toml` promises ≥ 3.9 and CI tests 3.9–3.12.

## License
To be determined (decide before publishing: without a license, nobody is legally allowed to reuse the code).

## Roadmap status
✅ done · 🟡 done with a stated gap · ⬜ not done

- ✅ Synthetic spectra generator · ✅ Parsing · ✅ QC · ✅ Preprocessing · ✅ Deconvolution · ✅ Derived parameters
- ✅ Visualisation · ✅ Single `analyze()` entry point, JSON, Excel bytes
- 🟡 Reference library (placeholders only) · 🟡 Benchmark (synthetic only) · 🟡 Classification (uncalibrated, CNN untrained)
- ⬜ Measured reference spectra, real-data validation, license, example real dataset
