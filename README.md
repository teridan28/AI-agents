# cyanospectra

Open-source Python library for analysing and deconvoluting *in vivo* absorption spectra of cyanobacteria
(parsing → QC → preprocessing → deconvolution → derived parameters → visualisation / classification).

## Install
```bash
pip install -e .            # core
pip install -e ".[dev]"     # + pytest
pip install -e ".[agent]"   # + anthropic SDK (optional AI agent)
pip install -e ".[cnn]"     # + torch (only to TRAIN the 1D CNN; inference is pure NumPy)
pytest                      # 44 tests
```

## Quick start
```python
import cyanospectra as cs

spectra = cs.parse_table("data/example_spectra.xlsx")      # or cs.parse_pasted(clipboard_text)
result = cs.analyze({
    "spectra": spectra,
    "preprocessing": {"smoothing": "savgol"},               # optional, logged
    "deconvolution": {"method": "both"},                    # 'nnls' | 'gaussian' | 'both'
    "uncertainty": {"method": "bootstrap", "n": 30, "seed": 0},
})
result["ratios"]    # {sample: {"PC/Chl": 0.52, "APC/PC": 0.26, "Car/Chl": 0.59, "PBS/Chl": 0.66}}
result["qc"]        # structured findings: code, severity, message
result["deconvolution"][sample]["gaussian"]["bands"]   # centre, FWHM, height, area, share
cs.viz.plot_deconvolution(result["deconvolution"][sample]["nnls"])   # returns a Matplotlib Figure
open("out.xlsx", "wb").write(cs.export_excel(result))
```
`analyze()` output is plain JSON-serializable (`cs.to_json(result)` = session file).
Note: `result["ratios"]` is keyed by sample, and comes from `result["default_method"]`
(per-method values: `result["ratios_by_method"]`).

Run `python examples/demo.py` for a complete synthetic example.

## Organism presets and replicate grouping
```python
result = cs.analyze({
    "spectra": spectra,
    "organism": "synechocystis",                       # opt-in preset, see below
    "grouping": {"pattern": r"^(?P<condition>[A-Z]{2}) (?P<replicate>\d)_(?P<phase>\d)$",
                 "by": ["condition", "phase"]},         # replicate groups from sample names such as 'LL 2_3'
    "deconvolution": {"method": "both"},
})
```
* **Presets** (`pigments.PRESETS`) are small, documented overrides of the generic band table; the defaults are
  unchanged. `"synechocystis"` puts the allophycocyanin band at its in vivo position of 660 nm (generic table:
  650 nm; Fuente et al. 2021, *Photosynth. Res.* 147:75-90, Table 1) and excludes phycoerythrin, which this organism
  does not have (otherwise the Gaussian fit selects a spurious PE band in most spectra). Band names never change,
  because model selection and `classification.FEATURE_BANDS` refer to them. Explicit options win
  (`"deconvolution": {"include_pe": "auto"}`). The matching parametric reference library is
  `cs.default_library("synechocystis")`. On synthetic data a 10 nm error in the APC position costs about 10 % in
  PC/Chl and PBS/Chl (median error ~2 % matched vs ~11 % mismatched); APC/PC stays uncertain (7-10 %) either way.
* **Grouping.** Without metadata the replicate group is derived from the sample name by stripping a trailing
  `_<digit>`. For names such as `LL 2_3` (condition, replicate culture, growth phase) that groups the *phases* of one
  culture. Pass `grouping` (or explicit `metadata` with a `group` field) to compare like with like in QC and replicate
  averaging. `cs.metadata_from_pattern(names, pattern, by)` returns the metadata.

## Modules
| Step | Module | Notes |
|---|---|---|
| Synthetic generator | `synthetic` | seeded; known areas/centres/ratios; noise, power-law scattering, band jitter, overlap |
| Parsing | `parsing` | xlsx / delimited text / pasted text / bytes; delimiter + decimal comma auto-detected; 1 nm grid |
| QC | `qc` | saturation, negatives, NaN, narrow range, noise, low signal, outlier replicates |
| Preprocessing | `preprocessing` | scattering (power law or offset), Savitzky–Golay, normalisation, replicate averaging; logged |
| Organism presets | `pigments.PRESETS`, `reference.default_library(preset)` | opt-in band-position overrides with a documented source; generic defaults untouched |
| Reference library | `reference`, `data/reference_library.json` | versioned; every record documents origin/solvent/method/source; add own spectra (JSON/CSV) |
| Deconvolution | `deconvolution` | `GaussianDeconvolver` (bounded LSQ, centre ±5 nm, FWHM bounds, AIC/BIC band selection) and `NNLSDeconvolver`, one interface |
| Uncertainty | `uncertainty` | residual bootstrap or Monte Carlo, seeded |
| Derived parameters | `derived` | band area/centre/FWHM/share, PC/Chl, APC/PC, Car/Chl, PBS/Chl (PE/PC if PE present) |
| Visualisation | `viz` | spectra, overlay, difference, 2nd/4th derivative, deconvolution + residuals, benchmark |
| Classification | `classification` | rule-based interpreter; PLS-DA/logreg on raw spectrum vs. mechanistic features; grouped CV; NumPy CNN inference |
| Benchmark | `benchmark` | error vs noise, overlap, scattering error |
| Entry point | `pipeline.analyze` | pure function: dict in, dict out |
| AI agent (optional) | `agent` | Claude tool-use definitions + loop; offline summary without any model |

Ratios are ratios of **integrated absorption (band areas)** of pigment contributions, not concentrations.
Scattering model: `A = a500·(λ/500 nm)^-b` (`a500` = scattering at 500 nm; equivalent to `a·λ^-b`).

## Benchmark result (synthetic, 6 spectra per condition, seed 0, median relative error of the 4 ratios)
| condition | Gaussian | NNLS |
|---|---|---|
| noise sd 0.001 / 0.003 / 0.01 | 3.7 / 6.9 / 13.8 % | 2.9 / 2.8 / 3.1 % |
| band widening ×1.0 / 1.15 / 1.3 | 6.8 / 13.3 / 21.1 % | 2.8 / 7.8 / 14.3 % |
| scattering removed with error 0 / +10 % / −10 % / +30 % | 6.8 / 49.4 / 12.1 / 42.0 % | 2.8 / 4.6 / 4.7 / 11.2 % |
| scattering fitted in NIR (710–750 nm) only | 46.7 % | 5.8 % |
| scattering fitted **jointly** with the bands | **3.7 %** | 3.7 % |

Conclusions encoded in the defaults: (1) NNLS is the more robust method overall → `DEFAULT_METHOD = "nnls"`;
(2) extrapolating scattering from a short NIR window is the dominant failure mode, especially for the Gaussian
fit → `analyze()` fits the power-law baseline **jointly** with the bands unless you request a separate
`scattering` correction; (3) both methods degrade when bands overlap more than assumed.
Rerun with `cs.run_benchmark()`; correctness is asserted in `tests/` on every run.

## Validation on real data (one dataset)
Dataset (**not distributed with this repository**): the batch-cultivation experiment of Zavřel et al. (2021, see
References). *Synechocystis* sp. PCC 6803 was grown in 400 mL flat-panel photobioreactors at 32 °C under four regimes
(red light 55 or 220 µmol photons m⁻² s⁻¹ plus 25 µmol of blue light; 450 or 5000 ppm CO2 in the bubbling gas):
`LL`, `LH`, `HL`, `HH` = low/high light x low/high CO2. Here: 2-3 independent cultures per regime (11 in total, HL only
two), each sampled in the exponential, early linear and linear growth phases (10⁷ to 5×10⁸ cells/mL). The 32
whole-cell spectra were recorded, as the article states, with a Shimadzu UV-2450 with integrating sphere ISR-240A.
Pigments of the same samples come from methanol (Chl a, carotenoids) and phosphate-buffer (PC, APC) extracts
(protocols in References). Every ratio is compared only on samples whose required extracts lie within the
linear range of their protocol (n = 27-30; one whole-cell spectrum with shifted bands was excluded as a measurement
artefact).

The scripts that produce the numbers below are in `validation/` (scripts only; the dataset is not distributed).

**Agreement with extract ratios** (Spearman rho, preset `synechocystis`; interval = 95 % bootstrap over cultures):

| ratio | n | NNLS | NNLS, any one culture dropped | Gaussian |
|---|---|---|---|---|
| Car/Chl | 30 | **0.94** [0.83, 0.97] | 0.92-0.95 | 0.91 [0.73, 0.96] |
| APC/PC | 29 | 0.82 [0.63, 0.91] | 0.77-0.87 | 0.24 [-0.17, 0.59] |
| PC/Chl | 27 | 0.62 [0.42, 0.79] | 0.58-0.67 | 0.41 [0.31, 0.62] |
| PBS/Chl | 27 | 0.55 [0.28, 0.75] | 0.49-0.62 | 0.39 [0.24, 0.62] |

With 10-11 cultures the intervals are indicative (a bootstrap tends to be too narrow). On this dataset the difference
between the `synechocystis` preset and the generic table is within noise.

* **Car/Chl is validated.** A deliberately simple ratio of band maxima after linear baseline removal gives rho = 0.58
  (derivative-based or other baseline-corrected ratios were not tested). NNLS is the better default; the Gaussian fit
  drives APC to zero in 10 of 32 spectra (23 with the generic table), so do not use its APC/PC.
* **APC/PC** is moderately supported with NNLS; part of the agreement is the trend between growth phases (phases 1-2
  alone: rho = 0.53, interval includes 0).
* **PC/Chl and PBS/Chl are not established.** They agree moderately in growth phases 1-2 (rho ~0.6) and not at all in
  phase 3. In phase 3 the PC/Chl of the PBS extracts is about half of what the whole-cell spectra imply for the
  **high-CO2** cultures (`LH`, `HH`: relative efficiency 0.44-0.51 vs 0.72-0.92 for `LL`, `HL`; unrelated to culture
  density), and the cause is **unexplained**: genuine physiology (e.g. glycogen accumulation at high CO2), an
  unrecorded difference in sample handling, or both. In addition, PC/Chl from the PBS extracts (~61, w/w) is about
  3x the example in the extraction protocols and about 9x the value reported for wild-type *Synechocystis* (~7;
  Fuente et al. 2021). Treat PC/Chl and PBS/Chl from this dataset as unconfirmed.
* **Whole-cell absorbance does not scale with culture density**: the Chl band rises x1.3 from phase 1 to 3 while
  extract Chl rises x15, so the samples were evidently measured at roughly equalised density. Whether and how they
  were diluted is not recorded, and the article does not say how the samples were prepared for the absorption spectra;
  at its stated densities (OD680 0.1 ≈ 10⁷ cells/mL at inoculation, up to 5×10⁸ cells/mL at sampling) undiluted
  cultures would absorb far more than measured, so dilution is likely. The absorbances are low (maximum 0.16), so
  saturation or shading is not expected in these spectra, provided the file holds raw instrument values.
* **Not modelled:** the package effect (Fuente et al. 2021, Fig. S1: for wild type Qa* ~0.77 near 440 nm, ~0.86 near
  625 nm, ~0.87 near 680 nm, read from the figure), which depends on cell size and pigment density. Absolute ratios
  from whole cells are therefore biased; rankings are less affected.

**Classifying the conditions** (balanced accuracy, leave-one-culture-out, PLS-DA / logistic regression; the
permutation null over cultures is ~0.40 for two classes and ~0.12 for four, not 0.50 / 0.25):

| features | light (L/H) | CO2 (L/H) | 4 conditions |
|---|---|---|---|
| normalised spectrum | 0.96 / 1.00 | 0.85 / 0.87 | 0.59 / 0.90 |
| NNLS ratios + shares | 1.00 / 1.00 | 0.47 / 0.43 | 0.36 / 0.68 |
| Gaussian ratios + shares | 0.81 / 0.94 | 0.40 / 0.33 | 0.26 / 0.61 |
| extract ratios (Car/Chl, APC/PC; n = 27) | 0.95 / 0.91 | 0.23 / 0.23 | 0.04 / 0.12 |

Light is separable by every feature set (mainly 400-550 nm, carotenoids), which is a ceiling and does not decide between
them. The CO2 level is separable only from the spectrum (0.81-0.88), not from the four pigment ratios; the
information lies in the 700-750 nm region (alone 0.78-0.85) and is not captured by the power-law scattering
parameters of the fit. Its cause is unknown (physiology, cell size, or a measurement-session effect). Features from the
deconvolution help interpretation, not accuracy. Exploratory: 11 cultures (HL only two).

## Known limitations (please read)
* **The built-in reference library is a parametric placeholder** (Gaussian bands at the in vivo positions from the
  project table), not measured spectra, and it uses the same band templates as the synthetic generator. Band
  jitter in the generator mitigates this "inverse crime", but NNLS accuracy on real data depends entirely on
  the quality of the reference spectra: add measured ones (`ReferenceLibrary.add` / `add_csv`).
* Benchmark numbers hold for synthetic data. The real-data validation above covers one species, one laboratory and 11
  cultures: treat it as a first check, not a calibration.
* Bootstrap/Monte-Carlo uncertainty captures **noise only**. Systematic error (reference mismatch, wrong
  scattering) is not included: on jittered synthetic data the error vs. truth is often several times the reported SD.
* Rule-based thresholds (`DEFAULT_THRESHOLDS`) and the synthetic class definitions (LL/HL/N_lim) are illustrative, not calibrated.
* `train_cnn1d` (PyTorch) was **not run** in development (torch not installed); the NumPy inference path is tested.
* The agent loop is tested against a fake client, **not against the live API**.
* Gaussian fit has no negative-baseline term unless `baseline="offset"/"power_law"`; over-subtracted spectra fit badly.

## AI agent (optional)
```python
from cyanospectra import agent
print(agent.offline_summary(result))                         # no model needed
print(agent.run_agent("Is this culture high-light acclimated?", table_text=pasted))  # needs ANTHROPIC_API_KEY
agent.TOOLS; agent.dispatch_tool(name, args)                 # reuse in any agent framework / MCP server
```
The model only plans calls and explains results; all numbers come from the library's tools.

See `CHANGES.md` for the latest changes.

## References
* Zavřel T, Schoffman H, Lukeš M, Fedorko J, Keren N, Červený J (2021) Monitoring fitness and productivity in
  cyanobacteria batch cultures. *Algal Research* 56:102328. https://doi.org/10.1016/j.algal.2021.102328 (source of the
  real dataset used for validation)
* Zavřel T, Chmelík D, Sinetova MA, Červený J (2018) Spectrophotometric determination of phycobiliprotein content in
  cyanobacterium *Synechocystis*. *J Vis Exp* 139:e58076 (PC and APC from the PBS extract)
* Zavřel T, Sinetova MA, Červený J (2015) Measurement of chlorophyll a and carotenoids concentration in
  cyanobacteria. *Bio-protocol* 5(9):e1467 (Chl a and carotenoids from the methanol extract)
* Fuente D, Lazár D, Oliver-Villanueva JV, Urchueguía JF (2021) Reconstruction of the absorption spectrum of
  *Synechocystis* sp. PCC 6803 optical mutants from the in vivo signature of individual pigments. *Photosynth Res*
  147:75-90. https://doi.org/10.1007/s11120-020-00799-8 (in vivo APC position, package effect, reference values)

## License
To be determined.

## Roadmap status
Legend: ✅ implemented and tested · 🟡 implemented, with a stated gap · ⬜ not done

- ✅ Synthetic spectra generator (seeded, known composition, noise, scattering; round-trip verified)
- ✅ Data parsing (files, pasted text, delimiter/decimal detection, 1 nm resampling, metadata)
- ✅ Quality control (saturation, negatives, narrow range, noise, outlier replicates)
- ✅ Preprocessing (scattering, Savitzky–Golay, normalisation, replicate averaging; fully logged)
- 🟡 Reference spectral library (versioned, documented, extensible; **shipped spectra are parametric placeholders**, measured spectra still to be added)
- ✅ Deconvolution (Gaussian decomposition and NNLS behind one interface, AIC/BIC, bootstrap/MC uncertainty)
- 🟡 Benchmark (synthetic comparison and default-method choice done; first real-data validation on one dataset: Car/Chl validated, PBS ratios not established)
- ✅ Derived parameters (band parameters and physiological ratios)
- ✅ Visualisation (overlays, differences, 2nd/4th derivatives, deconvolution with residuals)
- 🟡 Classification (rule-based interpreter, PLS-DA, logistic regression, grouped CV, NumPy CNN inference; **CNN training untested, thresholds uncalibrated; raw-vs-feature comparison run on synthetic data and on one real dataset with 11 cultures**)
- ✅ Organism presets and name-pattern grouping (opt-in; defaults unchanged)
- ✅ Handover packaging (JSON-serializable outputs, session JSON, Excel bytes, single `analyze()` entry point)
- ⬜ Installation docs beyond `pip install -e .`, license, CI, real example dataset (TBD)
