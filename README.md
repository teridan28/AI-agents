# cyanospectra

Open-source Python library for analysing and deconvoluting *in vivo* absorption spectra of cyanobacteria
(parsing → QC → preprocessing → deconvolution → derived parameters → visualisation / classification).

## Install
```bash
pip install -e .            # core
pip install -e ".[dev]"     # + pytest
pip install -e ".[agent]"   # + anthropic SDK (optional AI agent)
pip install -e ".[cnn]"     # + torch (only to TRAIN the 1D CNN; inference is pure NumPy)
pytest                      # 61 tests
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
| Extract concentrations | `concentrations` | Chl a, carotenoids (methanol extract) and PC, APC (PBS extract) in µg/ml from absorbance, with dilution and linear-range check; Beer–Lambert helper for your own coefficients |
| Derived parameters | `derived` | band area/centre/FWHM/share, PC/Chl, APC/PC, Car/Chl, PBS/Chl (PE/PC if PE present) |
| Visualisation | `viz` | spectra, overlay, difference, 2nd/4th derivative, deconvolution + residuals, benchmark |
| Classification | `classification` | rule-based interpreter; PLS-DA/logreg on raw spectrum vs. mechanistic features; grouped CV; NumPy CNN inference |
| Benchmark | `benchmark` | error vs noise, overlap, scattering error |
| Entry point | `pipeline.analyze` | pure function: dict in, dict out |
| AI agent (optional) | `agent` | Claude tool-use definitions + loop; offline summary without any model |

Ratios are ratios of **integrated absorption (band areas)** of pigment contributions, not concentrations.
Concentrations come only from extracts (`concentrations`), not from whole-cell spectra:

```python
import cyanospectra as cs
cs.chl_car_methanol(a470=0.50, a665=0.40, a720=0.0)             # {'chl': ..., 'car': ...} µg/ml
cs.phycobiliproteins_pbs(a615=1.0, a652=0.5, dilution=10)       # {'pc': ..., 'apc': ...} µg/ml
cs.extract_concentrations(spectra, "methanol")                  # every sample of a parsed spectra dict
```
Equations: Chl = 12.9447 (A665−A720) (Ritchie 2006); Car = [1000 (A470−A720) − 2.86 Chl]/221 (Wellburn 1994);
PC and APC after Bennett & Bogorad 1973. Linear range checked on raw A470/A665 (methanol, 0.01–2.5) and
A615/A652 (PBS, 0.1–3.0). No other solvents are built in; `concentration_from_extinction` takes your own coefficient.
Scattering model: `A = a500·(λ/500 nm)^-b` (`a500` = scattering at 500 nm; equivalent to `a·λ^-b`).

## Benchmark result (synthetic data, 5 spectra per condition, seed 0, median relative error of the 4 ratios)
| condition | Gaussian | NNLS |
|---|---|---|
| noise sd 0.001 / 0.003 / 0.01 | 3.3 / 8.1 / 14.1 % | 3.3 / 3.3 / 3.6 % |
| band widening ×1.0 / 1.15 / 1.3 | 6.0 / 13.3 / 21.1 % | 3.3 / 6.3 / 11.2 % |
| scattering removed with error 0 / +10 % / −10 % / +30 % | 6.0 / 49.4 / 33.5 / 46.7 % | 3.3 / 5.0 / 3.4 / 14.3 % |
| scattering fitted in NIR (710–750 nm) only | 46.7 % | 6.6 % |
| scattering fitted **jointly** with the bands | **2.5 %** | 3.9 % |
| template mismatch (band centre ±0 / 1 / 3 / 5 nm, width ±0 / 4 / 8 / 12 %), joint scattering | 8.7 / 2.5 / 3.2 / 16.1 % | 0.2 / 3.9 / 7.9 / 14.5 % |

Reading the table (synthetic data only):
* **No method wins everywhere.** NNLS (fixed template shapes) has low variance and is best at high noise, but its error
  grows when real bands deviate from the templates, above all for APC/PC (7 / 19 / 29 % at 1 / 3 / 5 nm). The Gaussian
  fit (free centres and widths) has little bias but is sensitive to noise, and its Car/Chl is poor even with a perfect
  template (17 %), because the free Soret band is collinear with the carotenoid bands.
* An earlier version of this benchmark generated the spectra from the same templates the NNLS library uses (no mismatch),
  which favoured NNLS; the mismatch sweep above removes that artefact. `DEFAULT_METHOD = "nnls"` is kept (lower mean error
  over the sweeps), both methods always run and `METHODS_DISAGREE` is raised when they differ.
* The dominant failure mode is estimating scattering from a short NIR window; `analyze()` therefore fits the power-law
  baseline **jointly** with the bands unless a separate `scattering` correction is requested.
* PE is reported only when it makes up at least 10 % of the phycobiliprotein area (`pe_min_fraction`); BIC alone found
  non-existent PE under template mismatch.

Rerun with `cs.run_benchmark(n_rep=5, seed=0)`; with so few spectra per condition the values vary by several percentage
points between seeds.

## Validation on real data (one dataset)
Dataset (**not distributed with this repository**): the batch-cultivation experiment of Zavřel et al. (2021, see
References). *Synechocystis* sp. PCC 6803 was grown in 400 mL flat-panel photobioreactors at 32 °C under four regimes
(red light 55 or 220 µmol photons m⁻² s⁻¹ plus 25 µmol of blue light; 450 or 5000 ppm CO2 in the bubbling gas):
`LL`, `LH`, `HL`, `HH` = low/high light x low/high CO2. Here: 2-3 independent cultures per regime (11 in total, HL only
two), each sampled in the exponential (`_1`), early linear (`_2`) and linear (`_3`) growth phases. The 32
whole-cell spectra were recorded, as the article states, with a Shimadzu UV-2450 with integrating sphere ISR-240A (with a
sphere only a residue of scattering remains, so the scattering term of the model is a nuisance baseline and is not
interpreted physically). Pigments of the same samples come from methanol (Chl a, carotenoids) and phosphate-buffer
(PC, APC) extracts (protocols in References). Every ratio is compared only on samples whose required extracts lie within
the linear range of their protocol; one whole-cell spectrum with shifted bands (`HH 3_2`) was excluded as a measurement
artefact (it is also the only one flagged by `PEAK_SHIFTED`).

**Main analysis: growth phases 1-2 only.** The person who ran the experiment advised not to correlate the phase-3
(`_3`) whole-cell spectra with the Chl and PBS extracts, and phase 3 behaves differently (below). Scripts that produce
all numbers are in `validation/` (scripts only; the dataset is not distributed).

**Agreement with extract ratios, phases 1-2** (Spearman rho, preset `synechocystis`; interval = 95 % bootstrap over
cultures; n = samples, 10-11 cultures):

| ratio | n | NNLS | NNLS, any one culture dropped | Gaussian |
|---|---|---|---|---|
| Car/Chl | 21 | **0.95** [0.86, 0.97] | 0.94-0.95 | 0.93 [0.84, 0.97] |
| PC/Chl | 18 | 0.53 [-0.00, 0.79] | 0.41-0.67 | 0.33 [-0.20, 0.87] |
| PBS/Chl | 18 | 0.53 [0.03, 0.79] | 0.41-0.63 | 0.25 [-0.30, 0.84] |
| APC/PC | 18 | 0.42 [-0.31, 0.80] | 0.19-0.61 | -0.21 [-0.66, 0.33] |

For comparison, with all growth phases (n = 27-30), NNLS gives Car/Chl 0.93 [0.79, 0.97], APC/PC 0.79 [0.53, 0.93],
PC/Chl 0.59 [0.39, 0.76], PBS/Chl 0.53 [0.27, 0.72]; part of that agreement is only the trend between phases.
With 10-11 cultures the intervals are indicative (a bootstrap tends to be too narrow).

* **Car/Chl is validated** (the only ratio with a clearly positive interval in every variant).
* **PC/Chl, PBS/Chl and APC/PC are not established.** The point estimates are moderate and the intervals reach zero or
  below. The Gaussian fit is worse than NNLS for all three and drives APC to zero in many spectra, so do not use its
  APC/PC.
* **The `synechocystis` preset (APC at 660 nm) makes no distinguishable difference** on this dataset: change in rho for
  NNLS (phases 1-2, preset minus generic) PC/Chl 0.02, PBS/Chl 0.04, Car/Chl 0.00, APC/PC 0.14 [-0.09, 0.49]. It is a
  documented option, not a demonstrated improvement.
* **Phase 3 is unexplained.** The PC/Chl of the PBS extracts is about half of what the whole-cell spectra imply for the
  **high-CO2** cultures (`LH`, `HH`: relative extraction efficiency 0.45-0.52 vs 0.71-0.96 for `LL`, `HL`; median over
  phase 3 0.52; exact Mann-Whitney p = 0.016, n = 9, each a different culture), and it is unrelated to culture density
  (Spearman rho 0.00). Two independent analyses of this dataset obtained the same median (0.52 and 0.51) and p. This
  confirms the number, not its cause: extraction, spectrum, genuine physiology (e.g. glycogen at high CO2) or an
  unrecorded difference in sample handling. Phase-3 PBS extracts are also turbid (A720 x dilution ~0.5 vs 0.01-0.02).
  PC/Chl from the PBS extracts (~61, w/w) is about 3x the example in the extraction protocols and about 9x the value
  reported for wild-type *Synechocystis* (~7; Fuente et al. 2021).
* **Whole-cell absorbance does not scale with culture density**: the Chl band rises x1.3 from phase 1 to 3 while
  extract Chl rises x15, so the samples were evidently measured at roughly equalised density. Whether and how they
  were diluted is not recorded and the blank used is unknown. The absorbances are low (maximum 0.16), so saturation or
  shading is not expected, provided the file holds raw instrument values.
* **Not modelled:** the package effect (Fuente et al. 2021, Fig. S1), which depends on cell size and pigment density.
  Absolute ratios from whole cells are therefore biased; rankings are less affected.

**Classifying the conditions, phases 1-2** (balanced accuracy, leave-one-culture-out, PLS-DA / logistic regression; the
permutation null over cultures is ~0.41 for two classes and ~0.14 for four, not 0.50 / 0.25; 11 cultures, 21 spectra):

| features | light (L/H) | CO2 (L/H) | 4 conditions |
|---|---|---|---|
| normalised spectrum | 1.00 / 1.00 | 0.76 / 0.86 | 0.80 / 1.00 |
| NNLS ratios + shares | 1.00 / 1.00 | 0.67 / 0.67 | 0.74 / 0.96 |
| Gaussian ratios + shares | 0.82 / 0.90 | 0.51 / 0.47 | 0.47 / 0.80 |
| extract ratios (Car/Chl, APC/PC; n = 18) | 1.00 / 0.93 | 0.67 / 0.67 | 0.43 / 0.56 |
| 700-750 nm only | 0.58 / 0.54 | 0.91 / 0.86 | 0.43 / 0.43 |

Light is separable by every feature set (mainly 400-550 nm, carotenoids), which is a ceiling and does not decide between
them. CO2 is separated clearly only from the spectrum (permutation p <= 0.02); the four pigment ratios do not reach
significance (p = 0.10-0.16 for NNLS). The CO2 information lies in the 700-750 nm region, whose cause is unknown
(physiology, cell size, or a measurement-session effect). Exploratory: 11 cultures (HL only two).

## Known limitations (please read)
* **The built-in reference library is a parametric placeholder** (Gaussian bands at the in vivo positions from the
  project table), not measured spectra, and it uses the same band templates as the synthetic generator. Band
  jitter in the generator mitigates this "inverse crime", but NNLS accuracy on real data depends entirely on
  the quality of the reference spectra: add measured ones (`ReferenceLibrary.add` / `add_csv`).
* Benchmark numbers hold for synthetic data and no method dominates (see Benchmark). The real-data validation above
  covers one species, one laboratory and 11 cultures: treat it as a first check, not a calibration.
* Agreement with extracts is about the **ranking of samples**, not absolute values (a band-area ratio is not a mass ratio).
* Names such as `WT_24`, `WT_48` are no longer treated as replicates (since 0.2.0); a replicate is `rep1`, `r2`,
  `replicate3`, or use the `group` metadata field or `grouping`.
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
MIT, see `LICENSE`. The data from Zavřel et al. 2021 used in `validation/` are not part of this repository and are not covered by this licence.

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
- ✅ Organism presets and name-pattern grouping (opt-in)
- ✅ Handover packaging (JSON-serializable outputs, session JSON, Excel bytes, single `analyze()` entry point)
- ✅ CI (GitHub Actions runs the tests)
- 🟡 Licence (MIT file added; copyright holders to be filled in after approval), installation docs beyond `pip install -e .`, measured reference spectra, real example dataset (TBD)
