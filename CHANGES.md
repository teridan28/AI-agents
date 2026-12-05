# Changes

## 0.2.1 (this version: review fixes + presets + real-data validation, merged)
Merges two lines of work that both started from v0.1: the review fixes and real-data check (v0.2.0/0.2.1) and
the organism presets, name-pattern grouping and validation scripts. 61 tests (31 original + 13 presets/grouping + 9 regression + 8 concentrations).

### Added: extract concentrations
`cyanospectra.concentrations` (Chl a, carotenoids, PC, APC in µg/ml from methanol / PBS extract absorbance, dilution, linear-range check). `validation/extract_pigments.py` now uses it; its output CSV is identical to the previous inline version.

### Review fixes (each has a regression test that fails on v0.1)
| # | Defect in v0.1 | Fix |
|---|---|---|
| 1 | `group_of` treated any trailing number as a replicate index (`WT_24/WT_48` silently merged) | only `rep`/`replicate`/separated `r` + number count as replicates |
| 2 | `scattering='power_law'` on a 400-700 nm spectrum raised `ValueError` | `SCATTERING_FALLBACK` finding + joint fit |
| 3 | noise estimate blind on data resampled from a 2 or 5 nm grid | parser records instrument step; `RESAMPLED` finding |
| 4 | NNLS fitted the scattering exponent on a 0.25 grid | separable least squares (NNLS for weights, 1-D optimiser for `b`) |
| 5 | BIC invented PE under template mismatch | `pe_min_fraction` = 10 % of phycobiliprotein area |
| 6 | benchmark never varied template mismatch ("inverse crime"); "NNLS most robust" was an artefact | `mismatch` sweep; README states the real trade-off |
| 7 | no signal when the two methods disagree | `METHODS_DISAGREE` finding |
Also: new QC finding `PEAK_SHIFTED` (Chl Qy maximum outside 670-690 nm).

### Added
* `pigments.PRESETS`, `get_preset()`, `nominal_bands(preset=None)`: organism presets. `"synechocystis"`: APC band at
  660 nm, phycoerythrin excluded. `default_library(preset)`, `GaussianDeconvolver(preset=)`, `NNLSDeconvolver(preset=)`,
  `generate_spectrum(preset=)`, `analyze({"organism": "<preset>"})` (sets `include_pe=False` when the preset excludes PE).
* `parsing.metadata_from_pattern()` and `analyze({"grouping": {"pattern", "by"}})`: replicate groups from structured names.
* `validation/`: scripts for the real-data validation (no data; `.gitignore` excludes `01_data/` and `03_results/`).

### Fixed
* `cs.to_json(result)` failed with a custom `ReferenceLibrary` in the payload (`to_jsonable` serialises `to_dict()`).

### Changed default numbers
The separable NNLS scattering fit and the PE threshold change the default numbers (e.g. NNLS PC/Chl on the pinned
synthetic spectrum 0.5537 -> 0.5485); the pinned test was updated. The earlier guarantee "defaults differ from the
previous version by < 1e-10" therefore applies only to the presets/grouping additions, not to the review fixes.
The generic band table and `reference_library.json` are unchanged.

### Documentation
README (benchmark with mismatch sweep, validation on real data, limitations), IMPLEMENTATION_REPORT.
