# Changes (unreleased)

## Added
* `pigments.PRESETS`, `pigments.get_preset()`, `nominal_bands(preset=None)`: documented organism presets. Preset
  `"synechocystis"`: APC band at 660 nm, phycoerythrin excluded. Band names are preserved.
* `default_library(preset=None)` / `build_builtin(preset=None)`: parametric reference library of a preset (computed,
  cached, source recorded). `GaussianDeconvolver(preset=)`, `NNLSDeconvolver(preset=)`, `generate_spectrum(preset=)`.
* `analyze({"organism": "<preset>"})`: sets `preset` for both methods and `include_pe=False` when the preset excludes PE
  (explicit options win).
* `parsing.metadata_from_pattern()` and `analyze({"grouping": {"pattern", "by"}})`: replicate groups from structured
  sample names (explicit `metadata` takes precedence).
* `tests/test_presets.py` (13 tests; 44 in total).
* `validation/`: scripts reproducing the real-data validation (no data; `.gitignore` excludes `01_data/` and `03_results/`).

## Fixed
* `cs.to_json(result)` raised `TypeError: ReferenceLibrary is not JSON serializable` when a custom library was passed in
  the payload; `_utils.to_jsonable` now serialises objects exposing `to_dict()`.

## Documentation
* README: organism presets and grouping, validation on one real dataset (with caveats), updated limitations and roadmap.
* IMPLEMENTATION_REPORT: addendum (section 9).

## Unchanged (verified)
* Default behaviour: with default settings, ratios of both methods (incl. bootstrap uncertainty) differ from the previous
  version by < 1e-10 on synthetic spectra (pinned in `test_default_analysis_numbers_pinned`). The original 31 tests pass.
  The generic band table and the shipped `reference_library.json` are untouched.
