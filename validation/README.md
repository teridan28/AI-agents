# Validation scripts (real data)

The scripts behind the "Validation on real data" section of the main README. They reproduce its numbers from a
dataset that is **not distributed** with this repository (the batch-cultivation experiment of Zavřel et al. 2021,
*Algal Research* 56:102328, https://doi.org/10.1016/j.algal.2021.102328); this folder contains scripts
only, and `.gitignore` keeps `01_data/` and `03_results/` out of the repository.

## Expected input (put it into `validation/01_data/`)
* `Whole_cell_spectra_Izrael.xlsx`: whole-cell absorption spectra; first column wavelength (nm), one column per sample;
  other columns (e.g. `Blank`) are ignored.
* `Chl_car_Izrael.xlsx`: methanol-extract spectra (Chl a, carotenoids), same layout.
* `Phycobilisomes_izrael.xlsx`: PBS-extract spectra (PC, APC); the row above the header holds dilution notes such as
  `10x dilluted`.

File names are matched ignoring case, spaces and underscores. Sample names are `<light><CO2> <replicate>_<phase>`, e.g.
`LH 2_3` = low light, high CO2, replicate culture 2, growth phase 3.

## Run (in this order; needs `pip install -e .` of this library)
1. `extract_pigments.py` writes `03_results/pigmenty_vysledky.csv`: Chl a and carotenoids (Ritchie 2006, Wellburn 1994)
   and PC, APC (Bennett & Bogorad 1973) from the extracts. Each extract is checked against the linear range of its
   protocol (methanol 0.01-2.5, PBS 0.1-3.0).
2. `compare_methods.py` compares the deconvolution with the extract ratios (Spearman rho, bootstrap over cultures),
   the `synechocystis` preset with the generic table, and adds two diagnostics: the phase-3 efficiency of the PBS
   extracts and whole-cell absorbance vs culture density.
3. `klasifikace_podminek.py` classifies the conditions from spectra vs deconvolution features (leave-one-culture-out,
   permutation test over cultures; takes several minutes).

`spolecne.py` holds the shared paths and the spectra loader. Comments and console output are in Czech.

## Numbers to check a run against
* Step 1 lists five samples outside the linear range or without a PBS spectrum: `LL 2_3`, `HH 3_3` (methanol),
  `LH 3_2` (PBS), `HL 1_2`, `HH 3_1` (no PBS spectrum).
* Step 2 (NNLS, preset `synechocystis`, growth phases 1-2 = main result): Car/Chl rho 0.95 (n = 21), PC/Chl 0.53,
  PBS/Chl 0.53, APC/PC 0.42 (n = 18; intervals in the main README). All phases: Car/Chl 0.93 (n = 30), PC/Chl 0.59 (n = 27).
  Phase-3 relative efficiency of PC extraction: median 0.52 (exact Mann-Whitney p = 0.016, high vs low CO2).
* Step 3 (phases 1-2, 21 spectra): all four conditions from NNLS ratios + shares 0.74 / 0.96 (PLS-DA / logistic
  regression); the CO2 level is separable from the spectrum (0.76-0.86) but not from the pigment ratios.
* The numbers were produced with version 0.2.1 (separable NNLS scattering fit); earlier versions differ by a few hundredths.
