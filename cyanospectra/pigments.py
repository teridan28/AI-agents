"""Nominal in vivo pigment bands (from the project overview table).

Each band is (centre_nm, fwhm_nm, relative_height). Relative heights only fix the
shape of a pigment inside the model; the absolute amount of a pigment is its total
band area (absorbance * nm).
"""
from __future__ import annotations
import math

PIGMENTS = ("Chl", "Car", "PE", "PC", "APC")
PBS_PIGMENTS = ("PC", "APC", "PE")
LABELS = {"Chl": "Chl a", "Car": "Carotenoids", "PE": "Phycoerythrin",
          "PC": "Phycocyanin", "APC": "Allophycocyanin"}

PIGMENT_BANDS = {
    "Chl": [(435.0, 28.0, 0.85), (678.0, 22.0, 1.00)],
    "Car": [(450.0, 26.0, 0.80), (478.0, 24.0, 1.00), (500.0, 24.0, 0.70)],
    "PE": [(565.0, 40.0, 0.60)],
    "PC": [(620.0, 48.0, 1.00)],
    "APC": [(650.0, 30.0, 1.00)],
}
# bands that may be dropped during model selection
OPTIONAL_BANDS = ("Car_500", "PE_565")


def band_name(pigment: str, centre: float) -> str:
    return f"{pigment}_{int(round(centre))}"


# ---------------------------------------------------------------- organism presets
# A preset is a small, documented set of overrides of the generic band table above.
# Band NAMES are never changed (they label the nominal band and are used by OPTIONAL_BANDS and by
# classification.FEATURE_BANDS); only the centre is replaced. The generic bands are already in vivo positions,
# so a preset only overrides a band whose published in vivo position differs from the table by more than 5 nm.
PRESETS = {
    "synechocystis": {
        "description": "Synechocystis sp. PCC 6803: APC band at its in vivo position; no phycoerythrin.",
        "centre_overrides": {"APC_650": 660.0},
        "exclude_pigments": ("PE",),
        "source": ("Fuente et al. 2021, Photosynth Res 147:75-90, Table 1: allophycocyanin 648 nm in vitro + 12 nm "
                   "in vivo shift = 660 nm (generic table: 650 nm). Chl a (438/680), PC (624) and the "
                   "mass-weighted carotenoid position (~474 nm) differ from the table by < 5 nm and are left unchanged."),
    },
}


def get_preset(name) -> dict:
    if name not in PRESETS:
        raise KeyError(f"unknown organism preset '{name}', choose from {sorted(PRESETS)}")
    return PRESETS[name]


def nominal_bands(preset=None) -> list:
    """List of band dicts with name, pigment, centre, fwhm, rel_height, area_fraction.

    preset: None (generic table) or a name from PRESETS. Names stay those of the nominal bands.
    """
    out = []
    for pig in PIGMENTS:
        raw = PIGMENT_BANDS[pig]
        areas = [h * f * math.sqrt(math.pi / (4 * math.log(2))) for _, f, h in raw]
        tot = sum(areas)
        for (c, f, h), a in zip(raw, areas):
            out.append({"name": band_name(pig, c), "pigment": pig, "centre": c, "fwhm": f,
                        "rel_height": h, "area_fraction": a / tot})
    if preset:
        ov = get_preset(preset)["centre_overrides"]
        for b in out:
            if b["name"] in ov:
                b["centre"] = float(ov[b["name"]])
    out.sort(key=lambda b: b["centre"])
    return out
