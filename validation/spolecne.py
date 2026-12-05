# Společné pro všechny skripty: cesty a načtení celobuněčných spekter.
import re
from pathlib import Path
import pandas as pd

try:
    HERE = Path(__file__).resolve().parent
except NameError:                                  # spuštění po řádcích v konzoli
    HERE = Path.cwd()
ROOT = HERE.parent if HERE.name == "02_scripts" else HERE
DATA, RESULTS = ROOT / "01_data", ROOT / "03_results"
RESULTS.mkdir(exist_ok=True)

VZOREK = re.compile(r"^(LL|LH|HL|HH) \d_\d$")      # podmínka, replikace (kultura), fáze: 'LL 2_3'
VYRAZENA = {"HH 3_2"}                              # celobuněčné spektrum s posunutými pásy (Soret ~456, Qy ~698 nm), artefakt měření
# replikáty = stejná podmínka a stejná fáze (jinak by knihovna za replikáty brala fáze téže kultury)
GROUPING = {"pattern": r"^(?P<condition>[A-Z]{2}) (?P<replicate>\d)_(?P<phase>\d)$", "by": ["condition", "phase"]}


def find_data(name):                               # toleruje mezery/podtržítka a velikost písmen v názvu souboru
    key = lambda s: re.sub(r"[\s_]+", "_", s).lower()
    for p in DATA.glob("*.xlsx"):
        if key(p.name) == key(name):
            return p
    raise FileNotFoundError(f"V {DATA} chybí soubor podobný '{name}'.")


def load_whole_cell():
    """Celobuněčná spektra pro knihovnu cyanospectra: bez prázdných sloupců, Blanku a vyřazených vzorků."""
    import cyanospectra as cs
    df = pd.read_excel(find_data("Whole_cell_spectra_Izrael.xlsx"))
    df.columns = [str(c).strip() for c in df.columns]
    vzorky = [c for c in df.columns[1:] if VZOREK.match(c) and c not in VYRAZENA and df[c].notna().any()]
    print(f"Celobuněčná spektra v analýze: {len(vzorky)} (vyřazeno: {', '.join(sorted(VYRAZENA))})")
    return cs.parse_table(df[[df.columns[0]] + vzorky])
