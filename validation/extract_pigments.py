# Koncentrace pigmentů a jejich poměry z extraktů: methanol (Chl, Car) a PBS (PC, APC).
# Vstup: 01_data (Chl_car_Izrael.xlsx, Phycobilisomes_izrael.xlsx). Výstup: 03_results/pigmenty_vysledky.csv
import re
import pandas as pd
from spolecne import find_data, RESULTS, VZOREK
from cyanospectra import chl_car_methanol, phycobiliproteins_pbs, check_linear_range


def nacti(soubor, hlavicka):
    """Spektra jako tabulka (řádky = nm, sloupce = vzorky) a poznámky o ředění z řádku nad hlavičkou."""
    df = pd.read_excel(find_data(soubor), header=hlavicka)
    df.columns = [str(c).strip() for c in df.columns]
    poznamky = pd.read_excel(find_data(soubor), header=None, nrows=1).iloc[0].tolist() if hlavicka else []
    redeni = {c: float(re.match(r"\s*(\d+)\s*x", p).group(1)) for c, p in zip(df.columns, poznamky) if isinstance(p, str)}
    df = df.set_index(df.columns[0])
    return df[[c for c in df.columns if VZOREK.match(c)]], redeni


chl, _ = nacti("Chl_car_Izrael.xlsx", 0)
pbs, redeni = nacti("Phycobilisomes_izrael.xlsx", 1)

d = pd.DataFrame({"sample": chl.columns})
d[["condition", "replicate", "phase"]] = d["sample"].str.extract(r"^(\w\w) (\d)_(\d)$")
d[["replicate", "phase"]] = d[["replicate", "phase"]].astype(int)
for jmeno, tab, nm in (("A470", chl, 470), ("A665", chl, 665), ("A720_MeOH", chl, 720),
                       ("A615", pbs, 615), ("A652", pbs, 652), ("A720_PBS", pbs, 720)):
    d[jmeno] = tab.loc[nm].reindex(d["sample"]).to_numpy()
d["dilution_PBS"] = d["sample"].map(redeni).fillna(1.0)
d = d.dropna(subset=["A470", "A665"]).reset_index(drop=True)          # vyhodí prázdný HL 3

# Chl a Car: Ritchie 2006 / Wellburn 1994 (µg/ml); PC a APC: Bennett & Bogorad 1973 (v protokolu mg/ml, tady µg/ml)
d["Chl_ug_ml"], d["Car_ug_ml"] = chl_car_methanol(d.A470, d.A665, d.A720_MeOH).values()
d["PC_ug_ml"], d["APC_ug_ml"] = phycobiliproteins_pbs(d.A615, d.A652, d.A720_PBS, d.dilution_PBS).values()
d["PC_Chl"] = d.PC_ug_ml / d.Chl_ug_ml
d["APC_PC"] = d.APC_ug_ml / d.PC_ug_ml
d["Car_Chl"] = d.Car_ug_ml / d.Chl_ug_ml
d["PBS_Chl"] = (d.PC_ug_ml + d.APC_ug_ml) / d.Chl_ug_ml

# každý extrakt se posuzuje zvlášť: methanol podle A470 a A665, PBS podle A615 a A652
d["ok_MeOH"] = check_linear_range("methanol", {470: d.A470, 665: d.A665})
d["ok_PBS"] = check_linear_range("pbs", {615: d.A615, 652: d.A652})

d.to_csv(RESULTS / "pigmenty_vysledky.csv", index=False)
print(f"Uloženo: pigmenty_vysledky.csv ({len(d)} vzorků). Mimo lineární rozsah nebo bez spektra:")
print(d.loc[~(d.ok_MeOH & d.ok_PBS), ["sample", "A470", "A665", "A615", "A652", "ok_MeOH", "ok_PBS"]].round(2).to_string(index=False))
