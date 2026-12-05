# Dekonvoluce celobuněčných spekter (knihovna cyanospectra) vs. poměry z extraktů.
# Míra shody: Spearmanovo ρ; interval = bootstrap po kulturách (fáze téže kultury nejsou nezávislé).
# Na konci diagnostiky: fáze 3 u PBS extraktů (REI) a závislost celobuněčné absorbance na hustotě vzorku.
# Vstup: 01_data (celobuněčná spektra), 03_results/pigmenty_vysledky.csv.
# Výstup: 03_results/porovnani_*.csv, porovnani.png, faze3_ucinnost_extrakce.csv a .png (druhá diagnostika jen výpis)
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
import cyanospectra as cs
from spolecne import RESULTS, GROUPING, load_whole_cell

PRESETY = [None, "synechocystis"]                  # None = obecná tabulka pásů; synechocystis = APC na 660 nm, bez fykoerytrinu
HLAVNI = "synechocystis"                           # pro tento preset se kreslí graf
METODY = ["nnls", "gaussian"]
POMERY = {"PC/Chl": "PC_Chl", "APC/PC": "APC_PC", "Car/Chl": "Car_Chl", "PBS/Chl": "PBS_Chl"}
POTREBA = {"PC/Chl": ("ok_MeOH", "ok_PBS"), "APC/PC": ("ok_PBS",), "Car/Chl": ("ok_MeOH",), "PBS/Chl": ("ok_MeOH", "ok_PBS")}
N_BOOT = 2000

ext = pd.read_csv(RESULTS / "pigmenty_vysledky.csv")
if "ok_MeOH" not in ext.columns:
    raise SystemExit("pigmenty_vysledky.csv je ze staré verze. Spusť znovu extract_pigments.py.")
if not hasattr(cs, "PRESETS"):
    raise SystemExit("Knihovna cyanospectra je stará (chybí volba `organism`). Aktualizuj ji: pip install -e .")

# 1) dekonvoluce (NNLS i Gauss) pro každý preset
spektra = load_whole_cell()
vysledky = {}
for p in PRESETY:
    payload = {"spectra": spektra, "grouping": GROUPING, "uncertainty": {"n": 0}, "interpret": False,
               "deconvolution": {"method": "both", "include_pe": False}}      # Synechocystis nemá fykoerytrin
    vysledky[p or "obecný"] = cs.analyze({**payload, **({"organism": p} if p else {})})
for f in vysledky[HLAVNI]["qc"]:
    print(f"QC [{f['severity']}] {f['code']}: {f['message']}")

# 2) spárovat s extrakty; každý poměr jen ze vzorků, jejichž potřebné extrakty jsou v lineárním rozsahu
pary = []
for preset, r in vysledky.items():
    for _, e in ext.iterrows():
        for m in METODY:
            rd = r["ratios_by_method"].get(e["sample"], {}).get(m, {})
            for rn, sloupec in POMERY.items():
                if rn in rd and all(e[k] for k in POTREBA[rn]):
                    pary.append(dict(preset=preset, sample=e["sample"], condition=e.condition, phase=e.phase, replicate=e.replicate,
                                     method=m, ratio=rn, extract=e[sloupec], deconv=rd[rn]))
pary = pd.DataFrame(pary).dropna(subset=["extract", "deconv"])
pary["kultura"] = pary.condition + "_" + pary.replicate.astype(str)
pary.to_csv(RESULTS / "porovnani_metod.csv", index=False)


# 3) statistiky
def rho(x, y):
    return spearmanr(x, y)[0] if len(x) >= 4 and len(set(x)) > 2 and len(set(y)) > 2 else np.nan


def interval(kultura, statistika):
    """95% bootstrap po kulturách: losují se celé kultury; statistika(i) dostane indexy vybraných vzorků."""
    rng = np.random.default_rng(0)
    ids = np.unique(kultura)
    idx = {c: np.flatnonzero(kultura == c) for c in ids}
    v = np.array([statistika(np.concatenate([idx[c] for c in rng.choice(ids, len(ids))])) for _ in range(N_BOOT)], float)
    v = v[np.isfinite(v)]
    return tuple(np.percentile(v, [2.5, 97.5])) if len(v) >= 200 else (np.nan, np.nan)


def statistiky(g):
    x, y, k = g.extract.to_numpy(), g.deconv.to_numpy(), g.kultura.to_numpy()
    lo, hi = interval(k, lambda i: rho(x[i], y[i]))
    bez = [rho(x[k != c], y[k != c]) for c in np.unique(k)]                   # citlivost: ρ po vynechání jedné kultury
    return dict(n=len(g), n_kultur=len(set(k)), spearman_rho=rho(x, y), rho_ci_lo=lo, rho_ci_hi=hi,
                rho_bez_kultury_min=np.nanmin(bez), rho_bez_kultury_max=np.nanmax(bez))


print("\nPočítám intervaly (může trvat kolem minuty)...")
st = pd.DataFrame([{"podmnožina": popis, "preset": p, "method": m, "ratio": rn, **statistiky(g)}
                   for popis, sub in (("všechny fáze", pary), ("fáze 1–2", pary[pary.phase < 3]))
                   for (p, m, rn), g in sub.groupby(["preset", "method", "ratio"])]).round(2)
st.to_csv(RESULTS / "porovnani_statistiky.csv", index=False)
print("\nHLAVNÍ VÝSLEDEK: fáze 1–2 (ρ [95% interval po kulturách]; rozsah ρ po vynechání jedné kultury):")
print(st[st.podmnožina == "fáze 1–2"].drop(columns="podmnožina").to_string(index=False))
print("\nPro srovnání všechny fáze (fáze 3 se podle Toma s Chl/PBS neporovnává, viz diagnostika níže):")
print(st[st.podmnožina == "všechny fáze"].drop(columns="podmnožina").to_string(index=False))

# rozdíl mezi presety (stejné vzorky, stejné losování kultur)
rozdily = []
pary12 = pary[pary.phase < 3]                      # rozdíl presetů jen na fázích 1–2
for m in METODY:
    for rn in POMERY:
        a, b = (pary12[(pary12.preset == p) & (pary12.method == m) & (pary12.ratio == rn)] for p in ("obecný", HLAVNI))
        w = a.merge(b, on=["sample", "method", "ratio"], suffixes=("_a", "_b"))
        x, ya, yb = w.extract_a.to_numpy(), w.deconv_a.to_numpy(), w.deconv_b.to_numpy()
        rozdil = lambda i: rho(x[i], yb[i]) - rho(x[i], ya[i])
        lo, hi = interval(w.kultura_a.to_numpy(), rozdil)
        rozdily.append(dict(method=m, ratio=rn, n=len(w), rho_obecny=rho(x, ya), rho_hlavni=rho(x, yb),
                            rozdil=rozdil(np.arange(len(w))), ci_lo=lo, ci_hi=hi))
rozdily = pd.DataFrame(rozdily).round(2)
rozdily.to_csv(RESULTS / "porovnani_presetu.csv", index=False)
print(f"\nRozdíl ρ ({HLAVNI} minus obecný), bootstrap po kulturách:")
print(rozdily.to_string(index=False))
print("\nPozor: kultur je jen 10–11 (HL dvě), intervaly jsou orientační a spíš příliš úzké.")

# 4) graf: extrakt (x) vs. dekonvoluce (y); barva = podmínka, tvar = fáze
BARVY = {"LL": "#1f77b4", "LH": "#2ca02c", "HL": "#ff7f0e", "HH": "#d62728"}
TVARY = {1: "o", 2: "s", 3: "^"}
fig, ax = plt.subplots(len(METODY), len(POMERY), figsize=(16, 7.5))
for r, m in enumerate(METODY):
    for c, rn in enumerate(POMERY):
        g = pary[(pary.preset == HLAVNI) & (pary.method == m) & (pary.ratio == rn)]
        for (cond, faze), gg in g.groupby(["condition", "phase"]):
            ax[r, c].scatter(gg.extract, gg.deconv, c=BARVY[cond] if faze < 3 else "none", marker=TVARY[faze], s=45,
                             edgecolor="k" if faze < 3 else "#999999", linewidth=.4 if faze < 3 else .8, alpha=1 if faze < 3 else .6)
        z = st[(st.podmnožina == "fáze 1–2") & (st.preset == HLAVNI) & (st.method == m) & (st.ratio == rn)].spearman_rho.iloc[0]
        ax[r, c].set(title=f"{m}: {rn} (fáze 1–2: ρ = {z:.2f}; fáze 3 šedě, nezapočtena)", xlabel="z extraktů", ylabel="z dekonvoluce")
fig.legend([plt.Line2D([], [], marker="o", ls="", color=v) for v in BARVY.values()] +
           [plt.Line2D([], [], marker=t, ls="", color="gray") for t in TVARY.values()],
           list(BARVY) + [f"fáze {f}" for f in TVARY], loc="upper right", ncol=7, fontsize=8, frameon=False)
fig.tight_layout(rect=(0, 0, 1, .95))
fig.savefig(RESULTS / "porovnani.png", dpi=150)

# 5) Fáze 3: je PC/Chl z PBS extraktů nižší, než odpovídá celým buňkám?
# REI = (PC/Chl z extraktu ÷ PC/Chl z dekonvoluce), vztaženo k mediánu fází 1–2. REI ≈ 1: extrakt sedí na celé buňky jako ve fázích 1–2.
f3 = pary[(pary.preset == HLAVNI) & (pary.method == "nnls") & (pary.ratio == "PC/Chl")]
f3 = f3.sort_values(["phase", "condition", "replicate"]).copy()
pomer = f3.extract / f3.deconv
f3["REI"] = pomer / pomer[f3.phase < 3].median()
f3["druhe_pismeno"] = f3.condition.str[1]                    # H/L = vysoké/nízké CO2 (značení potvrzeno)
f3["Chl_ug_ml"] = ext.set_index("sample").loc[f3["sample"], "Chl_ug_ml"].to_numpy()
f3[["sample", "condition", "phase", "druhe_pismeno", "extract", "deconv", "REI", "Chl_ug_ml"]].round(3).to_csv(
    RESULTS / "faze3_ucinnost_extrakce.csv", index=False)

print("\nFáze 3: REI, medián [min–max] podle fáze:")
for faze, g in f3.groupby("phase"):
    print(f"  fáze {faze}: {g.REI.median():.2f} [{g.REI.min():.2f}–{g.REI.max():.2f}]   n = {len(g)}")
f3_3 = f3[f3.phase == 3]
h, l = (f3_3[f3_3.druhe_pismeno == x].REI for x in "HL")
print(f"\nFáze 3, 2. písmeno H: {sorted(h.round(2))}\n        2. písmeno L: {sorted(l.round(2))}")
print(f"  přesný Mann-Whitney p = {mannwhitneyu(h, l)[1]:.3f} (každý vzorek fáze 3 je jiná kultura)")
rho3 = spearmanr(f3_3.Chl_ug_ml, f3_3.REI)[0]
print(f"Hustota: Spearman REI vs Chl (µg/ml) ve fázi 3 = {rho3:.2f} (n = {len(f3_3)})")
for popis, sub in (("fáze 3", f3_3), ("fáze 1–2", f3[f3.phase < 3])):
    H, L = (sub[sub.druhe_pismeno == x] for x in "HL")
    print(f"{popis}: poměr H/L  extrakt = {H.extract.median() / L.extract.median():.2f}   celé buňky = {H.deconv.median() / L.deconv.median():.2f}")
zakal = (ext.A720_PBS * ext.dilution_PBS).groupby(ext.phase).median()
print("Zákal PBS extraktu (A720 × ředění), medián podle fáze:", zakal.round(3).to_dict())

BARVY_L2 = {"H": "#d62728", "L": "#1f77b4"}
fig3, ax3 = plt.subplots(1, 2, figsize=(10, 4.3))
for x, barva in BARVY_L2.items():
    g = f3[f3.druhe_pismeno == x]
    ax3[0].scatter(g.phase + (.1 if x == "H" else -.1), g.REI, c=barva, s=48, edgecolor="k", linewidth=.4, label=f"2. písmeno {x}")
    for _, r in f3_3[f3_3.druhe_pismeno == x].iterrows():
        ax3[1].scatter(r.Chl_ug_ml, r.REI, c=barva, s=55, edgecolor="k", linewidth=.4)
        ax3[1].annotate(r["sample"], (r.Chl_ug_ml, r.REI), fontsize=7, xytext=(4, 3), textcoords="offset points")
ax3[0].axhline(1, color="gray", ls=":")
ax3[0].set(xticks=[1, 2, 3], xlabel="fáze růstu", ylabel="REI (PC/Chl extrakt ÷ celé buňky)", title="A) Relativní účinnost extrakce PC")
ax3[0].legend(fontsize=8)
ax3[1].axhline(1, color="gray", ls=":")
ax3[1].set(xlabel="Chl v methanolovém extraktu (µg/ml), hustota vzorku", ylabel="REI", title=f"B) Fáze 3: REI vs hustota (ρ = {rho3:.2f})")
fig3.tight_layout()
fig3.savefig(RESULTS / "faze3_ucinnost_extrakce.png", dpi=150)
# 6) Je celobuněčná absorbance úměrná hustotě vzorku? (Chl z extraktu = hustota; A_Chl = absorbance Chl pásu v celých buňkách)
wl = spektra["wavelength"]
jm = list(spektra["samples"])
Z = np.array([spektra["samples"][n] for n in jm])
Z = Z - Z[:, (wl >= 740) & (wl <= 750)].mean(axis=1, keepdims=True)
hust = pd.DataFrame({"sample": jm, "faze": [int(n.split("_")[1]) for n in jm], "A_Chl": Z[:, (wl >= 670) & (wl <= 690)].max(axis=1)})
hust["Chl_extrakt"] = ext.set_index("sample").loc[hust["sample"], "Chl_ug_ml"].to_numpy()
tab = hust.groupby("faze")[["Chl_extrakt", "A_Chl"]].median()
print("\nHustota vs celobuněčná absorbance, medián podle fáze (Chl z extraktu v µg/ml):")
print(tab.round(3).to_string())
print(f"Chl z extraktu roste fáze 1 → 3 ×{tab.Chl_extrakt[3] / tab.Chl_extrakt[1]:.1f}, absorbance Chl pásu v celých buňkách ×{tab.A_Chl[3] / tab.A_Chl[1]:.2f}")
print(f"Sklon log A_Chl ~ log Chl: {np.polyfit(np.log(hust.Chl_extrakt), np.log(hust.A_Chl), 1)[0]:.2f} (1,0 = úměrné)")
# orientační očekávání pro kyvetu 1 cm a Chl-specifický koeficient ~0,021 m²/mg (Fuente 2021, odečteno z grafu)
print("Naměřená ÷ očekávaná A_Chl, medián podle fáze:",
      (hust.A_Chl / (0.434 * 0.021 * hust.Chl_extrakt * 1000 * 0.01)).groupby(hust.faze).median().round(2).to_dict())

print("\nHotovo: porovnani_metod.csv, porovnani_statistiky.csv, porovnani_presetu.csv, porovnani.png, faze3_ucinnost_extrakce.csv a .png")
