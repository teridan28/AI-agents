# Klasifikace podmínek (LL, LH, HL, HH) z celobuněčných spekter: spektrum vs. rysy z dekonvoluce (a z extraktů).
# Validace: vynechání celé kultury (všechny její fáze jsou buď v trénování, nebo v testu). Permutační test po kulturách.
# Při vynechávání celých kultur je nulová hladina nižší než nominální (0,50 / 0,25), proto rozhoduje permutační p.
# 1. písmeno = světlo (L/H), 2. písmeno = CO2 (L/H); značení potvrzeno. Jsou to dvě binární úlohy, třetí úloha jsou všechny čtyři podmínky.
# Vstup: 01_data, 03_results/pigmenty_vysledky.csv. Výstup: 03_results/klasifikace_vysledky.csv a .png
import textwrap
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.metrics import balanced_accuracy_score
import cyanospectra as cs
from spolecne import RESULTS, GROUPING, load_whole_cell

N_PERM = 100                                       # počet permutací po kulturách (běh trvá několik minut)

FAZE = (1, 2)                                      # fáze zařazené do klasifikace (podle Toma bez fáze 3; (1, 2, 3) = všechny)

spektra = load_whole_cell()
spektra["samples"] = {n: v for n, v in spektra["samples"].items() if int(n[-1]) in FAZE}
wl, names = spektra["wavelength"], list(spektra["samples"])
Y = np.array([spektra["samples"][n] for n in names])
res = cs.analyze({"spectra": spektra, "grouping": GROUPING, "organism": "synechocystis", "interpret": False,
                  "deconvolution": {"method": "both"}, "uncertainty": {"n": 0}})
nn = {n: res["deconvolution"][n]["nnls"] for n in names}
chl = (wl >= 670) & (wl <= 690)


def normuj(Z):                                      # odečíst pozadí při 740–750 nm, vydělit maximem Chl pásu (670–690 nm)
    Z = Z - Z[:, (wl >= 740) & (wl <= 750)].mean(axis=1, keepdims=True)
    return Z / Z[:, chl].max(axis=1, keepdims=True)


rozptyl = np.array([nn[n]["baseline"] for n in names])                       # rozptyl odhadnutý společně s pásy (NNLS)
bp = np.array([[nn[n]["baseline_params"]["a500"], nn[n]["baseline_params"]["b"]] for n in names])
rysy = {
    "spektrum (surové)": Y,
    "spektrum (normované)": normuj(Y),
    "spektrum bez rozptylu (normované)": normuj(Y - rozptyl),
    "jen 700–750 nm (rozptyl)": normuj(Y)[:, (wl >= 700) & (wl <= 750)],
    "rozptyl z dekonvoluce (b, a500/Chl)": np.column_stack([bp[:, 1], bp[:, 0] / (Y - rozptyl)[:, chl].max(axis=1)]),
    "NNLS: poměry + podíly": cs.feature_matrix(nn, names, drop_band_features=True)[0],
    "Gauss: poměry + podíly": cs.feature_matrix({n: res["deconvolution"][n]["gaussian"] for n in names}, names, drop_band_features=True)[0],
}
# reference: poměry z extraktů, jen vzorky, jejichž oba extrakty jsou v lineárním rozsahu
e = pd.read_csv(RESULTS / "pigmenty_vysledky.csv").set_index("sample").reindex(names)
ok_ext = (e.ok_MeOH & e.ok_PBS).fillna(False).to_numpy(dtype=bool)
rysy["extrakty: Car/Chl + APC/PC (reference)"] = e[["Car_Chl", "APC_PC"]].to_numpy()

podminka = np.array([n[:2] for n in names])
kultura = np.array([n[:2] + "_" + n[3] for n in names])                       # 'LL 2_3' -> 'LL_2'
ULOHY = {"1. písmeno (L/H)": np.array([c[0] for c in podminka]), "2. písmeno (L/H)": np.array([c[1] for c in podminka]),
         "4 podmínky": podminka}
rng = np.random.default_rng(0)


def presnost(model, X, y, skupiny):
    """Vyvážená přesnost při vynechání vždy jedné celé kultury."""
    pred = np.empty(len(y), dtype=object)
    for tr, te in LeaveOneGroupOut().split(X, y, skupiny):
        pred[te] = cs.make_model(model).fit(X[tr], y[tr]).predict(X[te])
    return balanced_accuracy_score(y, pred)


def zamichej(y_kultury, skupiny):
    """Zamíchá štítky mezi kulturami (štítek je vlastnost kultury, ne vzorku)."""
    ids = np.unique(skupiny)
    nove = dict(zip(ids, rng.permutation([y_kultury[g] for g in ids])))
    return np.array([nove[g] for g in skupiny])


radky = []
for uloha, y_all in ULOHY.items():
    for jmeno, X_all in rysy.items():
        pouzit = ok_ext if jmeno.startswith("extrakty") else np.ones(len(names), bool)
        X, y, g = X_all[pouzit], y_all[pouzit], kultura[pouzit]
        y_kultury = {c: y[g == c][0] for c in np.unique(g)}
        for model in ("plsda", "logreg"):
            bal = presnost(model, X, y, g)
            nula = [presnost(model, X, zamichej(y_kultury, g), g) for _ in range(N_PERM)]
            radky.append(dict(uloha=uloha, rysy=jmeno, model=model, n=len(y), n_kultur=len(set(g)), vyvazena_presnost=bal,
                              nulova_hladina_perm=np.mean(nula), nahodna_hladina=1 / len(set(y)),
                              p_perm=(1 + sum(v >= bal for v in nula)) / (1 + N_PERM)))
    print(f"hotovo: {uloha}")
out = pd.DataFrame(radky)
out.round(3).to_csv(RESULTS / "klasifikace_vysledky.csv", index=False)

print("\nVyvážená přesnost (vynechání celé kultury); v závorce permutační p. Model: PLS-DA / logistická regrese")
for uloha in ULOHY:
    d = out[out.uloha == uloha]
    print(f"\n{uloha}  (nominální náhodná hladina {d.nahodna_hladina.iloc[0]:.2f}, průměr permutační nuly {d.nulova_hladina_perm.mean():.2f})")
    for jmeno in rysy:
        a, b = (d[(d.rysy == jmeno) & (d.model == m)].iloc[0] for m in ("plsda", "logreg"))
        print(f"  {jmeno:40s} {a.vyvazena_presnost:.2f} (p={a.p_perm:.3f}) / {b.vyvazena_presnost:.2f} (p={b.p_perm:.3f})   n={a.n}")

fig, ax = plt.subplots(1, len(ULOHY), figsize=(20, 5.6), sharey=True)
for a, uloha in zip(ax, ULOHY):
    d = out[out.uloha == uloha]
    x = np.arange(len(rysy))
    for k, (model, barva) in enumerate((("plsda", "#4c72b0"), ("logreg", "#dd8452"))):
        a.bar(x + (k - .5) * .38, [d[(d.rysy == j) & (d.model == model)].vyvazena_presnost.iloc[0] for j in rysy], .38, color=barva, label=model)
    a.axhline(d.nahodna_hladina.iloc[0], color="k", ls=":", lw=1, label="nominální náhodná hladina")
    a.axhline(d.nulova_hladina_perm.mean(), color="#c44e52", ls="--", lw=1, label="průměr permutační nuly")
    a.set_xticks(x)
    a.set_xticklabels([textwrap.fill(j, 14) for j in rysy], fontsize=7)
    a.set(title=uloha, ylim=(0, 1.05))
ax[0].set_ylabel("vyvážená přesnost (vynechání kultury)")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, fontsize=8, frameon=False)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(RESULTS / "klasifikace_vysledky.png", dpi=150)
