"""Figures, taules i xifres del manuscrit.

Ús (des de qualsevol directori):
    PYTHON article/analisi.py REPO [DIR_IFN]          (dins del repositori: REPO és «.»)
    PYTHON scripts/analisi.py REPO [DIR_IFN]          (a la carpeta de treball del manuscrit)

PYTHON   l'intèrpret d'un entorn amb els paquets de REPO/requirements.txt més matplotlib i scipy (l'entorn es
         crea fora de OneDrive: ~/Desktop/Projectes/_entorns/carboni-pinedes-andorra/venv/bin/python)

REPO     carpeta del repositori carboni-pinedes-andorra (dades, calibratge i codi del model)
DIR_IFN  (opcional) fitxers bruts de l'IFN2/IFN3/IFN4 de Lleida, per comptar el flux de filtratge

Escriu figures/*.pdf, generat/xifres.tex (macros \\newcommand) i generat/taula_*.tex: dins del repositori, a
article/; a la carpeta de treball del manuscrit, al costat de manuscrit.tex. Les xifres de la comparació amb
l'inventari francès es llegeixen de franca/resultats.json (les escriu compara_creixement_franca.py).
"""

import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as sm  # noqa: E402
import statsmodels.formula.api as smf  # noqa: E402

_AQUI = Path(__file__).resolve().parent
# Dins del repositori l'script és a article/ i hi escriu; a la carpeta del manuscrit és a scripts/.
ARTICLE = _AQUI if (_AQUI.parent / "data" / "calibracio.json").exists() else _AQUI.parent
REPO = Path(sys.argv[1]).resolve()
DIR_IFN = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from carboni.creixement import (  # noqa: E402
    CO2_PER_C,
    FORMULA_CREIXEMENT,
    FORMULA_MORTALITAT,
    PERIODE_REFERENCIA,
    QUANTIL_PESSIMISTA,
    SENSE_PERTORBACIONS,
    SIMULACIONS_MC,
    TERME_PERIODE,
    ModelEspecie,
    _competencia,
    _predictor_lineal,
    carregar_models,
    carregar_pertorbacions,
    estoc,
    perdua_acumulada_mc,
    pertorbacio_pessimista,
    pertorbacio_risc_mitja,
    simular,
    variables_arbre,
)
from carboni.intervencio import aclarir  # noqa: E402
from carboni.inventari import carregar_inf1and, pinars, resum_parceles, rodal_de_parcela  # noqa: E402
import calibrar as cb  # noqa: E402  (scripts/calibrar.py del repo: validació creuada i pertorbacions)

FIG = ARTICLE / "figures"
GEN = ARTICLE / "generat"
FIG.mkdir(exist_ok=True)
GEN.mkdir(exist_ok=True)

DATA = REPO / "data"
CAL = json.loads((DATA / "calibracio.json").read_text(encoding="utf-8"))
MODELS = carregar_models(DATA / "calibracio.json")
# Escenari per defecte de l'app per a les projeccions: mortalitat de fons + pèrdua mitjana per pertorbacions.
PARAM_PERT = carregar_pertorbacions(DATA / "calibracio.json")
RISC_MITJA = pertorbacio_risc_mitja(PARAM_PERT)
# Horitzó de les projeccions i de la banda d'incertesa (anys).
HORITZO = 30
SP = {"Pinus sylvestris": "Ps", "Pinus uncinata": "Pu"}
COLORS = {"Pinus sylvestris": "#2D6A55", "Pinus uncinata": "#2E5F8A"}
MARQUES = {"Pinus sylvestris": "o", "Pinus uncinata": "s"}
# Informe de carboni de l'INF1-AND (Beltran Barba et al. 2023), taula 26: mitjanes per hàbitat, que és com
# s'agrupen aquí les parcel·les (la taula 14, per estrat, posa part d'aquestes parcel·les als boscos de protecció).
INFORME = {
    "PNM": {"cat": 66.6, "cst": 35.7, "icat": 2.0},
    "PNX": {"cat": 70.9, "cst": 39.8, "icat": 1.8},
    "PRM": {"cat": 86.0, "cst": 29.8, "icat": 2.5},
    "PRX": {"cat": 68.1, "cst": 25.6, "icat": 2.0},
}
PERIODES = {"IFN2-IFN3": "DosTres", "IFN3-IFN4": "TresQuatre"}
# Hàbitats de pineda de l'INF1-AND (taula 26). La columna «estrat» d'andorra_parceles.csv i el nom dels fitxers
# taula_estrats.tex i fig_estrats.pdf es mantenen perquè els llegeix el curs; el contingut és per hàbitat.
NOMS_HABITAT = {"PNM": "P. uncinata, mesic", "PNX": "P. uncinata, xeric",
                "PRM": "P. sylvestris, mesic", "PRX": "P. sylvestris, xeric"}

plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42,
})

xifres: dict[str, str] = {}


def xifra(nom: str, valor, fmt: str = "{:,.0f}") -> None:
    text = fmt.format(valor).replace(",", "\\,")
    xifres[nom] = "\\ensuremath{-}" + text[1:] if text.startswith("-") else text


def xifra_p(nom: str, p: float) -> None:
    """Valor p amb la relació: «<0.001» o «=0.02» (s'escriu $p\\xNom$ al text)."""
    xifres[nom] = "<0.001" if p < 0.001 else f"={p:.2f}" if p >= 0.01 else f"={p:.3f}"


def xifra_sci(nom: str, valor: float) -> None:
    """Notació científica amb dues xifres significatives, p. ex. 1.3\\times10^{-6} (en mode matemàtic)."""
    mantissa, exponent = f"{valor:.1e}".split("e")
    xifres[nom] = f"{mantissa}\\times10^{{{int(exponent)}}}"


def desar(fig, nom: str) -> None:
    fig.savefig(FIG / f"{nom}.pdf", bbox_inches="tight")
    plt.close(fig)


def taula_tex(nom: str, text: str) -> None:
    text = re.sub(r"(?<![\w$^{-])-(?=\d)", "$-$", text)
    (GEN / f"taula_{nom}.tex").write_text(text, encoding="utf-8")


def mediana_interval(s: pd.Series, dec: int = 0, pesos: pd.Series | None = None) -> str:
    """Mediana (P10--P90). Amb pesos (peus/ha), percentils ponderats."""
    if pesos is None:
        q = s.quantile([0.1, 0.5, 0.9]).to_numpy()
    else:
        ordre = np.argsort(s.to_numpy(), kind="stable")
        v, w = s.to_numpy()[ordre], pesos.to_numpy()[ordre]
        acumulat = (np.cumsum(w) - 0.5 * w) / w.sum()
        q = np.interp([0.1, 0.5, 0.9], acumulat, v)
    f = f"{{:,.{dec}f}}"
    return f"{f.format(q[1])} ({f.format(q[0])}--{f.format(q[2])})".replace(",", "\\,")


# Bootstrap de parcel·les (les parcel·les, no els arbres, són les unitats independents).
BOOTSTRAP = 2000
RNG = np.random.default_rng(20261229)


def ic_parceles(sumes: np.ndarray, estadistic) -> np.ndarray:
    """Interval del 95 % d'un estadístic de sumes per parcel·la (files = parcel·les), remostrejant parcel·les."""
    if len(sumes) < 2:
        return np.array([np.nan, np.nan])
    idx = RNG.integers(0, len(sumes), (BOOTSTRAP, len(sumes)))
    return np.nanquantile(estadistic(sumes[idx].sum(axis=1)), [0.025, 0.975])


# ---------------------------------------------------------------- INF1-AND
parceles_and, arbres_and = carregar_inf1and(DATA / "inf1and")
arbres_tots = pd.read_csv(DATA / "inf1and" / "arbres.csv", encoding="utf-8-sig")
resum_and = resum_parceles(parceles_and, arbres_and)
pins_and = pinars(resum_and)
xifra("andParceles", len(parceles_and))
xifra("andArbresTots", len(arbres_tots))
xifra("andArbresVius", len(arbres_and))
xifra("andArbresMorts", len(arbres_tots) - len(arbres_and))
xifra("andPinars", len(pins_and))
xifra("andPinarsPu", int((pins_and["especie_dominant"] == "Pu").sum()))
xifra("andPinarsPs", int((pins_and["especie_dominant"] == "Ps").sum()))
xifra("andAltitudEstimada", int(pins_and["altitud_estimada"].sum()))

# ---------------------------------------------------------------- IFN Lleida
ifn = pd.read_csv(DATA / "ifn_lleida_arbres.csv")
ifn_vius = ifn[~ifn["mort"]]
xifra("ifnArbres", len(ifn))
xifra("ifnParceles", ifn["parcela"].nunique())
xifra("ifnMorts", int(ifn["mort"].sum()))
xifra("ifnParcelesComunes", int(ifn.groupby("parcela")["periode"].nunique().eq(2).sum()))
# Morts per causa (agent causant de l'IFN, agrupat a scripts/preparar_ifn.py, CAUSES).
morts_ifn = ifn[ifn["mort"]]
xifra("ifnMortsFons", int((morts_ifn["causa"] == "fons").sum()))
xifra("ifnMortsPert", int((morts_ifn["causa"] != "fons").sum()))
xifra("ifnMortsSenseAgent", int(morts_ifn["agent"].isna().sum()))
for causa, nom in {"fons": "Fons", "biotic": "Biotic", "neu_vent": "NeuVent", "foc": "Foc", "sequera": "Sequera",
                   "altres": "Altres"}.items():
    xifra(f"morts{nom}Pct", 100 * (morts_ifn["causa"] == causa).mean(), "{:.0f}")
for periode, sufix in PERIODES.items():
    p = ifn[ifn["periode"] == periode]
    xifra(f"ifnArbres{sufix}", len(p))
    xifra(f"ifnParceles{sufix}", p["parcela"].nunique())
    xifra(f"ifnMorts{sufix}", int(p["mort"].sum()))
    xifra(f"ifnAnysMin{sufix}", p["anys"].min())
    xifra(f"ifnAnysMax{sufix}", p["anys"].max())

if DIR_IFN is not None:
    from preparar_ifn import construir  # noqa: E402

    _, recomptes = construir(DIR_IFN)
    for periode, sufix in PERIODES.items():
        xifra(f"ifnRemesurades{sufix}", recomptes[periode]["parceles_remesurades"])
        xifra(f"ifnTallades{sufix}", recomptes[periode]["parceles_tallades"])
        # Cadena de les parcel·les amb pins remesurats: totes, les que tenen algun peu tallat, i les finals.
        xifra(f"ifnPins{sufix}", recomptes[periode]["parceles_pins"])
        xifra(f"ifnPinsTallades{sufix}",
              recomptes[periode]["parceles_pins"] - recomptes[periode]["parceles_pins_sense_tallades"])
        assert recomptes[periode]["parceles_pins_finals"] == ifn.loc[ifn["periode"] == periode, "parcela"].nunique()
# Morts de fons segons l'agent de l'IFN: 200 = causa desconeguda; 316 = dominància (competència).
fons_ifn = morts_ifn[morts_ifn["causa"] == "fons"]
assert set(fons_ifn["agent"].dropna().astype(int)) <= {200, 316}
xifra("fonsDesconegudaPct", 100 * (fons_ifn["agent"] == 200).mean(), "{:.0f}")
xifra("fonsDominanciaPct", 100 * (fons_ifn["agent"] == 316).mean(), "{:.0f}")
xifra("ifnParcelesInterval", ifn.groupby(["periode", "parcela"]).ngroups)

# Taula descriptiva de dades.
files = []
for especie, codi in SP.items():
    p = pins_and[pins_and["especie_dominant"] == codi]
    c = ifn[ifn["especie"] == especie]
    cp = c.groupby(["periode", "parcela"]).agg(n=("n", "first"), ab=("ab", "first"), altitud=("altitud", "first"))
    files.append((especie, p, c, cp))


def pins_sp(p: pd.DataFrame) -> pd.DataFrame:
    """Pins de l'espècie dominant de les pinedes d'Andorra p (com al calibratge: només arbres de l'espècie)."""
    codi_ = p["especie_dominant"].iloc[0]
    return arbres_and[arbres_and["parcela"].isin(p["parcela"]) & (arbres_and["sp"] == codi_)]


xifra("ifnParcelesDuesEspecies", sum(f[2]["parcela"].nunique() for f in files) - ifn["parcela"].nunique())
linies = []
for etiqueta, f_and, f_ifn in [
    ("Plots", lambda p: f"{len(p)}", lambda c, cp: f"{c['parcela'].nunique():,}".replace(",", "\\,")),
    ("Plot--interval combinations", lambda p: "--", lambda c, cp: f"{len(cp):,}".replace(",", "\\,")),
    ("Tree records of the species", lambda p: f"{len(pins_sp(p)):,}".replace(",", "\\,"),
     lambda c, cp: f"{len(c):,}".replace(",", "\\,")),
    ("Density (trees ha$^{-1}$)", lambda p: mediana_interval(p["n"]), lambda c, cp: mediana_interval(cp["n"])),
    ("Basal area (m$^2$ ha$^{-1}$)", lambda p: mediana_interval(p["ab"], 1), lambda c, cp: mediana_interval(cp["ab"], 1)),
    ("Quadratic mean diameter (cm)", lambda p: mediana_interval(p["dq"], 1),
     lambda c, cp: mediana_interval(np.sqrt(4 * cp["ab"] / (np.pi * cp["n"])) * 100, 1)),
    ("Elevation (m)", lambda p: mediana_interval(p["altitud"]), lambda c, cp: mediana_interval(cp["altitud"])),
    ("Tree DBH (cm)$^{a}$", lambda p: mediana_interval(pins_sp(p)["dbh"], 1, pins_sp(p)["f"]),
     lambda c, cp: mediana_interval(c["dbh"], 1, c["f"])),
    ("Annual DBH increment (cm yr$^{-1}$)$^{b}$", lambda p: "--",
     lambda c, cp: mediana_interval(c.loc[~c["mort"] & (c["id_dbh"] * 10 > -1), "id_dbh"], 2)),
    ("Trees dead between surveys", lambda p: "--", lambda c, cp: f"{int(c['mort'].sum())}"),
    ("\\quad of which background mortality", lambda p: "--",
     lambda c, cp: f"{int((c['mort'] & (c['causa'] == 'fons')).sum())}"),
]:
    cel = []
    for especie, p, c, cp in files:
        # Primer les dades de calibratge (inventari remesurat), després el cas d'estudi (Andorra).
        cel += [f_ifn(c, cp), f_and(p)]
    linies.append(f"{etiqueta} & " + " & ".join(cel) + r" \\")
taula_tex("dades", "\n".join(linies))

# ---------------------------------------------------------------- Coeficients amb errors estàndard
noms_coef = {
    "Intercept": r"Intercept", "lnd": r"$\ln D$", "dbh": r"$D$", "bal_l": r"$BAL/\ln(D+1)$",
    "lnab": r"$\ln G$", "alt": r"Elevation (km)", "inv_d": r"$1/D$", "bal": r"$BAL$",
    TERME_PERIODE: r"Period IFN3--IFN4",
}


def preparar(d: pd.DataFrame) -> pd.DataFrame:
    d = d.copy()
    d["lnd"] = np.log(d["dbh"])
    d["bal_l"] = d["bal"] / np.log(d["dbh"] + 1)
    d["lnab"] = np.log(d["ab"])
    d["alt"] = d["altitud"] / 1000
    d["inv_d"] = 1 / d["dbh"]
    d["dd10"] = d["id_dbh"] * 10
    d["y"] = np.log(d["dd10"] + 1)
    # Mortalitat de fons: els morts per pertorbacions no compten com a morts i es treuen de l'ajust (censurats).
    d["pertorbat"] = d["mort"] & (d["causa"].fillna("fons") != "fons")
    d["m"] = (d["mort"] & ~d["pertorbat"]).astype(int)
    d[TERME_PERIODE] = (d["periode"] == "IFN3-IFN4").astype(int)
    return d


def estrelles(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


linies_c, linies_m = [], []
ajustos = {}
for especie in SP:
    d = preparar(ifn[ifn["especie"] == especie])
    vius = d[~d["mort"] & (d["dd10"] > -1)]
    # Constants aleatòries niades: parcel·la (u_p) i parcel·la×període (v_pt), com a scripts/calibrar.py.
    mc = smf.mixedlm(f"{FORMULA_CREIXEMENT} + {TERME_PERIODE}", vius, groups=vius["parcela"], re_formula="1",
                     vc_formula={"periode": "0 + C(periode)"}).fit(reml=True)
    d = d[~d["pertorbat"]]
    # Mortalitat de fons: errors estàndard robustos agrupats per parcel·la (els coeficients no canvien).
    mm = smf.glm(f"{FORMULA_MORTALITAT} + {TERME_PERIODE}", d,
                 family=sm.families.Binomial(link=sm.families.links.CLogLog()), offset=np.log(d["anys"])).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(d["parcela"])[0]})
    ajustos[especie] = (mc, mm, d)
    for nom_, tex_ in {"dbh": "D", "inv_d": "InvD", "bal": "Bal"}.items():
        xifra_p(f"mortP{tex_}{SP[especie]}", mm.pvalues[nom_])
    # Efecte del període sobre l'increment diametral (no sobre ΔD10+1): raó de les prediccions amb P = 1 i P = 0
    # als arbres de l'ajust, amb l'interval que dona l'error estàndard del coeficient.
    xb0 = mc.model.exog @ mc.fe_params.to_numpy() - mc.fe_params[TERME_PERIODE] * vius[TERME_PERIODE].to_numpy()
    c_ = CAL["especies"][especie]["correccio_biaix"]

    def efecte_increment(b: float) -> float:
        return 100 * ((c_ * np.exp(xb0 + b) - 1).sum() / (c_ * np.exp(xb0) - 1).sum() - 1)

    b_, ee_ = mc.fe_params[TERME_PERIODE], mc.bse_fe[TERME_PERIODE]
    xifra(f"pIncPct{SP[especie]}", efecte_increment(b_), "{:.1f}")
    xifra(f"pIncLo{SP[especie]}", efecte_increment(b_ - 1.96 * ee_), "{:.1f}")
    xifra(f"pIncHi{SP[especie]}", efecte_increment(b_ + 1.96 * ee_), "{:+.1f}")
    xifra(f"siteSd{SP[especie]}", np.sqrt(mc.cov_re.iloc[0, 0] + mc.vcomp[0]), "{:.2f}")
    # Residus condicionals (escala logarítmica): asimetria, per justificar l'estimador de raó de Snowdon.
    xifra(f"asimetria{SP[especie]}", float(pd.Series(mc.resid).skew()), "{:.2f}")
    # calibracio.json desa els coeficients del període de referència (IFN3-IFN4): p34 sumat a la constant.
    assert PERIODE_REFERENCIA == "IFN3-IFN4"
    for nom, valor in CAL["especies"][especie]["creixement"].items():
        refet = mc.fe_params[nom] + (mc.fe_params[TERME_PERIODE] if nom == "Intercept" else 0.0)
        assert abs(refet - valor) < 1e-6, "els coeficients refets no coincideixen amb calibracio.json"
    for nom, valor in CAL["especies"][especie]["mortalitat"].items():
        refet = mm.params[nom] + (mm.params[TERME_PERIODE] if nom == "Intercept" else 0.0)
        assert abs(refet - valor) < 1e-6, "la mortalitat refeta no coincideix amb calibracio.json"
    codi = SP[especie]
    xifra(f"pCreix{codi}", mc.fe_params[TERME_PERIODE], "{:.3f}")
    xifra(f"pCreixEE{codi}", mc.bse_fe[TERME_PERIODE], "{:.3f}")
    xifra(f"pCreixPct{codi}", 100 * (np.exp(mc.fe_params[TERME_PERIODE]) - 1), "{:.1f}")
    xifra(f"pCreixP{codi}", mc.pvalues[TERME_PERIODE], "{:.3f}")
    xifra(f"pMortHR{codi}", np.exp(mm.params[TERME_PERIODE]), "{:.2f}")
    xifra(f"pMortP{codi}", mm.pvalues[TERME_PERIODE], "{:.3f}")
    xifra(f"pMortHRLo{codi}", np.exp(mm.params[TERME_PERIODE] - 1.96 * mm.bse[TERME_PERIODE]), "{:.2f}")
    xifra(f"pMortHRHi{codi}", np.exp(mm.params[TERME_PERIODE] + 1.96 * mm.bse[TERME_PERIODE]), "{:.2f}")
    xifra(f"sigmaU{SP[especie]}", np.sqrt(mc.cov_re.iloc[0, 0]), "{:.3f}")
    xifra(f"sigmaV{SP[especie]}", np.sqrt(mc.vcomp[0]), "{:.3f}")
    xifra(f"sigmaE{SP[especie]}", np.sqrt(mc.scale), "{:.3f}")
    # Prova de raó de versemblances (ML) contra el model amb només u_p, desada per scripts/calibrar.py.
    prova = CAL["especies"][especie]["ajust"]["creixement"]["prova_lr_parcela_periode"]
    xifra(f"lrNiat{SP[especie]}", prova["lr"], "{:.0f}")
    xifra(f"nCreix{SP[especie]}", len(vius))
    xifra(f"descartats{SP[especie]}", int((~d["mort"] & (d["dd10"] <= -1)).sum()))
    xifra(f"correccio{SP[especie]}", CAL["especies"][especie]["correccio_biaix"], "{:.3f}")
    xifra(f"sdiMax{SP[especie]}", CAL["especies"][especie]["sdi_max"])
    xifra(f"sdiAnd{SP[especie]}", CAL["especies"][especie]["sdi_p50_andorra"])
    xifra(f"sdiLle{SP[especie]}", CAL["especies"][especie]["sdi_p50_lleida"])
    xifra(f"sdiN{SP[especie]}", CAL["especies"][especie]["n_parceles"])

for nom in ["Intercept", "lnd", "dbh", "bal_l", "lnab", "alt", TERME_PERIODE]:
    cel = []
    for especie in SP:
        mc = ajustos[especie][0]
        cel.append(f"{mc.fe_params[nom]:.4f}$^{{{estrelles(mc.pvalues[nom])}}}$ & ({mc.bse[nom]:.4f})")
    linies_c.append(f"{noms_coef[nom]} & " + " & ".join(cel) + r" \\")
for nom in ["Intercept", "inv_d", "dbh", "bal", TERME_PERIODE]:
    cel = []
    for especie in SP:
        mm = ajustos[especie][1]
        cel.append(f"{mm.params[nom]:.4f}$^{{{estrelles(mm.pvalues[nom])}}}$ & ({mm.bse[nom]:.4f})")
    linies_m.append(f"{noms_coef[nom]} & " + " & ".join(cel) + r" \\")
taula_tex("creixement", "\n".join(linies_c))

# Figura S1: residus condicionals del model de creixement (escala logarítmica) contra el valor ajustat, i
# quantils contra els de la normal.
from scipy import stats as _stats  # noqa: E402

fig, axes = plt.subplots(2, 2, figsize=(6.6, 5.2))
for fila_ax, especie in zip(axes, SP):
    mc = ajustos[especie][0]
    residus, ajustat = np.asarray(mc.resid), np.asarray(mc.fittedvalues)
    fila_ax[0].scatter(ajustat, residus, s=2, alpha=0.15, color=COLORS[especie], linewidths=0, rasterized=True)
    fila_ax[0].axhline(0, color="0.4", lw=0.8, ls="--")
    fila_ax[0].set(xlabel="Fitted $\\ln(\\Delta D_{10}+1)$", ylabel="Conditional residual",
                   title=f"$\\it{{{especie.replace(' ', '~')}}}$")
    (teorics, ordenats), _ = _stats.probplot(residus / residus.std(), dist="norm")
    fila_ax[1].scatter(teorics, ordenats, s=2, color=COLORS[especie], linewidths=0, rasterized=True)
    lim_ = [min(teorics.min(), ordenats.min()), max(teorics.max(), ordenats.max())]
    fila_ax[1].plot(lim_, lim_, color="0.4", lw=0.8, ls="--")
    fila_ax[1].set(xlabel="Normal quantile", ylabel="Standardised residual quantile")
fig.tight_layout()
fig.savefig(FIG / "fig_residus.pdf", bbox_inches="tight", dpi=300)
plt.close(fig)

# Àrea basal de la parcel·la (lineal) afegida al model de mortalitat de fons: signe i significació (errors agrupats).
for especie, codi in SP.items():
    d_ = ajustos[especie][2]
    amb_g = smf.glm(f"{FORMULA_MORTALITAT} + ab + {TERME_PERIODE}", d_,
                    family=sm.families.Binomial(link=sm.families.links.CLogLog()), offset=np.log(d_["anys"])).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(d_["parcela"])[0]})
    xifra(f"mortGCoef{codi}", amb_g.params["ab"], "{:.3f}")
    xifra_p(f"mortGP{codi}", amb_g.pvalues["ab"])
taula_tex("mortalitat", "\n".join(linies_m))

# ---------------------------------------------------------------- Període × competència (decisió D3)
# Creixement: raó de versemblances (ML, model niat) d'afegir p34·BAL/ln(D+1) i p34·ln G (2 gl). Mortalitat de fons:
# Wald de p34·BAL.
from scipy import stats  # noqa: E402

for especie, codi in SP.items():
    d_ = preparar(ifn[ifn["especie"] == especie])
    v_ = d_[~d_["mort"] & (d_["dd10"] > -1)]
    base = f"{FORMULA_CREIXEMENT} + {TERME_PERIODE}"
    opcions = {"groups": v_["parcela"], "re_formula": "1", "vc_formula": {"periode": "0 + C(periode)"}}
    sense_i = smf.mixedlm(base, v_, **opcions).fit(reml=False)
    amb_i = smf.mixedlm(f"{base} + {TERME_PERIODE}:bal_l + {TERME_PERIODE}:lnab", v_, **opcions).fit(reml=False)
    xifra(f"intCreixP{codi}", stats.chi2.sf(2 * (amb_i.llf - sense_i.llf), 2), "{:.2f}")
    # Forma alternativa de la mida (1/D + ln D en lloc de ln D + D), mateix nombre de paràmetres: diferència d'AIC.
    forma_alt = smf.mixedlm(f"y ~ inv_d + lnd + bal_l + lnab + alt + {TERME_PERIODE}", v_, **opcions).fit(reml=False)
    xifra(f"daicForma{codi}", -2 * (forma_alt.llf - sense_i.llf), "{:.0f}")
    d_ = d_[~d_["pertorbat"]]
    mi = smf.glm(f"{FORMULA_MORTALITAT} + {TERME_PERIODE} + {TERME_PERIODE}:bal", d_,
                 family=sm.families.Binomial(link=sm.families.links.CLogLog()), offset=np.log(d_["anys"])).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(d_["parcela"])[0]})
    xifra(f"intMortP{codi}", mi.pvalues[f"{TERME_PERIODE}:bal"], "{:.2f}")
raons_sdi = [CAL["especies"][e]["sdi_p50_andorra"] / CAL["especies"][e]["sdi_p50_lleida"] for e in SP]
xifra("sdiRatioMin", min(raons_sdi), "{:.1f}")
xifra("sdiRatioMax", max(raons_sdi), "{:.1f}")

# ---------------------------------------------------------------- Terme de període del pi negre (decisió D13)
# Interval de confiança del 95 % de l'efecte relatiu del període al creixement, i valor p amb només u_p (el
# model anterior al niat), per mostrar que el p depèn de l'estructura d'efectes aleatoris.
for especie, codi in SP.items():
    mc = ajustos[especie][0]
    coef, ee = mc.fe_params[TERME_PERIODE], mc.bse_fe[TERME_PERIODE]
    xifra(f"pCreixLo{codi}", 100 * (np.exp(coef - 1.96 * ee) - 1), "{:.1f}")
    xifra(f"pCreixHi{codi}", 100 * (np.exp(coef + 1.96 * ee) - 1), "{:+.1f}")
vius_pu = preparar(ifn[ifn["especie"] == "Pinus uncinata"])
vius_pu = vius_pu[~vius_pu["mort"] & (vius_pu["dd10"] > -1)]
simple_pu = smf.mixedlm(f"{FORMULA_CREIXEMENT} + {TERME_PERIODE}", vius_pu, groups=vius_pu["parcela"]).fit(reml=True)
xifra("pCreixPSimplePu", simple_pu.pvalues[TERME_PERIODE], "{:.3f}")
# Anàlisi de sensibilitat: creixement del pi negre sense el terme de període (mateix model niat, mateixes dades,
# correcció de Snowdon recalculada). La resta del model (pi roig, mortalitat, pertorbacions) no canvia.
sense_p_pu = smf.mixedlm(FORMULA_CREIXEMENT, vius_pu, groups=vius_pu["parcela"], re_formula="1",
                         vc_formula={"periode": "0 + C(periode)"}).fit(reml=True)
correccio_sense_p = float((vius_pu["dd10"] + 1).mean()
                          / np.exp(sense_p_pu.model.exog @ sense_p_pu.fe_params.to_numpy()).mean())
MODELS_SENSE_PERIODE_PU = dict(MODELS)
MODELS_SENSE_PERIODE_PU["Pu"] = ModelEspecie("Pinus uncinata", {k: float(v) for k, v in sense_p_pu.fe_params.items()},
                                             correccio_sense_p, MODELS["Pu"].mortalitat, MODELS["Pu"].sdi_max)

# ---------------------------------------------------------------- Validació creuada refeta (prediccions fora de plec)
# Les mateixes prediccions fora de plec que scripts/calibrar.py (plecs deterministes), per als intervals per
# bootstrap de parcel·les i per a les figures.
VALIDAT = {}
for especie in SP:
    dd_ = cb.preparar(ifn[ifn["especie"] == especie].copy())
    VALIDAT[especie] = cb.validar_especie(dd_, cb.FORMULA_PERTORBACIO_MIDA if especie in cb.ESPECIES_RISC_MIDA
                                          else None)
    refet = cb.metriques(cb.vius(VALIDAT[especie])["id_dbh"].to_numpy(),
                         cb.vius(VALIDAT[especie])["id_predit"].to_numpy())["rmse"]
    assert abs(refet - CAL["especies"][especie]["validacio"]["creixement"]["rmse"]) < 1e-9

# ---------------------------------------------------------------- Pertorbacions: risc segons la mida (decisió D21)
for especie, codi in SP.items():
    mida = CAL["especies"][especie]["pertorbacions"]["mida"]
    d_ = mida["alternatives"]["D"]
    xifra(f"midaLr{codi}", d_["lr"], "{:.1f}")
    xifra(f"midaDaic{codi}", d_["delta_aic"], "{:.1f}")
    xifra_p(f"midaPLr{codi}", d_["p"])
    xifra(f"midaPRob{codi}", d_["p_wald_robust"], "{:.4f}" if d_["p_wald_robust"] < 0.001 else "{:.2f}")
    xifra(f"midaIntra{codi}", mida["intra_parcela"]["coef_dbh"], "{:.3f}")
    xifra_p(f"midaPIntra{codi}", mida["intra_parcela"]["p"])
    xifra(f"midaArbres{codi}", mida["arbres"])
    xifra(f"midaMorts{codi}", mida["morts_pertorbacio"])
    for causa, nom in {"biotic": "Biotic", "neu_vent": "NeuVent"}.items():
        c = mida["per_causa"][causa]
        xifra(f"mida{nom}Coef{codi}", c["coef_dbh"], "{:.3f}")
        xifra_p(f"mida{nom}PRob{codi}", c["p_robust"])
    # Mortalitat per pertorbacions dels pins >45 cm (% d'arbres per any, validació creuada).
    gran = CAL["especies"][especie]["validacio"]["calibratge_pertorbacio_mida"][-1]
    xifra(f"pertGranObs{codi}", gran["observada"], "{:.2f}")
    xifra(f"pertGranUnif{codi}", gran["uniforme"], "{:.2f}")
    xifra(f"pertGranMida{codi}", gran["model"], "{:.2f}")
    xifra(f"mortTotGranObs{codi}", gran["total_observada"], "{:.2f}")
    xifra(f"mortTotGranUnif{codi}", gran["total_uniforme"], "{:.2f}")
    xifra(f"mortTotGranMida{codi}", gran["total_model"], "{:.2f}")
    xifra(f"pertGranMin{codi}", gran["dbh_min"], "{:.0f}")
coef_pu = CAL["especies"]["Pinus uncinata"]["pertorbacions"]["mida"]["coeficients"]
xifra("midaCoefPu", coef_pu["dbh"], "{:.4f}")
xifra("midaPctCmPu", 100 * (np.exp(coef_pu["dbh"]) - 1), "{:.1f}")
xifra("midaRatioPu", np.exp(coef_pu["dbh"] * (50 - 10)), "{:.1f}")
# Validació creuada de les parcel·les de pi negre: risc uniforme vs segons la mida.
v_pu = CAL["especies"]["Pinus uncinata"]["validacio"]
for nom, bloc in {"Unif": v_pu["risc_uniforme"], "Mida": v_pu}.items():
    xifra(f"rdosAb{nom}Pu", bloc["parceles"]["r2"], "{:.3f}")
    xifra(f"biaixAb{nom}Pu", bloc["parceles"]["biaix"], "{:.2f}")
    xifra(f"rmseAb{nom}Pu", bloc["parceles"]["rmse"], "{:.2f}")
    xifra(f"rdosInc{nom}Pu", bloc["increment_ab_parceles"]["r2"], "{:.3f}")
# Pi roig: les alternatives que l'AIC prefereix (amb D² i BAL) empitjoren la validació creuada de les parcel·les, i
# el model amb D sola empitjora la classe d'arbres grossos. Es refà la validació creuada amb cada alternativa.
mida_ps = CAL["especies"]["Pinus sylvestris"]["pertorbacions"]["mida"]["alternatives"]
xifra("midaDaicAltMinPs", max(mida_ps[k]["delta_aic"] for k in ("D + BAL", "D + D² + BAL")), "{:.0f}")
xifra("midaDaicAltMaxPs", min(mida_ps[k]["delta_aic"] for k in ("D + BAL", "D + D² + BAL")), "{:.0f}")
dades_ps = cb.preparar(ifn[ifn["especie"] == "Pinus sylvestris"].copy())
r2_alt = {}
for nom, formula in {"D": "y ~ dbh", "D + BAL": "y ~ dbh + bal", "D + D² + BAL": "y ~ dbh + d2 + bal"}.items():
    validat = cb.validar_especie(dades_ps, formula, anual=False)
    r2_alt[nom] = cb.metriques_parceles(cb.validar_parceles(validat), "ab_2001_predita")["increment_ab_parceles"]["r2"]
    if nom == "D":
        xifra("pertGranMidaDPs", cb.calibratge_mida(validat)[-1]["model"], "{:.2f}")
xifra("rdosIncUnifPs", CAL["especies"]["Pinus sylvestris"]["validacio"]["increment_ab_parceles"]["r2"], "{:.3f}")
xifra("rdosIncAltMinPs", min(r2_alt["D + BAL"], r2_alt["D + D² + BAL"]), "{:.3f}")
xifra("rdosIncAltMaxPs", max(r2_alt["D + BAL"], r2_alt["D + D² + BAL"]), "{:.3f}")

# ---------------------------------------------------------------- Variabilitat de les pertorbacions entre períodes (D14)
for especie, codi in SP.items():
    d_ = cb.preparar(ifn[ifn["especie"] == especie].copy())
    for periode, sufix in PERIODES.items():
        est_p = cb.estimar_pertorbacions(d_[d_["periode"] == periode])
        xifra(f"pertTaxa{sufix}{codi}", 100 * est_p["taxa_perdua_ab_total"], "{:.2f}")
        for causa, nom in {"neu_vent": "NeuVent", "biotic": "Biotic"}.items():
            xifra(f"pert{nom}{sufix}{codi}", 100 * est_p["causes"][causa]["taxa_perdua_ab"], "{:.2f}")
        inc = CAL["especies"][especie]["validacio"]["per_periode"][periode]["increment_ab_parceles"]
        xifra(f"incObs{sufix}{codi}", inc["mitjana_observada"], "{:.2f}")
        xifra(f"incPred{sufix}{codi}", inc["mitjana_observada"] + inc["biaix"], "{:.2f}")
        cr = CAL["especies"][especie]["validacio"]["per_periode"][periode]["creixement"]
        xifra(f"creixBiaixPct{sufix}{codi}", 100 * cr["biaix"] / cr["mitjana_observada"], "{:.1f}")
    xifra(f"altMin{codi}", CAL["especies"][especie]["calibratge"]["altitud_min"], "{:,.0f}")
    xifra(f"altMax{codi}", CAL["especies"][especie]["calibratge"]["altitud_max"], "{:,.0f}")

# ---------------------------------------------------------------- Pertorbacions: interval de ζ, part crònica i taula
linies_p = []
NOMS_PERT = {"foc": "Fire and lightning", "sequera": "Drought and frost", "neu_vent": "Snow, wind and hail",
             "biotic": "Biotic agents", "altres": "Other"}
for especie, codi in SP.items():
    d_ = cb.preparar(ifn[ifn["especie"] == especie].copy())
    u_ = cb.unitats_parcela(d_).reset_index()
    u_["exposicio"] = u_["g0"] * u_["anys"]
    u_["pert"] = u_[list(NOMS_PERT)].sum(axis=1)
    per_parcela = u_.groupby("parcela")[["pert", "exposicio"]].sum().to_numpy()
    lo, hi = ic_parceles(per_parcela, lambda s: s[:, 0] / s[:, 1])
    xifra(f"pertTaxaLo{codi}", 100 * lo, "{:.2f}")
    xifra(f"pertTaxaHi{codi}", 100 * hi, "{:.2f}")
    # Diferència de la taxa entre intervals (IFN2-IFN3 menys IFN3-IFN4), remostrejant parcel·les.
    amples = u_.pivot_table(index="parcela", columns="periode", values=["pert", "exposicio"], aggfunc="sum").fillna(0)
    m_ = amples.to_numpy()  # columnes: exposicio(23, 34), pert(23, 34)
    lo, hi = ic_parceles(m_, lambda s: s[:, 2] / s[:, 0] - s[:, 3] / s[:, 1])
    xifra(f"pertDifLo{codi}", 100 * lo, "{:.2f}")
    xifra(f"pertDifHi{codi}", 100 * hi, "{:+.2f}")
    par = PARAM_PERT[codi]
    xifra(f"pertCronica{codi}", 100 * par["taxa_cronica"], "{:.2f}")
    xifra(f"pertCronicaPct{codi}", 100 * par["taxa_cronica"] / par["taxa_anual"], "{:.0f}")
    xifra(f"pertParceles{codi}", CAL["especies"][especie]["pertorbacions"]["parceles"])
    causes = CAL["especies"][especie]["pertorbacions"]["causes"]
    for k_, nom_ in NOMS_PERT.items():
        c_ = causes[k_]
        sev = f"{100 * c_['fraccio_mitjana']:.0f}" if c_["fraccio_mitjana"] is not None else "--"
        conj = "$^{a}$" if par["tipus"][k_]["severitat_conjunta"] else ""
        linies_p.append(f"{'\\textit{' + especie + '}' if k_ == 'foc' else ''} & {nom_} & {c_['parceles_amb_morts']} & "
                        f"{c_['parceles_afectades']}{conj} & {1000 * c_['taxa_episodis']:.2f} & {sev} & "
                        f"{100 * c_['taxa_perdua_ab']:.3f} \\\\")
taula_tex("pertorbacions", "\n".join(linies_p))

# ---------------------------------------------------------------- Validació
linies_v, linies_com = [], []
val_tot = pd.read_csv(DATA / "validacio_parceles.csv")
for especie, codi in SP.items():
    v = CAL["especies"][especie]["validacio"]
    xifra(f"rdosAb{codi}", v["parceles"]["r2"], "{:.2f}")
    xifra(f"biaixAb{codi}", v["parceles"]["biaix"], "{:.2f}")
    xifra(f"rmseAb{codi}", v["parceles"]["rmse"], "{:.2f}")
    xifra(f"nParVal{codi}", v["parceles"]["n"])
    xifra(f"rdosInc{codi}", v["increment_ab_parceles"]["r2"], "{:.2f}")
    xifra(f"incObs{codi}", v["increment_ab_parceles"]["mitjana_observada"], "{:.2f}")
    xifra(f"biaixIncPct{codi}", 100 * v["increment_ab_parceles"]["biaix"] / v["increment_ab_parceles"]["mitjana_observada"], "{:.1f}")
    xifra(f"rdosD{codi}", v["creixement"]["r2"], "{:.2f}")
    xifra(f"rmseD{codi}", v["creixement"]["rmse"], "{:.3f}")
    xifra(f"auc{codi}", v["mortalitat"]["auc"], "{:.2f}")
    xifra(f"mortsObs{codi}", v["mortalitat"]["morts_observats"])
    xifra(f"mortsPred{codi}", v["mortalitat"]["morts_predits"])
    xifra(f"censurats{codi}", v["mortalitat"]["censurats_pertorbacio"])
    sp_ = v["sense_pertorbacions"]
    xifra(f"rdosAbSense{codi}", sp_["parceles"]["r2"], "{:.2f}")
    xifra(f"biaixAbSense{codi}", sp_["parceles"]["biaix"], "{:.2f}")
    xifra(f"rmseAbSense{codi}", sp_["parceles"]["rmse"], "{:.2f}")
    xifra(f"rdosIncSense{codi}", sp_["increment_ab_parceles"]["r2"], "{:.2f}")
    xifra(f"nParSense{codi}", sp_["parceles"]["n"])
    xifra(f"biaixAbFons{codi}", v["nomes_fons"]["parceles"]["biaix"], "{:.2f}")
    pert = CAL["especies"][especie]["pertorbacions"]
    xifra(f"pertTaxa{codi}", 100 * pert["taxa_perdua_ab_total"], "{:.2f}")
    xifra(f"fonsTaxa{codi}", 100 * pert["taxa_perdua_ab_fons_observada"], "{:.2f}")
    comp = v["comparacio_informe"]
    comp_ht = v["comparacio_informe_alcada_mesurada"]
    xifra(f"iavcDens{codi}", comp[-1]["informe_sobre_observat"], "{:.2f}")
    xifra(f"modelDens{codi}", comp[-1]["model_sobre_observat"], "{:.2f}")
    xifra(f"iavcBaix{codi}", comp[0]["informe_sobre_observat"], "{:.2f}")
    # Model només de mida (sense competència) i comparació amb l'alçada mesurada de cada arbre.
    xifra(f"midaDens{codi}", comp[-1]["mida_sobre_observat"], "{:.2f}")
    xifra(f"midaBaix{codi}", comp[0]["mida_sobre_observat"], "{:.2f}")
    xifra(f"iavcDensHt{codi}", comp_ht[-1]["informe_sobre_observat"], "{:.2f}")
    xifra(f"iavcBaixHt{codi}", comp_ht[0]["informe_sobre_observat"], "{:.2f}")
    xifra(f"iavcMinHt{codi}", min(r["informe_sobre_observat"] for r in comp_ht), "{:.2f}")
    xifra(f"iavcMaxHt{codi}", max(r["informe_sobre_observat"] for r in comp_ht), "{:.2f}")
    xifra(f"htFactorBaix{codi}", comp_ht[0]["factor_alcada_media"], "{:.2f}")
    xifra(f"htFactorDens{codi}", comp_ht[-1]["factor_alcada_media"], "{:.2f}")
    xifra(f"iavcGlobal{codi}", v["comparacio_informe_global"]["corba"]["informe_sobre_observat"], "{:.2f}")
    xifra(f"iavcGlobalHt{codi}", v["comparacio_informe_global"]["alcada_mesurada"]["informe_sobre_observat"], "{:.2f}")
    xifra(f"midaGlobal{codi}", v["comparacio_informe_global"]["corba"]["mida_sobre_observat"], "{:.2f}")
    xifra(f"iavcDensParceles{codi}", comp[-1]["parceles"])
    xifra(f"iavcConstMin{codi}", 100 * min(r["part_constant_informe"] for r in comp), "{:.0f}")
    xifra(f"iavcConstMax{codi}", 100 * max(r["part_constant_informe"] for r in comp), "{:.0f}")
    # Pas anual (el model aplicat any a any, com el simulador) i referència de «cap canvi».
    inc, inc_a = v["increment_ab_parceles"], v["pas_anual"]["increment_ab_parceles"]
    xifra(f"biaixIncAnualPct{codi}", 100 * inc_a["biaix"] / inc_a["mitjana_observada"], "{:.1f}")
    xifra(f"biaixIncAbs{codi}", abs(100 * inc["biaix"] / inc["mitjana_observada"]), "{:.1f}")
    xifra(f"biaixIncAnualAbs{codi}", abs(100 * inc_a["biaix"] / inc_a["mitjana_observada"]), "{:.1f}")
    xifra(f"rdosAbAnual{codi}", v["pas_anual"]["parceles"]["r2"], "{:.2f}")
    xifra(f"rdosIncAnual{codi}", inc_a["r2"], "{:.2f}")
    xifra(f"biaixAbAnual{codi}", v["pas_anual"]["parceles"]["biaix"], "{:.2f}")
    xifra(f"rdosSenseCanvi{codi}", v["sense_canvi"]["r2"], "{:.2f}")
    xifra(f"nParcelesVal{codi}", val_tot.loc[val_tot["especie"] == especie, "parcela"].nunique())
    xifra(f"nParcelesSense{codi}", val_tot.loc[(val_tot["especie"] == especie)
                                               & (val_tot["perdua_pertorbacions"] <= cb.LLINDAR_VALIDACIO),
                                               "parcela"].nunique())
    # Biaix per comarca (deixant fora la comarca sencera).
    com = v["per_comarca"]["comarca_fora"]
    xifra(f"comarcaMin{codi}", 100 * min(c_["biaix_creixement"] for c_ in com.values()), "{:.0f}")
    xifra(f"comarcaMax{codi}", 100 * max(c_["biaix_creixement"] for c_ in com.values()), "{:+.0f}")
    xifra(f"comarcaIncMin{codi}", 100 * min(c_["biaix_increment_ab"] for c_ in com.values()), "{:.0f}")
    xifra(f"comarcaIncMax{codi}", 100 * max(c_["biaix_increment_ab"] for c_ in com.values()), "{:+.0f}")
    xifra(f"comarcaPinedesMin{codi}", min(c_["pinedes"] for c_ in com.values()), "{:.0f}")
    for nom_, c_ in com.items():
        dins = v["per_comarca"]["plecs_per_parcela"][nom_]
        linies_com.append(
            f"{'\\textit{' + especie + '}' if nom_ == sorted(com)[0] else ''} & {nom_} & {c_['parceles']} & "
            f"{c_['arbres']:,} & {100 * dins['biaix_creixement']:+.0f} & {100 * c_['biaix_creixement']:+.0f} "
            f"({100 * c_['ic95'][0]:+.0f} to {100 * c_['ic95'][1]:+.0f}) & {c_['pinedes']} & "
            f"{100 * c_['biaix_increment_ab']:+.0f} \\\\".replace(",", "\\,"))
    cerd = com["Cerdanya"]
    xifra(f"comarcaCerdanya{codi}", 100 * cerd["biaix_creixement"], "{:+.0f}")
    linies_v.append(
        f"\\textit{{{especie}}} & {v['creixement']['n']:,} & {v['creixement']['biaix']:+.4f} & {v['creixement']['rmse']:.3f} & "
        f"{v['creixement']['r2']:.2f} & {v['parceles']['n']} & {v['parceles']['biaix']:.2f} & {v['parceles']['rmse']:.2f} & "
        f"{v['parceles']['r2']:.2f} & {v['sense_canvi']['r2']:.2f} & {v['increment_ab_parceles']['r2']:.2f} & "
        f"{100 * inc['biaix'] / inc['mitjana_observada']:+.1f} & {100 * inc_a['biaix'] / inc_a['mitjana_observada']:+.1f} & "
        f"{v['mortalitat']['auc']:.2f} & "
        f"{v['mortalitat']['morts_predits']:.0f}/{v['mortalitat']['morts_observats']} \\\\".replace(",", "\\,")
    )
taula_tex("validacio", "\n".join(linies_v))
taula_tex("comarques", "\n".join(linies_com))
ratios_model = [r["model_sobre_observat"] for e in SP for r in CAL["especies"][e]["validacio"]["comparacio_informe"]]
xifra("modelRatioMin", min(ratios_model), "{:.2f}")
xifra("modelRatioMax", max(ratios_model), "{:.2f}")
ratios_mida = [r["mida_sobre_observat"] for e in SP for r in CAL["especies"][e]["validacio"]["comparacio_informe"]]
xifra("midaRatioMin", min(ratios_mida), "{:.2f}")
xifra("midaRatioMax", max(ratios_mida), "{:.2f}")
ratios_ht = [r["model_sobre_observat"] for e in SP
             for r in CAL["especies"][e]["validacio"]["comparacio_informe_alcada_mesurada"]]
xifra("modelRatioHtMin", min(ratios_ht), "{:.2f}")
xifra("modelRatioHtMax", max(ratios_ht), "{:.2f}")

# Biaix del creixement diametral per classes de mida (fora de plec), per al suplement.
linies_bm = []
CLASSES_MIDA = [7.5, 12.5, 22.5, 32.5, 42.5, 200]
ETIQ_MIDA = ["7.5--12.5", "12.5--22.5", "22.5--32.5", "32.5--42.5", "$>$42.5"]
for etiq, (baix, dalt) in zip(ETIQ_MIDA, zip(CLASSES_MIDA[:-1], CLASSES_MIDA[1:])):
    cel = []
    for especie, codi in SP.items():
        x_ = cb.vius(VALIDAT[especie])
        x_ = x_[(x_["dbh"] >= baix) & (x_["dbh"] < dalt)]
        sumes = x_.groupby("parcela")[["id_predit", "id_dbh"]].sum().to_numpy()
        lo, hi = ic_parceles(sumes, lambda s: s[:, 0] / s[:, 1] - 1)
        biaix_ = x_["id_predit"].sum() / x_["id_dbh"].sum() - 1
        cel.append(f"{len(x_):,} & {100 * biaix_:+.0f} ({100 * lo:+.0f} to {100 * hi:+.0f})".replace(",", "\\,"))
        if dalt == 200:
            xifra(f"biaixGrans{codi}", abs(100 * biaix_), "{:.0f}")
    linies_bm.append(f"{etiq} & " + " & ".join(cel) + " \\\\")
taula_tex("biaix_mida", "\n".join(linies_bm))

# Figura: AB predita vs observada.
val = pd.read_csv(DATA / "validacio_parceles.csv")
fig, ax = plt.subplots(figsize=(3.4, 3.2))
for especie in SP:
    v = val[val["especie"] == especie]
    ax.scatter(v["ab_2001_observada"], v["ab_2001_predita"], s=9, alpha=0.55, color=COLORS[especie],
               marker=MARQUES[especie], linewidths=0, label=f"$\\it{{{especie.replace(' ', '~')}}}$ (n={len(v)})")
lim = val[["ab_2001_observada", "ab_2001_predita"]].max().max() * 1.03
ax.plot([0, lim], [0, lim], color="0.5", lw=0.8, ls="--")
ax.set(xlim=(0, lim), ylim=(0, lim), xlabel="Observed basal area at remeasurement (m$^2$ ha$^{-1}$)",
       ylabel="Predicted basal area (m$^2$ ha$^{-1}$)")
ax.legend(frameon=False, loc="upper left")
desar(fig, "fig_ab_validacio")

# Figura: ràtio predit/observat del creixement en volum per classe de densitat, amb intervals del 95 % per
# bootstrap de parcel·les. Tres sèries: el model, el model només de mida (sense competència, mateixes dades i
# mateixa validació) i l'equació IAVC de l'informe. Taula del suplement: el mateix amb l'alçada mesurada.
SERIES_VOLUM = {"model": "This model", "mida": "Size-only model, same data", "informe": "IAVC equation of the report"}
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.9), sharey=True)
linies_ht = []
for ax, (especie, codi) in zip(axes, SP.items()):
    taules = {}
    for ht in (False, True):
        vol = cb.volums_informe(especie, VALIDAT[especie], alcada_mesurada=ht)
        files_ = []
        for classe, x_ in vol.groupby("classe", observed=True):
            sumes = x_.groupby("parcela")[["observat", *SERIES_VOLUM]].sum().to_numpy()
            fila = {"classe": classe, "arbres": len(x_), "parceles": len(sumes),
                    "factor": float(x_["factor_alcada"].median())}
            for i, serie in enumerate(SERIES_VOLUM, start=1):
                fila[serie] = sumes[:, i].sum() / sumes[:, 0].sum()
                fila[f"{serie}_lo"], fila[f"{serie}_hi"] = ic_parceles(sumes, lambda s_, i=i: s_[:, i] / s_[:, 0])
            files_.append(fila)
        taules[ht] = pd.DataFrame(files_)
    comp = taules[False]
    json_ = CAL["especies"][especie]["validacio"]["comparacio_informe"]
    assert np.allclose(comp["model"], [r["model_sobre_observat"] for r in json_])
    assert np.allclose(comp["informe"], [r["informe_sobre_observat"] for r in json_])
    etiq = [(f"{c.left:.0f}–{c.right:.0f}" if c.right < 100 else f">{c.left:.0f}") + f"\n({n} plots)"
            for c, n in zip(comp["classe"], comp["parceles"])]
    x = np.arange(len(comp))
    estils = {"model": dict(color=COLORS[especie]), "mida": dict(color=COLORS[especie], alpha=0.35),
              "informe": dict(color="white", edgecolor=COLORS[especie], hatch="///")}
    for desplacament, (serie, nom_) in zip((-0.27, 0.0, 0.27), SERIES_VOLUM.items()):
        err = np.abs(comp[[f"{serie}_lo", f"{serie}_hi"]].to_numpy().T - comp[serie].to_numpy())
        ax.bar(x + desplacament, comp[serie], 0.26, yerr=err, capsize=1.5, error_kw={"lw": 0.7}, label=nom_,
               **estils[serie])
    ax.axhline(1, color="0.4", lw=0.8, ls="--")
    ax.set_xticks(x, etiq)
    ax.set_xlabel("Plot basal area class (m$^2$ ha$^{-1}$)")
    ax.set_title(f"$\\it{{{especie.replace(' ', '~')}}}$")
    xifra(f"modelDensLo{codi}", comp["model_lo"].iloc[-1], "{:.2f}")
    xifra(f"modelDensHi{codi}", comp["model_hi"].iloc[-1], "{:.2f}")
    xifra(f"iavcDensLo{codi}", comp["informe_lo"].iloc[-1], "{:.2f}")
    xifra(f"iavcDensHi{codi}", comp["informe_hi"].iloc[-1], "{:.2f}")
    for (_, r0), (_, r1) in zip(taules[False].iterrows(), taules[True].iterrows()):
        c = r0["classe"]
        nom_c = f"{c.left:.0f}--{c.right:.0f}" if c.right < 100 else f"$>${c.left:.0f}"
        linies_ht.append(
            f"{'\\textit{' + especie + '}' if c.left == 0 else ''} & {nom_c} & {r0['parceles']} & {r0['arbres']:,} & "
            f"{r1['factor']:.2f} & {r0['model']:.2f} & {r0['mida']:.2f} & {r0['informe']:.2f} & "
            f"{r1['model']:.2f} & {r1['mida']:.2f} & {r1['informe']:.2f} ({r1['informe_lo']:.2f}--{r1['informe_hi']:.2f}) \\\\"
            .replace(",", "\\,"))
axes[0].set_ylabel("Predicted / observed volume growth")
for ax in axes:
    ax.tick_params(axis="x", labelsize=7)
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncol=3, fontsize=7,
           bbox_to_anchor=(0.5, 1.05))
desar(fig, "fig_iavc")
taula_tex("iavc_alcada", "\n".join(linies_ht))


# Figura i xifres: mortalitat de fons per classe diamètrica, amb prediccions fora de plec (validació creuada) i
# intervals del 95 % per bootstrap de parcel·les.
def taxa_anual(sumes: np.ndarray) -> np.ndarray:
    """% anual a partir de sumes (morts o probabilitat, arbres, anys): 1 − (1 − fracció)^(1/anys mitjans)."""
    fraccio, anys_ = sumes[..., 0] / sumes[..., 1], sumes[..., 2] / sumes[..., 1]
    return 100 * (1 - (1 - fraccio) ** (1 / anys_))


fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.5), sharey=True)
classes = [7.5, 15, 25, 35, 45, 120]
for ax, (especie, codi) in zip(axes, SP.items()):
    d = cb.fons(VALIDAT[especie]).assign(un=1.0)
    d = d.assign(classe=pd.cut(d["dbh"], classes))
    obs, pred, lo, hi = [], [], [], []
    for classe, x_ in d.groupby("classe", observed=True):
        s_obs = x_.groupby("parcela")[["m", "un", "anys"]].sum().to_numpy()
        obs.append(float(taxa_anual(s_obs.sum(axis=0))))
        pred.append(float(taxa_anual(x_[["p_mort_periode", "un", "anys"]].sum().to_numpy())))
        l_, h_ = ic_parceles(s_obs, taxa_anual)
        lo.append(l_), hi.append(h_)
    obs, pred = np.array(obs), np.array(pred)
    x = np.arange(len(obs))
    ax.errorbar(x, obs, yerr=[obs - np.array(lo), np.array(hi) - obs], fmt="o", color="0.25", ms=4, capsize=2,
                label="Observed (95% CI)")
    ax.plot(x, pred, marker=MARQUES[especie], color=COLORS[especie], lw=1.4, label="Predicted (out of fold)")
    ax.set_xticks(x, ["7.5–15", "15–25", "25–35", "35–45", ">45"])
    ax.set_xlabel("DBH class (cm)")
    ax.set_title(f"$\\it{{{especie.replace(' ', '~')}}}$")
    xifra(f"mortGranObs{codi}", obs[-1], "{:.2f}")
    xifra(f"mortGranPred{codi}", pred[-1], "{:.2f}")
    xifra(f"mortGranLo{codi}", lo[-1], "{:.2f}")
    xifra(f"mortGranHi{codi}", hi[-1], "{:.2f}")
axes[0].set_ylabel("Annual background mortality (%)")
axes[0].legend(frameon=False)
desar(fig, "fig_mortalitat")

# Sensibilitat: la parcel·la 1001 (pi negre, IFN3-IFN4) perd la majoria dels pins per un agent no registrat
# (codi 200), que compta com a mortalitat de fons. Es dona el resultat amb la parcel·la i sense.
PARCELA_ANOMALA = 1001
d_pu = cb.fons(VALIDAT["Pinus uncinata"]).assign(un=1.0)
anomala = d_pu[(d_pu["parcela"] == PARCELA_ANOMALA) & (d_pu["periode"] == "IFN3-IFN4")]
xifra("anomalaArbres", len(anomala))
xifra("anomalaMorts", int(anomala["m"].sum()))
xifra("anomalaAb", float(anomala["ab"].iloc[0]), "{:.0f}")
xifra("anomalaPctMortsFons", 100 * anomala["m"].sum() / d_pu["m"].sum(), "{:.0f}")
sense_anomala = d_pu.drop(anomala.index)
grans = sense_anomala[sense_anomala["dbh"] > 45]
xifra("mortGranObsSensePu", float(taxa_anual(grans[["m", "un", "anys"]].sum().to_numpy())), "{:.2f}")
dades_pu = cb.preparar(ifn[ifn["especie"] == "Pinus uncinata"].copy())
mm_sense = cb.ajustar_mortalitat(dades_pu[~((dades_pu["parcela"] == PARCELA_ANOMALA)
                                            & (dades_pu["periode"] == "IFN3-IFN4"))], agrupat=True)
mm_amb = ajustos["Pinus uncinata"][1]
xifra("balMortSensePu", mm_sense.params["bal"], "{:.3f}")
xifra("balMortAmbPu", mm_amb.params["bal"], "{:.3f}")
xifra("dMortSensePu", mm_sense.params["dbh"], "{:.3f}")
xifra("dMortAmbPu", mm_amb.params["dbh"], "{:.3f}")
xifra_p("dMortPSensePu", mm_sense.pvalues["dbh"])
MODELS_SENSE_ANOMALA = dict(MODELS)
MODELS_SENSE_ANOMALA["Pu"] = ModelEspecie("Pinus uncinata", MODELS["Pu"].creixement, MODELS["Pu"].correccio_biaix,
                                          cb.plegar_periode({k: float(v) for k, v in mm_sense.params.items()}),
                                          MODELS["Pu"].sdi_max)

# ---------------------------------------------------------------- Andorra: estoc i creixement brut per hàbitat
from carboni.inventari import factor_alcada_local  # noqa: E402

# Context de cada pineda: arbres, competència a l'inici, hàbitat i factor d'alçada local.
CTX = []
for _, fila in pins_and.iterrows():
    rodal = rodal_de_parcela(resum_and, arbres_and, fila["parcela"])
    arbres = rodal.arbres[["sp", "dbh", "f"]].assign(altitud=rodal.altitud)
    CTX.append({"parcela": fila["parcela"], "habitat_inf": fila["habitat"], "habitat": rodal.habitat,
                "sp": fila["especie_dominant"], "ab": fila["ab"], "rodal": rodal, "arbres": arbres,
                "comp": _competencia(arbres), "factor": factor_alcada_local(rodal)})


def icat_parceles(increment: dict, amb_factor: bool = True) -> pd.Series:
    """Increment brut anual de carboni aeri (t C/ha/any) de cada pineda: variació del CAT dels pins vius després
    d'un any de creixement predit, sense mortalitat. increment: funció per espècie (codi) que dona l'increment
    diametral anual (cm) a partir de la taula d'arbres amb la competència."""
    resultat = {}
    for c in CTX:
        inc = np.zeros(len(c["arbres"]))
        for codi, funcio in increment.items():
            idx = (c["arbres"]["sp"] == codi).to_numpy()
            if idx.any():
                inc[idx] = funcio(c["comp"].loc[idx])
        factor = c["factor"] if amb_factor else 1.0
        cat0 = estoc(c["arbres"], c["habitat"], factor)["cat"].sum()
        cat1 = estoc(c["arbres"].assign(dbh=c["arbres"]["dbh"] + inc), c["habitat"], factor)["cat"].sum()
        resultat[c["parcela"]] = cat1 - cat0
    return pd.Series(resultat)


INC_MODEL = {codi: m.increment_diametral for codi, m in MODELS.items()}
# Model només de mida (sense competència), de calibracio.json: referència per separar nivell i competència.
MODELS_MIDA = {SP[e]: ModelEspecie(e, CAL["especies"][e]["creixement_mida"]["coeficients"],
                                   CAL["especies"][e]["creixement_mida"]["correccio_biaix"], {}, np.inf) for e in SP}
icat = icat_parceles(INC_MODEL)
icat_mida = icat_parceles({codi: m.increment_diametral for codi, m in MODELS_MIDA.items()})
files_e = []
comp_and = []
for c in CTX:
    serie = simular(c["rodal"], MODELS, 1).serie
    comp_and.append(c["comp"].assign(parcela=c["parcela"]))
    sense_factor = estoc(c["arbres"], c["habitat"], 1.0)
    files_e.append({"parcela": c["parcela"], "estrat": c["habitat_inf"], "sp": c["sp"], "ab": c["ab"],
                    "cat": serie["cat"].iloc[0], "cst": serie["cst"].iloc[0], "icat": icat[c["parcela"]],
                    "net": serie["carboni"].iloc[1] - serie["carboni"].iloc[0],
                    "icat_mida": icat_mida[c["parcela"]], "cat_sense_factor": sense_factor["cat"].sum(),
                    "factor": c["factor"]})
est = pd.DataFrame(files_e)
est[["parcela", "estrat", "sp", "ab", "cat", "cst", "icat", "net"]].to_csv(GEN / "andorra_parceles.csv", index=False)
linies_e = []
dif_cat, dif_cst, dif_cat_sf = [], [], []
PI_HABITAT = {"PNM": "Pu", "PNX": "Pu", "PRM": "Ps", "PRX": "Ps"}
for estrat, inf in INFORME.items():
    e = est[est["estrat"] == estrat]
    dif = 100 * (e["cat"].mean() / inf["cat"] - 1)
    dif_s = 100 * (e["cst"].mean() / inf["cst"] - 1)
    dif_cat.append(abs(dif)), dif_cst.append(abs(dif_s))
    dif_cat_sf.append(abs(100 * (e["cat_sense_factor"].mean() / inf["cat"] - 1)))
    linies_e.append(
        f"{NOMS_HABITAT[estrat]} ({estrat}) & {len(e)} & {e['cat'].mean():.1f} & {inf['cat']:.1f} & {dif:+.1f} & "
        f"{e['cst'].mean():.1f} & {inf['cst']:.1f} & {dif_s:+.1f} & {e['icat'].mean():.2f} & {inf['icat']:.1f} & "
        f"{e['icat'].mean() / inf['icat']:.2f} \\\\"
    )
linies_e = [re.sub(r"^(P\. \w+)", r"\\textit{\1}", l_) for l_ in linies_e]
taula_tex("estrats", "\n".join(linies_e))
dins_habitats = est[est["estrat"].isin(INFORME)]
xifra("difCatMax", max(dif_cat), "{:.1f}")
xifra("difCstMax", max(dif_cst), "{:.1f}")
xifra("difCatMaxSenseFactor", max(dif_cat_sf), "{:.1f}")
xifra("estratsN", len(dins_habitats))
xifra("estratsFora", len(est) - len(dins_habitats))
xifra("estratsAltrePi", int((dins_habitats["sp"] != dins_habitats["estrat"].map(PI_HABITAT)).sum()))
xifra("estratsInformeN", int(resum_and["habitat"].isin(INFORME).sum()))
xifra("factorMitja", 100 * (dins_habitats["cat"].sum() / dins_habitats["cat_sense_factor"].sum() - 1), "{:.1f}")
xifra("factorLimitBaix", int((est["factor"] <= 0.7 + 1e-9).sum()))
xifra("factorLimitAlt", int((est["factor"] >= 1.4 - 1e-9).sum()))
xifra("factorSense", int((est["factor"] == 1.0).sum()))
xifra("andAbMediana", est["ab"].median(), "{:.1f}")
xifra("andAbMajorQuaranta", 100 * (est["ab"] > 40).mean(), "{:.0f}")
xifra("icatMin", est.groupby("estrat")["icat"].mean().loc[list(INFORME)].min(), "{:.2f}")
xifra("icatMax", est.groupby("estrat")["icat"].mean().loc[list(INFORME)].max(), "{:.2f}")
# Domini d'aplicació en àrea basal: màxim de les parcel·les amb arbres a l'ajust del creixement, per espècie.
ab_max_sp = {SP[e]: CAL["especies"][e]["calibratge"]["ab_max_creixement"] for e in SP}
xifra("lleidaAbMax", max(ab_max_sp.values()), "{:.0f}")
xifra("andAbSobreLleida", 100 * (est["ab"] > est["sp"].map(ab_max_sp)).mean(), "{:.0f}")
for especie, codi in SP.items():
    e = est[est["sp"] == codi]
    xifra(f"lleidaAbMax{codi}", ab_max_sp[codi], "{:.1f}")
    xifra(f"andAbSobre{codi}", 100 * (e["ab"] > ab_max_sp[codi]).mean(), "{:.0f}")
    xifra(f"andAbSobreN{codi}", int((e["ab"] > ab_max_sp[codi]).sum()))
    pinedes = val_tot[val_tot["especie"] == especie]
    xifra(f"lleidaMajorQuaranta{codi}", 100 * (pinedes["ab_parcela"] > 40).mean(), "{:.0f}")
    xifra(f"lleidaMajorQuarantaN{codi}", int((pinedes["ab_parcela"] > 40).sum()))
    xifra(f"lleidaMajorCinquantaN{codi}", int((pinedes["ab_parcela"] > 50).sum()))
    xifra(f"andMajorQuaranta{codi}", 100 * (e["ab"] > 40).mean(), "{:.0f}")
    xifra(f"andMajorCinquanta{codi}", 100 * (e["ab"] > 50).mean(), "{:.0f}")
    xifra(f"andSobrePnoranta{codi}", 100 * (e["ab"] > pinedes["ab_parcela"].quantile(0.9)).mean(), "{:.0f}")
xifra("icatMajorCinquantaPct", 100 * est.loc[est["ab"] > 50, "icat"].sum() / est["icat"].sum(), "{:.0f}")
# Increment brut publicat (taula 26) i raó model/informe per hàbitat.
xifra("icatInfMin", min(v["icat"] for v in INFORME.values()), "{:.1f}")
xifra("icatInfMax", max(v["icat"] for v in INFORME.values()), "{:.1f}")
raons_icat = [est.loc[est["estrat"] == s, "icat"].mean() / v["icat"] for s, v in INFORME.items()]
xifra("icatRatioMin", min(raons_icat), "{:.2f}")
xifra("icatRatioMax", max(raons_icat), "{:.2f}")
xifra("icatRatio", np.mean(raons_icat), "{:.2f}")
# El mateix amb el model només de mida: quina part de la diferència amb l'informe és nivell i quina competència.
raons_mida = [est.loc[est["estrat"] == s, "icat_mida"].mean() / v["icat"] for s, v in INFORME.items()]
xifra("icatMidaRatioMin", min(raons_mida), "{:.2f}")
xifra("icatMidaRatioMax", max(raons_mida), "{:.2f}")
rebaixa = [100 * (1 - a_ / b_) for a_, b_ in zip(raons_icat, raons_mida)]
xifra("icatCompMin", min(rebaixa), "{:.0f}")
xifra("icatCompMax", max(rebaixa), "{:.0f}")
# Sensibilitat al nivell regional: si el creixement fos el dels Pirineus francesos (verificacio_franca).
FRANCA = ARTICLE / "franca" / "resultats.json"
if not FRANCA.exists():
    FRANCA = REPO.parent / "verificacio_franca" / "resultats" / "resultats.json"
if FRANCA.exists():
    fr = json.loads(FRANCA.read_text(encoding="utf-8"))
    total_pir = fr["franca_pirineus"][-1]
    assert total_pir["classe"] == "total"
    xifra("francaRatio", total_pir["pred_obs"], "{:.2f}")
    xifra("francaArbres", total_pir["arbres"])
    xifra("francaParceles", total_pir["parceles"])
    per_classe = [r["pred_obs"] for r in fr["franca_pirineus"][:-1]]
    xifra("francaMin", min(per_classe), "{:.2f}")
    xifra("francaMax", max(per_classe), "{:.2f}")
    xifra("francaDensLo", fr["ic95_pred_obs"]["pirineus_G40"][0], "{:.2f}")
    xifra("francaDensHi", fr["ic95_pred_obs"]["pirineus_G40"][1], "{:.2f}")
    xifra("francaAlps", fr["franca_alps"][-1]["pred_obs"], "{:.2f}")
    xifra("francaInfra", 100 * (1 / total_pir["pred_obs"] - 1), "{:.0f}")
    xifra("icatRatioFrancaMin", min(raons_icat) / total_pir["pred_obs"], "{:.2f}")
    xifra("icatRatioFrancaMax", max(raons_icat) / total_pir["pred_obs"], "{:.2f}")

# Altitud: terme quadràtic (sensibilitat). Es refà el model de creixement amb E i E², i l'ICAT d'Andorra.
for especie, codi in SP.items():
    v_ = cb.vius(cb.preparar(ifn[ifn["especie"] == especie].copy())).assign(alt2=lambda t: t["alt"] ** 2)
    quad = smf.mixedlm(f"{FORMULA_CREIXEMENT} + alt2 + {TERME_PERIODE}", v_, groups=v_["parcela"], re_formula="1",
                       vc_formula={"periode": "0 + C(periode)"}).fit(reml=True)
    xifra_p(f"altQuadP{codi}", quad.pvalues["alt2"])
    coef_q = cb.plegar_periode({k: float(v) for k, v in quad.fe_params.items()})
    c_q = float((v_["dd10"] + 1).mean() / np.exp(quad.model.exog @ quad.fe_params.to_numpy()).mean())
    if quad.fe_params["alt2"] < 0:
        xifra(f"altOptim{codi}", -500 * quad.fe_params["alt"] / quad.fe_params["alt2"], "{:,.0f}")

    def increment_quad(arbres_, coef_q=coef_q, c_q=c_q):
        x_ = variables_arbre(arbres_).assign(alt2=lambda t: t["alt"] ** 2)
        return np.maximum(np.exp(_predictor_lineal(coef_q, x_)) * c_q - 1.0, 0.0) / 10.0

    icat_q = icat_parceles(INC_MODEL | {codi: increment_quad})
    parceles_sp = est.loc[est["sp"] == codi, "parcela"]
    xifra(f"altQuadIcat{codi}", 100 * (icat_q[parceles_sp].sum() / icat[parceles_sp].sum() - 1), "{:+.0f}")

# Domini d'aplicació: pins de les pinedes d'Andorra dins del rang (percentils 1–99) dels arbres de calibratge.
comp_and = pd.concat(comp_and, ignore_index=True)
VARS_DOMINI = {"dbh": "D", "bal": "Bal", "ab": "G", "altitud": "Alt"}
for especie, codi in SP.items():
    cal_sp = ifn[ifn["especie"] == especie]
    a = comp_and[comp_and["sp"] == codi]
    dins_tots = np.ones(len(a), dtype=bool)
    for var, nom in VARS_DOMINI.items():
        lo, hi = cal_sp[var].quantile([0.01, 0.99])
        dins = a[var].between(lo, hi).to_numpy()
        dins_tots &= dins
        # Pes de cada registre: peus/ha (f), com a la resta de l'article.
        xifra(f"domini{nom}{codi}", 100 * np.average(dins, weights=a["f"]), "{:.0f}")
        xifra(f"dominiSup{nom}{codi}", hi, "{:,.0f}")
    xifra(f"dominiTots{codi}", 100 * np.average(dins_tots, weights=a["f"]), "{:.0f}")
    xifra(f"dominiAltMax{codi}", CAL["especies"][especie]["calibratge"]["altitud_max"], "{:,.0f}")
    pl = est[est["sp"] == codi]
    xifra(f"andAltSobre{codi}", 100 * (pins_and.set_index("parcela").loc[pl["parcela"], "altitud"]
                                       > CAL["especies"][especie]["calibratge"]["altitud_max"]).mean(), "{:.0f}")
    xifra(f"andPinsAltSobre{codi}", 100 * np.average(a["altitud"] > cal_sp["altitud"].max(), weights=a["f"]), "{:.0f}")

fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6))
x = np.arange(len(INFORME))
for ax, (var, titol, unitats) in zip(axes, [("cat", "Aboveground carbon stock", "t C ha$^{-1}$"),
                                             ("icat", "Gross aboveground carbon increment", "t C ha$^{-1}$ yr$^{-1}$")]):
    mitjanes = [est.loc[est["estrat"] == s, var].mean() for s in INFORME]
    errors = [est.loc[est["estrat"] == s, var].std() / np.sqrt((est["estrat"] == s).sum()) for s in INFORME]
    ax.bar(x - 0.18, mitjanes, 0.36, yerr=1.96 * np.array(errors), color="#2D6A55", capsize=2, label="This study")
    ax.bar(x + 0.18, [INFORME[s][var] for s in INFORME], 0.36, color="white", edgecolor="#2D6A55", hatch="///",
           label="INF1-AND carbon report (Table 26)")
    ax.set_xticks(x, list(INFORME))
    ax.set_xlabel("Habitat")
    ax.set_title(titol)
    ax.set_ylabel(unitats)
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncol=2,
           bbox_to_anchor=(0.5, 1.06))
desar(fig, "fig_estrats")


# ---------------------------------------------------------------- Exemple de projecció
def parcela_mediana(taula: pd.DataFrame) -> str:
    """Parcel·la amb l'AB més propera a la mediana; en cas d'empat, la de codi més baix (regla determinista)."""
    t = taula.assign(dist=(taula["ab"] - taula["ab"].median()).abs().round(6))
    return t.sort_values(["dist", "parcela"], kind="stable")["parcela"].iloc[0]


pu = est[(est["sp"] == "Pu") & (est["estrat"] == "PNM")]
exemple = parcela_mediana(pu)
rodal = rodal_de_parcela(resum_and, arbres_and, exemple)
anys = HORITZO
sense = simular(rodal, MODELS, anys, RISC_MITJA).serie
sense_pert = simular(rodal, MODELS, anys).serie
tipus_noms = {"baix": "from below", "dalt": "from above", "sistematica": "systematic"}
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={"wspace": 0.35})
axes[0].plot(sense["any"], sense["co2"], color="#2D6A55", lw=1.8, label="Unthinned")
axes[1].plot(sense["any"], sense["densitat"], color="#2D6A55", lw=1.8)
estils = {"baix": "-", "dalt": "--", "sistematica": ":"}
resultats_aclarides = []
for tipus in ["baix", "dalt", "sistematica"]:
    aclarit, _ = aclarir(rodal, tipus, 0.30)
    s = simular(aclarit, MODELS, anys, RISC_MITJA).serie
    axes[0].plot(s["any"], s["co2"], color="#2E5F8A", ls=estils[tipus], lw=1.4,
                 label=f"30% BA thinning {tipus_noms[tipus]}")
    axes[1].plot(s["any"], s["densitat"], color="#2E5F8A", ls=estils[tipus], lw=1.4)
    resultats_aclarides.append((tipus, s))
axes[0].set(xlabel="Years from 2022", ylabel="Live-tree CO$_2$ stock (t ha$^{-1}$)")
axes[1].set(xlabel="Years from 2022", ylabel="Density (trees ha$^{-1}$)")
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncol=4, fontsize=7,
           bbox_to_anchor=(0.5, 1.04))
desar(fig, "fig_projeccio")
xifra("exempleParcela", exemple, "{}")
xifra("exempleAb", rodal.arbres.eval("3.141592653589793*(dbh/200)**2*f").sum(), "{:.1f}")
xifra("exempleN", rodal.arbres["f"].sum())
xifra("exempleAltitud", rodal.altitud)
xifra("exempleCoIni", sense["co2"].iloc[0])
xifra("exempleCaptSense", sense["co2"].iloc[-1] - sense["co2"].iloc[0])
xifra("exempleCaptSensePert", sense_pert["co2"].iloc[-1] - sense_pert["co2"].iloc[0])
for tipus, s in resultats_aclarides:
    nom = {"baix": "Baix", "dalt": "Dalt", "sistematica": "Sist"}[tipus]
    xifra(f"exempleCapt{nom}", s["co2"].iloc[-1] - s["co2"].iloc[0])
    xifra(f"exempleExtret{nom}", sense["co2"].iloc[0] - s["co2"].iloc[0])

# ---------------------------------------------------------------- Banda de pertorbacions (D22)
# Pèrdua acumulada d'AB per pertorbacions a l'horitzó: Monte Carlo (Poisson compost) de carboni/creixement.py.
xifra("horitzo", HORITZO)
xifra("bandaSims", SIMULACIONS_MC)
xifra("bandaQuantil", 100 * QUANTIL_PESSIMISTA, "{:.0f}")
for codi, param in PARAM_PERT.items():
    perdua = perdua_acumulada_mc(param, HORITZO)
    xifra(f"perduaMitj{codi}", 100 * perdua.mean(), "{:.1f}")
    xifra(f"perduaMed{codi}", 100 * np.median(perdua), "{:.1f}")
    xifra(f"perduaPnov{codi}", 100 * np.quantile(perdua, QUANTIL_PESSIMISTA), "{:.1f}")
    xifra(f"perduaCap{codi}", 100 * (perdua == perdua.min()).mean(), "{:.0f}")
    # Estabilitat del percentil: el mateix amb unes altres llavors.
    altres = [np.quantile(perdua_acumulada_mc(param, HORITZO, llavor=ll), QUANTIL_PESSIMISTA) for ll in range(1, 6)]
    assert max(abs(100 * q - 100 * np.quantile(perdua, QUANTIL_PESSIMISTA)) for q in altres) < 0.05, codi
PESSIMISTA = pertorbacio_pessimista(PARAM_PERT, HORITZO)

# Variants del model per a les anàlisis de sensibilitat de la projecció.
# (a) Efecte d'estació: constant del creixement desplaçada ±1,28 desviacions de la suma dels efectes aleatoris de
#     parcel·la i de parcel·la×període (percentils 10 i 90 d'una parcel·la presa a l'atzar).
# (b) Coeficients del període IFN2-IFN3 (P = 0) al creixement i a la mortalitat de fons de totes dues espècies.
MODELS_ESTACIO = {"baix": {}, "alt": {}}
MODELS_PZERO = {}
for especie, codi in SP.items():
    mc, mm, _ = ajustos[especie]
    sd_estacio = float(np.sqrt(mc.cov_re.iloc[0, 0] + mc.vcomp[0]))
    for nom_, signe in {"baix": -1.0, "alt": 1.0}.items():
        coef = dict(MODELS[codi].creixement)
        coef["Intercept"] += signe * 1.2816 * sd_estacio
        MODELS_ESTACIO[nom_][codi] = ModelEspecie(especie, coef, MODELS[codi].correccio_biaix, MODELS[codi].mortalitat,
                                                  MODELS[codi].sdi_max)
    MODELS_PZERO[codi] = ModelEspecie(
        especie, {k: float(v) for k, v in mc.fe_params.items() if k != TERME_PERIODE}, MODELS[codi].correccio_biaix,
        {k: float(v) for k, v in mm.params.items() if k != TERME_PERIODE}, MODELS[codi].sdi_max)

# Captura a 30 anys (variació del CO2 dels pins vius, part aèria i subterrània) de les pinedes d'Andorra en els
# tres escenaris de pertorbacions, amb les variants de sensibilitat i amb una aclarida del 30 % de l'AB l'any 0.
ESCENARIS = [("cap", MODELS, SENSE_PERTORBACIONS), ("risc", MODELS, RISC_MITJA), ("pes", MODELS, PESSIMISTA),
             ("senseP", MODELS_SENSE_PERIODE_PU, RISC_MITJA), ("pZero", MODELS_PZERO, RISC_MITJA),
             ("estacioBaix", MODELS_ESTACIO["baix"], RISC_MITJA), ("estacioAlt", MODELS_ESTACIO["alt"], RISC_MITJA),
             ("senseAnomala", MODELS_SENSE_ANOMALA, RISC_MITJA)]
files_c = []
for c in CTX:
    rodal = c["rodal"]
    fila_c = {"parcela": c["parcela"], "sp": c["sp"], "ab": c["ab"]}
    limit_sdi = MODELS[c["sp"]].sdi_max
    for nom, models, pert in ESCENARIS:
        s = simular(rodal, models, HORITZO, pert).serie
        fila_c[nom] = s["co2"].iloc[-1] - s["co2"].iloc[0]
        if nom in ("cap", "risc"):
            # Descomposició: creixement brut i carboni dels pins que moren (fons, pertorbacions i autoaclarida).
            fila_c[f"brut_{nom}"] = s["increment_brut"].sum() * CO2_PER_C
            # (el que es perd és el brut menys la captura neta: inclou el creixement de l'any dels pins que moren)
            fila_c[f"mort_{nom}"] = fila_c[f"brut_{nom}"] - fila_c[nom]
            assert abs(s["morts_carboni"].sum() * CO2_PER_C - fila_c[f"mort_{nom}"]) < 0.05 * fila_c[f"brut_{nom}"] + 1
            fila_c[f"auto_{nom}"] = bool((s["sdi"].iloc[1:] >= max(limit_sdi, s["sdi"].iloc[0]) * (1 - 1e-6)).any())
            fila_c[f"ab_final_{nom}"] = s["ab"].iloc[-1]
        if nom == "risc":
            fila_c["sobre_sdi"] = bool(s["sdi"].iloc[0] > limit_sdi)
            fila_c["co2_final"] = s["co2"].iloc[-1]
            fila_c["net_ini"] = (s["carboni"].iloc[10] - s["carboni"].iloc[0]) / 10
            fila_c["net_fi"] = (s["carboni"].iloc[-1] - s["carboni"].iloc[-11]) / 10
            fila_c["aeri"] = (s["cat"].iloc[-1] - s["cat"].iloc[0]) * CO2_PER_C
    for tipus in ["baix", "dalt", "sistematica"]:
        aclarit, _ = aclarir(rodal, tipus, 0.30)
        s = simular(aclarit, MODELS, HORITZO, RISC_MITJA).serie
        fila_c[f"acl_{tipus}"] = s["co2"].iloc[-1] - s["co2"].iloc[0]
        fila_c[f"acl_final_{tipus}"] = s["co2"].iloc[-1]
    files_c.append(fila_c)
capt = pd.DataFrame(files_c)
for grup, sufix in [(capt, "Tot"), (capt[capt["sp"] == "Pu"], "Pu"), (capt[capt["sp"] == "Ps"], "Ps")]:
    xifra(f"captCap{sufix}", grup["cap"].mean())
    xifra(f"captRisc{sufix}", grup["risc"].mean())
    xifra(f"captPes{sufix}", grup["pes"].mean())
    xifra(f"captSenseP{sufix}", grup["senseP"].mean())
    xifra(f"sensPeriode{sufix}", 100 * (grup["senseP"].mean() / grup["risc"].mean() - 1), "{:+.1f}")
    # Fracció de la captació sense pertorbacions que es manté amb el risc mitjà (substitueix «about half»).
    xifra(f"captRatioRisc{sufix}", grup["risc"].mean() / grup["cap"].mean(), "{:.2f}")
    # Distribució entre parcel·les de la captura central i dels límits de la banda.
    for col, nom_ in {"risc": "Risc", "pes": "Pes", "cap": "Cap"}.items():
        q = grup[col].quantile([0.1, 0.5, 0.9]).to_numpy()
        xifra(f"capt{nom_}Pdeu{sufix}", q[0])
        xifra(f"capt{nom_}Med{sufix}", q[1])
        xifra(f"capt{nom_}Pnoranta{sufix}", q[2])
    xifra(f"captRiscNegN{sufix}", int((grup["risc"] < 0).sum()))
    xifra(f"captPesNegPct{sufix}", 100 * (grup["pes"] < 0).mean(), "{:.0f}")
    xifra(f"captCapNegN{sufix}", int((grup["cap"] < 0).sum()))
    # Sensibilitats: període de referència, efecte d'estació (per parcel·la) i parcel·la anòmala.
    xifra(f"captPZero{sufix}", grup["pZero"].mean())
    xifra(f"sensPZero{sufix}", 100 * (grup["pZero"].mean() / grup["risc"].mean() - 1), "{:+.0f}")
    xifra(f"captEstacioBaix{sufix}", (grup["estacioBaix"] - grup["risc"]).median())
    xifra(f"captEstacioAlt{sufix}", (grup["estacioAlt"] - grup["risc"]).median(), "{:+,.0f}")
    xifra(f"captSenseAnomala{sufix}", grup["senseAnomala"].mean())
    # Descomposició de la captura amb el risc mitjà.
    xifra(f"captBrut{sufix}", grup["brut_risc"].mean())
    xifra(f"captMort{sufix}", grup["mort_risc"].mean())
    xifra(f"captMortCap{sufix}", grup["mort_cap"].mean())
    xifra(f"captAeriPct{sufix}", 100 * grup["aeri"].sum() / grup["risc"].sum(), "{:.0f}")
    xifra(f"captNetIni{sufix}", grup["net_ini"].mean(), "{:.2f}")
    xifra(f"captNetFi{sufix}", grup["net_fi"].mean(), "{:.2f}")
    # Aclarides del 30 % de l'AB a totes les parcel·les: diferència de captura respecte de no aclarir.
    for tipus, nom_ in {"baix": "Baix", "dalt": "Dalt", "sistematica": "Sist"}.items():
        guany = grup[f"acl_{tipus}"] - grup["risc"]
        xifra(f"acl{nom_}{sufix}", guany.mean(), "{:+,.0f}")
        xifra(f"acl{nom_}Pct{sufix}", 100 * (guany > 0).mean(), "{:.0f}")
        assert (grup[f"acl_final_{tipus}"] < grup["co2_final"]).all(), "estoc final aclarit ≥ sense aclarir"
xifra("captN", len(capt))
xifra("captNPu", int((capt["sp"] == "Pu").sum()))
xifra("autoRisc", int(capt["auto_risc"].sum()))
xifra("autoCap", int(capt["auto_cap"].sum()))
xifra("autoInici", int(capt["sobre_sdi"].sum()))
ab_max_fila = capt["sp"].map(ab_max_sp)
xifra("abFinalSobreRisc", 100 * (capt["ab_final_risc"] > ab_max_fila).mean(), "{:.0f}")
xifra("abFinalSobreCap", 100 * (capt["ab_final_cap"] > ab_max_fila).mean(), "{:.0f}")
exemple_fila = capt[capt["parcela"] == exemple].iloc[0]
xifra("exemplePercentil", 100 * (capt.loc[capt["sp"] == "Pu", "risc"] < exemple_fila["risc"]).mean(), "{:.0f}")

# ---------------------------------------------------------------- Macros
(GEN / "xifres.tex").write_text(
    "\n".join(f"\\newcommand{{\\x{k}}}{{{v}}}" for k, v in sorted(xifres.items())) + "\n", encoding="utf-8"
)
print(f"{len(xifres)} xifres, figures a {FIG}")
