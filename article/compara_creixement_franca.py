"""Pas 2: creixement diametral del pi negre a l'IFN francès, observat (barrina, IR5) i predit pel model v5.

Execució:
    PYTHON compara_creixement_franca.py [DIR_IFN_FRANCA [DIR_IFN]]

DIR_IFN_FRANCA  carpeta export_2005_2025 de les dades brutes de l'IFN francès
DIR_IFN         fitxers bruts de l'IFN de Lleida (cal ifn2_25/IIFL00BD.DBF)
Sense arguments es fan servir les carpetes de treball (../dades_brutes/...). Dins del repositori (article/) el
model és el de ../data i els resultats van a article/franca/; fora, a resultats/.

Dades:
- IFN francès (IGN), dades brutes 2005-2025, a ../dades_brutes/ifn_franca/export_2005_2025/ (primera visita).
- Factor d'escorça del pi negre: IFN2 de Lleida (IIFL00BD.DBF, volum amb i sense escorça de cada peu).
- Altitud: API d'altimetria de l'IGN (RGE ALTI), mitjana d'una graella de 5x5 punts en el quadrat de 1 km del
  centre de la malla (les coordenades publicades són el centre de la malla quilomètrica; la parcel·la és a 700 m
  com a màxim). Es desa a resultats/altitud_parceles.csv per no tornar-la a demanar.
- Model: ../carboni-pinedes-andorra/data/calibracio.json (v5, període de referència IFN3-IFN4).

Resultats a resultats/.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from dbfread import DBF

AQUI = Path(__file__).resolve().parent
ARREL = AQUI.parent
DINS_REPO = (ARREL / "data" / "calibracio.json").exists()
REPO = ARREL if DINS_REPO else ARREL / "carboni-pinedes-andorra"
sys.path.insert(0, str(REPO))
from carboni.creixement import carregar_models  # noqa: E402

FR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ARREL / "dades_brutes" / "ifn_franca" / "export_2005_2025"
DIR_IFN = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else ARREL / "dades_brutes" / "ifn"
LLEIDA = REPO / "data"
RES = AQUI / ("franca" if DINS_REPO else "resultats")
RES.mkdir(exist_ok=True)
PU_FR, PU_ES = "58", "22"
FRACCIO_MIN = 0.7          # com el filtre de validació del v5
CLASSES = [0, 20, 30, 40, 50, 1000]
ETIQ = ["0-20", "20-30", "30-40", "40-50", ">=50"]


# ------------------------------------------------------------------ Lambert-93 -> WGS84 (IGN, ALG0004)
def lambert93_a_wgs84(x, y):
    a, e = 6378137.0, 0.0818191910428158
    n, c, xs, ys = 0.7256077650532670, 11754255.426096, 700000.0, 12655612.049876
    lon0 = np.radians(3.0)
    x, y = np.asarray(x, float), np.asarray(y, float)
    r = np.hypot(x - xs, y - ys)
    gamma = np.arctan((x - xs) / (ys - y))
    lon = lon0 + gamma / n
    lat_iso = -np.log(np.abs(r / c)) / n
    lat = 2 * np.arctan(np.exp(lat_iso)) - np.pi / 2
    for _ in range(12):
        lat = 2 * np.arctan(((1 + e * np.sin(lat)) / (1 - e * np.sin(lat))) ** (e / 2) * np.exp(lat_iso)) - np.pi / 2
    return np.degrees(lon), np.degrees(lat)


def altituds(punts: pd.DataFrame) -> np.ndarray:
    """Altitud (m) de cada punt (lon, lat) amb l'API d'altimetria de l'IGN, en lots de 100."""
    sortida = []
    for i in range(0, len(punts), 100):
        lot = punts.iloc[i:i + 100]
        url = ("https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json?"
               f"lon={'|'.join(f'{v:.6f}' for v in lot['lon'])}&lat={'|'.join(f'{v:.6f}' for v in lot['lat'])}"
               "&resource=ign_rge_alti_wld&zonly=true")
        for intent in range(5):
            try:
                with urllib.request.urlopen(url, timeout=60) as r:
                    sortida += json.loads(r.read())["elevations"]
                break
            except Exception:
                time.sleep(2 * (intent + 1))
        else:
            raise RuntimeError("API d'altimetria no disponible")
    z = np.asarray(sortida, float)
    z[z < -100] = np.nan          # valor de no-dada de l'API
    return z


# ------------------------------------------------------------------ 1. Arbres francesos i competència
pl = pd.read_csv(FR / "PLACETTE.csv", sep=";", dtype=str, encoding="utf-8-sig",
                 usecols=["CAMPAGNE", "IDP", "VISITE", "XL", "YL", "DEP", "GRECO"])
pl = pl[pl["VISITE"] == "1"].drop(columns="VISITE")
ar = pd.read_csv(FR / "ARBRE.csv", sep=";", dtype=str, encoding="utf-8-sig",
                 usecols=["CAMPAGNE", "IDP", "A", "ESPAR", "VEGET", "C13", "W", "IR5"])
for c in ("C13", "W", "IR5"):
    ar[c] = pd.to_numeric(ar[c], errors="coerce")
a = ar.merge(pl, on=["CAMPAGNE", "IDP"])
a = a[(a["VEGET"] == "0") & (a["C13"] >= 0.235) & a["W"].notna()].copy()
a["parcela"] = a["CAMPAGNE"] + "-" + a["IDP"]
a["dbh"] = a["C13"] * 100.0 / np.pi
a["f"] = a["W"]
a["g"] = np.pi * (a["dbh"] / 200.0) ** 2 * a["f"]
# Competència com a preparar_ifn.competencia: BAL = AB dels arbres més grossos (totes les espècies), AB = total.
a = a.sort_values(["parcela", "dbh"], ascending=[True, False])
a["bal"] = a.groupby("parcela")["g"].cumsum() - a["g"]
a["ab"] = a.groupby("parcela")["g"].transform("sum")
a["es_pu"] = a["ESPAR"] == PU_FR
frac = a[a["es_pu"]].groupby("parcela")["g"].sum() / a.groupby("parcela")["g"].sum()
a["frac_pu"] = a["parcela"].map(frac).fillna(0.0)

# ------------------------------------------------------------------ 2. Factor d'escorça (IFN2 Lleida)
d2 = pd.DataFrame(iter(DBF(str(DIR_IFN / "ifn2_25" / "IIFL00BD.DBF"), encoding="latin-1")))
d2 = d2[(d2["ESPECIE"].astype(str).str.lstrip("0") == PU_ES) & (d2["VSC"] > 0) & (d2["VCC"] > 0)].copy()
d2["dbh"] = (pd.to_numeric(d2["DN1"]) + pd.to_numeric(d2["DN2"])) / 20.0
d2["k"] = np.sqrt(d2["VCC"] / d2["VSC"])      # D amb escorça / D sense escorça, si l'escorça és proporcional
k_coef = np.polyfit(d2["dbh"], d2["k"], 1)
k_info = {"arbres": int(len(d2)), "k_mitja": float(d2["k"].mean()), "k_p10": float(d2["k"].quantile(.1)),
          "k_p90": float(d2["k"].quantile(.9)), "recta_k_D": [float(v) for v in k_coef]}

# ------------------------------------------------------------------ 3. Pins negres amb IR5 a parcel·les de pi negre
pu = a[a["es_pu"] & a["IR5"].notna() & (a["frac_pu"] >= FRACCIO_MIN)].copy()
k = np.polyval(k_coef, pu["dbh"])
# IR5: gruix (m) dels 5 últims anells, sota escorça. Increment diametral anual amb escorça (cm/any):
pu["id_obs"] = 2.0 * pu["IR5"] * 100.0 / 5.0 * k
# Estat a l'inici dels 5 anys (el model prediu des de l'estat inicial): D0 dels pins mesurats.
pu["dbh0"] = pu["dbh"] - 5.0 * pu["id_obs"]

# ------------------------------------------------------------------ 4. Altitud
cache = RES / "altitud_parceles.csv"
parc = pu.groupby("parcela").agg(XL=("XL", "first"), YL=("YL", "first"), greco=("GRECO", "first"),
                                 dep=("DEP", "first"), ab=("ab", "first"), frac_pu=("frac_pu", "first"))
if cache.exists():
    alt = pd.read_csv(cache, dtype={"parcela": str}).set_index("parcela")
else:
    malla = np.linspace(-400, 400, 5)
    files = []
    for p, r in parc.iterrows():
        for dx in malla:
            for dy in malla:
                files.append((p, float(r["XL"]) + dx, float(r["YL"]) + dy))
    pts = pd.DataFrame(files, columns=["parcela", "x", "y"])
    pts["lon"], pts["lat"] = lambert93_a_wgs84(pts["x"], pts["y"])
    pts["z"] = altituds(pts)
    alt = pts.groupby("parcela")["z"].agg(altitud="mean", altitud_sd="std", altitud_min="min", altitud_max="max")
    alt["lon"] = pts.groupby("parcela")["lon"].mean()
    alt["lat"] = pts.groupby("parcela")["lat"].mean()
    alt.reset_index().to_csv(cache, index=False)
parc = parc.join(alt)
pu = pu.join(alt[["altitud", "altitud_sd"]], on="parcela")

# ------------------------------------------------------------------ 5. Predicció del model v5
model = carregar_models(LLEIDA / "calibracio.json")["Pu"]
pu["id_pred"] = model.increment_diametral(pu[["dbh", "bal", "ab", "altitud"]])
pu["id_pred_ini"] = model.increment_diametral(pu.assign(dbh=pu["dbh0"].clip(lower=7.5))[["dbh", "bal", "ab", "altitud"]])
pu["id_pred_alt_mes"] = model.increment_diametral(pu.assign(altitud=pu["altitud"] + 300)[["dbh", "bal", "ab", "altitud"]])
pu["classe"] = pd.cut(pu["ab"], CLASSES, right=False, labels=ETIQ)

# Increment d'àrea basimètrica per hectàrea (només els pins negres mesurats), observat i predit
def iab(d, dd, f):
    return (f * np.pi / 4 * ((d + dd) ** 2 - d ** 2) / 1e4)
pu["iab_obs"] = iab(pu["dbh0"], pu["id_obs"], pu["f"])
pu["iab_pred"] = iab(pu["dbh0"], pu["id_pred_ini"], pu["f"])

# ------------------------------------------------------------------ 6. Referència: Lleida (fora de mostra)
ll = pd.read_csv(LLEIDA / "validacio_arbres.csv")
ll = ll[ll["especie"] == "Pinus uncinata"].copy()
ll["classe"] = pd.cut(ll["ab"], CLASSES, right=False, labels=ETIQ)


def resum(df, obs, pred, pes=None):
    files = []
    for et in ETIQ + ["total"]:
        g = df if et == "total" else df[df["classe"] == et]
        if len(g) == 0:
            files.append({"classe": et, "arbres": 0})
            continue
        w = np.ones(len(g)) if pes is None else g[pes].to_numpy()
        o, p = np.average(g[obs], weights=w), np.average(g[pred], weights=w)
        files.append({"classe": et, "arbres": int(len(g)), "parceles": int(g["parcela"].nunique()),
                      "id_obs": o, "id_pred": p, "pred_obs": p / o})
    return pd.DataFrame(files)


fr_tot = resum(pu, "id_obs", "id_pred_ini", "f")
fr_pir = resum(pu[pu["GRECO"] == "I"], "id_obs", "id_pred_ini", "f")
fr_alp = resum(pu[pu["GRECO"] == "H"], "id_obs", "id_pred_ini", "f")
fr_fi = resum(pu, "id_obs", "id_pred", "f")
fr_alt = resum(pu, "id_obs", "id_pred_alt_mes", "f")
ll_r = resum(ll, "id_dbh", "id_predit")

# Bootstrap de parcel·les per al quocient de la classe densa (G >= 40), Pirineus i total
rng = np.random.default_rng(20261025)


def ic_quocient(df, n=2000):
    parts = df.groupby("parcela").apply(lambda g: pd.Series({"o": np.sum(g["f"] * g["id_obs"]),
                                                             "p": np.sum(g["f"] * g["id_pred_ini"])}),
                                        include_groups=False)
    q = []
    for _ in range(n):
        s = parts.sample(len(parts), replace=True, random_state=int(rng.integers(1e9)))
        q.append(s["p"].sum() / s["o"].sum())
    return float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))


densa = pu[pu["ab"] >= 40]
ic = {"total_G40": ic_quocient(densa), "pirineus_G40": ic_quocient(densa[densa["GRECO"] == "I"]),
      "total_totes": ic_quocient(pu)}
iab_densa = {"parceles": int(densa["parcela"].nunique()),
             "iab_obs_m2ha_any": float(densa.groupby("parcela")["iab_obs"].sum().mean()),
             "iab_pred_m2ha_any": float(densa.groupby("parcela")["iab_pred"].sum().mean())}

pd.set_option("display.width", 160)
for nom, t in (("FRANÇA total (estat inicial, ponderat per f)", fr_tot), ("FRANÇA Pirineus", fr_pir),
               ("FRANÇA Alps", fr_alp), ("FRANÇA total, estat final (sensibilitat)", fr_fi),
               ("FRANÇA total, altitud +300 m (sensibilitat)", fr_alt),
               ("LLEIDA, validació fora de mostra (remesures, sense ponderar)", ll_r)):
    print(f"\n{nom}\n{t.round(3).to_string(index=False)}")
print("\nIC 95 % pred/obs (bootstrap de parcel·les):", {k_: tuple(round(v, 2) for v in v_) for k_, v_ in ic.items()})
print("Increment d'AB dels pins negres mesurats, parcel·les G>=40:", {k_: round(v, 3) for k_, v in iab_densa.items()})
print("Factor d'escorça:", {k_: (round(v, 3) if isinstance(v, float) else v) for k_, v in k_info.items()})
print("Altitud: mitjana", round(parc["altitud"].mean()), "m; desviació dins del quadrat de 1 km, mediana",
      round(parc["altitud_sd"].median()), "m")
print("Pins:", len(pu), "parcel·les:", pu["parcela"].nunique(), "| G>=40:", len(densa), "pins,", densa["parcela"].nunique(),
      "parcel·les; Pirineus:", densa[densa["GRECO"] == "I"]["parcela"].nunique())

json.dump({"franca_total": fr_tot.to_dict("records"), "franca_pirineus": fr_pir.to_dict("records"),
           "franca_alps": fr_alp.to_dict("records"), "sensibilitat_estat_final": fr_fi.to_dict("records"),
           "sensibilitat_altitud_mes300": fr_alt.to_dict("records"), "lleida_fora_mostra": ll_r.to_dict("records"),
           "ic95_pred_obs": ic, "iab_densa": iab_densa, "factor_escorca": k_info},
          open(RES / "resultats.json", "w"), ensure_ascii=False, indent=1, default=float)
pu[["parcela", "GRECO", "DEP", "dbh", "dbh0", "bal", "ab", "frac_pu", "altitud", "f", "IR5", "id_obs", "id_pred",
    "id_pred_ini", "classe"]].to_csv(RES / "pins_negres.csv", index=False)
