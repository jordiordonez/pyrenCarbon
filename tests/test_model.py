from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from carboni.creixement import (
    EPISODIS,
    SENSE_PERTORBACIONS,
    Pertorbacio,
    carregar_models,
    carregar_pertorbacions,
    perdua_acumulada_mc,
    pertorbacio_episodi,
    pertorbacio_pessimista,
    pertorbacio_risc_mitja,
    sdi,
    simular,
)
from carboni.equacions import CO2_PER_C, FRACCIO_CARBONI, alcada, biomassa_aeria_kg
from carboni.intervencio import aclarir, area_basimetrica
from carboni.inventari import (
    carregar_inf1and,
    factor_alcada_local,
    pinars,
    resum_parceles,
    rodal_analog,
    rodal_de_csv,
    rodal_de_parcela,
)

DATA = Path(__file__).resolve().parent.parent / "data"


@pytest.fixture(scope="module")
def inf():
    parceles, arbres = carregar_inf1and(DATA / "inf1and")
    return resum_parceles(parceles, arbres), arbres


@pytest.fixture(scope="module")
def models():
    return carregar_models(DATA / "calibracio.json")


@pytest.fixture(scope="module")
def pertorbacions():
    return carregar_pertorbacions(DATA / "calibracio.json")


@pytest.fixture(scope="module")
def rodal_pu(inf):
    resum, arbres = inf
    codi = pinars(resum, "Pu").sort_values("parcela")["parcela"].iloc[0]
    return rodal_de_parcela(resum, arbres, codi)


def test_inventari_nomes_arbres_vius(inf):
    _, arbres = inf
    assert arbres["asp"].isin([1, 2]).all()


def test_hi_ha_pinars_de_les_dues_especies(inf):
    resum, _ = inf
    assert len(pinars(resum, "Pu")) >= 80
    assert len(pinars(resum, "Ps")) >= 60
    assert pinars(resum)["altitud"].notna().all()


def test_estoc_per_estrat_coherent_amb_informe_ari(inf, models):
    """Carboni aeri mitjà per hàbitat dins del ±10 % de la taula 26 (per hàbitat) de l'informe de l'INF1-AND."""
    resum, arbres = inf
    informe = {"PNM": 66.6, "PNX": 70.9, "PRM": 86.0, "PRX": 68.1}
    seleccio = pinars(resum)
    for habitat, valor in informe.items():
        codis = seleccio.loc[seleccio["habitat"] == habitat, "parcela"]
        cat = [simular(rodal_de_parcela(resum, arbres, c), models, 0).serie["cat"].iloc[0] for c in codis]
        assert np.mean(cat) == pytest.approx(valor, rel=0.10), habitat


def test_simulacio_creix_i_perd_peus(rodal_pu, models):
    serie = simular(rodal_pu, models, 30).serie
    assert len(serie) == 31
    assert serie["dq"].is_monotonic_increasing
    assert serie["densitat"].iloc[-1] < serie["densitat"].iloc[0]
    assert serie["carboni"].iloc[-1] > serie["carboni"].iloc[0]
    assert (serie["increment_brut"].iloc[1:] > 0).all()
    assert serie["co2"].to_numpy() == pytest.approx(serie["carboni"].to_numpy() * CO2_PER_C)


def test_autoaclarida_no_supera_el_maxim(rodal_pu, models):
    dens = replace(rodal_pu, arbres=rodal_pu.arbres.assign(f=rodal_pu.arbres["f"] * 3))
    serie = simular(dens, models, 40).serie
    assert serie["sdi"].iloc[1:].max() <= serie["sdi"].iloc[0] * 1.001


def test_aclarida_per_baix_treu_els_prims(rodal_pu):
    abans = area_basimetrica(rodal_pu.arbres)
    restant, extrets = aclarir(rodal_pu, "baix", 0.3)
    assert area_basimetrica(restant.arbres) == pytest.approx(abans * 0.7, rel=1e-6)
    assert extrets["dbh"].max() <= restant.arbres.loc[restant.arbres["sp"] == "Pu", "dbh"].min() + 1e-9 or len(
        extrets) == 0


def test_aclarida_mante_el_factor_d_alcada(rodal_pu):
    """El factor d'alçada local és el del rodal abans d'aclarir, sigui quin sigui el tipus d'aclarida."""
    abans = factor_alcada_local(rodal_pu)
    for tipus in ("baix", "dalt", "sistematica"):
        restant, _ = aclarir(rodal_pu, tipus, 0.3)
        assert factor_alcada_local(restant) == pytest.approx(abans)


def test_aclarida_per_dalt_treu_els_gruixuts(rodal_pu):
    abans = area_basimetrica(rodal_pu.arbres)
    restant, extrets = aclarir(rodal_pu, "dalt", 0.3)
    assert area_basimetrica(restant.arbres) == pytest.approx(abans * 0.7, rel=1e-6)
    assert extrets["dbh"].min() >= restant.arbres.loc[restant.arbres["sp"] == "Pu", "dbh"].max() - 1e-9


def test_aclarida_sistematica_mante_el_dq(rodal_pu):
    restant, _ = aclarir(rodal_pu, "sistematica", 0.4)
    dq = lambda a: np.sqrt((a["dbh"] ** 2 * a["f"]).sum() / a["f"].sum())  # noqa: E731
    assert dq(restant.arbres) == pytest.approx(dq(rodal_pu.arbres))


def test_rodal_analog_reprodueix_n_i_ab(inf):
    resum, arbres = inf
    rodal = rodal_analog(resum, arbres, "Ps", "m", 1700.0, 900.0, 35.0)
    assert rodal.arbres["f"].sum() == pytest.approx(900.0)
    assert area_basimetrica(rodal.arbres) == pytest.approx(35.0)


def test_rodal_de_csv():
    taula = pd.DataFrame({"especie": ["Pinus uncinata", "pi negre", "Pu", "Aa"], "DBH": [12, 25.5, 40, 30]})
    rodal = rodal_de_csv(taula, "m", 2000.0, superficie_m2=400.0)
    assert list(rodal.arbres["sp"]) == ["Pu", "Pu", "Pu", "Aa"]
    assert rodal.arbres["f"].iloc[0] == pytest.approx(25.0)
    with pytest.raises(ValueError):
        rodal_de_csv(pd.DataFrame({"especie": ["Pu"], "dbh": [20]}), "m", 2000.0, superficie_m2=None)


def test_biomassa_arbre_individual():
    sp, dbh = pd.Series(["Ps"]), pd.Series([30.0])
    ht = pd.Series(alcada(sp, dbh, "m"))
    esperat = 0.05539335 * 30**2.04694079 * ht.iloc[0] ** 0.55768901
    assert biomassa_aeria_kg(sp, dbh, ht)[0] == pytest.approx(esperat)
    assert FRACCIO_CARBONI == 0.5


def test_sdi_reineke():
    assert sdi(1000, 25.0) == pytest.approx(1000)


def test_creixement_validat_sense_biaix_greu():
    import json

    calibracio = json.loads((DATA / "calibracio.json").read_text(encoding="utf-8"))
    for especie, p in calibracio["especies"].items():
        v = p["validacio"]
        assert abs(v["parceles"]["biaix"]) < 0.5, especie
        assert v["parceles"]["r2"] > 0.9, especie
        assert v["mortalitat"]["morts_predits"] == pytest.approx(v["mortalitat"]["morts_observats"], rel=0.05)
        assert v["mortalitat"]["tipus"] == "fons"
        assert abs(v["sense_pertorbacions"]["parceles"]["biaix"]) < 0.5, especie


def test_pertorbacions_calibrades(pertorbacions):
    for sp in ("Ps", "Pu"):
        p = pertorbacions[sp]
        assert 0.0 < p["taxa_anual"] < 0.02
        assert set(p["tipus"]) >= set(EPISODIS)
        for t in EPISODIS:
            assert 0.0 < p["tipus"][t]["severitat"] <= 1.0, (sp, t)


def test_sense_pertorbacions_es_el_mode_per_defecte(rodal_pu, models):
    a = simular(rodal_pu, models, 10).serie
    b = simular(rodal_pu, models, 10, SENSE_PERTORBACIONS).serie
    pd.testing.assert_frame_equal(a, b)
    assert (b["morts_pertorbacio"] == 0).all()


def test_risc_mitja_mata_mes_que_sense_pertorbacions(rodal_pu, models, pertorbacions):
    sense = simular(rodal_pu, models, 30, SENSE_PERTORBACIONS).serie
    risc = simular(rodal_pu, models, 30, pertorbacio_risc_mitja(pertorbacions)).serie
    assert sense["morts_peus"].sum() <= risc["morts_peus"].sum()
    assert (risc["morts_pertorbacio"].iloc[1:] > 0).all()
    assert risc["carboni"].iloc[-1] < sense["carboni"].iloc[-1]


def test_risc_mitja_uniforme_al_pi_roig(inf, models, pertorbacions):
    """Al pi roig el risc és uniforme: la pèrdua anual és, com a molt, la taxa calibrada sobre els pins vius."""
    resum, arbres = inf
    codi = pinars(resum, "Ps").sort_values("parcela")["parcela"].iloc[0]
    rodal = rodal_de_parcela(resum, arbres, codi)
    assert pertorbacions["Ps"]["risc_mida"] is None
    risc = simular(rodal, models, 20, pertorbacio_risc_mitja(pertorbacions)).serie
    densitat_previa = risc["densitat"].shift(1).iloc[1:]
    assert (risc["morts_pertorbacio"].iloc[1:] <= densitat_previa * pertorbacions["Ps"]["taxa_anual"] + 1e-9).all()


def test_risc_segons_la_mida_al_pi_negre(pertorbacions):
    """Al pi negre el risc anual creix amb el diàmetre i, a les dades de calibratge, la pèrdua d'AB esperada és
    la taxa observada (la constant està calibrada a la taxa)."""
    coeficients = pertorbacions["Pu"]["risc_mida"]
    assert coeficients["dbh"] > 0
    pertorbacio = pertorbacio_risc_mitja(pertorbacions)
    arbres = pd.DataFrame({"sp": ["Pu", "Pu", "Ps"], "dbh": [10.0, 50.0, 50.0], "f": 10.0, "altitud": 2000.0,
                           "bal": 0.0, "ab": 30.0})
    supervivencia = pertorbacio.supervivencia(1, arbres, np.array([True, True, True]))
    assert supervivencia[1] < supervivencia[0] < 1.0
    assert supervivencia[2] == pytest.approx(1.0 - pertorbacions["Ps"]["taxa_anual"])
    lleida = pd.read_csv(DATA / "ifn_lleida_arbres.csv")
    pu = lleida[lleida["especie"] == "Pinus uncinata"]
    pes = np.pi * (pu["dbh"] / 200.0) ** 2 * pu["f"] * pu["anys"]
    risc = np.exp(coeficients["Intercept"] + coeficients["dbh"] * pu["dbh"])
    assert (pes * risc).sum() / pes.sum() == pytest.approx(pertorbacions["Pu"]["taxa_anual"], rel=0.01)


def test_episodi_puntual(rodal_pu, models):
    sense = simular(rodal_pu, models, 20, SENSE_PERTORBACIONS).serie
    foc = simular(rodal_pu, models, 20, pertorbacio_episodi("foc", 5, 0.5)).serie
    pd.testing.assert_frame_equal(sense.iloc[:5], foc.iloc[:5])
    assert foc["morts_pertorbacio"].iloc[5] > 0
    assert (foc["morts_pertorbacio"].drop(index=5) == 0).all()
    assert foc["ab"].iloc[5] < 0.6 * sense["ab"].iloc[5]
    assert foc["carboni"].iloc[-1] < sense["carboni"].iloc[-1]
    with pytest.raises(ValueError):
        pertorbacio_episodi("altres", 5, 0.5)
    with pytest.raises(ValueError):
        Pertorbacio("episodi", severitat=1.5)


def test_monte_carlo_de_pertorbacions(pertorbacions):
    """La pèrdua mitjana del Monte Carlo és la del risc mitjà; el percentil 90 és més alt a 30 anys; i la llavor
    fixa el fa reproduïble."""
    for sp, p in pertorbacions.items():
        perdua = perdua_acumulada_mc(p, 30)
        assert perdua.mean() == pytest.approx(1 - (1 - p["taxa_anual"]) ** 30, rel=0.05), sp
        assert np.quantile(perdua, 0.9) > 2 * perdua.mean(), sp
        np.testing.assert_array_equal(perdua, perdua_acumulada_mc(p, 30))


def test_cas_pessimista(rodal_pu, models, pertorbacions):
    risc = simular(rodal_pu, models, 30, pertorbacio_risc_mitja(pertorbacions)).serie
    pessimista = pertorbacio_pessimista(pertorbacions, 30)
    assert all(e > 1 for e in pessimista.escala.values())
    assert simular(rodal_pu, models, 30, pessimista).serie["carboni"].iloc[-1] < risc["carboni"].iloc[-1]
    # En horitzons curts, menys d'1 de cada 10 rodals pateix un episodi: el cas pessimista és el risc mitjà.
    assert pertorbacio_pessimista(pertorbacions, 5).escala == {"Ps": 1.0, "Pu": 1.0}
