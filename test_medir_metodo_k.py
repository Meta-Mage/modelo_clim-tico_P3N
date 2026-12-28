# test_medir_metodo_k.py -- 4.2.0: la medida capa a capa (herramientas/medir_metodo_k.py) da lo mismo que
# medir_solapamiento.py y que el mapa del generador, con lineas sinteticas; y la cuadratura en angulos.
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import fase52_mapa as MP            # noqa: E402
import fase52_referencia as R       # noqa: E402
import medir_metodo_k as MK         # noqa: E402
import medir_solapamiento as MS     # noqa: E402
from test_generar_tablas_k import _iso, _lineas        # noqa: E402

BANDA = (660, 680)


def datos_de(ib):
    rng = np.random.default_rng(5)
    return {"H2O": (_lineas(rng, 40, 650, 690, 3e-21), _iso(18.0)), "CO2": (_lineas(rng, 40, 650, 690, 3e-20), _iso(44.0)),
            "O3": (_lineas(rng, 40, 650, 690, 3e-20), _iso(48.0))}, None


def test_igual_que_medir_solapamiento(tmp_path):
    fm = str(tmp_path / "mapa.npz")
    res, mapa, n, _ = MK.medir_banda(BANDA, 0, ["ref", "polar"], 5, 2, datos_de, (), fm)
    datos, _ = datos_de(0)
    m2 = MP.mapa_banda(datos, BANDA, None, n_capas=5)
    with np.load(fm) as d:
        assert np.array_equal(d["nu"], m2["nu"]) and np.array_equal(d["grupo"], m2["grupo"])
        assert np.array_equal(d["pesos"], m2["pesos"])
    ref = R.columna(5, Ts=288.0)
    for nc in ("ref", "polar"):
        v = MS.medir_banda(datos, BANDA, R.columna(5, Ts=R.COLUMNAS[nc]), None, col_ref=ref)
        for a, b in (("LBL", "LBL"), ("PM", "PM"), ("PM+fr", "PM+fr"), ("MAPA", "MAPA-trV")):
            assert np.allclose(res[f"{a} {nc}"], v[b], rtol=1e-10, atol=1e-12), (nc, a)
    # con el mapa ya hecho, lo mismo
    otra, _, _, _ = MK.medir_banda(BANDA, 0, ["polar"], 5, 2, datos_de, (), fm)
    assert np.allclose(otra["MAPA polar"], res["MAPA polar"], rtol=1e-12)


def test_angulos():
    """La transmision difusa con 4 angulos es 2 E3(tau) (exacta), y con tau = 0 es 1."""
    from scipy.special import expn
    for tau in (0.0, 0.1, 0.5, 1.0, 3.0):
        t = sum(w * np.exp(-s * tau) for s, w in MK.angulos())
        assert abs(t - 2 * expn(3, tau)) < 1e-3


def test_columnas_propias(tmp_path):
    """4.3.0: con las columnas dadas una a una sale lo mismo que por su nombre; guardar y leer no las cambia; y si el
    suelo esta mas caliente que el aire, solo cambia el flujo hacia arriba."""
    import columnas_comprobacion as CC
    fm, fc = str(tmp_path / "mapa.npz"), str(tmp_path / "columnas.npz")
    res, _, _, _ = MK.medir_banda(BANDA, 0, ["polar"], 5, 2, datos_de, (), fm)
    col = R.columna(5, Ts=R.COLUMNAS["polar"])
    CC.guardar(fc, {"igual": col, "suelo_caliente": {**col, "Ts": col["Ts"] + 20.0}})
    otra, _, _, _ = MK.medir_banda(BANDA, 0, CC.leer(fc), 5, 2, datos_de, (), fm)
    for m in ("LBL", "LBL-ang", "MAPA"):
        assert np.allclose(otra[f"{m} igual"], res[f"{m} polar"], rtol=1e-12)
        assert np.allclose(otra[f"{m} suelo_caliente"][1], res[f"{m} polar"][1], rtol=1e-12)
        assert np.all(otra[f"{m} suelo_caliente"][0] > res[f"{m} polar"][0])
    assert MK.errores(otra, "LBL", "igual", CC.leer(fc), "LBL")["max"] == 0.0


def test_columnas_extremas():
    """Capas ordenadas, vapor positivo y dentro de las tablas (<= 6 %), y 180 DU de ozono."""
    import columnas_comprobacion as CC
    import fase52_ozono as OZ
    for col in CC.extremas().values():
        x = col["vmr"]["H2O"]
        assert np.all(np.diff(col["pm"]) > 0) and x.min() >= 3e-6 and x.max() <= 0.06
        assert np.isclose(OZ.columna_DU(col["ph"], col["vmr"]["O3"], R.G_P3N), 180.0, rtol=1e-3)
