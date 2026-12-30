# test_medir_dispersion_luz.py -- herramientas/medir_dispersion_luz.py (Fase 5.2, 4.7.0), con tablas inventadas.
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "herramientas"))
import fase52_hitran as H  # noqa: E402
import fase52_luz_tablas as LT  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402
import medir_dispersion_luz as D  # noqa: E402
import medir_metodo_luz as ML  # noqa: E402


def _tablas(n_g=3):
    """TablasLuz sin archivos: un gas con k distinto en cada grupo, el mismo a cualquier p, T y vapor."""
    T = LT.TablasLuz.__new__(LT.TablasLuz)
    nb = len(H.BANDAS_LUZ)
    T.bandas = [tuple(float(x) for x in b) for b in H.BANDAS_LUZ]
    T.pesos = np.full((nb, n_g), 1 / n_g)
    T.fraccion_estrella = np.tile([0.5, 0.3, 0.2], (nb, 1))
    T.fraccion_banda = np.linspace(1, 2, nb) / np.linspace(1, 2, nb).sum()
    T.rayleigh = np.full((nb, n_g), 1e-27) * np.arange(1, nb + 1)[:, None]
    T.peso_luz = T.fraccion_banda[:, None] * T.fraccion_estrella
    k = np.zeros((nb, 2, 2, 1, n_g)) + np.array([1e-26, 1e-25, 1e-24])
    T.tablas = {"O2": {"k": k, "lp": np.log([1e-2, 2e3]), "T": np.array([100.0, 400.0]), "vmr": np.array([0.0])}}
    T.interpolacion = "log"
    return T


def test_banda_a_banda_suma_lo_mismo_que_todas_juntas():
    """El informe calcula cada banda por separado (sub_bandas, sub_gotas): pesadas con su luz, dan TablasLuz.flujos."""
    T, g = _tablas(), O.TablaGotas(os.path.join(AQUI, "datos", "optica_gotas_luz.npz"))
    col = ML.columnas()["ref"]
    todas = D.con_tablas(T, col, g)
    suma = sum(f * D.con_tablas(D.sub_bandas(T, [i]), col, D.sub_gotas(g, [i])) for i, f in enumerate(T.fraccion_banda))
    assert todas.shape == (len(D.JUEGOS["base"][1]), len(ML.MU0), 2, len(col["pm"]) + 1)
    assert np.allclose(todas, suma, rtol=1e-12)
    assert np.allclose(todas[:, :, 1, 0], 1.0)                       # arriba baja toda la luz
    assert np.all(todas[2, :, 0, 0] > todas[1, :, 0, 0]) and np.all(todas[1, :, 0, 0] > todas[0, :, 0, 0])


def test_tramo_linea_a_linea_sin_lineas(monkeypatch):
    """Sin gases y con gotas iguales en toda la banda, el tramo da el dos flujos de una columna con Rayleigh y la nube."""
    import fase52_onda_corta as OC
    import fase52_rayleigh as RAY
    col = ML.columnas()["ref"]
    n = len(col["pm"])
    monkeypatch.setattr(D.G, "_datos_luz", lambda _: (np.ones_like, None, None))
    lineas = {g: (None, {}) for g in ML.GASES}
    casos = D.JUEGOS["base"][1].values()
    gotas = {(D.capa_nube(col, c[0]), c[2]): np.tile([150.0, 0.999, 0.86], (D.TRAMOS_NUBE, 1)) for n in casos for c in n}
    nu = np.array([20000.0])
    _, f, luz = D.trozo(((9, "ref"), "", "", nu, np.array([2.0]), lineas, col, gotas, "base"))
    assert luz == 2.0
    ray = RAY.seccion_aire(0.5, RAY.composicion(D.G.O2_P3N, D.G.CO2_P3N)) * np.asarray(col["n_aire"])
    c = D.capa_nube(col, 850.0)
    t, w, g = ray.copy(), np.ones(n), np.zeros(n)
    t[c] += 15.0
    w[c] = (ray[c] + 0.999 * 15.0) / t[c]
    g[c] = 0.999 * 0.86 * 15.0 / (ray[c] + 0.999 * 15.0)
    r = OC.columna(t, w, g, 0.5, 0.2)
    assert np.allclose(f[1, 1, 0] / luz, r["arriba"], atol=1e-9)
    assert np.allclose(f[1, 1, 1] / luz, r["abajo_difuso"] + r["abajo_directo"], atol=1e-9)


def test_partes_iguales_dan_lo_mismo_que_la_banda():
    """TablasLuz con las gotas por grupo y partes: si todas son iguales, los flujos son los de un valor por banda; y si no, la
    media de los flujos de cada parte por separado."""
    T, col = _tablas(), ML.columnas()["ref"]
    n, nb = len(col["pm"]), len(T.bandas)
    u = {"O2": col["n_aire"]}

    def flujos(nubes):
        return T.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.5, 0.2, nubes)
    banda = np.zeros((3, nb, n))
    banda[:, :, 26] = np.array([15.0, 0.99, 0.86])[:, None]
    partes = np.broadcast_to(banda[:, :, None, None], (3, nb, 3, 4, n)).copy()
    a, b = flujos(banda), flujos(partes)
    assert all(np.allclose(a[c], b[c], rtol=1e-12, atol=1e-14) for c in a)
    partes[1, ..., 26] = np.array([0.999, 0.99, 0.95, 0.8])
    c = flujos(partes)
    sueltas = [flujos(np.broadcast_to(partes[:, :, :, [m]], partes.shape)) for m in range(4)]
    assert np.allclose(c["arriba"], np.mean([x["arriba"] for x in sueltas], axis=0), rtol=1e-12)
    assert abs(c["R"] + c["A_capas"].sum() + c["A_suelo"] - 1) < 1e-12


def test_muestra_conserva_la_anchura():
    nu, dnu = np.arange(23.0), np.linspace(1, 2, 23)
    assert D.muestra(nu, dnu, 1)[0] is nu
    x, d = D.muestra(nu, dnu, 5)
    assert np.array_equal(x, [2, 7, 12, 17, 21]) and np.isclose(d.sum(), dnu.sum()) and np.isclose(d[1], dnu[5:10].sum())
