# test_medir_nubes_ir.py -- las nubes de agua en el infrarrojo (Fase 5.2, 4.8.0), con tablas inventadas.
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "herramientas"))
import fase52_hitran as H  # noqa: E402
import fase52_infrarrojo as F  # noqa: E402
import medir_nubes_ir as M  # noqa: E402


def _tablas(n_g=3):
    """TablasInfrarrojo sin archivos: un gas con k distinto en cada grupo y la misma fraccion de Planck a toda temperatura."""
    T = F.TablasInfrarrojo.__new__(F.TablasInfrarrojo)
    T.bandas = [tuple(float(x) for x in b) for b in H.BANDAS_IR]
    T.pesos = np.tile([0.5, 0.3, 0.2], (16, 1))
    T.T_fr, T.fr = np.array([100.0, 400.0]), np.tile(np.array([0.5, 0.3, 0.2])[None, :, None], (16, 1, 2))
    k = np.zeros((16, 2, 2, 1, n_g)) + np.array([1e-26, 1e-25, 1e-24])
    T.tablas = {"CO2": {"k": k, "lp": np.log([1e-2, 2e3]), "T": np.array([100.0, 400.0]), "vmr": np.array([0.0])}}
    T.interpolacion = "log"
    return T


def _flujos(T, col, nube, retro=None):
    return np.array(T.flujos(col["pm"], col["Tm"], col["Th"], col["Ts"], {"CO2": col["vmr"]["CO2"] * col["n_aire"]},
                             col["vmr"]["H2O"], tau_nube=nube, retro_nube=retro))


def test_nube_en_las_tablas_del_infrarrojo():
    """Sin agua, los flujos de siempre bit a bit; una nube muy gruesa emite como un cuerpo negro a la temperatura de sus
    bordes; y una fina deja salir algo menos de calor y manda mas al suelo."""
    T, col = _tablas(), M.columnas()["ref"]
    n = len(col["pm"])
    base = _flujos(T, col, None)
    assert np.array_equal(base, _flujos(T, col, np.zeros((16, n))))
    nube = np.zeros((16, n))
    nube[:, 24] = 1e5
    U, D = _flujos(T, col, nube)
    assert np.isclose(U[24], F.SIGMA * col["Th"][24] ** 4, rtol=1e-3)
    assert np.isclose(D[25], F.SIGMA * col["Th"][25] ** 4, rtol=1e-3)
    nube[:, 24] = 0.3
    U, D = _flujos(T, col, nube)
    assert U[0] < base[0, 0] and D[-1] > base[1, -1]
    # con dispersion (4.9.0): sin retroceso, lo mismo; con el, sale menos calor y llega mas al suelo
    assert np.allclose(_flujos(T, col, nube, 0 * nube), (U, D), rtol=1e-12)
    U2, D2 = _flujos(T, col, nube, 0.2 * nube)
    assert U2[0] < U[0] and D2[-1] > D[-1]


def test_flujos_tablas_igual_que_el_modelo():
    """flujos_tablas (el del informe, banda a banda, con partes o sin ellas) suma lo mismo que TablasInfrarrojo.flujos, salvo
    la emision de fuera de las bandas (T20: menos del 0,05 %)."""
    T, col = _tablas(), M.columnas()["ref"]
    nubes = M.JUEGOS["validacion"]["dos_nubes"]
    tau = np.zeros((16, len(col["pm"])))
    for p, lwp, _ in nubes:
        tau[:, M.D.capa_nube(col, p)] += 80.0 * lwp
    uno = sum(M.flujos_tablas(T, col, nubes, lambda ib, t, r: 80.0, ib) for ib in range(16))
    partes = sum(M.flujos_tablas(T, col, nubes, lambda ib, t, r: np.full((3, 4), 80.0), ib) for ib in range(16))
    assert np.allclose(uno, partes, rtol=1e-12, atol=1e-12)
    assert np.allclose(uno, _flujos(T, col, tau), rtol=1e-3, atol=0.05)
