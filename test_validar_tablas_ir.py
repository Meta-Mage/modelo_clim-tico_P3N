# test_validar_tablas_ir.py -- las cuadraturas en angulos y los flujos por banda de herramientas/validar_tablas_ir.py.
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "herramientas"))

import fase52_infrarrojo as F        # noqa: E402
import fase52_referencia as R        # noqa: E402
import validar_tablas_ir as V        # noqa: E402


def test_cuadraturas():
    """Los pesos suman 1, y con mas angulos la transmision difusa se acerca a la exacta, 2 E3(tau)."""
    from scipy.special import expn
    tau = np.linspace(0.0, 4.0, 41)
    err = {n: max(abs(sum(w * np.exp(-s * t) for s, w in q) - 2 * expn(3, t)) for t in tau)
           for n, q in V.CUADRATURAS.items()}
    assert all(abs(sum(w for _, w in q) - 1) < 1e-12 for q in V.CUADRATURAS.values())
    assert np.isclose(V.jacobi(1, 1)[0][0], 1.5)                  # Hogan (2023) §2: con beta = 1 y un angulo, mu = 2/3
    assert np.allclose(sorted(F.ANGULOS), sorted(V.jacobi(2)), rtol=1e-8)      # la tabla 1 de Hogan es la de la formula
    assert err["Jacobi-5, 3"] < err[V.MODELO] < err["Jacobi-1, 2"] < err["factor 1,66"]


def test_flujos_por_banda_suman_los_de_las_tablas(tmp_path):
    """Con los dos angulos (T19), la suma de las bandas es TablasInfrarrojo.flujos (con menos de 16 bandas, sin las colas T20)."""
    rng = np.random.default_rng(3)
    pesos, T = np.full((2, 4), 0.25), np.array([100.0, 350.0])
    np.savez(tmp_path / "mapas_infrarrojo.npz", bandas=np.array([[630, 700], [700, 820]]), pesos=pesos, T_fr=T,
             fraccion_planck=np.repeat(pesos[:, :, None], 2, axis=2))
    for g, nv in (("CO2", 1), ("H2O", 2)):
        np.savez(tmp_path / f"tabla_k_{g}.npz", k=10 ** rng.uniform(-24, -20, (2, 3, 2, nv, 4)), p_hPa=np.array([1000.0, 100.0, 1.0]),
                 T_K=np.array([150.0, 330.0]), vmr=np.array([1e-6, 1e-2][:nv]))
    TI, col = F.TablasInfrarrojo(str(tmp_path)), R.columna(6)
    f = V.flujos_bandas(TI, col, V.CUADRATURAS[V.MODELO])
    u = {g: col["vmr"][g] * col["n_aire"] for g in ("CO2", "H2O")}
    U, D = TI.flujos(col["pm"], col["Tm"], col["Th"], col["Th"][-1], u, col["vmr"]["H2O"])
    assert np.allclose(f.sum(axis=0), [U, D], rtol=1e-12)
