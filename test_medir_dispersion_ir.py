# test_medir_dispersion_ir.py -- el infrarrojo con dispersion de herramientas/medir_dispersion_ir.py (Fase 5.2).
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "herramientas"))
import fase52_infrarrojo as F  # noqa: E402
import medir_dispersion_ir as DI  # noqa: E402


def test_sin_dispersion_es_dos_flujos_con_los_mismos_angulos():
    rng = np.random.default_rng(1)
    tau, Bh, Bs = 10 ** rng.uniform(-3, 1, (5, 6)), rng.uniform(50, 100, (5, 7)), rng.uniform(90, 110, 5)
    U, D = DI.exacto(tau, 0 * tau, 0 * tau, Bh, Bs)
    x, w = np.polynomial.legendre.leggauss(8)
    mu = 0.5 * (x + 1)
    for i in range(5):
        u, d = F.dos_flujos(tau[i], [1.0], Bh[i], Bs[i], angulos=list(zip(1 / mu, w * mu)))
        assert np.allclose(U[i], u, rtol=1e-12) and np.allclose(D[i], d, rtol=1e-12)


def test_isotermo_es_un_cuerpo_negro():
    """Con todo a la misma temperatura (y entrando lo mismo por arriba), los flujos son los del cuerpo negro."""
    U, D = DI.exacto(np.array([[0.5, 3.0, 0.2]]), np.array([[0.0, 0.7, 0.0]]), np.array([[0.0, 0.85, 0.0]]),
                     np.full((1, 4), 100.0), np.array([100.0]), arriba=100.0)
    assert np.allclose(U, 100.0, rtol=1e-5) and np.allclose(D, 100.0, rtol=1e-5)


@pytest.mark.parametrize("omega", [0.5, 0.9])
def test_albedo_de_una_nube_infinita_isotropa(omega):
    """Luz difusa sobre una capa muy gruesa que dispersa por igual: 1 - 2 sqrt(1 - omega) ∫ H mu dmu, con la funcion H de
    Chandrasekhar, que se calcula aqui por otro camino."""
    x, w = np.polynomial.legendre.leggauss(64)
    mu, w = 0.5 * (x + 1), 0.5 * w
    H = np.ones(64)
    for _ in range(500):
        H = 1 / (np.sqrt(1 - omega) + 0.5 * omega * np.sum(w * mu * H / (mu[:, None] + mu), axis=1))
    A = 1 - 2 * np.sqrt(1 - omega) * np.sum(w * mu * H)
    U, _ = DI.exacto(np.array([[60.0]]), np.array([[omega]]), np.array([[0.0]]), np.zeros((1, 2)), np.zeros(1), arriba=1.0,
                     n_sub=200)
    assert U[0, 0] == pytest.approx(A, abs=2e-3)


def test_chou():
    """Sin dispersion hacia atras queda lo que absorbe; con g = 0 vuelve la mitad."""
    assert DI.espesor_chou(2.0, 0.6, 1.0) == pytest.approx(2.0 * 0.4, rel=1e-12)
    assert DI.espesor_chou(2.0, 0.6, 0.0) == pytest.approx(2.0 * 0.7, rel=1e-12)
