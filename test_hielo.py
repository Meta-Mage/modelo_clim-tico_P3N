# test_hielo.py -- la optica de los cristales de hielo (Fase 5.2, 4.10.0): el dato de Baum et al. 2014 y sus tablas.
import hashlib
import os
import sys

import numpy as np
import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "herramientas"))
import fase52_optica_nubes as O  # noqa: E402
import generar_optica_hielo as GH  # noqa: E402


def _tabla(nombre):
    return O.TablaGotas(os.path.join(AQUI, "datos", nombre))


def test_archivo_original_y_su_procedencia():
    carpeta = os.path.join(AQUI, "datos", "hielo_ecrad")
    with open(os.path.join(carpeta, "baum-general-habit-mixture_ice_scattering.nc"), "rb") as f:
        huella = hashlib.sha256(f.read()).hexdigest()
    assert huella in open(os.path.join(carpeta, "PROCEDENCIA.md"), encoding="utf-8").read()
    assert "Apache License" in open(os.path.join(carpeta, "LICENSE"), encoding="utf-8").read()


def test_propiedades_del_hielo():
    """En los nodos, el dato; en el visible, casi sin absorcion y beta ~ 3 / (2 rho r_e) con el hielo macizo (917 kg/m^3);
    entre radios, entre los vecinos; fuera, el extremo."""
    h = O.Hielo()
    b, w, g = h.propiedades(h.nu, h.r_e[7])
    assert np.allclose(b, h.beta[7], rtol=1e-12) and np.allclose(w, h.omega[7]) and np.allclose(g, h.g[7])
    b, w, g = h.propiedades(1e4 / 0.55, 30.0)
    assert b == pytest.approx(3 / (2 * 917 * 30e-6), rel=0.03) and w > 0.9999 and 0.78 < g < 0.82
    x = [h.propiedades(1e4 / 0.55, r)[0] for r in (30.0, 31.0, 32.5)]
    assert x[0] > x[1] > x[2]
    assert np.allclose(h.propiedades(900.0, 200.0), h.propiedades(900.0, 60.0))


def test_tablas_del_hielo():
    """Las del repositorio son las que salen del dato (una casilla rehecha) y las lee TablaGotas."""
    h, ir, luz = O.Hielo(), _tabla("optica_hielo_infrarrojo.npz"), _tabla("optica_hielo_luz_grupos.npz")
    assert np.allclose(ir.propiedades(30.0, 220.0), GH.infrarrojo(h, 30.0, 220.0), rtol=1e-7)       # radios en float32
    gotas = _tabla("optica_gotas_luz_grupos.npz")
    assert luz.bandas == gotas.bandas and np.array_equal(luz.fraccion_estrella, gotas.fraccion_estrella)
    for t in (ir, luz):
        b, w, g = t.propiedades(27.0, 230.0)
        assert np.all((b > 0) & (w > 0) & (w <= 1) & (g > 0) & (g < 1))
    b, w, g = luz.propiedades(30.0, 200.0)
    p = luz.fraccion_estrella[:, :, None] / O.N_SUB
    visible = luz.bandas.index((16000.0, 22650.0))
    assert (p * b).sum((1, 2))[visible] == pytest.approx(h.propiedades(19000.0, 30.0)[0], rel=0.01)
    s = (1 - w) / (1 - w * g)                                   # las partes van de menos a mas absorcion, en este orden
    assert np.all(np.diff(s, axis=-1) >= -1e-7)


def test_radio_efectivo_del_hielo():
    """La formula de Sun 2001 con las constantes del IFS: un valor hecho a mano, crece con T y con el hielo, y los limites."""
    q, T = 0.02, 230.0
    a, b = 45.8966 * np.exp(0.2214 * np.log(q)), 0.7957 * np.exp(0.2535 * np.log(q))
    assert O.radio_efectivo_hielo_um(q, T) == pytest.approx(0.64952 * (1.2351 - 0.0105 * 43.15) * (a + b * 146.85), rel=1e-12)
    r = O.radio_efectivo_hielo_um(np.array([0.001, 0.005, 0.02])[:, None], np.array([215.0, 230.0, 245.0]))
    assert np.all(np.diff(r[1:], axis=0) > 0) and np.all(np.diff(r[1:], axis=1) > 0)
    assert O.radio_efectivo_hielo_um(0.0, 230.0) == O.RE_MIN_HIELO_UM and O.radio_efectivo_hielo_um(1.0, 265.0) == 60.0
