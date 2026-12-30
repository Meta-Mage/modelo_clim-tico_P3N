# generar_optica_hielo.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): las tablas de la optica del HIELO de las nubes a partir de
# los cristales de Baum et al. 2014 (datos/hielo_ecrad), promediadas como las gotas de agua: por banda en el infrarrojo
# (Planck a la temperatura de la nube) y por grupo y parte en la luz (promedio_grupos, con los mapas de las tablas k).
# Las lee TablaGotas: datos/optica_hielo_infrarrojo.npz y datos/optica_hielo_luz_grupos.npz.
#
# Uso:  python herramientas/generar_optica_hielo.py          (menos de un minuto)

import argparse
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [AQUI, os.path.join(AQUI, "herramientas")]
import fase52_hitran as H  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402
import generar_optica_gotas as GO  # noqa: E402

T_NODOS = np.array([180.0, 200.0, 220.0, 240.0, 273.0])


def infrarrojo(hielo, r_e, T, n=GO.TRAMOS):
    """(3, bandas): beta, omega y g de cada banda con el promedio de T18."""
    sal = []
    for b in H.BANDAS_IR:
        nu = O.puntos_banda(*b, n)
        be, w, g = hielo.propiedades(nu, r_e)
        s = O.planck_nu(nu, T)
        sal.append((s @ be / s.sum(), s @ (be * w) / (s @ be), s @ (be * w * g) / (s @ (be * w))))
    return np.array(sal).T


def main():
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="Tablas de la optica del hielo de las nubes (Fase 5.2)")
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0"))
    ap.add_argument("--luz", default=os.path.join(datos, "luz"))
    a = ap.parse_args()
    hielo = O.Hielo()
    ir = np.array([[infrarrojo(hielo, r, T) for T in T_NODOS] for r in hielo.r_e]).transpose(2, 3, 0, 1)
    np.savez_compressed(os.path.join(AQUI, "datos", "optica_hielo_infrarrojo.npz"), beta_m2_kg=ir[0], omega=ir[1], g=ir[2],
                        r_e_um=hielo.r_e, T_K=T_NODOS, bandas=np.array(H.BANDAS_IR, float))
    with np.load(os.path.join(a.tablas, "luz", "mapas_luz.npz")) as m:
        bandas, fr = m["bandas"].astype(float), m["fraccion_estrella"]
    out = np.zeros((3, len(bandas), len(hielo.r_e), 2, fr.shape[1], O.N_SUB), dtype=np.float32)
    for ib, b in enumerate(bandas):
        W = GO.luz_tramo_grupo(a.tablas, a.luz, ib, b, fr.shape[1])
        assert np.allclose(W.sum(0) / W.sum(), fr[ib], atol=1e-9), "los mapas no son los de las tablas"
        nu = O.puntos_banda(*b, GO.TRAMOS)
        for ir_, r in enumerate(hielo.r_e):
            out[:, ib, ir_] = O.promedio_grupos(*hielo.propiedades(nu, r), W)[:, None]
    np.savez_compressed(os.path.join(AQUI, "datos", "optica_hielo_luz_grupos.npz"), beta_m2_kg=out[0], coalbedo=out[1], g=out[2],
                        r_e_um=hielo.r_e, T_K=T_NODOS[[0, -1]], bandas=bandas, fraccion_estrella=fr)
    print("Escritas datos/optica_hielo_infrarrojo.npz y datos/optica_hielo_luz_grupos.npz")


if __name__ == "__main__":
    main()
