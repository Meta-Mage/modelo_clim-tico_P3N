# medir_forma_hielo.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): sensibilidad de la radiacion a la FORMA de los cristales de
# hielo. Compara la mezcla rugosa de Baum et al. 2014 (la del modelo) con las columnas hexagonales de Fu, rugosa y lisa,
# que estan en ecRad (carpeta data, Apache 2.0) y NO en este repositorio: hay que bajarlas y dar su carpeta con --fu.
# El radio efectivo es el de la formula del modelo (radio_efectivo_hielo_um). Nube de una capa que cubre todo el cielo.
#
# Uso:  python herramientas/medir_forma_hielo.py --fu CARPETA        (menos de un minuto)

import argparse
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [AQUI, os.path.join(AQUI, "herramientas")]
import fase52_infrarrojo as F  # noqa: E402
import fase52_luz_tablas as LT  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402
import generar_optica_gotas as GO  # noqa: E402
import generar_optica_hielo as GH  # noqa: E402
import medir_dispersion_luz as D  # noqa: E402
import parametros as P  # noqa: E402

FU = {"columna rugosa": "fu-muskatel-rough_ice_scattering.nc", "columna lisa": "fu-muskatel_ice_scattering.nc"}
K_B = 1.380649e-23


def main():
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="Sensibilidad a la forma de los cristales de hielo (Fase 5.2)")
    ap.add_argument("--fu", required=True, help="carpeta con los archivos fu-muskatel de ecRad")
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0"))
    ap.add_argument("--luz", default=os.path.join(datos, "luz"))
    a = ap.parse_args()
    TL, TI, cols = LT.TablasLuz(os.path.join(a.tablas, "luz")), F.TablasInfrarrojo(a.tablas), D.ML.columnas()
    formas = {"mezcla": O.Hielo(), **{k: O.Hielo(os.path.join(a.fu, v)) for k, v in FU.items()}}
    W = [GO.luz_tramo_grupo(a.tablas, a.luz, ib, b, TL.pesos.shape[1]) for ib, b in enumerate(TL.bandas)]
    mu, wm = np.polynomial.legendre.leggauss(4)
    mu, wm = (mu + 1) / 2, wm / 2
    S0 = P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    print("Efecto de la nube arriba (W/m2; luz con media de dia y noche): luz, infrarrojo, neto")
    print("columna   p hPa  T K  hielo g/m3  g/m2  r_e um | " + " | ".join(f"{k:^22s}" for k in formas) + " | neto - mezcla")
    peor = 0.0
    for nc, c in cols.items():
        n = len(c["pm"])
        u = {g: c["vmr"][g] * c["n_aire"] if g in c["vmr"] else c["n_aire"] for g in TL.tablas}

        def arriba(luz=None, ab=np.zeros((16, n)), re=np.zeros((16, n))):
            r = sum(w * 2 * m * TL.flujos(c["pm"], c["Tm"], u, c["vmr"]["H2O"], c["n_aire"], m, 0.2, luz)["R"]
                    for m, w in zip(mu, wm)) * S0 / 4
            return r, TI.flujos(c["pm"], c["Tm"], c["Th"], c["Ts"], u, c["vmr"]["H2O"], tau_nube=ab, retro_nube=re)[0][0]
        r0, i0 = arriba()
        for p in (250.0, 450.0):
            k = D.capa_nube(c, p)
            T = c["Tm"][k]
            dz = c["n_aire"][k] * 1e4 * K_B * T / (c["pm"][k] * 100)        # m; n_aire en moleculas/cm^2 y pm en hPa
            for q in (0.005, 0.02, 0.1):
                r_e, iwp = float(O.radio_efectivo_hielo_um(q, T)), q * dz * 1e-3
                sal = []
                for h in formas.values():
                    luz, ab, re = np.zeros((3, len(TL.bandas), TL.pesos.shape[1], O.N_SUB, n)), np.zeros((16, n)), np.zeros((16, n))
                    for ib, b in enumerate(TL.bandas):
                        luz[:, ib, :, :, k] = O.promedio_grupos(*h.propiedades(O.puntos_banda(*b, GO.TRAMOS), r_e), W[ib])
                    luz[1, ..., k] = 1 - luz[1, ..., k]
                    luz[0] *= iwp
                    be, w, g = GH.infrarrojo(h, r_e, T)
                    ab[:, k], re[:, k] = iwp * be * (1 - w), iwp * be * w * (1 - g) / 2
                    r, i = arriba(luz, ab, re)
                    sal.append((r0 - r, i0 - i))
                neto = [sum(x) for x in sal]
                peor = max(peor, *(abs(x - neto[0]) for x in neto))
                print(f"{nc:9s} {p:5.0f} {T:4.0f} {q:9.3f} {iwp * 1e3:7.1f} {r_e:6.1f}  | " + " | ".join(
                    f"{x[0]:+7.1f}{x[1]:+7.1f}{sum(x):+7.1f} " for x in sal) + " | " + " ".join(f"{x - neto[0]:+5.1f}" for x in neto[1:]))
    print(f"Mayor cambio del neto respecto a la mezcla: {peor:.1f} W/m2")


if __name__ == "__main__":
    main()
