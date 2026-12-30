# validar_optica_gotas_luz.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): comprueba datos/optica_gotas_luz.npz (la tabla de
# las gotas de nube en las 14 bandas de la luz) con los criterios fijados el 30/12/2026 antes de medir:
#   1. convergencia: cada valor frente a otro calculo con los radios escalonados de otra forma (y, por tanto, otras gotas);
#   2. rejilla: a mitad de camino entre los nodos de radio y de temperatura, la luz reflejada y absorbida por una nube
#      sola (sin gases ni suelo) con lo interpolado frente a lo calculado de verdad;
#   3. T18: la misma nube con el promedio de banda frente al calculo numero de onda a numero de onda (solo se mide).
#
# Uso:  python herramientas/validar_optica_gotas_luz.py [--hilos N]        (~1-2 min)

import argparse
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
import fase52_onda_corta as OC  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402

LWP = (0.010, 0.050, 0.100, 0.300)      # kg/m^2
MU0 = (1.0, 0.5, 0.25)


def nube(beta, omega, g):
    """(R, A) de la nube sola para cada LWP y mu0: (2, 4, 3)."""
    r = [[OC.capa(beta * w, omega, g, m) for m in MU0] for w in LWP]
    return np.array([[[x[c] for x in fila] for fila in r] for c in ("R", "A_capa")])


def tarea(t):
    clase, ib, banda, re, T, B, S = t
    if clase == "fase":
        return t[:5], O.optica_banda_luz(*banda, re, T, B, S, fase=0.5)
    if clase == "nodo":                 # en flujos, el ruido de 1 - omega en el visible (~1e-7) no cuenta
        return t[:5], O.optica_banda_luz(*banda, re, T, B, S, n_nu=160, n_radios=520)
    n = 160                             # espectral: cada tramo, con su propia nube
    bordes = np.linspace(*banda, n + 1)
    acum = np.concatenate([[0.0], np.cumsum(S * np.diff(B))])
    w = np.diff(np.interp(bordes, B, acum))
    flujos = [nube(*O.optica_banda_luz(a, b, re, T, B, S, n_nu=1, n_radios=1000)) for a, b in zip(bordes[:-1], bordes[1:])]
    return t[:5], np.tensordot(w / w.sum(), np.array(flujos), 1)


def main():
    import multiprocessing as mp
    ap = argparse.ArgumentParser(description="Comprueba la tabla de las gotas en la luz (Fase 5.2)")
    ap.add_argument("--hilos", type=int, default=10)
    ap.add_argument("--espectro", default=os.path.expanduser("~/Documentos/B3N/datos/luz/espectro_s3n.npz"))
    a = ap.parse_args()
    tab = O.TablaGotas(os.path.join(AQUI, "datos", "optica_gotas_luz.npz"))
    with np.load(a.espectro) as e:
        B, S, fr = e["nu_bordes"], e["S"], e["fraccion_bandas_luz"]
    fr = fr / fr.sum()
    rm, Tm = np.sqrt(tab.r_e[1:] * tab.r_e[:-1]), 0.5 * (tab.T[1:] + tab.T[:-1])
    casos = [(r, 273.0) for r in rm] + [(r, T) for r in (4.0, 10.0, 25.0) for T in Tm]
    L = [("fase", ib, b, r, 273.0, B, S) for ib, b in enumerate(tab.bandas) for r in (4.0, 10.0, 40.0)]
    L += [("nodo", ib, b, r, T, B, S) for ib, b in enumerate(tab.bandas) for r, T in casos]
    L += [("espectral", ib, b, r, 273.0, B, S) for ib, b in enumerate(tab.bandas) for r in (4.0, 10.0, 25.0)]
    coste = {"fase": lambda b: np.prod(O.puntos_luz(b)), "nodo": lambda b: 83200, "espectral": lambda b: 160000}
    L.sort(key=lambda t: -coste[t[0]](t[2]) * t[2][1] * t[3])
    t0 = time.time()
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        R = {(k[0], k[1], k[3], k[4]): v for k, v in pool.imap_unordered(tarea, L)}

    print("1. Convergencia: la tabla frente a otros radios (peor de r_e = 4, 10 y 40 µm)")
    print("   banda (cm-1)      beta (rel)   1-omega (rel)   g (abs)")
    peor = np.zeros(3)
    for ib, b in enumerate(tab.bandas):
        d = np.zeros(3)
        for r in (4.0, 10.0, 40.0):
            be, w, g = (x[ib] for x in tab.propiedades(r, 273.0))
            v = R["fase", ib, r, 273.0]
            d = np.maximum(d, [abs(be / v[0] - 1), abs((1 - w) / (1 - v[1]) - 1), abs(g - v[2])])
        peor = np.maximum(peor, d)
        print(f"   {b[0]:6.0f}-{b[1]:6.0f}    {d[0]:.1e}      {d[1]:.1e}         {d[2]:.1e}")
    print(f"   PEOR {peor[0]:.1e} (limite 1e-3), {peor[1]:.1e} (1e-2), {peor[2]:.1e} (1e-3):",
          "CUMPLE" if np.all(peor < [1e-3, 1e-2, 1e-3]) else "NO CUMPLE")

    def tabla_nube(r, T):
        return np.array([nube(*(x[ib] for x in tab.propiedades(r, T))) for ib in range(len(tab.bandas))])
    print("2. Rejilla: error de R y de A de la nube, suma de bandas, en % de la luz que llega (peor LWP y mu0)")
    peor = 0.0
    for r, T in casos:
        v = np.array([nube(*R["nodo", ib, r, T]) for ib in range(len(tab.bandas))])
        d = 100 * np.tensordot(fr, tabla_nube(r, T) - v, 1)
        x = np.abs(d).max(axis=(1, 2))
        peor = max(peor, x.max())
        print(f"   r_e = {r:5.2f} µm, T = {T:5.1f} K:  R {x[0]:.3f}   A {x[1]:.3f}")
    print(f"   PEOR {peor:.3f} % (limite 0,1 %):", "CUMPLE" if peor < 0.1 else "NO CUMPLE")

    print("3. T18: promedio de banda menos calculo espectral, suma de bandas, % de la luz que llega (nube sola)")
    for r in (4.0, 10.0, 25.0):
        v = np.array([R["espectral", ib, r, 273.0] for ib in range(len(tab.bandas))])
        t = tabla_nube(r, 273.0)
        d = 100 * np.tensordot(fr, t - v, 1)
        for iw, w in enumerate(LWP):
            print(f"   r_e = {r:4.0f} µm, {1000 * w:3.0f} g/m2:  R " + " ".join(f"{x:+.2f}" for x in d[0, iw])
                  + "   A " + " ".join(f"{x:+.2f}" for x in d[1, iw]) + "   (mu0 = 1, 0,5, 0,25); A espectral "
                  + " ".join(f"{x:.1f}" for x in 100 * np.tensordot(fr, v, 1)[1, iw]))
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
