# validar_optica_gotas_grupos.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7, D): comprueba datos/optica_gotas_luz_grupos.npz (las
# gotas en cada grupo de las tablas de la luz y sus partes) en una columna con gases y una nube a ~850 hPa: la luz que
# sube arriba y la que absorbe la nube, con lo interpolado frente a lo calculado de verdad, a mitad de camino entre los
# nodos de radio y de temperatura, y en los nodos con otros radios de gota (convergencia). Limite: 0,1 % de la luz que
# llega, el de la tabla por banda. La comparacion linea a linea la hace medir_dispersion_luz.py.
#
# Uso:  python herramientas/validar_optica_gotas_grupos.py [--hilos N]        (~1-2 min)

import argparse
import multiprocessing as mp
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [AQUI, os.path.join(AQUI, "herramientas")]
import fase52_luz_tablas as LT  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402
import generar_optica_gotas as GO  # noqa: E402
import medir_dispersion_luz as D  # noqa: E402

LWP, LIMITE = (0.010, 0.050, 0.100, 0.300), 0.1


def tramos(args):
    ib, banda, r_e, T, B, S, fase = args
    x = np.linspace(*banda, GO.TRAMOS + 1)
    return (ib, r_e, T), np.array([O.optica_banda_luz(p, q, r_e, T, B, S, n_nu=1, n_radios=1000, fase=(fase + i * O.AUREA) % 1.0)
                                   for i, (p, q) in enumerate(zip(x[:-1], x[1:]))])


def main():
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="Comprueba la tabla de las gotas por grupo (Fase 5.2)")
    ap.add_argument("--hilos", type=int, default=10)
    ap.add_argument("--luz", default=os.path.join(datos, "luz"))
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0"))
    a = ap.parse_args()
    tab = O.TablaGotas(os.path.join(AQUI, "datos", "optica_gotas_luz_grupos.npz"))
    TL = LT.TablasLuz(os.path.join(a.tablas, "luz"))
    n_g = TL.pesos.shape[1]
    assert np.array_equal(tab.fraccion_estrella, TL.fraccion_estrella), "la tabla de gotas es de otras tablas k"
    with np.load(os.path.join(a.luz, "espectro_s3n.npz")) as e:
        B, S = e["nu_bordes"], e["S"]
    rm, Tm = np.sqrt(tab.r_e[1:] * tab.r_e[:-1]), 0.5 * (tab.T[1:] + tab.T[:-1])
    casos = [("nodo", r, 273.0, 0.5) for r in (4.0, 10.0, 40.0)] + [("rejilla", r, 273.0, 0.0) for r in rm]
    casos += [("rejilla", r, T, 0.0) for r in (4.0, 10.0, 25.0) for T in Tm]
    L = [(ib, b, r, T, B, S, f) for _, r, T, f in casos for ib, b in enumerate(tab.bandas)]
    L.sort(key=lambda t: -t[1][1] * t[2])
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        it = pool.imap_unordered(tramos, L)
        W = [GO.luz_tramo_grupo(a.tablas, a.luz, ib, b, n_g) for ib, b in enumerate(tab.bandas)]
        R = {k: O.promedio_grupos(*v.T, W[k[0]]) for k, v in it}
    col = D.ML.columnas()["ref"]
    c = D.capa_nube(col, 850.0)
    u = {g: col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"] for g in TL.tablas}

    def luz(p):
        """(LWP, mu0, [sube arriba, absorbe la nube])."""
        out = np.zeros((len(LWP), len(D.ML.MU0), 2))
        for i, w in enumerate(LWP):
            nubes = np.zeros((3,) + p[0].shape + (len(col["pm"]),))
            nubes[..., c] = p[0] * w, p[1], p[2]
            for j, m in enumerate(D.ML.MU0):
                r = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], m, 0.2, nubes)
                out[i, j] = r["R"], r["A_capas"][c]
        return out
    peor = {"nodo": 0.0, "rejilla": 0.0}
    print("Error, en % de la luz que llega (el peor de 10, 50, 100 y 300 g/m2 y mu0 = 1, 0,5 y 0,25)")
    for clase, r, T, _ in casos:
        v = np.array([R[ib, r, T] for ib in range(len(tab.bandas))]).swapaxes(0, 1).copy()
        v[1] = 1.0 - v[1]
        x = 100 * np.abs(luz(tab.propiedades(r, T)) - luz(v)).max(axis=(0, 1))
        peor[clase] = max(peor[clase], x.max())
        print(f"   {clase:8s} r_e = {r:5.2f} µm, T = {T:5.1f} K:  sube {x[0]:.3f}   absorbe la nube {x[1]:.3f}")
    for clase, x in peor.items():
        print(f"PEOR, {clase}: {x:.3f} % (limite {LIMITE} %): {'CUMPLE' if x < LIMITE else 'NO CUMPLE'}")


if __name__ == "__main__":
    main()
