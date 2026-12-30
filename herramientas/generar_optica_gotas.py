# generar_optica_gotas.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7, T18): calcula la TABLA de las propiedades opticas
# de las gotas de agua de las nubes en las 16 bandas del INFRARROJO (fase52_optica_nubes: Mie propio, indices de T17,
# promedio de banda pesado con Planck a la temperatura de la nube). No depende de ningun dato descargado: se calculo en
# el entorno de la IA y el resultado esta en el repositorio (datos/optica_gotas_infrarrojo.npz); este programa queda
# para repetirlo.
# Con --luz (4.7.0), las 14 bandas de la LUZ, pesadas con el espectro de S3N (~/Documentos/B3N/datos/luz/espectro_s3n.npz):
# datos/optica_gotas_luz.npz. Usa optica_banda_luz, con los puntos por banda de puntos_luz.
# Con --luz --grupos (4.7.0), lo mismo en cada grupo de las tablas de la luz y sus partes (promedio_grupos), con los mapas de
# esas tablas: datos/optica_gotas_luz_grupos.npz. Solo vale para esas tablas (guarda su reparto de la luz para comprobarlo).
#
# Uso:  python herramientas/generar_optica_gotas.py [--hilos N]           (~30 min con 1 hilo)
#      python herramientas/generar_optica_gotas.py --luz --hilos 11   (~10 min)
#      python herramientas/generar_optica_gotas.py --luz --grupos --hilos 10   (unos minutos)
#
# Rejilla: radio efectivo 2, 3, 4, 6, 8, 10, 12, 15, 20, 25, 30 y 40 µm (varianza efectiva 0,1, la de
# fase52_optica_nubes); temperatura 240, 253, 263, 273 y 298 K (los nodos de T17). 20 numeros de onda por banda
# (medido: con 40 cambia < 0,01 %) y 400 radios por poblacion (con 200 u 800, igual en la quinta cifra).

import argparse
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)

R_E = np.array([2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0])
R_E_LUZ = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0])    # 4.7.0
T_NODOS = np.array([240.0, 253.0, 263.0, 273.0, 298.0])
SALIDA = os.path.join(AQUI, "datos", "optica_gotas_infrarrojo.npz")


def casilla(args):
    import fase52_optica_nubes as O
    ib, a, b, ir, it = args
    return ib, ir, it, O.optica_banda_agua(a, b, float(R_E[ir]), float(T_NODOS[it]), n_nu=20, n_radios=400)


def casilla_luz(args):
    import fase52_optica_nubes as O
    ib, a, b, ir, it, nu_bordes, S = args
    return ib, ir, it, O.optica_banda_luz(a, b, float(R_E_LUZ[ir]), float(T_NODOS[it]), nu_bordes, S)


def sin_temperatura(x, y):
    """Si el indice no cambia entre las temperaturas de la tabla (T17), la banda se calcula una sola vez."""
    import fase52_indices as I
    lam = 1e4 / np.linspace(x, y, 2001)
    m = np.array([I.indice_agua(lam, T) for T in T_NODOS])
    return bool(np.all(np.abs(m - m[0]) <= 1e-12 * np.abs(m[0])))


def tabla_luz(a):
    import hashlib

    import fase52_hitran as H
    with open(a.espectro, "rb") as f:
        huella = hashlib.sha256(f.read()).hexdigest()
    with np.load(a.espectro) as e:
        B, S, T_estrella = e["nu_bordes"], e["S"], float(e["T"])
    bandas = [(float(x), float(y)) for x, y in H.BANDAS_LUZ]
    sin_T = [sin_temperatura(x, y) for x, y in bandas]
    tareas = [(ib, x, y, ir, it, B, S) for ib, (x, y) in enumerate(bandas) for ir in range(len(R_E_LUZ))
              for it in range(1 if sin_T[ib] else len(T_NODOS))]
    tareas.sort(key=lambda t: -t[2] * R_E_LUZ[t[3]] * (64 if t[1] >= 16000 else 16 if t[1] >= 12850 else 4 if t[1] >= 8050 else 1))   # largas primero
    out = np.zeros((3, len(bandas), len(R_E_LUZ), len(T_NODOS)))
    t0 = time.time()
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        for ib, ir, it, v in pool.imap_unordered(casilla_luz, tareas):
            out[:, ib, ir, slice(None) if sin_T[ib] else it] = np.array(v)[:, None] if sin_T[ib] else v
    destino = a.salida or SALIDA.replace("infrarrojo", "luz")
    with open(destino, "wb") as f:
        np.savez_compressed(f, beta_m2_kg=out[0], omega=out[1], g=out[2], r_e_um=R_E_LUZ, T_K=T_NODOS,
                            bandas=np.array(bandas), v_e=np.array(0.1), T_estrella=np.array(T_estrella),
                            huella_espectro=np.array(huella))
    print(f"Escrito {destino} en {(time.time() - t0) / 60:.1f} min")


TRAMOS = 160                 # por banda, los de medir_dispersion_luz


def casilla_tramos(args):
    """(tramos, 3): las gotas en cada tramo de la banda, sin promediar."""
    import fase52_optica_nubes as O
    ib, a, b, ir, it, nu_bordes, S, fase = args
    x = np.linspace(a, b, TRAMOS + 1)
    return ib, ir, it, np.array([O.optica_banda_luz(p, q, float(R_E_LUZ[ir]), float(T_NODOS[it]), nu_bordes, S, n_nu=1,
                                                    n_radios=1000, fase=(fase + i * O.AUREA) % 1.0)
                                 for i, (p, q) in enumerate(zip(x[:-1], x[1:]))])


def luz_tramo_grupo(tablas, luz_dir, ib, banda, n_g):
    """(tramos, grupos): luz de la estrella de cada tramo de la banda en cada grupo del mapa de las tablas."""
    sys.path.insert(0, os.path.join(AQUI, "herramientas"))
    import generar_tablas_k as G
    m, (a, b) = G.cargar_mapa(tablas, ib, luz=True), banda
    j = np.clip(((m["nu"] - a) / (b - a) * TRAMOS).astype(int), 0, TRAMOS - 1)
    return np.bincount(j * n_g + m["grupo"], weights=G._datos_luz(luz_dir)[0](m["nu"]) * m["dnu"],
                       minlength=TRAMOS * n_g).reshape(TRAMOS, n_g)


def tabla_grupos(a):
    import multiprocessing as mp

    import fase52_optica_nubes as O
    t0 = time.time()
    with np.load(a.espectro) as e:
        B, S = e["nu_bordes"], e["S"]
    with np.load(os.path.join(a.tablas, "luz", "mapas_luz.npz")) as m:
        bandas, fr = [tuple(map(float, b)) for b in m["bandas"]], m["fraccion_estrella"]
    n_g = fr.shape[1]
    sin_T = [sin_temperatura(x, y) for x, y in bandas]
    tareas = [(ib, x, y, ir, it, B, S, a.fase) for ib, (x, y) in enumerate(bandas) for ir in range(len(R_E_LUZ))
              for it in range(1 if sin_T[ib] else len(T_NODOS))]
    tareas.sort(key=lambda t: -t[2] * R_E_LUZ[t[3]])
    out = np.zeros((3, len(bandas), len(R_E_LUZ), len(T_NODOS), n_g, O.N_SUB), dtype=np.float32)
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        gotas = pool.imap_unordered(casilla_tramos, tareas)
        W = [luz_tramo_grupo(a.tablas, os.path.dirname(a.espectro), ib, b, n_g) for ib, b in enumerate(bandas)]
        for ib, w in enumerate(W):
            assert np.allclose(w.sum(0) / w.sum(), fr[ib], atol=1e-9), "los mapas no son los de las tablas"
        for ib, ir, it, v in gotas:
            r = O.promedio_grupos(*v.T, W[ib])
            out[:, ib, ir, slice(None) if sin_T[ib] else it] = r[:, None] if sin_T[ib] else r
    destino = a.salida or SALIDA.replace("infrarrojo", "luz_grupos")
    with open(destino, "wb") as f:
        np.savez_compressed(f, beta_m2_kg=out[0], coalbedo=out[1], g=out[2], r_e_um=R_E_LUZ, T_K=T_NODOS,
                            bandas=np.array(bandas), v_e=np.array(0.1), fraccion_estrella=fr)
    print(f"Escrito {destino} en {(time.time() - t0) / 60:.1f} min")


def main():
    import fase52_hitran as H
    ap = argparse.ArgumentParser(description="Tabla de la optica de las gotas en el infrarrojo (Fase 5.2)")
    ap.add_argument("--hilos", type=int, default=1)
    ap.add_argument("--salida", default=None)
    ap.add_argument("--luz", action="store_true", help="las bandas de la luz, con el espectro de S3N")
    ap.add_argument("--espectro", default=os.path.expanduser("~/Documentos/B3N/datos/luz/espectro_s3n.npz"))
    ap.add_argument("--grupos", action="store_true", help="con --luz: en cada grupo de las tablas de la luz y sus partes")
    ap.add_argument("--tablas", default=os.path.expanduser("~/Documentos/B3N/datos/tablas_k_4.5.0"))
    ap.add_argument("--fase", type=float, default=0.0, help="con --grupos: otros radios, para medir la convergencia")
    a = ap.parse_args()
    if a.luz and a.grupos:
        return tabla_grupos(a)
    if a.luz:
        return tabla_luz(a)
    a.salida = a.salida or SALIDA
    bandas = list(H.BANDAS_IR)
    tareas = [(ib, ba, bb, ir, it) for ib, (ba, bb) in enumerate(bandas) for ir in range(len(R_E))
              for it in range(len(T_NODOS))]
    out = np.zeros((3, len(bandas), len(R_E), len(T_NODOS)))
    t0 = time.time()
    if a.hilos > 1:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(a.hilos) as pool:
            res = list(pool.imap_unordered(casilla, tareas))
    else:
        res = [casilla(t) for t in tareas]
    for ib, ir, it, v in res:
        out[:, ib, ir, it] = v
    os.makedirs(os.path.dirname(a.salida), exist_ok=True)
    with open(a.salida, "wb") as f:
        np.savez_compressed(f, beta_m2_kg=out[0], omega=out[1], g=out[2], r_e_um=R_E, T_K=T_NODOS,
                            bandas=np.array(bandas, float), v_e=np.array(0.1))
    print(f"Escrito {a.salida} en {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
