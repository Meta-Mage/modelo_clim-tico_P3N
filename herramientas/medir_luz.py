# medir_luz.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7, T25): MIDE en el PC el error de las tablas de la luz
# (herramientas/generar_tablas_k.py --luz) frente al calculo linea a linea, con las lineas de HITRAN de verdad.
# No forma parte del modelo.
#
# Que compara: la luz DIRECTA que llega al suelo (sin dispersion ni nubes, suelo negro), banda a banda, en las tres
# columnas de prueba (fase52_referencia.COLUMNAS: ref 288 K, tropical 300 K, polar 255 K; 30 capas) y con el sol a
# varias alturas (mu0 = 1, 0,5 y 0,25 por defecto):
#   - linea a linea: Σ S(nu) e^(-tau_columna(nu)/mu0) / Σ S(nu), con S el espectro de S3N, en la misma rejilla y con
#     los mismos datos que las tablas (lineas, continuo MT_CKD, ozono de Serdyuchenko);
#   - con las tablas: Σ_grupos f_grupo e^(-tau_grupo/mu0) (fase52_luz_tablas.TablasLuz.opticas sin Rayleigh).
# La absorcion de los gases es lo unico que cambia entre los dos: mide el error del mapa, del promedio y de la
# interpolacion en las tablas (no el de los dos flujos, que es aparte).
#
# Uso (en la carpeta de M3N, con el venv activado; despues de generar_tablas_k.py --luz):
#     python herramientas/medir_luz.py                    # todas las bandas
#     python herramientas/medir_luz.py --bandas 7 9 --hilos 2
# Calculo largo (como los mapas de la luz): se puede cortar y relanzar (guarda cada banda y columna en medidas_luz/).
# Al final escribe un resumen: pasale a Claude lo que sale en la terminal.

import argparse
import json
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

MU0 = (1.0, 0.5, 0.25)


def linea_a_linea(args):
    """Transmision directa de la banda ib en la columna 'nombre' para cada mu0 (se guarda en un .json)."""
    hitran, datos_luz, carpeta, ib, nombre, gases, mu0s = args
    fichero = os.path.join(carpeta, f"lbl_b{ib:02d}_{nombre}.json")
    if os.path.exists(fichero):
        return fichero, 0.0
    import fase52_hitran as H
    import fase52_mapa as MP
    import fase52_referencia as R
    import generar_tablas_k as G
    t0 = time.time()
    banda = H.BANDAS_LUZ[ib]
    peso_fn, k_o3, k_cia = G._datos_luz(datos_luz)
    datos = {}
    for g in gases:
        if g == "CIA":
            continue
        datos[g] = G._lineas_banda(hitran, g, banda)
        G._LINEAS.clear()
    extra = {}
    if "O3" in gases:
        extra["O3"] = k_o3
    if "CIA" in gases and k_cia is not None:
        extra["CIA"] = k_cia
    col = R.columna(30, Ts=R.COLUMNAS[nombre])
    nu, dnu = R.rejilla_comun(datos, banda, col)
    mt = G._mtckd(hitran)
    num = np.zeros(len(mu0s))
    den = 0.0
    for i0 in range(0, len(nu), G.TROZO):
        sl = slice(i0, min(i0 + G.TROZO, len(nu)))
        a, b = nu[sl][0] - dnu[sl][0], nu[sl][-1] + dnu[sl][-1]
        tau = np.zeros(sl.stop - sl.start)
        for g, par in datos.items():
            for t in R.espesores({g: MP._lineas_cerca(par, a, b)}, nu[sl], col, mt).values():
                tau += t.sum(axis=0)
        for g, fn in extra.items():
            u = col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"]
            for c in range(len(u)):
                tau += np.maximum(fn(nu[sl], col["Tm"][c], col["pm"][c]), 0.0) * u[c]
        w = peso_fn(nu[sl]) * dnu[sl]
        den += float(w.sum())
        for k, m in enumerate(mu0s):
            num[k] += float((w * np.exp(-tau / m)).sum())
    res = {"banda": list(banda), "columna": nombre, "mu0": list(mu0s), "transmision": list(num / den),
           "puntos": int(len(nu))}
    with open(fichero + ".tmp", "w") as f:
        json.dump(res, f)
    os.replace(fichero + ".tmp", fichero)
    return fichero, time.time() - t0


def con_tablas(TL, ib, nombre, mu0s):
    """Transmision directa de la banda con las tablas (sin Rayleigh) en la columna de 30 capas."""
    import fase52_referencia as R
    col = R.columna(30, Ts=R.COLUMNAS[nombre])
    u = {g: (col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"]) for g in TL.tablas}
    tau, _, _ = TL.opticas(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], rayleigh=False)
    j = TL.bandas.index(tuple(float(x) for x in ib))
    t = tau[j].sum(axis=1)
    return [float((TL.fraccion_estrella[j] * np.exp(-t / m)).sum()) for m in mu0s]


def main():
    import multiprocessing as mp
    import fase52_hitran as H
    import fase52_luz_tablas as LT
    import parametros as P
    ap = argparse.ArgumentParser(description="Error de las tablas de la luz de M3N frente al linea a linea")
    ap.add_argument("--hitran", default=os.path.expanduser("~/Documentos/B3N/datos/hitran"))
    ap.add_argument("--tablas", default=os.path.expanduser("~/Documentos/B3N/datos/tablas_k_4.5.0/luz"))
    ap.add_argument("--datos-luz", default=os.path.expanduser("~/Documentos/B3N/datos/luz"))
    ap.add_argument("--bandas", type=int, nargs="+", default=None)
    ap.add_argument("--columnas", nargs="+", default=["ref", "tropical", "polar"])
    ap.add_argument("--hilos", type=int, default=max(1, min(3, (os.cpu_count() or 2) - 1)))
    a = ap.parse_args()
    TL = LT.TablasLuz(a.tablas)
    gases = sorted(TL.tablas)
    bandas = a.bandas if a.bandas is not None else [H.BANDAS_LUZ.index(tuple(int(x) for x in b)) for b in TL.bandas]
    carpeta = os.path.join(os.path.dirname(a.tablas.rstrip("/")), "medidas_luz")
    os.makedirs(carpeta, exist_ok=True)
    trabajo = [(a.hitran, a.datos_luz, carpeta, ib, c, gases, MU0) for ib in bandas for c in a.columnas]
    t0 = time.time()
    # como los mapas: mucha memoria por proceso, como mucho 3 a la vez
    with mp.get_context("spawn").Pool(max(1, min(a.hilos, 3, len(trabajo)))) as pool:
        for n, (f, dt) in enumerate(pool.imap_unordered(linea_a_linea, trabajo), 1):
            print(f"\r{n}/{len(trabajo)} | {(time.time() - t0) / 60:6.1f} min ", end="", flush=True)
    print()
    S0 = P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    print(f"Luz directa al suelo (sin dispersion): tablas - linea a linea. En fraccion de la luz de la banda y en W/m2 "
          f"con S0 = {S0:.1f} W/m2 por mu0 (por la fraccion de la estrella en la banda).")
    peor = 0.0
    for ib in bandas:
        b = H.BANDAS_LUZ[ib]
        jb = TL.bandas.index(tuple(float(x) for x in b))
        fb = float(TL.fraccion_banda[jb])
        for c in a.columnas:
            with open(os.path.join(carpeta, f"lbl_b{ib:02d}_{c}.json")) as f:
                r = json.load(f)
            tab = con_tablas(TL, b, c, MU0)
            partes = []
            for m, x, y in zip(MU0, r["transmision"], tab):
                w = (y - x) * fb * S0 * m
                peor = max(peor, abs(w))
                partes.append(f"mu0 {m:4.2f}: {x:.4f} -> {y - x:+.4f} ({w:+6.2f} W/m2)")
            print(f"  {b[0]:6d}-{b[1]:6d} {c:8s} | " + " | ".join(partes))
    print(f"Peor diferencia: {peor:.2f} W/m2. Pasale a Claude lo que ha salido en la terminal.")


if __name__ == "__main__":
    main()
