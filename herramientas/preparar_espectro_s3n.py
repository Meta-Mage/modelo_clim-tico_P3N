# preparar_espectro_s3n.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): prepara, UNA vez y en el PC de Carlos, EL ESPECTRO
# DE S3N a partir de los modelos PHOENIX que descarga herramientas/descargar_luz.py. No forma parte del modelo: lo usan
# las tablas de la luz (herramientas/generar_tablas_k.py --luz) para pesar los promedios y repartir la luz entre los
# grupos.
#
# Uso (con el venv de M3N activado):
#     python herramientas/preparar_espectro_s3n.py              # con ~/Documentos/B3N/datos/luz
#     python herramientas/preparar_espectro_s3n.py --carpeta OTRA --T 5420
#     python herramientas/preparar_espectro_s3n.py --sol           # 3.25.0: el Sol (5772 K) para el modo Tierra,
#                                                                   # en espectro_sol.npz
#
# Que hace:
#   1. comprueba que los archivos son los descargados el 13/10/2026 (huellas de descargar_luz.HUELLAS);
#   2. interpola el logaritmo del flujo de PHOENIX (log g = 4,5, [Fe/H] = -0,5) en la temperatura de S3N
#      (parametros.S3N_TEMPERATURA, ~5420 K, entre los modelos de 5400 y 5500 K): fase52_luz.espectro_phoenix;
#   3. lo pasa a tramos de 1 cm^-1 de 500 a 50 000 cm^-1 (0,2-20 µm): fraccion del flujo total de la estrella por
#      cm^-1 (mas alla de 5,5 µm, cola de cuerpo negro a la temperatura de S3N: fase52_luz.integral_acumulada);
#   4. reparte la luz entre las 14 bandas de la luz de M3N (fase52_hitran.BANDAS_LUZ) y dice cuanta queda fuera;
#   5. resume los archivos del ozono y de las colisiones (para decidir que hacer si hay tramos solapados).
# Escribe espectro_s3n.npz en la misma carpeta y saca un resumen: pasale a Claude lo que sale en la terminal.

import argparse
import hashlib
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

PASO = 1.0                       # cm^-1
NU_MIN, NU_MAX = 500.0, 50000.0  # cm^-1
TEFF_MODELOS = (5300, 5400, 5500)
TEFF_SOL = (5700, 5800)
T_SOL = 5772.0         # K, temperatura efectiva nominal del Sol (resolucion B3 de la UAI de 2015)


def sha256(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def calcular(carpeta, T, comprobar=True, sol=False):
    """El espectro y las fracciones (dict con todo lo que se guarda). sol: con los modelos del Sol (modo Tierra)."""
    import descargar_luz as DL
    import fase52_hitran as H
    import fase52_luz as L
    lista, teffs = (DL.MODELOS_SOL, TEFF_SOL) if sol else (DL.MODELOS, TEFF_MODELOS)
    nombres = ["WAVE_PHOENIX-ACES-AGSS-COND-2011.fits"] + lista
    huellas = {}
    for n in nombres:
        ruta = os.path.join(carpeta, n)
        if not os.path.exists(ruta):
            sys.exit(f"Falta {n}: lanza antes herramientas/descargar_luz.py")
        huellas[n] = sha256(ruta)
        if comprobar and n in DL.HUELLAS and huellas[n] != DL.HUELLAS[n]:
            sys.exit(f"{n} no es el descargado el 13/10/2026 (huella distinta): avisa a Claude antes de seguir")
    modelos = {t: os.path.join(carpeta, m) for t, m in zip(teffs, lista)}
    lam, flujo = L.espectro_phoenix(os.path.join(carpeta, nombres[0]), modelos, T)
    bordes = np.arange(NU_MIN, NU_MAX + PASO / 2, PASO)
    S = L.espectro_numero_de_onda(lam, flujo, bordes, T)
    fr_luz, cubierta = L.fracciones_bandas(lam, flujo, H.BANDAS_LUZ, T)
    I, total = L.integral_acumulada(lam, flujo, T)

    def entre(l1, l2):                       # fraccion entre dos longitudes de onda (µm)
        return float((I(l2) - I(l1)) / total)
    return {"nu_bordes": bordes, "S": S, "T": float(T), "bandas_luz": np.array(H.BANDAS_LUZ, float),
            "fraccion_bandas_luz": fr_luz,
            # las bandas de la luz de RRTMG cubren 820-50000 cm^-1 (0,2-12,2 µm); la 14 (820-2600) se solapa con el
            # infrarrojo a proposito (es la luz de la estrella en esas longitudes de onda)
            "fuera_por_arriba": entre(0.0, 0.2), "por_debajo_de_213nm": entre(0.0, 0.213),
            "fuera_por_abajo": 1.0 - entre(0.0, 1e4 / 820.0),
            "ultravioleta_menos_400nm": entre(0.0, 0.4), "visible_400_700nm": entre(0.4, 0.7),
            "lam_max_modelo_um": float(np.max(lam)), "lam_min_modelo_um": float(np.min(lam)),
            "huellas": np.array([f"{n} {h}" for n, h in huellas.items()])}


def resumen_otros(carpeta):
    """Texto: el ozono (forma de la tabla) y los tramos de cada archivo de colisiones."""
    import fase52_luz as L
    lineas = []
    ruta = os.path.join(carpeta, "serdyuchenkogorshelev5digits.dat")
    if os.path.exists(ruta):
        l, Ts, s = L.leer_serdyuchenko(ruta)
        lineas.append(f"Ozono: {len(l)} longitudes de onda de {l.min():.2f} a {l.max():.2f} nm; temperaturas "
                      f"{Ts.min():.0f}-{Ts.max():.0f} K; seccion maxima {np.nanmax(s):.3e} cm^2 a "
                      f"{l[np.nanargmax(s[0])]:.2f} nm (293 K)")
    for f in ("N2-N2_2021.cia", "O2-O2_2024.cia", "O2-N2_2024.cia"):
        ruta = os.path.join(carpeta, f)
        if not os.path.exists(ruta):
            continue
        bl = L.leer_cia(ruta)
        lineas.append(f"{f}: {len(bl)} bloques")
        tramos = L.resumen_cia(bl)
        for par, a, b, Ts in tramos:
            lineas.append(f"  {par:6s} {a:9.3f}-{b:9.3f} cm^-1 | {len(Ts):2d} temperaturas: {Ts[0]:.1f}-{Ts[-1]:.1f} K")
        orden = sorted((a, b) for _, a, b, _ in tramos)
        sol = [(x, y) for x, y in zip(orden[:-1], orden[1:]) if y[0] < x[1]]
        lineas.append(f"  tramos solapados: {len(sol)}" + (f" (p. ej. {sol[0][0]} y {sol[0][1]})" if sol else ""))
    return "\n".join(lineas)


def main():
    import parametros as P
    ap = argparse.ArgumentParser(description="Espectro de S3N para las tablas de la luz de M3N (Fase 5.2)")
    ap.add_argument("--carpeta", default=os.path.expanduser(os.path.join("~", "Documentos", "B3N", "datos", "luz")))
    ap.add_argument("--T", type=float, default=None, help="por defecto, la de S3N (o la del Sol con --sol)")
    ap.add_argument("--sol", action="store_true", help="el Sol para el modo Tierra (espectro_sol.npz)")
    a = ap.parse_args()
    T = a.T if a.T is not None else (T_SOL if a.sol else float(P.S3N_TEMPERATURA))
    r = calcular(a.carpeta, T, sol=a.sol)
    destino = os.path.join(a.carpeta, "espectro_sol.npz" if a.sol else "espectro_s3n.npz")
    np.savez_compressed(destino + ".tmp.npz", **r)
    os.replace(destino + ".tmp.npz", destino)
    print("Huellas (sha256) de los modelos usados:", *[f"  {h}" for h in r["huellas"]], sep="\n")
    print(f"{'Sol' if a.sol else 'S3N'}: {r['T']:.1f} K (modelo de {r['lam_min_modelo_um']:.3f} a {r['lam_max_modelo_um']:.3f} µm)")
    print("Fraccion de la luz de la estrella en cada banda de la luz (cm^-1):")
    for (b1, b2), f in zip(r["bandas_luz"], r["fraccion_bandas_luz"]):
        print(f"  {b1:7.0f}-{b2:7.0f}: {f:.5f}")
    print(f"  suma: {r['fraccion_bandas_luz'].sum():.5f} | por encima de 50 000 cm^-1 (< 0,2 µm): "
          f"{r['fuera_por_arriba']:.2e} | por debajo de 820 cm^-1 (> 12,2 µm): {r['fuera_por_abajo']:.2e}")
    print(f"  < 213 nm (sin datos del ozono): {r['por_debajo_de_213nm']:.2e} | < 400 nm: "
          f"{r['ultravioleta_menos_400nm']:.4f} | 400-700 nm: {r['visible_400_700nm']:.4f}")
    print(resumen_otros(a.carpeta))
    print(f"\nGuardado en {destino}. Pasale a Claude lo que ha salido en la terminal.")


if __name__ == "__main__":
    main()
