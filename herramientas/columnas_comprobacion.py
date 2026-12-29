# columnas_comprobacion.py -- 4.3.0, Fase 5.2: columnas de aire NUEVAS para comprobar las tablas del infrarrojo, distintas
# de las tres (ref, tropical, polar) con las que se decidieron T9, T19 y T21. Elegidas por regla ANTES de medir
# (DISENO_FASE_5.2.md §7). Diagnostico: no cambia nada del modelo.
#
# Uso:  python herramientas/columnas_comprobacion.py [--estado ESTADO_I16.pkl] [--salida outputs/metodo_k_comprobacion/columnas.npz]
#       python herramientas/medir_metodo_k.py --columnas-de ARCHIVO --salida outputs/metodo_k_comprobacion     (horas)
#       python herramientas/validar_tablas_ir.py --lbl outputs/metodo_k_comprobacion                           (segundos)
#
# Todas, con las 20 capas de M3N y el ozono prescrito (fase52_ozono, 180 DU):
#   - cuatro celdas del ultimo dia de la simulacion de P3N (3.21.0): la de mas vapor, la de vapor mediano, la del suelo
#     mas caliente y la del suelo mas frio; con la temperatura de su suelo, que no es la del aire;
#   - tres casos extremos: calida y muy humeda (308 K, 90 % de humedad relativa), desierto (310 K, 10 %) y muy fria con
#     inversion (el suelo a 235 K y 10 K mas a 850 hPa).

import argparse
import os
import pickle
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)

import fase30_multicapa as M30       # noqa: E402
import fase31_agua as AG             # noqa: E402
import fase52_ozono as OZ            # noqa: E402
import fase52_referencia as R        # noqa: E402

OZONO_DU = 180.0
CAMPOS = ("ph", "pm", "Th", "Tm", "n_aire", "dp")


def columna_de_capas(ph, Tm, vmr_h2o, Ts, T_aire_sup):
    """El dict de fase52_referencia.columna a partir de capas dadas (de arriba abajo; ph en hPa, puede empezar en 0)."""
    ph, Tm = np.asarray(ph, float), np.asarray(Tm, float)
    pm = 0.5 * (ph[1:] + ph[:-1])
    n = len(pm)
    Th = np.concatenate([[Tm[0]], np.interp(np.log(ph[1:-1]), np.log(pm), Tm), [T_aire_sup]])      # como fase30
    vmr = {"H2O": np.asarray(vmr_h2o, float), **{g: np.full(n, v) for g, v in R.VMR.items()}}
    vmr["O3"] = OZ.perfil(np.maximum(ph, 1e-3), R.G_P3N, OZONO_DU)
    dp = np.diff(ph) * 100.0
    return {"ph": ph, "pm": pm, "Th": Th, "Tm": Tm, "Ts": float(Ts), "vmr": vmr,
            "n_aire": dp / (R.G_P3N * R.M_AIRE) / 1e4, "dp": dp}


def celdas_p3n(T, q, Ts, ps):
    """{nombre: columna} de las celdas elegidas por regla. T, q (razon de mezcla): (capas, filas, columnas); ps en Pa."""
    s = M30.sigma_seminiveles(T.shape[0])
    agua = (np.maximum(q, 0.0) * np.diff(s)[:, None, None]).sum(axis=0) * ps
    cuales = {"p3n_humeda": agua.argmax(), "p3n_mediana": np.abs(agua - np.median(agua)).argmin(),
              "p3n_caliente": Ts.argmax(), "p3n_fria": Ts.argmin()}
    out = {}
    for nombre, c in cuales.items():
        i, j = np.unravel_index(c, Ts.shape)
        ph, m = s * ps[i, j] / 100.0, np.maximum(q[:, i, j], 0.0)
        aire = T[-1, i, j] * (ph[-1] / (0.5 * (ph[-1] + ph[-2]))) ** M30.KAPPA     # la capa de abajo, llevada al suelo
        out[nombre] = columna_de_capas(ph, T[:, i, j], m / (m + AG.EPSILON), Ts[i, j], aire)
    return out


def extremas(n=20):
    ph = M30.sigma_seminiveles(n) * 1000.0
    pm = 0.5 * (ph[1:] + ph[:-1])
    z = -7.0 * np.log(pm / 1000.0)
    es = lambda T: 6.112 * np.exp(17.67 * (T - 273.15) / (T - 29.65))           # hPa, como fase52_referencia
    out = {}
    for nombre, Ts, hr in (("calida_humeda", 308.0, 0.90), ("desierto", 310.0, 0.10)):
        T = np.maximum(Ts - 6.5 * z, 217.0)
        forma = np.clip((pm / 1000.0 - 0.02) / 0.98, 0.0, 1.0) if hr > 0.5 else 1.0      # la humeda, con la de Manabe
        out[nombre] = columna_de_capas(ph, T, np.maximum(np.minimum(hr * forma * es(T) / pm, 0.06), 3e-6)
                                       if hr > 0.5 else np.where(pm > 100.0, np.maximum(hr * es(T) / pm, 3e-6), 3e-6), Ts, Ts)
    zi = -7.0 * np.log(0.85)
    T = np.where(z < zi, 235.0 + 10.0 * z / zi, np.maximum(245.0 - 6.5 * (z - zi), 205.0))
    out["fria_inversion"] = columna_de_capas(ph, T, np.where(pm > 100.0, np.maximum(0.7 * es(T) / pm, 3e-6), 3e-6), 235.0, 235.0)
    return out


def segundo_juego(T, q, Ts, ps):
    """4.5.0: otras siete columnas, para comprobar el reparto de 352 grupos (el primer juego sirvio para elegirlo).
    Cinco celdas de P3N que no esten en el primero: la de suelo mas caliente respecto al aire, la de suelo mas frio
    respecto al aire, la de menos vapor, la de menos presion (la mas alta) y la del percentil 99 de temperatura del
    suelo. Y dos casos extremos: desierto con el suelo a 335 K y el aire a 315 K (10 % de humedad), y templada (293 K,
    70 %)."""
    s = M30.sigma_seminiveles(T.shape[0])
    q = np.maximum(q, 0.0)
    agua = (q * np.diff(s)[:, None, None]).sum(axis=0) * ps
    aire = T[-1] * (1.0 / (0.5 * (1.0 + s[-2]))) ** M30.KAPPA
    usadas = {int(x) for x in (agua.argmax(), np.abs(agua - np.median(agua)).argmin(), Ts.argmax(), Ts.argmin())}
    reglas = {"p3n_salto": -(Ts - aire), "p3n_inversion": Ts - aire, "p3n_seca": agua, "p3n_alta": ps,
              "p3n_p99": np.abs(Ts - np.percentile(Ts, 99))}                 # la de menor valor de cada regla
    out = {}
    for nombre, x in reglas.items():
        c = next(int(i) for i in np.argsort(x, axis=None, kind="stable") if int(i) not in usadas)
        usadas.add(c)
        i, j = np.unravel_index(c, Ts.shape)
        out[nombre] = columna_de_capas(s * ps[i, j] / 100.0, T[:, i, j], q[:, i, j] / (q[:, i, j] + AG.EPSILON), Ts[i, j], aire[i, j])
    ph = M30.sigma_seminiveles(T.shape[0]) * 1000.0
    pm = 0.5 * (ph[1:] + ph[:-1])
    for nombre, Ta, suelo, hr in (("desierto_caliente", 315.0, 335.0, 0.10), ("templada", 293.0, 293.0, 0.70)):
        t = np.maximum(Ta + 6.5 * 7.0 * np.log(pm / 1000.0), 217.0)
        es = 6.112 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
        out[nombre] = columna_de_capas(ph, t, np.where(pm > 100.0, np.maximum(hr * es / pm, 3e-6), 3e-6), suelo, Ta)
    return out


def guardar(ruta, columnas):
    d = {"nombres": np.array(list(columnas))}
    for nc, col in columnas.items():
        d.update({f"{nc} {k}": col[k] for k in CAMPOS + ("Ts",)})
        d.update({f"{nc} vmr {g}": v for g, v in col["vmr"].items()})
    np.savez(ruta, **d)


def leer(ruta):
    with np.load(ruta) as d:
        out = {}
        for nc in d["nombres"]:
            col = {k: d[f"{nc} {k}"] for k in CAMPOS}
            col["Ts"], pre = float(d[f"{nc} Ts"]), f"{nc} vmr "
            col["vmr"] = {k[len(pre):]: d[k] for k in d.files if k.startswith(pre)}
            out[str(nc)] = col
    return out


def main():
    ap = argparse.ArgumentParser(description="Columnas nuevas para comprobar las tablas del infrarrojo (Fase 5.2)")
    ap.add_argument("--estado", default=os.path.join("outputs", "clima_dinamico", "p3n_3.21.0", "estado_i16.pkl"),
                    help="punto de control propio de clima_dinamico.py (pickle: solo archivos hechos por M3N)")
    ap.add_argument("--salida", default=os.path.join("outputs", "metodo_k_comprobacion", "columnas.npz"))
    ap.add_argument("--segundo-juego", action="store_true", help="las siete de la 4.5.0, distintas de las primeras")
    a = ap.parse_args()
    with open(a.estado, "rb") as f:
        d = pickle.load(f)
    if a.segundo_juego:
        cols = segundo_juego(d["T_cl"], d["AGUA_EST"]["q"], d["AGUA_EST"]["T_sup"], d["DIN"]["act"][0])
    else:
        cols = celdas_p3n(d["T_cl"], d["AGUA_EST"]["q"], d["AGUA_EST"]["T_sup"], d["DIN"]["act"][0])
        cols.update(extremas(d["T_cl"].shape[0]))
    os.makedirs(os.path.dirname(a.salida) or ".", exist_ok=True)
    guardar(a.salida, cols)
    print(f"{'':16s}{'ps hPa':>8s}{'suelo K':>9s}{'aire K':>8s}{'arriba K':>9s}{'vapor kg/m2':>12s}{'vapor abajo %':>14s}{'arriba ppm':>11s}")
    for nc, c in cols.items():
        x = c["vmr"]["H2O"]
        print(f"{nc:16s}{c['ph'][-1]:8.0f}{c['Ts']:9.1f}{c['Th'][-1]:8.1f}{c['Tm'][0]:9.1f}"
              f"{(x * c['n_aire']).sum() * 1e4 * 18.015e-3 / 6.02214076e23:12.1f}{100 * x[-1]:14.2f}{1e6 * x[0]:11.0f}")


if __name__ == "__main__":
    main()
