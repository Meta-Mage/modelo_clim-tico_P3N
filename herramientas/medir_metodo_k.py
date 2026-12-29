# medir_metodo_k.py -- 4.2.0, Fase 5.2: error del metodo de las tablas k (T9, mapa espectral fijo) y del factor de
# difusividad (T19) frente al calculo linea a linea, en las 16 bandas del infrarrojo y con todos los gases.
# Diagnostico: no cambia nada del modelo.
#
# Mide lo mismo que medir_solapamiento.py (que se conserva: las pruebas comparan los dos), pero CAPA A CAPA: aquel guarda
# el espesor de cada gas en cada capa y numero de onda, que con HITRAN completo son hasta 18 GB por columna. Aqui cada
# proceso calcula una capa, suma sus gases en un archivo compartido en memoria y devuelve solo los promedios por grupo.
#
# Uso (en la carpeta de M3N, con el venv activado):
#     python herramientas/medir_metodo_k.py                 # las 16 bandas; se puede cortar y relanzar
#     python herramientas/medir_metodo_k.py --bandas 3 5
#     python herramientas/medir_metodo_k.py --columnas-de ARCHIVO --salida CARPETA     # 4.3.0: otras columnas, las de
#         columnas_comprobacion.py, con los mapas ya hechos de --mapas (sin PM)
# Opciones: --hitran CARPETA, --columnas ref tropical polar, --capas 30, --hilos N, --salida outputs/metodo_k.
#
# Metodos: PM y PM+fr (la mezcla ordenada capa a capa, sin y con su fraccion de Planck: la mejor alternativa a T9) y
# MAPA (T9 y T21: el que usan las tablas, con el k de cada capa sin interpolar en la rejilla de T15). Ademas, el linea a
# linea con 4 angulos (LBL-ang) frente al del factor 1,66 (LBL): el error de T19.
# Salida: mapas/mapa_bNN.npz (los mismos que hace generar_tablas_k.py), banda_NN.npz (flujos de cada metodo en todos los
# niveles; los LBL sirven para validar despues las tablas) e informe.txt, con el criterio de DISENO_FASE_5.2.md §7.

import argparse
import hashlib
import multiprocessing as mp
import os
import shutil
import sys
import tempfile
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import columnas_comprobacion as CC   # noqa: E402
import fase52_continuo as C          # noqa: E402
import fase52_hitran as H            # noqa: E402
import fase52_infrarrojo as F        # noqa: E402
import fase52_k as K                 # noqa: E402
import fase52_mapa as MP             # noqa: E402
import fase52_referencia as R        # noqa: E402
from medir_solapamiento import flujos_lbl, flujos_terminos       # noqa: E402

LIMITE_FLUJO, LIMITE_CALENTAMIENTO, P_CALENTAMIENTO = 2.0, 0.15, 4.0      # W/m2; K/dia; hPa (DISENO_FASE_5.2.md §7)
TROZO = 100000
W = {}                               # lo que cada proceso tiene cargado de su banda


def _iniciar(datos_de, args_datos, ib, carpeta, capas):
    """datos_de(*args_datos, ib) -> (datos, mtckd); carpeta: la de los archivos compartidos."""
    W["datos"], W["mtckd"] = datos_de(*args_datos, ib)
    W["carpeta"], W["capas"] = carpeta, capas


def leer_datos(hitran, gases, ib):
    ruta = os.path.join(hitran, "absco-ref_wv-mt-ckd.nc")
    if not os.path.exists(ruta):
        raise FileNotFoundError(ruta)
    datos = {g: R.cargar(hitran, g, *H.BANDAS_IR[ib]) for g in gases}
    faltan = [g for g, v in datos.items() if v[0] is None]
    if faltan:
        raise FileNotFoundError(f"faltan las lineas de {faltan} en {hitran}")
    return datos, C.leer_mtckd(ruta)


def _abrir(nombre, modo="r"):
    return np.load(os.path.join(W["carpeta"], nombre + ".npy"), mmap_mode=modo)


def _k_capa(gas, nu, col, c):
    u = col["vmr"][gas] * col["n_aire"]
    k = R.k_linea_a_linea(*W["datos"][gas], nu, col["pm"][c], col["Tm"][c], col["vmr"][gas][c], float(u.sum()),
                          gas == "H2O", W["mtckd"])
    return k, u[c]


def tau_capa(args):
    """Espesor de la capa c de la columna de referencia, sumando los gases (para hacer el mapa)."""
    col, c = args
    nu = np.array(_abrir("nu"))
    tau = np.zeros(len(nu))
    for gas in W["datos"]:
        k, u = _k_capa(gas, nu, col, c)
        tau += k * u
    _abrir("tau", "r+")[c] = tau


def clave_tramo(args):
    i0, i1 = args
    tau = np.array(_abrir("tau")[:, i0:i1])
    return F.clave_mapa(np.vstack([np.zeros(i1 - i0), np.cumsum(tau, axis=0)]))


def medir_capa(args):
    """La capa c de una columna: guarda su espesor total y devuelve (c, espesor de cada grupo con MAPA, espesor de los
    puntos g de la mezcla ordenada, {seminivel: fraccion de Planck de esos puntos}). Como medir_solapamiento.medir_banda:
    MAPA-trV, PM y fracciones_planck_mezcla."""
    col, c, mapa, con_pm = args
    nu, dnu, grupo = np.array(_abrir("nu")), np.array(_abrir("dnu")), np.array(_abrir("grupo"))
    n_g = len(mapa["pesos"])
    planck = nu ** 3 / np.expm1(F.C2 * nu / col["Tm"][c]) * dnu
    tau, tau_mapa = np.zeros(len(nu)), np.zeros(n_g)
    for gas in W["datos"]:
        k, u = _k_capa(gas, nu, col, c)
        # la cantidad del promedio, como en fase52_mapa.k_grupos: la del vapor, la suya (T21); las demas, la del mapa
        if gas == "H2O":
            up = max(col["vmr"][gas][c], 1e-12) * MP.u_referencia(mapa, "aire", col["pm"][c])
        else:
            up = MP.u_referencia(mapa, gas, col["pm"][c])
        tau_mapa += F.media_transmision_por_grupo((k * up)[None, :], planck, grupo, n_g)[0] / up * u
        tau += k * u
    if not np.all(np.isfinite(tau)):
        raise ValueError(f"espesor no finito: suelo {col['Ts']} K, capa {c}")
    _abrir("tau", "r+")[c] = tau
    del planck
    if not con_pm:
        return c, tau_mapa, 0.0, {}
    g, pesos = K.nodos_g()
    orden = np.argsort(tau, kind="stable")
    Gc = np.cumsum(dnu[orden])
    tau_pm = K.k_en_g(tau[orden], Gc / Gc[-1], g)
    Gc = (Gc - 0.5 * dnu[orden]) / Gc[-1]
    gm = np.clip(np.searchsorted(np.concatenate([[0.0], np.cumsum(pesos)]), Gc, side="right") - 1, 0, len(pesos) - 1)
    fr = {}
    for h in ([0, 1] if c == 0 else [c + 1]):
        B = (nu ** 3 / np.expm1(F.C2 * nu / col["Th"][h]) * dnu)[orden]
        fr[h] = np.bincount(gm, weights=B, minlength=len(pesos)) / B.sum()
    return c, tau_mapa, tau_pm, fr


def angulos(n=4):
    """[(1/mu, peso)] de Gauss-Legendre en mu para el flujo de un hemisferio: 2 ∫ I mu dmu; los pesos suman 1."""
    x, w = np.polynomial.legendre.leggauss(n)
    mu = 0.5 * (x + 1.0)
    return list(zip(1.0 / mu, w * mu))


def flujos_tramo(args):
    """Flujos linea a linea de un tramo de la banda: (con el factor de difusividad, con 4 angulos)."""
    col, i0, i1 = args
    tau, nu, dnu = np.array(_abrir("tau")[:, i0:i1]), np.array(_abrir("nu")[i0:i1]), np.array(_abrir("dnu")[i0:i1])
    a = np.array(flujos_lbl(tau, nu, dnu, col, TROZO))
    b = np.zeros_like(a)
    for sec, peso in angulos():       # dos_flujos usa el camino DIFUSIVIDAD tau: se le da el tau que hace sec tau
        b += peso * np.array(flujos_lbl(tau * (sec / F.DIFUSIVIDAD), nu, dnu, col, TROZO))
    return a, b


def _hilos(n_nu, capas, hilos):
    """Cuantos procesos caben: ~14 vectores de la rejilla cada uno, mas el archivo compartido, en el 75 % de lo libre."""
    with open("/proc/meminfo") as f:
        libre = next(int(l.split()[1]) * 1024 for l in f if l.startswith("MemAvailable"))
    caben = int((0.75 * libre - capas * n_nu * 8) / (14 * n_nu * 8 + 3e8))
    if caben < 1:
        raise MemoryError(f"no cabe una banda de {n_nu} puntos en {libre / 1e9:.0f} GB libres")
    return min(hilos, caben)


def medir_banda(banda, ib, columnas, capas, hilos, datos_de, args_datos, fichero_mapa=None):
    """{'LBL ref': (2, niveles), ...} y el mapa de la banda. columnas: nombres de fase52_referencia.COLUMNAS, o (4.3.0)
    {nombre: columna}, todas de 'capas' capas: entonces fichero_mapa tiene que existir (su rejilla y su mapa) y no hay PM."""
    propias = isinstance(columnas, dict)
    if propias:
        with np.load(fichero_mapa) as d:
            nu, dnu = d["nu"], d["dnu"]
    else:
        columnas = {nc: R.columna(capas, Ts=R.COLUMNAS[nc]) for nc in columnas}
        datos, _ = datos_de(*args_datos, ib)
        nu, dnu = R.rejilla_comun(datos, banda, R.columna(capas, Ts=R.COLUMNAS["ref"]))
        del datos
    n = len(nu)
    g, pesos = K.nodos_g()
    if propias:                           # los grupos, los del mapa (4.5.0: no siempre 16)
        with np.load(fichero_mapa) as d:
            pesos = d["pesos"]
    hilos = _hilos(n, capas, hilos)
    tramos = [(i, min(i + 5 * TROZO, n)) for i in range(0, n, 5 * TROZO)]
    base = "/dev/shm" if os.path.isdir("/dev/shm") and shutil.disk_usage("/dev/shm").free > 1.2 * capas * n * 8 else None
    carpeta = tempfile.mkdtemp(prefix="m3n_metodo_k_", dir=base)
    try:
        np.save(os.path.join(carpeta, "nu.npy"), nu)
        np.save(os.path.join(carpeta, "dnu.npy"), dnu)
        np.lib.format.open_memmap(os.path.join(carpeta, "tau.npy"), mode="w+", dtype=float, shape=(capas, n)).flush()
        with mp.get_context("spawn").Pool(hilos, _iniciar, (datos_de, args_datos, ib, carpeta, capas)) as pool:
            if fichero_mapa and os.path.exists(fichero_mapa):
                with np.load(fichero_mapa) as d:
                    if not np.array_equal(d["nu"], nu):
                        raise ValueError(f"{fichero_mapa} es de otra rejilla")
                    grupo = d["grupo"].astype(int)
            else:
                list(pool.imap_unordered(tau_capa, [(R.columna(capas, Ts=R.COLUMNAS["ref"]), c) for c in range(capas - 1, -1, -1)]))
                clave = np.concatenate(pool.map(clave_tramo, tramos, chunksize=1))
                if not np.all(np.isfinite(clave)):
                    raise ValueError(f"mapa de la banda {banda}: espesores no finitos")
                grupo = F.agrupar_mapa(clave, dnu, pesos)
            np.save(os.path.join(carpeta, "grupo.npy"), grupo)
            col = R.columna(capas, Ts=R.COLUMNAS["ref"])
            u_ref = {x: col["vmr"][x] * col["n_aire"] for x in list(R.GASES) + ["O2"]}
            u_ref["aire"] = col["n_aire"]
            mapa = {"pesos": np.bincount(grupo, weights=dnu, minlength=len(pesos)) / dnu.sum(), "pm_ref": col["pm"],
                    "u_ref": u_ref}
            if propias:                   # la columna del mapa (30 capas), no una de 'capas' capas
                with np.load(fichero_mapa) as d:
                    mapa.update(pm_ref=d["pm_ref"], u_ref={k[6:]: d[k] for k in d.files if k.startswith("u_ref_")})
            if fichero_mapa and not os.path.exists(fichero_mapa):         # mismo formato que generar_tablas_k.hacer_mapa
                np.savez_compressed(fichero_mapa + ".tmp.npz", nu=nu, dnu=dnu, grupo=grupo.astype(np.int16),
                                    pesos=mapa["pesos"], pm_ref=mapa["pm_ref"], banda=np.array(banda, float),
                                    **{f"u_ref_{x}": v for x, v in u_ref.items()})
                os.replace(fichero_mapa + ".tmp.npz", fichero_mapa)
            res = {}
            for nc, col in columnas.items():
                t_mapa, t_pm = np.zeros((capas, len(pesos))), np.zeros((capas, len(pesos)))
                fr_pm = np.zeros((len(pesos), capas + 1))
                for c, a, b, fr in pool.imap_unordered(medir_capa, [(col, c, mapa, not propias) for c in range(capas - 1, -1, -1)]):
                    t_mapa[c], t_pm[c] = a, b
                    for h, v in fr.items():
                        fr_pm[:, h] = v
                partes = pool.map(flujos_tramo, [(col, *t) for t in tramos], chunksize=1)
                res[f"LBL {nc}"], res[f"LBL-ang {nc}"] = sum(p[0] for p in partes), sum(p[1] for p in partes)
                Bb = F.planck_integral(banda[0], banda[1], col["Th"])
                if not propias:
                    res[f"PM {nc}"] = np.array(flujos_terminos(t_pm, pesos, Bb))
                    res[f"PM+fr {nc}"] = np.array(flujos_terminos(t_pm, pesos, Bb, fr_pm))
                m_ = {"nu": nu, "dnu": dnu, "grupo": grupo, "pesos": mapa["pesos"]}
                ok = mapa["pesos"] > 0
                w = mapa["pesos"][ok]
                Bg = MP.fracciones_planck(m_, col["Th"])[ok] * Bb[None, :] / w[:, None]
                Bs = MP.fracciones_planck(m_, [col["Ts"]])[ok][:, 0] * F.planck_integral(banda[0], banda[1], [col["Ts"]])[0] / w
                res[f"MAPA {nc}"] = np.array(F.dos_flujos(t_mapa[:, ok].T, w, Bg, Bs))
        return res, mapa, n, hilos
    finally:
        shutil.rmtree(carpeta)           # la temporal que ha creado esta misma funcion


def errores(res, metodo, nc, capas, base="LBL"):
    """Errores de los flujos (W/m2) y del calentamiento (K/dia) de un metodo en una columna. capas: cuantas (columnas de
    fase52_referencia) o el dict {nombre: columna}."""
    col = capas[nc] if isinstance(capas, dict) else R.columna(capas, Ts=R.COLUMNAS[nc])
    d = res[f"{metodo} {nc}"] - res[f"{base} {nc}"]
    q = F.calentamiento(d[0], d[1]) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
    s = col["pm"] >= P_CALENTAMIENTO
    return {"OLR": d[0][0], "suelo": d[1][-1], "max": np.abs(d).max(), "q_rms": np.sqrt(np.mean(q[s] ** 2)),
            "q_max": np.abs(q[s]).max()}


def informe(por_banda, columnas, capas):
    L = [f"{'':24s}{'dOLR':>9s}{'dSuelo':>9s}{'peor nivel':>12s}{'dQ rms':>9s}{'dQ max':>9s}   (W/m2; K/dia)"]

    def fila(nombre, e):
        return f"  {nombre:22s}{e['OLR']:9.3f}{e['suelo']:9.3f}{e['max']:12.3f}{e['q_rms']:9.3f}{e['q_max']:9.3f}"
    casos = (("MAPA", "LBL"), ("PM+fr", "LBL"), ("PM", "LBL"), ("LBL", "LBL-ang"))
    if isinstance(capas, dict):
        casos = (("MAPA", "LBL"), ("LBL", "LBL-ang"))
    nombres = {"LBL": "T19"}
    for ib in sorted(por_banda):
        L.append(f"Banda {ib} {H.BANDAS_IR[ib]}")
        for nc in columnas:
            L += [fila(f"{nombres.get(m, m)} {nc}", errores(por_banda[ib], m, nc, capas, b)) for m, b in casos]
    total = {k: sum(r[k] for r in por_banda.values()) for k in next(iter(por_banda.values()))}
    L.append(f"\nSUMA DE {len(por_banda)} BANDAS (T19 = error del factor de difusividad 1,66 frente a 4 angulos)")
    bien = True
    for nc in columnas:
        col = total[f"LBL {nc}"]
        L.append(f"Columna {nc}: linea a linea, al espacio {col[0][0]:.2f} y al suelo {col[1][-1]:.2f} W/m2")
        L += [fila(nombres.get(m, m), errores(total, m, nc, capas, b)) for m, b in casos]
        e = errores(total, "MAPA", nc, capas)
        bien = bien and e["max"] < LIMITE_FLUJO and e["q_rms"] < LIMITE_CALENTAMIENTO
    L.append(f"\nCRITERIO de MAPA (flujos < {LIMITE_FLUJO} W/m2 en todos los niveles y calentamiento rms < "
             f"{LIMITE_CALENTAMIENTO} K/dia hasta {P_CALENTAMIENTO:g} hPa): "
             + ("faltan bandas" if len(por_banda) < len(H.BANDAS_IR) else "SE CUMPLE" if bien else "NO SE CUMPLE"))
    return L


def main():
    ap = argparse.ArgumentParser(description="Error del metodo de las tablas k frente al linea a linea (Fase 5.2)")
    ap.add_argument("--hitran", default=os.path.expanduser("~/Documentos/B3N/datos/hitran"))
    ap.add_argument("--bandas", type=int, nargs="+", default=list(range(len(H.BANDAS_IR))))
    ap.add_argument("--columnas", nargs="+", default=list(R.COLUMNAS), choices=list(R.COLUMNAS))
    ap.add_argument("--capas", type=int, default=30)
    ap.add_argument("--hilos", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--salida", default=os.path.join("outputs", "metodo_k"))
    ap.add_argument("--columnas-de", default=None, help="archivo de columnas_comprobacion.py")
    ap.add_argument("--mapas", default=os.path.join("outputs", "metodo_k", "mapas"), help="solo con --columnas-de (4.5.0: los del reparto nuevo, en mapas/ de la carpeta de las tablas)")
    a = ap.parse_args()
    propias = CC.leer(a.columnas_de) if a.columnas_de else None
    columnas, capas, mapas = a.columnas, a.capas, os.path.join(a.salida, "mapas")
    clave = repr((a.columnas, a.capas))
    if propias:
        capas, mapas = len(next(iter(propias.values()))["pm"]), a.mapas
        columnas, clave = list(propias), hashlib.sha256(open(a.columnas_de, "rb").read()).hexdigest()
    os.makedirs(a.salida if propias else mapas, exist_ok=True)
    por_banda, t0 = {}, time.time()
    for j, ib in enumerate(a.bandas):
        f = os.path.join(a.salida, f"banda_{ib:02d}.npz")
        if os.path.exists(f):
            with np.load(f) as d:
                if str(d["clave"]) == clave:
                    por_banda[ib] = {k: d[k] for k in d.files if k != "clave"}
        if ib not in por_banda:
            t1 = time.time()
            res, _, n, h = medir_banda(H.BANDAS_IR[ib], ib, propias or columnas, capas, a.hilos, leer_datos,
                                       (a.hitran, tuple(R.GASES)), os.path.join(mapas, f"mapa_b{ib:02d}.npz"))
            np.savez(f + ".tmp.npz", clave=clave, **res)
            os.replace(f + ".tmp.npz", f)
            por_banda[ib] = res
            print(f"banda {ib:2d}: {n / 1e6:.1f} M puntos, {h} procesos, {(time.time() - t1) / 60:.1f} min | "
                  f"{j + 1}/{len(a.bandas)} | {(time.time() - t0) / 60:.0f} min en total", flush=True)
    texto = "\n".join(informe(por_banda, columnas, propias or capas))
    with open(os.path.join(a.salida, "informe.txt"), "w", encoding="utf-8") as f:
        f.write(texto + "\n")
    print(texto)


if __name__ == "__main__":
    main()
