# medir_metodo_luz.py -- 4.4.0, Fase 5.2: error del METODO de las tablas de la luz (T25: mapa fijo de grupos, promedio
# pesado con la luz de S3N) frente al calculo linea a linea, ANTES de hacer las tablas. Como medir_metodo_k.py en el
# infrarrojo. Diagnostico: no cambia nada del modelo.
#
# Que compara: la luz DIRECTA (sin dispersion ni nubes) en todos los niveles, con el sol a varias alturas, y lo que
# calienta cada capa; en las 14 bandas, en las tres columnas de fase52_referencia y en las siete de
# columnas_comprobacion.py. Con el k de cada capa sin interpolar: falta el error de la rejilla (T15, T21) y el descarte
# (T14), que se miden con las tablas hechas. Rayleigh no entra: es casi igual en los dos.
#
# Uso (con el venv activado):  python herramientas/medir_metodo_luz.py [--bandas 1 7] [--hilos N] [--salida outputs/metodo_luz]
# Se puede cortar y relanzar: guarda cada banda y columna. Salida: mapas (los de generar_tablas_k.py --luz) e informe.txt,
# con el criterio de DISENO_FASE_5.2.md §7.

import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import columnas_comprobacion as CC   # noqa: E402
import fase52_hitran as H            # noqa: E402
import fase52_infrarrojo as F        # noqa: E402
import fase52_mapa as MP             # noqa: E402
import fase52_referencia as R        # noqa: E402
import generar_tablas_k as G         # noqa: E402

MU0 = (1.0, 0.5, 0.25)
LIMITE_FLUJO, LIMITE_CALENTAMIENTO, P_CALENTAMIENTO = 2.0, 0.10, 4.0      # W/m2; K/dia; hPa (DISENO_FASE_5.2.md §7)
GASES = tuple(G.GASES_LUZ) + ("CIA",)
TROZO = 200000        # puntos de la rejilla por tramo: asi trabajan todos los procesos a la vez, con poca memoria


def columnas(fichero=None, solo_fichero=False):
    out = {} if solo_fichero else {nc: R.columna(30, Ts=Ts) for nc, Ts in R.COLUMNAS.items()}
    if fichero:
        out.update(CC.leer(fichero))
    return out


def medir_trozo(args):
    """Un tramo de la rejilla de una banda en una columna: las sumas que hacen falta para medir (se suman entre tramos).
    El k de cada numero de onda solo depende de las lineas cercanas: partir la banda no cambia la cuenta."""
    clave, hitran, datos_luz, nu, dnu, grupo, n_g, lineas, u_prom, col = args
    mtckd = G._mtckd(hitran)
    peso_fn, k_o3, k_cia = G._datos_luz(datos_luz)
    luz, D = peso_fn(nu) * dnu, F.DIFUSIVIDAD
    n = len(col["pm"])
    tau = np.zeros((n, len(nu)))
    absor, trans = np.zeros((len(GASES), n, n_g)), np.zeros((len(GASES), n, n_g))
    for ig, gas in enumerate(GASES):
        lin, iso = lineas[gas]
        u = col["vmr"][gas] * col["n_aire"] if gas in col["vmr"] else col["n_aire"]
        for c in range(n):
            x = col["vmr"][gas][c] if gas in col["vmr"] else 0.0
            if lin is not None:
                k = R.k_linea_a_linea(lin, iso, nu, col["pm"][c], col["Tm"][c], x, float(u.sum()), gas == "H2O", mtckd)
            else:
                k = np.zeros(len(nu))
            fn = {"O3": k_o3, "CIA": k_cia}.get(gas)
            if fn is not None:
                k = k + np.maximum(fn(nu, col["Tm"][c], col["pm"][c]), 0.0)
            t = -D * k * u_prom[ig, c]
            absor[ig, c] = np.bincount(grupo, weights=-luz * np.expm1(t), minlength=n_g)
            trans[ig, c] = np.bincount(grupo, weights=luz * np.exp(t), minlength=n_g)
            tau[c] += k * u[c]
    if not np.all(np.isfinite(tau)):
        raise ValueError(f"espesor no finito: {clave}")
    np.cumsum(tau, axis=0, out=tau)
    lbl = np.array([[luz.sum()] + [(luz * np.exp(-tau[c] / m)).sum() for c in range(n)] for m in MU0])
    return clave, {"peso": np.bincount(grupo, weights=luz, minlength=n_g), "lbl": lbl, "absor": absor, "trans": trans}


def reunir(d, u_prom, col):
    """De las sumas de toda la banda, las transmisiones (mu0, niveles): linea a linea y con los grupos. El promedio de
    cada grupo es el de fase52_infrarrojo.media_transmision_por_grupo, con la cantidad de fase52_mapa.k_grupos."""
    peso = np.where(d["peso"] > 0, d["peso"], 1.0)
    a, tr = d["absor"] / peso, d["trans"] / peso
    t = np.where(a < 0.5, -np.log1p(-np.minimum(a, 0.5)), -np.log(np.maximum(tr, 1e-300))) / F.DIFUSIVIDAD
    u = np.array([col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"] for g in GASES])
    cg = np.cumsum((t * (u / u_prom)[:, :, None]).sum(axis=0), axis=0)
    fr = d["peso"] / d["peso"].sum()
    tab = np.array([[1.0] + [(fr * np.exp(-cg[c] / m)).sum() for c in range(len(cg))] for m in MU0])
    return d["lbl"] / d["lbl"][:, :1], tab


def _fichero(salida, ib, nombre):
    return os.path.join(salida, f"luz_b{ib:02d}_{nombre}.npz")


def tareas(hitran, datos_luz, salida, bandas, cols, plan, trozo=TROZO):
    """Los tramos de las medidas que falten, banda a banda (solo una banda en memoria). Apunta en 'plan' cuantos tramos
    tiene cada medida y las cantidades de su promedio."""
    for ib in bandas:
        faltan = [nc for nc in cols if not os.path.exists(_fichero(salida, ib, nc))]
        if not faltan:
            continue
        mapa = G.cargar_mapa(salida, ib, luz=True)
        nu, dnu, grupo, n_g = mapa["nu"], mapa["dnu"], mapa["grupo"].astype(int), len(mapa["pesos"])
        lineas = {gas: G._lineas_banda(hitran, gas, H.BANDAS_LUZ[ib]) for gas in GASES}
        cortes = [slice(i, min(i + trozo, len(nu))) for i in range(0, len(nu), trozo)]
        if len(cortes) > 1 and cortes[-1].stop - cortes[-1].start < 1000:        # sin un ultimo tramo diminuto
            cortes[-2:] = [slice(cortes[-2].start, len(nu))]
        for nc in faltan:
            col = cols[nc]
            u_prom = np.array([[max(col["vmr"]["H2O"][c], 1e-12) * MP.u_referencia(mapa, "aire", col["pm"][c]) if g == "H2O"
                                else MP.u_referencia(mapa, g if g in mapa["u_ref"] else "aire", col["pm"][c])
                                for c in range(len(col["pm"]))] for g in GASES])
            plan[ib, nc] = [len(cortes), u_prom, None]
        for sl in cortes:
            cerca = {g: MP._lineas_cerca(par, nu[sl][0], nu[sl][-1]) for g, par in lineas.items()}
            for nc in faltan:
                yield ((ib, nc), hitran, datos_luz, nu[sl], dnu[sl], grupo[sl], n_g, cerca, plan[ib, nc][1], cols[nc])


def medir(hitran, datos_luz, salida, bandas, cols, hilos, trozo=TROZO):
    """Hace las medidas que falten; va dando el fichero de cada una segun se completa."""
    plan = {}
    with mp.get_context("spawn").Pool(hilos) as pool:
        for clave, d in pool.imap_unordered(medir_trozo, tareas(hitran, datos_luz, salida, bandas, cols, plan, trozo)):
            p = plan[clave]
            p[0] -= 1
            p[2] = d if p[2] is None else {k: p[2][k] + d[k] for k in d}
            if p[0] == 0:
                lbl, tab = reunir(p[2], p[1], cols[clave[1]])
                f = _fichero(salida, *clave)
                np.savez(f + ".tmp.npz", lbl=lbl, tab=tab)
                os.replace(f + ".tmp.npz", f)
                p[2] = None
                yield f


def errores(lbl, tab, S, col):
    """lbl, tab: transmision (mu0, niveles) o su suma pesada; S: W/m2 que llegan con el sol en el cenit. Un dict por mu0."""
    out = []
    for j, m in enumerate(MU0):
        d = (tab[j] - lbl[j]) * S * m
        q = (d[:-1] - d[1:]) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
        s = col["pm"] >= P_CALENTAMIENTO
        out.append({"suelo": d[-1], "max": np.abs(d).max(), "q_rms": np.sqrt(np.mean(q[s] ** 2)), "q_max": np.abs(q[s]).max()})
    return out


def informe(salida, bandas, cols, fraccion, S0, tablas=None):
    """tablas: None (los grupos sin interpolar, de las medidas) o funcion(col) -> (bandas, mu0, niveles), con las tablas."""
    L = [f"Luz directa, grupos - linea a linea; S0 = {S0:.1f} W/m2. Suelo y peor nivel, W/m2; calentamiento, K/dia (hasta "
         f"{P_CALENTAMIENTO:g} hPa)", f"{'columna':16s}{'mu0':>5s}{'luz al suelo':>13s}{'suelo':>8s}{'peor':>7s}{'dQ rms':>8s}{'dQ max':>8s}   bandas que mas pesan en el suelo"]
    bien = True
    for nc, col in cols.items():
        d = {ib: dict(np.load(_fichero(salida, ib, nc))) for ib in bandas}
        if tablas is not None:
            t = tablas(col)
            d = {ib: {"lbl": d[ib]["lbl"], "tab": t[ib]} for ib in bandas}
        lbl, tab = (sum(fraccion[ib] * d[ib][k] for ib in bandas) for k in ("lbl", "tab"))
        for j, e in enumerate(errores(lbl, tab, S0, col)):
            por = sorted(((float((d[ib]["tab"][j, -1] - d[ib]["lbl"][j, -1]) * fraccion[ib] * S0 * MU0[j]), ib) for ib in bandas),
                         key=lambda x: -abs(x[0]))[:3]
            L.append(f"{nc:16s}{MU0[j]:5.2f}{lbl[j, -1] * S0 * MU0[j]:13.2f}{e['suelo']:8.2f}{e['max']:7.2f}{e['q_rms']:8.3f}{e['q_max']:8.3f}   "
                     + ", ".join(f"{H.BANDAS_LUZ[ib][0]}-{H.BANDAS_LUZ[ib][1]}: {v:+.2f}" for v, ib in por))
            bien = bien and e["max"] < LIMITE_FLUJO and e["q_rms"] < LIMITE_CALENTAMIENTO
    L.append(f"CRITERIO (< {LIMITE_FLUJO} W/m2 en todos los niveles y < {LIMITE_CALENTAMIENTO} K/dia): "
             + ("faltan bandas" if len(bandas) < len(H.BANDAS_LUZ) else "SE CUMPLE" if bien else "NO SE CUMPLE"))
    return L


def main():
    import parametros as P
    ap = argparse.ArgumentParser(description="Error del metodo de las tablas de la luz (Fase 5.2)")
    ap.add_argument("--hitran", default=os.path.expanduser("~/Documentos/B3N/datos/hitran"))
    ap.add_argument("--datos-luz", default=os.path.expanduser("~/Documentos/B3N/datos/luz"))
    ap.add_argument("--columnas-de", default=os.path.join("outputs", "metodo_k_comprobacion", "columnas.npz"))
    ap.add_argument("--solo-columnas-de", action="store_true", help="sin las tres de fase52_referencia")
    ap.add_argument("--bandas", type=int, nargs="+", default=list(range(len(H.BANDAS_LUZ))))
    ap.add_argument("--hilos", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--salida", default=os.path.join("outputs", "metodo_luz"))
    a = ap.parse_args()
    for d in ("mapas", "casillas_mapa"):
        os.makedirs(os.path.join(a.salida, "luz", d), exist_ok=True)
    cols, t0 = columnas(a.columnas_de, a.solo_columnas_de), time.time()
    with mp.get_context("spawn").Pool(min(3, a.hilos)) as pool:           # los mapas piden mas memoria
        for f, dt in pool.imap_unordered(G.hacer_mapa, [(a.hitran, a.salida, GASES, ib, a.datos_luz) for ib in a.bandas]):
            print(f"{os.path.basename(f)}: {dt / 60:.1f} min | {(time.time() - t0) / 60:.0f} min en total", flush=True)
    total = sum(not os.path.exists(_fichero(a.salida, ib, nc)) for ib in a.bandas for nc in cols)
    print(f"{total} medidas; {a.hilos} procesos", flush=True)
    for n, f in enumerate(medir(a.hitran, a.datos_luz, a.salida, a.bandas, cols, a.hilos), 1):
        print(f"{n}/{total} {os.path.basename(f)} | {(time.time() - t0) / 60:.1f} min", flush=True)
    e = np.load(os.path.join(a.datos_luz, "espectro_s3n.npz"))
    fraccion = e["fraccion_bandas_luz"] / e["fraccion_bandas_luz"].sum()          # como TablasLuz: suman 1
    S0 = P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    texto = "\n".join(informe(a.salida, a.bandas, cols, fraccion, S0))
    with open(os.path.join(a.salida, "informe.txt"), "w", encoding="utf-8") as f:
        f.write(texto + "\n")
    print(texto)


if __name__ == "__main__":
    main()
