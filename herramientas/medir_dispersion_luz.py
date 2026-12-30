# medir_dispersion_luz.py -- 4.7.0, Fase 5.2: la luz CON DISPERSION (Rayleigh y nubes de agua) de las tablas terminadas
# (fase52_luz_tablas.TablasLuz) frente al mismo dos flujos resuelto numero de onda a numero de onda. validar_tablas_luz.py solo
# comprueba la luz directa. Criterio y casos, fijados antes de medir, en DISENO_FASE_5.2.md §7. Diagnostico: no cambia nada
# del modelo.
#
# En el calculo de referencia: gases linea a linea (como medir_metodo_luz.py), Rayleigh en cada numero de onda (T22) y
# las gotas en 160 tramos por banda, cada uno con sus propiedades. El error del dos flujos es comun a los dos y no se ve aqui.
#
# Uso: python herramientas/medir_dispersion_luz.py [--bandas 6 8] [--columnas ref] [--juego validacion] [--salto K] [--hilos N]
# Se puede cortar y relanzar (guarda cada banda y columna). Con todas las bandas y las tres columnas, ~2 h con 10 hilos.

import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import fase52_hitran as H            # noqa: E402
import fase52_luz_tablas as LT       # noqa: E402
import fase52_mapa as MP             # noqa: E402
import fase52_onda_corta as OC       # noqa: E402
import fase52_optica_nubes as O      # noqa: E402
import fase52_rayleigh as RAY        # noqa: E402
import fase52_referencia as R        # noqa: E402
import generar_tablas_k as G         # noqa: E402
import medir_metodo_luz as ML        # noqa: E402

# albedo del suelo y casos: las nubes de cada uno (hPa, kg/m2, radio efectivo en µm)
JUEGOS = {"base": (0.2, {"despejado": (), "baja_100": ((850.0, 0.100, 10.0),), "baja_300": ((850.0, 0.300, 10.0),),
                         "media_50": ((500.0, 0.050, 10.0),)}),
          "validacion": (0.06, {"r5_200": ((850.0, 0.200, 5.0),), "r20_100": ((700.0, 0.100, 20.0),),
                                "dos_nubes": ((850.0, 0.100, 10.0), (500.0, 0.050, 10.0))}),
          "hielo": (0.2, dict([("hielo_fina", ((250.0, 0.010, 20.0),)), ("hielo_media", ((250.0, 0.030, 30.0),)),
                 ("hielo_gruesa", ((300.0, 0.150, 40.0),)), ("hielo_dos", ((250.0, 0.030, 25.0), (450.0, 0.080, 50.0)))]))}
TRAMOS_NUBE = 160
CAMPOS = ("arriba", "abajo")


def capa_nube(col, p):
    return int(np.argmin(np.abs(np.asarray(col["pm"]) - p)))


def gotas_banda(args):
    """Propiedades de las gotas en cada tramo de la banda ib: (tramos, 3)."""
    ib, T, r_e, espectro = args[:4]
    with np.load(espectro) as e:
        B, S = e["nu_bordes"], e["S"]
    if args[4:] == ("hielo",):
        return (ib, T, r_e), np.array(O.Hielo().propiedades(O.puntos_banda(*H.BANDAS_LUZ[ib], TRAMOS_NUBE), r_e)).T
    b = np.linspace(*H.BANDAS_LUZ[ib], TRAMOS_NUBE + 1)
    return (ib, T, r_e), np.array([O.optica_banda_luz(x, y, r_e, T, B, S, n_nu=1, n_radios=1000) for x, y in zip(b[:-1], b[1:])])


def trozo(args):
    """Un tramo de la rejilla: flujos (casos, mu0, [arriba, abajo], niveles) sumados con la luz de S3N, y su luz."""
    clave, hitran, datos_luz, nu, dnu, lineas, col, gotas, juego = args
    albedo, casos = JUEGOS[juego]
    peso_fn, k_o3, k_cia = G._datos_luz(datos_luz)
    luz = peso_fn(nu) * dnu
    n = len(col["pm"])
    tau = np.zeros((len(nu), n))
    for gas in ML.GASES:
        lin, iso = lineas[gas]
        u = col["vmr"][gas] * col["n_aire"] if gas in col["vmr"] else col["n_aire"]
        fn = {"O3": k_o3, "CIA": k_cia}.get(gas)
        for c in range(n):
            x = col["vmr"][gas][c] if gas in col["vmr"] else 0.0
            if lin is not None:
                tau[:, c] += u[c] * R.k_linea_a_linea(lin, iso, nu, col["pm"][c], col["Tm"][c], x, float(u.sum()),
                                                      gas == "H2O", G._mtckd(hitran))
            if fn is not None:
                tau[:, c] += u[c] * np.maximum(fn(nu, col["Tm"][c], col["pm"][c]), 0.0)
    ray = RAY.seccion_aire(1e4 / nu, RAY.composicion(G.O2_P3N, G.CO2_P3N))[:, None] * np.asarray(col["n_aire"])[None, :]
    a, b = H.BANDAS_LUZ[clave[0]]
    j = np.clip(((nu - a) / (b - a) * TRAMOS_NUBE).astype(int), 0, TRAMOS_NUBE - 1)
    sal = np.zeros((len(casos), len(ML.MU0), 2, n + 1))
    for ic, nubes in enumerate(casos.values()):
        t, disp, g = tau + ray, ray.copy(), np.zeros_like(ray)
        for pn, lwp, r_e in nubes:         # una nube por capa
            c = capa_nube(col, pn)
            be, w, gg = gotas[c, r_e][j].T
            t[:, c] += be * lwp
            disp[:, c] += w * be * lwp
            g[:, c] = w * gg * be * lwp / disp[:, c]
        om = disp / t                     # Rayleigh no es nunca 0: t > 0
        for im, m in enumerate(ML.MU0):
            ar, dif, dire, _ = OC.columnas(t, om, g, m, albedo, luz)
            sal[ic, im] = ar, dif + dire
    return clave, sal, luz.sum()


def con_tablas(TL, col, tab_gotas, juego="base"):
    """Lo mismo con las tablas: (casos, mu0, 2, niveles), fraccion de la luz que llega."""
    u = {g: col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"] for g in TL.tablas}
    n = len(col["pm"])
    albedo, casos = JUEGOS[juego]
    out = np.zeros((len(casos), len(ML.MU0), 2, n + 1))
    for ic, lista in enumerate(casos.values()):
        nubes = None
        for pn, lwp, r_e in lista:
            c = capa_nube(col, pn)
            be, w, g = tab_gotas.propiedades(r_e, col["Tm"][c])          # (bandas,) o (bandas, grupos, partes)
            nubes = np.zeros((3,) + be.shape + (n,)) if nubes is None else nubes
            nubes[..., c] = be * lwp, w, g
        for im, m in enumerate(ML.MU0):
            r = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], m, albedo, nubes)
            out[ic, im] = r["arriba"], r["abajo"]
    return out


def muestra(nu, dnu, salto):
    """Uno de cada `salto` numeros de onda (el del medio de cada bloque), con la anchura de todo su bloque."""
    if salto == 1:
        return nu, dnu
    ini = np.arange(0, len(nu), salto)
    fin = np.minimum(ini + salto, len(nu))
    return nu[(ini + fin) // 2], np.add.reduceat(dnu, ini)


def tareas(a, cols, plan):
    """Los tramos de las medidas que faltan, banda a banda (los mapas, de las tablas terminadas)."""
    ctx = mp.get_context("spawn")
    pend = {(ib, nc) for ib in a.bandas for nc in cols if not os.path.exists(fichero(a.salida, ib, nc))}
    todas = sorted({(c[0], c[2]) for lista in JUEGOS[a.juego][1].values() for c in lista})
    claves = sorted({(ib, float(cols[nc]["Tm"][capa_nube(cols[nc], p)]), r) for ib, nc in pend for p, r in todas})
    with ctx.Pool(a.hilos) as pool:
        gotas = dict(pool.imap_unordered(gotas_banda, [(*k, os.path.join(a.luz, "espectro_s3n.npz"), a.juego) for k in claves]))
    for ib in a.bandas:
        faltan = [nc for nc in cols if (ib, nc) in pend]
        if not faltan:
            continue
        m = G.cargar_mapa(os.path.dirname(a.tablas), ib, luz=True)
        nu, dnu = muestra(m["nu"], m["dnu"], a.salto)
        lineas = {g: G._lineas_banda(a.hitran, g, H.BANDAS_LUZ[ib]) for g in ML.GASES}
        cortes = [slice(i, min(i + TROZO, len(nu))) for i in range(0, len(nu), TROZO)]
        if len(cortes) > 1 and cortes[-1].stop - cortes[-1].start < 1000:
            cortes[-2:] = [slice(cortes[-2].start, len(nu))]
        for nc in faltan:
            plan[ib, nc] = [len(cortes), 0.0, 0.0]
        for sl in cortes:
            cerca = {g: MP._lineas_cerca(par, nu[sl][0], nu[sl][-1]) for g, par in lineas.items()}
            for nc in faltan:
                col = cols[nc]
                gt = {(capa_nube(col, p), r): gotas[ib, float(col["Tm"][capa_nube(col, p)]), r] for p, r in todas}
                yield (ib, nc), a.hitran, a.luz, nu[sl], dnu[sl], cerca, col, gt, a.juego


def fichero(salida, ib, nc):
    return os.path.join(salida, f"disp_b{ib:02d}_{nc}.npz")


def informe(a, cols, TL, tab_gotas, S0):
    fr = TL.fraccion_banda[a.bandas]
    fr = fr / TL.fraccion_banda.sum()
    L = [f"Luz con dispersion, tablas - numero de onda a numero de onda; S0 = {S0:.1f} W/m2; W/m2 y K/dia (hasta "
         f"{ML.P_CALENTAMIENTO:g} hPa, sin las capas con nube)",
         f"{'columna':14s}{'caso':11s}{'mu0':>5s}{'sube arriba':>12s}{'error':>7s}{'llega suelo':>12s}{'error':>7s}{'peor':>7s}"
         f"{'dQ rms':>8s}{'nube absorbe':>13s}{'error':>7s}   bandas que mas pesan arriba"]
    bien = True
    for nc, col in cols.items():
        ref = np.array([np.load(fichero(a.salida, ib, nc))["flujos"] for ib in a.bandas])      # (bandas, casos, mu0, 2, niveles)
        tab = np.array([con_tablas(sub_bandas(TL, [ib]), col, sub_gotas(tab_gotas, [ib]), a.juego) for ib in a.bandas])
        for ic, (caso, nubes) in enumerate(JUEGOS[a.juego][1].items()):
            for im, m in enumerate(ML.MU0):
                r, t = ref[:, ic, im] * S0 * m * fr[:, None, None], tab[:, ic, im] * S0 * m * fr[:, None, None]
                R_, T_ = r.sum(0), t.sum(0)
                neto = (T_ - R_)[1] - (T_ - R_)[0]
                q = (neto[:-1] - neto[1:]) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
                ok = np.asarray(col["pm"]) >= ML.P_CALENTAMIENTO
                absorbe = err_abs = 0.0
                for pn, _, _ in nubes:
                    c = capa_nube(col, pn)
                    ok = ok & (np.arange(len(q)) != c)
                    nr = R_[1] - R_[0]
                    absorbe, err_abs = absorbe + nr[c] - nr[c + 1], err_abs + neto[c] - neto[c + 1]
                peor, q_rms = np.abs(T_ - R_).max(), np.sqrt(np.mean(q[ok] ** 2))
                bien = bien and peor < ML.LIMITE_FLUJO and q_rms < ML.LIMITE_CALENTAMIENTO
                por = (t - r)[:, 0, 0]
                o = np.argsort(-np.abs(por))[:3]
                L.append(f"{nc:14s}{caso:11s}{m:5.2f}{R_[0, 0]:12.2f}{(T_ - R_)[0, 0]:+7.2f}{R_[1, -1]:12.2f}{(T_ - R_)[1, -1]:+7.2f}"
                         f"{peor:7.2f}{q_rms:8.3f}{absorbe:13.2f}{err_abs:+7.2f}   "
                         + ", ".join(f"{H.BANDAS_LUZ[a.bandas[k]][0]}: {por[k]:+.2f}" for k in o))
    L.append("CRITERIO: " + ("faltan bandas" if len(a.bandas) < len(H.BANDAS_LUZ) else "SE CUMPLE" if bien else "NO SE CUMPLE"))
    return L


def sub_bandas(TL, bandas):
    """TablasLuz con solo esas bandas y sus pesos normalizados a 1."""
    import copy
    T = copy.copy(TL)
    T.bandas = [TL.bandas[i] for i in bandas]
    T.pesos, T.rayleigh, T.fraccion_estrella = TL.pesos[bandas], TL.rayleigh[bandas], TL.fraccion_estrella[bandas]
    w = TL.peso_luz[bandas]
    T.peso_luz = w / w.sum()
    T.tablas = {g: {**t, "k": t["k"][bandas]} for g, t in TL.tablas.items()}
    return T


def sub_gotas(tg, bandas):
    import copy
    T = copy.copy(tg)
    T.bandas = [tg.bandas[i] for i in bandas]
    T.beta, T.omega, T.g = tg.beta[bandas], tg.omega[bandas], tg.g[bandas]
    return T


TROZO = 50000           # puntos por tramo: con 30 capas y 12 calculos de flujo, poca memoria por proceso


def main():
    import parametros as P
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="La luz con dispersion: tablas frente a linea a linea (Fase 5.2)")
    ap.add_argument("--hitran", default=os.path.join(datos, "hitran"))
    ap.add_argument("--luz", default=os.path.join(datos, "luz"))
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0", "luz"))
    ap.add_argument("--juego", choices=JUEGOS, default="base")
    ap.add_argument("--salida", default=None, help="por defecto, outputs/dispersion_luz (o ..._validacion)")
    ap.add_argument("--bandas", type=int, nargs="*", default=list(range(len(H.BANDAS_LUZ))))
    ap.add_argument("--columnas", nargs="*", default=["ref", "tropical", "polar"])
    ap.add_argument("--gotas", default=None,
                    help="la tabla de las gotas (por banda: datos/optica_gotas_luz.npz); por defecto, optica_gotas_luz_grupos o optica_hielo_luz_grupos")
    ap.add_argument("--salto", type=int, default=1, help="usa uno de cada SALTO numeros de onda (su error se mide con el "
                    "juego base, frente a la referencia completa)")
    ap.add_argument("--hilos", type=int, default=10)
    a = ap.parse_args()
    a.salida = a.salida or os.path.join("outputs", "dispersion_luz" + ("" if a.juego == "base" else "_" + a.juego))
    os.makedirs(a.salida, exist_ok=True)
    todas = ML.columnas()
    cols = {nc: todas[nc] for nc in a.columnas}
    plan, t0 = {}, time.time()
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        for clave, f, luz in pool.imap_unordered(trozo, tareas(a, cols, plan)):
            p = plan[clave]
            p[0], p[1], p[2] = p[0] - 1, p[1] + f, p[2] + luz
            if p[0] == 0:
                np.savez(fichero(a.salida, *clave) + ".tmp.npz", flujos=p[1] / p[2])
                os.replace(fichero(a.salida, *clave) + ".tmp.npz", fichero(a.salida, *clave))
                p[1] = None
                print(f"  banda {clave[0]:2d}, {clave[1]}: {(time.time() - t0) / 60:.1f} min", flush=True)
    S0 = P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    L = informe(a, cols, LT.TablasLuz(a.tablas), O.TablaGotas(a.gotas or os.path.join(
        AQUI, "datos", f"optica_{'hielo' if a.juego == 'hielo' else 'gotas'}_luz_grupos.npz")), S0)
    print("\n".join(L))
    with open(os.path.join(a.salida, "informe.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
