# medir_nubes_ir.py -- Fase 5.2: las nubes de AGUA en el INFRARROJO con las tablas terminadas (dos angulos, T19) frente al
# linea a linea con 4 angulos. La nube solo absorbe y emite: espesor beta (1 - omega) por su agua (sin dispersion). Criterio
# y casos, fijados antes de medir, en DISENO_FASE_5.2.md §7. Diagnostico: no cambia nada del modelo.
#
# Uso: python herramientas/medir_nubes_ir.py [--salto K] [--bandas ...] [--hilos N] [--juego base|validacion|hielo]
# La referencia usa uno de cada K numeros de onda de los mapas; el informe da su error, medido sin nubes frente a la
# referencia completa de medir_metodo_k.py (--completa). Se puede cortar y relanzar (guarda cada banda).

import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [AQUI, os.path.join(AQUI, "herramientas")]
import fase52_hitran as H  # noqa: E402
import fase52_infrarrojo as F  # noqa: E402
import fase52_mapa as MP  # noqa: E402
import fase52_optica_nubes as O  # noqa: E402
import fase52_referencia as R  # noqa: E402
import generar_tablas_k as G  # noqa: E402
import medir_dispersion_luz as D  # noqa: E402
import medir_metodo_k as MK  # noqa: E402

JUEGOS = {"base": {"despejado": (), "baja_20": ((850.0, 0.020, 10.0),), "baja_100": ((850.0, 0.100, 10.0),),
                   "media_10": ((500.0, 0.010, 10.0),), "media_30": ((500.0, 0.030, 10.0),)},           # hPa, kg/m2, µm
          "validacion": {"r5_10": ((700.0, 0.010, 5.0),), "r20_40": ((600.0, 0.040, 20.0),),
                         "dos_nubes": ((850.0, 0.020, 10.0), (500.0, 0.010, 10.0))}}
CASOS = {k: v for j in JUEGOS.values() for k, v in j.items()}
HIELO = dict([("hielo_fina", ((250.0, 0.010, 20.0),)), ("hielo_media", ((250.0, 0.030, 30.0),)),
                 ("hielo_gruesa", ((300.0, 0.150, 40.0),)), ("hielo_dos", ((250.0, 0.030, 25.0), (450.0, 0.080, 50.0)))])
JUEGOS["hielo"] = {"despejado": (), **HIELO}


def casos_de(juego):
    """Los casos que se calculan juntos (y su orden en los archivos): los de agua o los de hielo."""
    return JUEGOS["hielo"] if juego == "hielo" else CASOS


def tabla(juego):
    return O.TablaGotas(os.path.join(AQUI, "datos", "optica_hielo_infrarrojo.npz") if juego == "hielo" else None)
TRAMOS, TROZO = 160, 10000


def columnas():
    return {nc: R.columna(30, Ts=T) for nc, T in R.COLUMNAS.items()}


def nubes_de(cols, juego="base"):
    """Las (temperatura, radio) de todas las nubes."""
    return sorted({(float(c["Tm"][D.capa_nube(c, p)]), r) for c in cols.values() for x in casos_de(juego).values() for p, _, r in x})


def gotas(args):
    """(tramos, 3): beta, omega y g en cada tramo de la banda."""
    ib, T, r_e, juego = args
    nu = O.puntos_banda(*H.BANDAS_IR[ib], TRAMOS)
    if juego == "hielo":
        return args[:3], np.array(O.Hielo().propiedades(nu, r_e)).T
    return args[:3], np.array([O.optica_monocromatica_agua(x, r_e, T) for x in nu])


def trozo(args):
    """Un tramo: (2, casos o 1, 2, niveles) por columna: con 4 angulos, y sin nubes con el factor 1,66 (para la muestra)."""
    ib, hitran, nu, dnu, lineas, cols, got, juego = args
    a, b = H.BANDAS_IR[ib]
    j = np.clip(((nu - a) / (b - a) * TRAMOS).astype(int), 0, TRAMOS - 1)
    sal = {}
    for nc, col in cols.items():
        tau = np.zeros((len(nu), len(col["pm"])))
        for gas, (lin, iso) in lineas.items():
            u = col["vmr"][gas] * col["n_aire"]
            for c in range(len(u)):
                tau[:, c] += u[c] * R.k_linea_a_linea(lin, iso, nu, col["pm"][c], col["Tm"][c], col["vmr"][gas][c], float(u.sum()),
                                                      gas == "H2O", G._mtckd(hitran))

        def B(T):
            return np.pi * F.C1 * nu[:, None] ** 3 / np.expm1(F.C2 * nu[:, None] / np.atleast_1d(T)[None, :])
        Bh, Bs = B(col["Th"]), B(col["Ts"])[:, 0]
        con = []
        for nubes in casos_de(juego).values():
            t = tau.copy()
            for p, lwp, r in nubes:
                c = D.capa_nube(col, p)
                be, w, _ = got[float(col["Tm"][c]), r][j].T
                t[:, c] += be * (1.0 - w) * lwp
            con.append(F.dos_flujos(t, dnu, Bh, Bs, angulos=MK.angulos(4)))
        sal[nc] = np.array(con), np.array(F.dos_flujos(tau, dnu, Bh, Bs))
    return ib, sal


def tareas(a, bandas, cols, got):
    for ib in bandas:
        m = G.cargar_mapa(a.tablas, ib)
        nu, dnu = D.muestra(m["nu"], m["dnu"], a.salto)
        lineas = {g: G._lineas_banda(a.hitran, g, H.BANDAS_IR[ib]) for g in R.GASES}
        g_ib = {(T, r): v for (i, T, r), v in got.items() if i == ib}
        for i in range(0, len(nu), TROZO):
            s = slice(i, i + TROZO)
            yield ib, a.hitran, nu[s], dnu[s], {g: MP._lineas_cerca(par, nu[s][0], nu[s][-1]) for g, par in lineas.items()}, cols, g_ib, a.juego


def flujos_tablas(TI, col, nubes, espesor, ib):
    """(2, niveles) de una banda con las tablas; espesor(ib, T, r_e): beta (1 - omega), un numero o (grupos, partes)."""
    u = {g: col["vmr"][g] * col["n_aire"] for g in TI.tablas}
    tau = TI.espesores(col["pm"], col["Tm"], u, col["vmr"]["H2O"])[ib]                       # (grupos, capas)
    ab = [(D.capa_nube(col, p), lwp * np.atleast_2d(espesor(ib, float(col["Tm"][D.capa_nube(col, p)]), r))) for p, lwp, r in nubes]
    n = max([x.shape[1] for _, x in ab], default=1)
    tau = np.repeat(tau[:, None], n, axis=1)
    for c, x in ab:
        tau[:, :, c] += x
    ok = TI.pesos[ib] > 0
    w = TI.pesos[ib][ok]
    banda = TI.bandas[ib]
    Bh = TI.fraccion(ib, col["Th"])[ok] * F.planck_integral(*banda, col["Th"])[None, :] / w[:, None]
    Bs = TI.fraccion(ib, col["Ts"])[ok][:, 0] * F.planck_integral(*banda, [col["Ts"]])[0] / w
    return np.array(F.dos_flujos(tau[ok].reshape(-1, tau.shape[2]), np.repeat(w / n, n), np.repeat(Bh, n, 0), np.repeat(Bs, n),
                                 angulos=F.ANGULOS))


def informe(a, TI, cols, espesor, juego):
    """Lineas del informe y si se cumple. espesor: ver flujos_tablas."""
    L = [f"{'columna':10s}{'caso':11s}{'al espacio':>11s}{'error':>7s}{'al suelo':>10s}{'error':>7s}{'peor':>7s}{'dQ rms':>8s}"
         f"{'nube gana':>11s}{'error':>7s}   bandas con mas error"]
    bien = True
    ref = [np.load(fichero(a, ib)) for ib in range(16)]
    for nc, col in cols.items():
        r = np.array([d[nc] for d in ref])                                               # (bandas, casos, 2, niveles)
        for caso, nubes in JUEGOS[juego].items():
            rb = r[:, list(casos_de(juego)).index(caso)]
            d = np.array([flujos_tablas(TI, col, nubes, espesor, ib) for ib in range(16)]) - rb
            e, s = d.sum(0), rb.sum(0)
            de_q, nube = F.calentamiento(*e), F.calentamiento(*s)
            capas = [D.capa_nube(col, p) for p, _, _ in nubes]
            ok = (np.asarray(col["pm"]) >= MK.P_CALENTAMIENTO) & ~np.isin(np.arange(len(de_q)), capas)
            q = np.sqrt(np.mean((de_q / (col["dp"] / R.G_P3N * R.CP) * 86400.0)[ok] ** 2))
            peor = np.abs(e).max()
            bien = bien and peor < MK.LIMITE_FLUJO and q < MK.LIMITE_CALENTAMIENTO
            pb = np.abs(d).max((1, 2))
            L.append(f"{nc:10s}{caso:11s}{s[0, 0]:11.2f}{e[0, 0]:+7.2f}{s[1, -1]:10.2f}{e[1, -1]:+7.2f}{peor:7.2f}{q:8.3f}"
                     f"{nube[capas].sum():11.2f}{de_q[capas].sum():+7.2f}   "
                     + ", ".join(f"{TI.bandas[i][0]:.0f}: {pb[i]:.2f}" for i in np.argsort(-pb)[:3]))
    return L, bien


def fichero(a, ib):
    return os.path.join(a.salida, f"nubes_b{ib:02d}.npz")


def main():
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="Las nubes de agua en el infrarrojo: tablas frente a linea a linea (Fase 5.2)")
    ap.add_argument("--hitran", default=os.path.join(datos, "hitran"))
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0"))
    ap.add_argument("--completa", default=os.path.join("outputs", "metodo_k"))
    ap.add_argument("--salida", default=None, help="por defecto, outputs/nubes_ir (o nubes_ir_hielo)")
    ap.add_argument("--bandas", type=int, nargs="*", default=list(range(16)))
    ap.add_argument("--salto", type=int, default=101)
    ap.add_argument("--juego", choices=JUEGOS, default="base")
    ap.add_argument("--hilos", type=int, default=10)
    a = ap.parse_args()
    a.salida = a.salida or os.path.join("outputs", "nubes_ir" + ("_hielo" if a.juego == "hielo" else ""))
    os.makedirs(a.salida, exist_ok=True)
    cols, t0 = columnas(), time.time()
    faltan = [ib for ib in a.bandas if not os.path.exists(fichero(a, ib))]
    if faltan:
        with mp.get_context("spawn").Pool(a.hilos) as pool:
            got = dict(pool.imap_unordered(gotas, [(ib, *k, a.juego) for ib in faltan for k in nubes_de(cols, a.juego)], chunksize=2))
            res = {}
            for ib, sal in pool.imap_unordered(trozo, tareas(a, faltan, cols, got)):
                x = res.setdefault(ib, {nc: [0.0, 0.0] for nc in cols})
                for nc, (con, un) in sal.items():
                    x[nc] = [x[nc][0] + con, x[nc][1] + un]
        for ib, x in res.items():
            np.savez(fichero(a, ib), **{nc: v[0] for nc, v in x.items()}, **{"un_angulo_" + nc: v[1] for nc, v in x.items()},
                     **{f"gotas_{T}_{r}": v for (i, T, r), v in got.items() if i == ib})
        print(f"{(time.time() - t0) / 60:.1f} min")
    if any(not os.path.exists(fichero(a, ib)) for ib in range(16)):
        return print("faltan bandas")
    for nc in cols:
        e = np.array([np.load(fichero(a, ib))["un_angulo_" + nc] - np.load(os.path.join(a.completa, f"banda_{ib:02d}.npz"))[f"LBL {nc}"]
                      for ib in range(16)])
        pb = np.abs(e).max((1, 2))
        print(f"Error de la muestra, {nc}: {np.abs(e.sum(0)).max():.4f} W/m2 (sumando el peor de cada banda, {pb.sum():.4f}; "
              f"bandas: {' '.join(f'{x:.4f}' for x in pb)})")
    tab = tabla(a.juego)

    def por_banda(ib, T, r):
        b, w, _ = tab.propiedades(r, T)
        return b[ib] * (1.0 - w[ib])
    L, bien = informe(a, F.TablasInfrarrojo(a.tablas), cols, por_banda, a.juego)
    print("\n".join(L) + f"\nCRITERIO: {'SE CUMPLE' if bien else 'NO SE CUMPLE'}")


if __name__ == "__main__":
    main()
