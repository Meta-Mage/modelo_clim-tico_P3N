# medir_grupos.py -- 4.4.0, Fase 5.2: que reparto en grupos necesitan las tablas k para cumplir el criterio, en el
# infrarrojo (T9) y en la luz (T25). Diagnostico: no cambia el modelo ni las tablas. Plan y regla de eleccion, escritos
# antes de medir, en DISENO_FASE_5.2.md §7.
#
# Una sola pasada linea a linea por banda y columna guarda SUMAS en celdas finas: cada grupo de hoy en SUB partes por
# profundidad, y por el gas que mas absorbe hasta la profundidad de la clave. Como las sumas se suman, despues se evalua
# cualquier reparto que junte celdas, en segundos. El linea a linea del infrarrojo es el de medir_metodo_k.py.
#
# Uso:  python herramientas/medir_grupos.py [--luz] [--bandas ...] [--hilos N]       (horas; se puede cortar y relanzar)
#       python herramientas/medir_grupos.py [--luz] --informe                        (segundos)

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
import fase52_infrarrojo as F        # noqa: E402
import fase52_k as K                 # noqa: E402
import fase52_mapa as MP             # noqa: E402
import fase52_referencia as R        # noqa: E402
import generar_tablas_k as G         # noqa: E402
import medir_metodo_luz as ML        # noqa: E402

SUB, N_G, TROZO, MU0 = 8, 16, 200000, ML.MU0
OBJETIVO = {False: (1.5, 0.12), True: (1.5, 0.08)}                         # W/m2, K/dia (infrarrojo, luz)


def gases(luz):
    return ML.GASES if luz else tuple(R.GASES)


def cantidad(col, gas):
    return col["vmr"][gas] * col["n_aire"] if gas in col["vmr"] else col["n_aire"]


def _planck(nu, T):
    return nu ** 3 / np.expm1(F.C2 * nu / T)


def _k(gas, par, nu, col, c, hitran, datos_luz, luz):
    x = col["vmr"][gas][c] if gas in col["vmr"] else 0.0
    k = np.zeros(len(nu)) if par[0] is None else R.k_linea_a_linea(
        *par, nu, col["pm"][c], col["Tm"][c], x, float(cantidad(col, gas).sum()), gas == "H2O", G._mtckd(hitran))
    if luz and gas in ("O3", "CIA"):
        fn = G._datos_luz(datos_luz)[1 if gas == "O3" else 2]
        if fn is not None:
            k = k + np.maximum(fn(nu, col["Tm"][c], col["pm"][c]), 0.0)
    return k


def clave_trozo(args):
    """Primera pasada: la clave de profundidad de cada numero de onda (fase52_infrarrojo.clave_mapa) y el gas que mas
    absorbe hasta esa profundidad, en la columna de referencia."""
    i, hitran, datos_luz, luz, nu, lineas, col = args
    gs, n = gases(luz), len(col["pm"])
    acum = np.zeros((len(gs), n + 1, len(nu)))
    for ig, gas in enumerate(gs):
        u = cantidad(col, gas)
        for c in range(n):
            acum[ig, c + 1] = acum[ig, c] + _k(gas, lineas[gas], nu, col, c, hitran, datos_luz, luz) * u[c]
    total = acum.sum(axis=0) / (G.UMBRAL_TAU_LUZ if luz else 1.0)
    llega = total >= 1.0
    nivel = np.where(llega.any(axis=0), llega.argmax(axis=0), n)
    return i, F.clave_mapa(total), acum[:, nivel, np.arange(len(nu))].argmax(axis=0)


def celdas_finas(clave, dnu, pesos):
    """La celda de profundidad (0..N_G SUB - 1) de cada numero de onda: los grupos de fase52_infrarrojo.agrupar_mapa,
    cada uno en SUB partes de la misma anchura."""
    return F.agrupar_mapa(clave, dnu, np.repeat(np.asarray(pesos) / SUB, SUB))


def sumas_trozo(args):
    """Segunda pasada: las sumas de un tramo en cada celda fina, para una columna."""
    clave, hitran, datos_luz, luz, nu, dnu, celda, lineas, u_prom, col = args
    gs, n, D = gases(luz), len(col["pm"]), F.DIFUSIVIDAD
    m = N_G * SUB * len(gs)

    def suma(w):
        return np.bincount(celda, weights=w, minlength=m)
    absor, trans = np.zeros((len(gs), n, m)), np.zeros((len(gs), n, m))
    if luz:
        w_luz = G._datos_luz(datos_luz)[0](nu) * dnu
    pesos = [w_luz if luz else _planck(nu, col["Tm"][c]) * dnu for c in range(n)]
    tau = np.zeros((n, len(nu))) if luz else None
    for ig, gas in enumerate(gs):
        u = cantidad(col, gas)
        for c in range(n):
            k = _k(gas, lineas[gas], nu, col, c, hitran, datos_luz, luz)
            t = -D * k * u_prom[ig, c]
            absor[ig, c], trans[ig, c] = suma(-pesos[c] * np.expm1(t)), suma(pesos[c] * np.exp(t))
            if luz:
                tau[c] += k * u[c]
    if not np.all(np.isfinite(absor)):
        raise ValueError(f"espesor no finito: {clave}")
    d = {"absor": absor, "trans": trans, "anchura": suma(dnu)}
    if luz:
        np.cumsum(tau, axis=0, out=tau)
        d["peso"] = suma(w_luz)[None, :]
        d["directa"] = np.array([[suma(w_luz)] + [suma(w_luz * np.exp(-tau[c] / mu)) for c in range(n)] for mu in MU0])
    else:
        d["peso"] = np.array([suma(p) for p in pesos])
        d["B"] = np.array([suma(_planck(nu, T) * dnu) for T in [*col["Th"], col["Ts"]]])
    return clave, d


def _fichero(salida, luz, ib, nc):
    return os.path.join(salida, f"sumas_{'luz' if luz else 'ir'}_b{ib:02d}_{nc}.npz")


def medir(hitran, datos_luz, mapas, salida, luz, bandas, cols, hilos, trozo=TROZO):
    """Hace las bandas que falten. mapas: carpeta de los mapa_bNN.npz (solo se usan su rejilla y sus cantidades)."""
    gs, pesos, ref = gases(luz), K.nodos_g()[1], R.columna(30, Ts=R.COLUMNAS["ref"])
    with mp.get_context("spawn").Pool(hilos) as pool:
        for ib in bandas:
            faltan = [nc for nc in cols if not os.path.exists(_fichero(salida, luz, ib, nc))]
            if not faltan:
                continue
            t0 = time.time()
            with np.load(os.path.join(mapas, f"mapa_b{ib:02d}.npz")) as d:
                nu, dnu, grupo = d["nu"], d["dnu"], d["grupo"]
                mapa = {"pm_ref": d["pm_ref"], "u_ref": {k[6:]: d[k] for k in d.files if k.startswith("u_ref_")}}
            banda = (H.BANDAS_LUZ if luz else H.BANDAS_IR)[ib]
            lineas = {g: G._lineas_banda(hitran, g, banda) for g in gs}
            cortes = [slice(i, min(i + trozo, len(nu))) for i in range(0, len(nu), trozo)]
            if len(cortes) > 1 and cortes[-1].stop - cortes[-1].start < 1000:
                cortes[-2:] = [slice(cortes[-2].start, len(nu))]
            cerca = [{g: MP._lineas_cerca(par, nu[s][0], nu[s][-1]) for g, par in lineas.items()} for s in cortes]
            clave, gas = np.empty(len(nu)), np.empty(len(nu), dtype=np.int64)
            for i, a, b in pool.imap_unordered(clave_trozo, ((i, hitran, datos_luz, luz, nu[s], cerca[i], ref) for i, s in enumerate(cortes))):
                clave[cortes[i]], gas[cortes[i]] = a, b
            if not np.all(np.isfinite(clave)):
                raise ValueError(f"mapa de la banda {banda}: espesores no finitos")
            prof = celdas_finas(clave, dnu, pesos)
            igual = float(np.mean(prof // SUB == grupo))
            celda = prof * len(gs) + gas
            t1, plan = time.time(), {}
            for nc in faltan:
                col = cols[nc]
                plan[nc] = [len(cortes), np.array([[(max(col["vmr"]["H2O"][c], 1e-12) if g == "H2O" else 1.0) * MP.u_referencia(
                    mapa, g if g != "H2O" and g in mapa["u_ref"] else "aire", col["pm"][c]) for c in range(len(col["pm"]))]
                    for g in gs]), None]
            for nc, d in pool.imap_unordered(sumas_trozo, ((nc, hitran, datos_luz, luz, nu[s], dnu[s], celda[s], cerca[i],
                                                            plan[nc][1], cols[nc]) for i, s in enumerate(cortes) for nc in faltan)):
                p = plan[nc]
                p[0] -= 1
                p[2] = d if p[2] is None else {k: p[2][k] + d[k] for k in d}
                if p[0] == 0:
                    f = _fichero(salida, luz, ib, nc)
                    np.savez(f + ".tmp.npz", u_prom=p[1], **p[2])
                    os.replace(f + ".tmp.npz", f)
                    p[2] = None
            yield ib, len(nu), igual, t1 - t0, time.time() - t0


# ------------------------------------------------------------------------------------------- evaluar repartos
def reparto(nombre, dominante, n_gases):
    """El grupo de cada celda fina. K16, K32, K64: por profundidad. G16, G32: 8 o 16 por profundidad, por 2 segun el gas
    que mas absorbe en la celda sea o no 'dominante'."""
    prof, gas = np.repeat(np.arange(N_G * SUB), n_gases), np.tile(np.arange(n_gases), N_G * SUB)
    n = int(nombre[1:])
    if nombre[0] == "K":
        return prof // (N_G * SUB // n)
    return (prof // (N_G * SUB * 2 // n)) * 2 + (gas != dominante)


def dominante(d, n_gases):
    return int(d["anchura"].reshape(-1, n_gases).sum(axis=0).argmax())


def _juntar(x, g, n):
    out = np.zeros(x.shape[:-1] + (n,))
    np.add.at(np.moveaxis(out, -1, 0), g, np.moveaxis(x, -1, 0))
    return out


def tau_grupos(d, g, n, col, luz):
    """Espesor de cada capa y grupo (el promedio de fase52_infrarrojo.media_transmision_por_grupo, sumando los gases)."""
    peso = _juntar(d["peso"], g, n)
    peso = np.where(peso > 0, peso, 1.0)
    a, tr = _juntar(d["absor"], g, n) / peso, _juntar(d["trans"], g, n) / peso
    t = np.where(a < 0.5, -np.log1p(-np.minimum(a, 0.5)), -np.log(np.maximum(tr, 1e-300))) / F.DIFUSIVIDAD
    u = np.array([cantidad(col, x) for x in gases(luz)])
    return (t * (u / d["u_prom"])[:, :, None]).sum(axis=0)


def flujos_ir(d, g, n, col, banda, angulos=None):
    """(2, niveles): los flujos de la banda con ese reparto."""
    w = _juntar(d["anchura"], g, n)
    ok = w > 0
    w = w[ok] / w.sum()
    B = _juntar(d["B"], g, n)[:, ok]
    B = B / B.sum(axis=1, keepdims=True) * F.planck_integral(*banda, np.append(col["Th"], col["Ts"]))[:, None] / w
    return np.array(F.dos_flujos(tau_grupos(d, g, n, col, False)[:, ok].T, w, B[:-1].T, B[-1], angulos=angulos or F.ANGULOS))


def correccion(d_ref, g, n, col_ref):
    """ecCKD §2.9: por capa de la columna de referencia y grupo, el espesor que da la luz directa exacta del grupo con
    mu0 = 0,5, entre el de las tablas. Donde ya no llega luz (< 1e-10), el de la capa de encima."""
    Fd = _juntar(d_ref["directa"][MU0.index(0.5)], g, n)
    tau, f = tau_grupos(d_ref, g, n, col_ref, True), np.ones((len(col_ref["pm"]), n))
    for c in range(len(f)):
        bien = (Fd[c + 1] > 1e-10 * Fd[0]) & (tau[c] > 1e-12)
        f[c] = np.where(bien, 0.5 * np.log(np.where(bien, Fd[c], 1.0) / np.where(bien, Fd[c + 1], 1.0)) / np.where(bien, tau[c], 1.0),
                        f[c - 1] if c else 1.0)
    return f


def directa(d, g, n, col, f=None, pm_ref=None):
    """(linea a linea, con los grupos), (mu0, niveles): fraccion de la luz de la banda."""
    tau = tau_grupos(d, g, n, col, True)
    if f is not None:
        x = np.log(pm_ref)
        tau = tau * np.array([np.interp(np.log(col["pm"]), x, f[:, j]) for j in range(n)]).T
    fr = _juntar(d["peso"][0], g, n) / d["peso"].sum()
    cum = np.vstack([np.zeros(n), np.cumsum(tau, axis=0)])
    lbl = d["directa"].sum(axis=2)
    return lbl / lbl[:, :1], np.array([(fr * np.exp(-cum / mu)).sum(axis=1) for mu in MU0])


def elegir(err, medidas, objetivo, opciones, bandas):
    """La regla de DISENO_FASE_5.2.md §7. err[banda][reparto]: {caso: errores por nivel}. medidas(total) -> (peor flujo,
    peor calentamiento). Devuelve los pasos: [(reparto de cada banda, medidas)]."""
    casos, plan = list(err[bandas[0]]["K16"]), {ib: "K16" for ib in bandas}

    def sin_compensar(p):
        return max(np.max(sum(np.abs(err[ib][p[ib]][c]) for ib in bandas)) for c in casos)

    def total(p):
        return medidas({c: sum(err[ib][p[ib]][c] for ib in bandas) for c in casos})
    pasos = [(dict(plan), total(plan))]
    while not (pasos[-1][1][0] < objetivo[0] and pasos[-1][1][1] < objetivo[1]):
        base, mejor = sin_compensar(plan), None
        for ib in bandas:
            for o in opciones:
                mas = int(o[1:]) - int(plan[ib][1:])
                if o == plan[ib] or mas < 0:
                    continue
                gana = base - sin_compensar({**plan, ib: o})
                nota = gana / max(mas, 1e-3)
                if gana > 1e-9 and (mejor is None or nota > mejor[0]):
                    mejor = (nota, ib, o)
        if mejor is None:
            break
        plan[mejor[1]] = mejor[2]
        pasos.append((dict(plan), total(plan)))
    return pasos


def informe(salida, luz, cols, lbl_de, datos_luz):
    """Tabla de todos los repartos y los pasos de la regla. lbl_de: {columna: carpeta de medir_metodo_k} (infrarrojo)."""
    import parametros as P
    bandas_nu = H.BANDAS_LUZ if luz else H.BANDAS_IR
    bandas = [ib for ib in range(len(bandas_nu)) if all(os.path.exists(_fichero(salida, luz, ib, nc)) for nc in cols)]
    nombres = ["K16", "K32", "K64", "G16", "G32"]
    if luz:
        with np.load(os.path.join(datos_luz, "espectro_s3n.npz")) as e:
            S = e["fraccion_bandas_luz"] / e["fraccion_bandas_luz"].sum() * P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    err = {}                                # err[correccion][banda][reparto][caso]
    for ib in bandas:
        ds = {nc: dict(np.load(_fichero(salida, luz, ib, nc))) for nc in cols}
        dom = dominante(ds["ref"], len(gases(luz)))
        for o in nombres:
            g = reparto(o, dom, len(gases(luz)))
            n = int(g.max()) + 1
            for corr in ((False, True) if luz else (False,)):
                e = err.setdefault(corr, {}).setdefault(ib, {}).setdefault(o, {})
                f = correccion(ds["ref"], g, n, cols["ref"]) if corr else None
                for nc, col in cols.items():
                    if luz:
                        a, b = directa(ds[nc], g, n, col, f, cols["ref"]["pm"])
                        for j, mu in enumerate(MU0):
                            e[nc, mu] = (b[j] - a[j]) * S[ib] * mu
                    else:
                        with np.load(os.path.join(lbl_de[nc], f"banda_{ib:02d}.npz")) as x:
                            e[nc, 0] = flujos_ir(ds[nc], g, n, col, bandas_nu[ib]) - x[f"LBL-ang {nc}"]

    def una(d, nc):
        col = cols[nc]
        neto = d if luz else d[1] - d[0]                                   # hacia abajo
        q = (neto[:-1] - neto[1:]) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
        return np.abs(d).max(), np.sqrt(np.mean(q[col["pm"] >= ML.P_CALENTAMIENTO] ** 2))

    def medidas(total):
        v = [una(d, c[0]) for c, d in total.items()]
        return max(x[0] for x in v), max(x[1] for x in v)
    L = [f"{'Luz' if luz else 'Infrarrojo'}: {len(bandas)} de {len(bandas_nu)} bandas, {len(cols)} columnas. Peor flujo (W/m2) y peor calentamiento rms (K/dia)"]
    for corr, e in err.items():
        L.append(f"\n{'CON la correccion de ecCKD 2.9' if corr else 'Sin correccion'}")
        for o in nombres:
            t = {c: sum(e[ib][o][c] for ib in bandas) for c in e[bandas[0]][o]}
            m, s = medidas(t), max(np.max(sum(np.abs(e[ib][o][c]) for ib in bandas)) for c in t)
            L.append(f"  todas {o}: {m[0]:6.3f} {m[1]:6.3f}   (sin compensar entre bandas {s:6.3f})")
            if o in ("K16", "K64"):
                L += [f"      {nc:16s}{mu or '':>5} " + "{:6.3f} {:6.3f}".format(*una(t[nc, mu], nc)) for nc, mu in t]
        pasos = elegir(e, medidas, OBJETIVO[luz], nombres, bandas)
        for p, m in pasos:
            cambios = ", ".join(f"{bandas_nu[ib][0]}-{bandas_nu[ib][1]}: {o}" for ib, o in p.items() if o != "K16")
            L.append(f"  regla: {sum(int(o[1:]) for o in p.values())} grupos, {m[0]:.3f} W/m2, {m[1]:.3f} K/dia | {cambios or 'como hoy'}")
        m = pasos[-1][1]
        L.append("  OBJETIVO " + ("ALCANZADO" if m[0] < OBJETIVO[luz][0] and m[1] < OBJETIVO[luz][1] else "NO ALCANZADO"))
    return L


# ---------------------------------------------------------------------------------- cortes a medida de la luz (4.6.0)
MAX_TRAMOS = 40                          # por banda y gas dominante


def _cortes_banda(args):
    """Por cada gas que domina en la banda: (banda, gas, coste minimo con 1..MAX_TRAMOS tramos, sus bordes, sus errores). El
    coste de un tramo de celdas de profundidad es su peor error propio en todas las columnas, alturas del sol y niveles
    (flujo o calentamiento, cada uno entre su objetivo); los tramos se eligen por programacion dinamica para que sea
    minima la SUMA de los costes: sin contar con que los errores de unos y otros se compensen."""
    salida, ib, cols, S = args
    ng, nz = len(gases(True)), N_G * SUB
    ds = {nc: dict(np.load(_fichero(salida, True, ib, nc))) for nc in cols}
    I, J = np.triu_indices(nz + 1, 1)
    pos = np.zeros((nz + 1, nz + 1), dtype=int)
    pos[I, J] = np.arange(len(I))
    out = []
    for a in range(ng):
        if ds["ref"]["anchura"].reshape(nz, ng)[:, a].sum() == 0:
            continue

        def tramos(x):                                                     # la suma de x en cada tramo [I, J)
            c = np.cumsum(x.reshape(x.shape[:-1] + (nz, ng))[..., a], axis=-1)
            c = np.concatenate([np.zeros(c.shape[:-1] + (1,)), c], axis=-1)
            return c[..., J] - c[..., I]
        coste, err = np.zeros(len(I)), {}
        for nc, col in cols.items():
            d = ds[nc]
            w = tramos(d["peso"][0])
            s = np.where(w > 0, w, 1.0)
            ab, tr = tramos(d["absor"]) / s, tramos(d["trans"]) / s
            t = np.where(ab < 0.5, -np.log1p(-np.minimum(ab, 0.5)), -np.log(np.maximum(tr, 1e-300))) / F.DIFUSIVIDAD
            u = np.array([cantidad(col, x) for x in gases(True)])
            cum = np.vstack([np.zeros(len(I)), np.cumsum((t * (u / d["u_prom"])[:, :, None]).sum(axis=0), axis=0)])
            lbl = tramos(d["directa"])
            for j, mu in enumerate(MU0):
                e = np.where(w > 0, w * np.exp(-cum / mu) - lbl[j], 0.0) / d["peso"].sum() * S * mu
                q = (e[:-1] - e[1:]) / (col["dp"] / R.G_P3N * R.CP)[:, None] * 86400.0
                q = np.sqrt(np.mean(q[col["pm"] >= ML.P_CALENTAMIENTO] ** 2, axis=0))
                coste = np.maximum(coste, np.maximum(np.abs(e).max(axis=0) / OBJETIVO[True][0], q / OBJETIVO[True][1]))
                err[nc, mu] = e.astype(np.float32)
        C = np.full((nz + 1, nz + 1), np.inf)
        C[I, J] = coste
        f, previos = C[0], []
        costes, bordes = [f[nz]], [[0, nz]]
        for _ in range(2, MAX_TRAMOS + 1):
            m = f[:, None] + C
            previos.append(m.argmin(axis=0))
            f, j, b = m.min(axis=0), nz, [nz]
            for p in previos[::-1]:
                j = int(p[j])
                b.append(j)
            costes.append(f[nz])
            bordes.append([0] + b[::-1])
        errores = [{c: e[:, [pos[x, y] for x, y in zip(b[:-1], b[1:])]].sum(axis=1) for c, e in err.items()} for b in bordes]
        out.append((ib, a, np.array(costes), bordes, errores))
    return out


def cortes_luz(salida, cols, S, hilos=4, bandas=None):
    """El reparto a medida: se van dando grupos al (banda, gas) donde mas baja el coste por grupo añadido, hasta cumplir el
    objetivo. Devuelve ({banda: texto para fase52_mapa.repartir_cortes}, grupos, peor flujo, peor calentamiento)."""
    with mp.get_context("spawn").Pool(hilos) as pool:
        partes = [x for r in pool.map(_cortes_banda, [(salida, ib, cols, S[ib]) for ib in (bandas or range(len(S)))], 1) for x in r]
    n = [1] * len(partes)

    def medidas():
        v = []
        for c in partes[0][4][0]:
            d, col = sum(p[4][k - 1][c] for p, k in zip(partes, n)), cols[c[0]]
            q = (d[:-1] - d[1:]) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
            v.append((np.abs(d).max(), np.sqrt(np.mean(q[col["pm"] >= ML.P_CALENTAMIENTO] ** 2))))
        return max(x[0] for x in v), max(x[1] for x in v)
    while True:
        m = medidas()
        if m[0] < OBJETIVO[True][0] and m[1] < OBJETIVO[True][1]:
            break
        gana = [max(((p[2][k - 1] - p[2][j - 1]) / (j - k), j) for j in range(k + 1, min(k + 6, MAX_TRAMOS) + 1))
                if k < MAX_TRAMOS else (0.0, k) for p, k in zip(partes, n)]
        i = max(range(len(gana)), key=lambda x: gana[x][0])
        if gana[i][0] <= 1e-9:
            raise RuntimeError(f"no se alcanza el objetivo: {m}")
        n[i] = gana[i][1]
    out = {}
    for p, k in sorted(zip(partes, n), key=lambda x: (x[0][0], -len(x[0][3][x[1] - 1]))):
        out.setdefault(p[0], []).append(gases(True)[p[1]] + ":" + ",".join(map(str, p[3][k - 1])))
    return {ib: ";".join(v) for ib, v in out.items()}, sum(n), *m


def main():
    ap = argparse.ArgumentParser(description="Que reparto en grupos necesitan las tablas k (Fase 5.2)")
    ap.add_argument("--luz", action="store_true")
    ap.add_argument("--informe", action="store_true", help="solo el informe, con las bandas que haya")
    ap.add_argument("--cortes", action="store_true", help="elige los cortes a medida de la luz y los escribe (4.6.0; segundos)")
    ap.add_argument("--hitran", default=os.path.expanduser("~/Documentos/B3N/datos/hitran"))
    ap.add_argument("--datos-luz", default=os.path.expanduser("~/Documentos/B3N/datos/luz"))
    ap.add_argument("--bandas", type=int, nargs="+", default=None)
    ap.add_argument("--hilos", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--salida", default=os.path.join("outputs", "grupos"))
    a = ap.parse_args()
    comp = os.path.join("outputs", "metodo_k_comprobacion")
    cols = ML.columnas(os.path.join(comp, "columnas.npz"))
    mapas = os.path.join("outputs", *(("metodo_luz", "luz") if a.luz else ("metodo_k",)), "mapas")
    os.makedirs(a.salida, exist_ok=True)
    t0 = time.time()
    if a.cortes:
        import parametros as P
        with np.load(os.path.join(a.datos_luz, "espectro_s3n.npz")) as e:
            S = e["fraccion_bandas_luz"] / e["fraccion_bandas_luz"].sum() * P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
        cortes, n, flujo, q = cortes_luz(a.salida, cols, S)
        print(f"# {n} grupos; metodo solo, en las columnas usadas para elegir: {flujo:.3f} W/m2, {q:.3f} K/dia")
        for ib, texto in cortes.items():
            print(f"    {H.BANDAS_LUZ[ib]}:\n        \"{texto}\",")
        return
    if not a.informe:
        bandas = a.bandas or range(len(H.BANDAS_LUZ if a.luz else H.BANDAS_IR))
        for ib, n, igual, tc, t in medir(a.hitran, a.datos_luz, mapas, a.salida, a.luz, bandas, cols, a.hilos):
            print(f"banda {ib}: {n / 1e6:.1f} M puntos, mapa igual al de hoy en {100 * igual:.4f} %, {tc / 60:.1f} + "
                  f"{(t - tc) / 60:.1f} min | {(time.time() - t0) / 60:.0f} min en total", flush=True)
    lbl_de = {nc: os.path.join("outputs", "metodo_k") if nc in R.COLUMNAS else comp for nc in cols}
    texto = "\n".join(informe(a.salida, a.luz, cols, lbl_de, a.datos_luz))
    with open(os.path.join(a.salida, f"informe_{'luz' if a.luz else 'ir'}.txt"), "w", encoding="utf-8") as f:
        f.write(texto + "\n")
    print(texto)


if __name__ == "__main__":
    main()
