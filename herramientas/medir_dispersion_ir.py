# medir_dispersion_ir.py -- Fase 5.2: cuanto importa que las gotas de nube DISPERSEN el infrarrojo, y con que error lo tratan
# las formas baratas. Regla fijada antes de medir en DISENO_FASE_5.2.md §7. Diagnostico: no cambia nada del modelo.
#
# Uso: python herramientas/medir_dispersion_ir.py [--juego validacion]      (segundos; necesita outputs/nubes_ir)

import argparse
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [AQUI, os.path.join(AQUI, "herramientas")]
import fase52_infrarrojo as F  # noqa: E402
import fase52_referencia as R  # noqa: E402
import medir_nubes_ir as M  # noqa: E402

A_CHOU = (0.5, 0.3738, 0.0076, 0.1186)          # Chou et al. 1999, ec. 11


def espesor_chou(beta, omega, g):
    """beta (1 - omega f): lo que absorbe la nube mas lo que devuelve hacia atras (Chou et al. 1999, ecs. 11 y 13)."""
    f = sum(a * g ** i for i, a in enumerate(A_CHOU))
    return beta * (1.0 - omega * f)


def exacto(tau, omega, g, Bh, Bs, arriba=0.0, n_ang=8, n_sub=40, tol=1e-6, max_iter=3000):
    """Flujos (U, D) en los seminiveles, (terminos, niveles), con dispersion: ordenadas discretas (n_ang por hemisferio,
    Gauss-Legendre) e iteracion de la fuente. tau, omega, g: (terminos, capas); Bh, Bs: emision (flujo, W/m^2) en los
    seminiveles y del suelo, negro; arriba: flujo isotropo que entra por arriba. Las capas que dispersan se parten en n_sub
    (mas finas en los bordes); la fuente es lineal en tau en cada parte, y la emision, en cada capa, como en dos_flujos."""
    m, n = tau.shape
    x, w = np.polynomial.legendre.leggauss(n_ang)
    mu, w = 0.5 * (x + 1.0), 0.5 * w
    M_ = 2 * n_ang
    corte = g ** M_                                                   # delta-M
    tau, omega = tau * (1.0 - omega * corte), omega * (1.0 - corte) / (1.0 - omega * corte)
    P = np.array([np.polynomial.legendre.Legendre.basis(k)(mu) for k in range(M_)])            # (orden, angulos)
    s = 0.5 * (1.0 - np.cos(np.pi * np.arange(n_sub + 1) / n_sub))
    dt, om, coef, B, nivel = [], [], [], [Bh[:, 0]], [0]
    for c in range(n):
        cortes = s if np.any(omega[:, c] > 0) else np.array([0.0, 1.0])
        ch = np.array([(2 * k + 1) * (g[:, c] ** k - corte[:, c]) / (1.0 - corte[:, c]) for k in range(M_)]).T
        for a, b in zip(cortes[:-1], cortes[1:]):
            dt.append(tau[:, c] * (b - a)); om.append(omega[:, c]); coef.append(ch)
            B.append(Bh[:, c] + (Bh[:, c + 1] - Bh[:, c]) * b)
        nivel.append(len(dt))
    N = len(dt)
    B = np.array(B)[:, :, None]                                       # (niveles, terminos, 1); en unidades de flujo
    xt = np.array(dt)[:, :, None] / mu
    tr, g1 = np.exp(-xt), F._g1(xt)
    om = np.array(om)[:, :, None]
    signo = (-1.0) ** np.arange(M_)
    dispersan = np.array([np.any(o > 0) for o in om])
    J = np.zeros((2, N, 2, m, n_ang))                                 # fuente dispersada: (arriba/abajo, parte, borde, ...)
    I = np.zeros((2, N + 1, m, n_ang))
    antes = None
    for _ in range(max_iter):
        S0, S1 = (1.0 - om) * B[:-1] + J[:, :, 0], (1.0 - om) * B[1:] + J[:, :, 1]
        I[1, 0] = arriba
        for k in range(N):
            I[1, k + 1] = I[1, k] * tr[k] + S1[1, k] * (1 - tr[k]) - (S1[1, k] - S0[1, k]) * g1[k]
        I[0, N] = Bs[:, None]
        for k in range(N - 1, -1, -1):
            I[0, k] = I[0, k + 1] * tr[k] + S0[0, k] * (1 - tr[k]) + (S1[0, k] - S0[0, k]) * g1[k]
        flujo = 2.0 * np.sum(I * (w * mu), axis=-1)
        if antes is not None and np.abs(flujo - antes).max() < tol * max(np.abs(flujo).max(), 1e-300):
            break
        antes = flujo
        for k in np.nonzero(dispersan)[0]:
            for borde in (0, 1):
                u, d = (I[0, k + borde] * w) @ P.T, (I[1, k + borde] * w) @ P.T       # momentos de Legendre
                J[0, k, borde] = 0.5 * om[k] * ((coef[k] * (u + signo * d)) @ P)
                J[1, k, borde] = 0.5 * om[k] * ((coef[k] * (signo * u + d)) @ P)
    else:
        raise RuntimeError("la dispersion no converge")
    return flujo[0][nivel].T, flujo[1][nivel].T


def terminos(TI, col, nubes, tab):
    """Todos los grupos de todas las bandas: (tau gas, extincion, omega y g de la nube, Bh, Bs, pesos)."""
    u = {g: col["vmr"][g] * col["n_aire"] for g in TI.tablas}
    tau = TI.espesores(col["pm"], col["Tm"], u, col["vmr"]["H2O"])
    n = tau.shape[2]
    ext, om, g = np.zeros((3, len(TI.bandas), n))
    for p, lwp, r in nubes:
        c = M.D.capa_nube(col, p)
        b, om[:, c], g[:, c] = tab.propiedades(r, col["Tm"][c])
        ext[:, c] = b * lwp
    sal = []
    for ib, banda in enumerate(TI.bandas):
        ok = TI.pesos[ib] > 0
        w = TI.pesos[ib][ok]
        Bh = TI.fraccion(ib, col["Th"])[ok] * F.planck_integral(*banda, col["Th"])[None, :] / w[:, None]
        Bs = TI.fraccion(ib, col["Ts"])[ok][:, 0] * F.planck_integral(*banda, [col["Ts"]])[0] / w
        rep = [np.broadcast_to(x[ib], (ok.sum(), n)) for x in (ext, om, g)]
        sal.append((tau[ib][ok], *rep, Bh, Bs, w))
    return [np.concatenate(x) for x in zip(*sal)]


def con_dispersion(gas, ext, om, g, Bh, Bs, w, **k):
    """Suma de los flujos exactos con la nube que dispersa (omega de la mezcla con el gas)."""
    U, D = exacto(gas + ext, om * ext / np.maximum(gas + ext, 1e-300), g, Bh, Bs, **k)
    return np.array([w @ U, w @ D])


def main():
    datos = os.path.expanduser("~/Documentos/B3N/datos")
    ap = argparse.ArgumentParser(description="La dispersion del infrarrojo en las gotas de nube (Fase 5.2)")
    ap.add_argument("--tablas", default=os.path.join(datos, "tablas_k_4.5.0"))
    ap.add_argument("--salida", default=None, help="la de medir_nubes_ir.py")
    ap.add_argument("--juego", choices=M.JUEGOS, default="base")
    a = ap.parse_args()
    a.salida = a.salida or os.path.join("outputs", "nubes_ir" + ("_hielo" if a.juego == "hielo" else ""))
    TI, tab, cols = F.TablasInfrarrojo(a.tablas), M.tabla(a.juego), M.columnas()
    ref = [np.load(M.fichero(a, ib)) for ib in range(16)]
    print(f"{'columna':10s}{'caso':11s}| efecto: al espacio, al suelo, peor | error total sin tratarla: peor, dQ | con Chou: peor, dQ | dos flujos con dispersion | "
          "conv.")
    bien = {"sin tratarla": True, "Chou": True, "dos flujos": True}
    for nc, col in cols.items():
        for caso, nubes in M.JUEGOS[a.juego].items():
            if not nubes:
                continue
            gas, ext, om, g, Bh, Bs, w = terminos(TI, col, nubes, tab)
            con = con_dispersion(gas, ext, om, g, Bh, Bs, w)
            sin = con_dispersion(gas, ext * (1 - om), 0 * om, g, Bh, Bs, w)
            conv = np.abs(con_dispersion(gas, ext, om, g, Bh, Bs, w, n_ang=12, n_sub=60)
                          - con_dispersion(gas, ext * (1 - om), 0 * om, g, Bh, Bs, w, n_ang=12) - con + sin).max()
            efecto = con - sin
            verdad = sum(d[nc][list(M.casos_de(a.juego)).index(caso)] for d in ref) + efecto
            capas = [M.D.capa_nube(col, p) for p, _, _ in nubes]
            ok = (np.asarray(col["pm"]) >= M.MK.P_CALENTAMIENTO) & ~np.isin(np.arange(len(col["pm"])), capas)
            fila = []
            for nombre, t, b in (("sin tratarla", ext * (1 - om), 0 * om), ("Chou", espesor_chou(ext, om, g), 0 * om),
                                 ("dos flujos", ext * (1 - om), ext * om * (1 - g) / 2)):
                e = np.array(F.dos_flujos_dispersion(gas + t, b, w, Bh, Bs)) - verdad
                q = F.calentamiento(*e) / (col["dp"] / R.G_P3N * R.CP) * 86400.0
                peor, rms = np.abs(e).max(), np.sqrt(np.mean(q[ok] ** 2))
                bien[nombre] = bien[nombre] and peor < M.MK.LIMITE_FLUJO and rms < M.MK.LIMITE_CALENTAMIENTO
                fila.append(f"{peor:6.2f} {rms:6.3f} (espacio {e[0, 0]:+.2f}, suelo {e[1, -1]:+.2f})")
            print(f"{nc:10s}{caso:11s}| {efecto[0, 0]:+6.2f} {efecto[1, -1]:+6.2f} {np.abs(efecto).max():6.2f} | " + " | ".join(fila)
                  + f" | {conv:.3f}", flush=True)
    print("CRITERIO: " + "; ".join(f"{k}, {'SE CUMPLE' if v else 'NO SE CUMPLE'}" for k, v in bien.items()))


if __name__ == "__main__":
    main()
