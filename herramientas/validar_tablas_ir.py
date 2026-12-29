# validar_tablas_ir.py -- Fase 5.2: las tablas k del infrarrojo TERMINADAS (generar_tablas_k.py) frente a los flujos linea
# a linea guardados por medir_metodo_k.py, con la interpolacion en la rejilla (T15, T21) y el descarte de lineas (T14).
# Prueba ademas varias formas de tratar los rayos inclinados (T19). Diagnostico: no cambia nada del modelo. Segundos.
#
# Uso (en la carpeta de M3N, con el venv activado):
#     python herramientas/validar_tablas_ir.py [--tablas CARPETA] [--lbl outputs/metodo_k]
# Si la carpeta de --lbl tiene un columnas.npz (columnas_comprobacion.py), se usan esas columnas.
# Con el factor 1,66 se compara con el linea a linea del mismo factor (solo el error de las tablas) y con el de 4 angulos
# (el error completo); las demas cuadraturas, con el de 4 angulos. El criterio se mira con el error completo de lo que
# usa TablasInfrarrojo.flujos (F.ANGULOS, T19).

import argparse
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import columnas_comprobacion as CC   # noqa: E402
import fase52_infrarrojo as F        # noqa: E402
import fase52_referencia as R        # noqa: E402
import medir_metodo_k as MK          # noqa: E402


def jacobi(n, beta=5):
    """[(1/mu, peso)]: cuadratura de Gauss-Jacobi-beta de n angulos para ∫ I 2 mu dmu (Hogan 2023, §2, ec. 10): mu =
    s^((beta+1)/2), con el peso (beta+1) s^beta en s; los pesos suman 1."""
    from scipy.special import roots_jacobi
    x, w = roots_jacobi(n, 0.0, float(beta))
    return list(zip((0.5 * (1.0 + x)) ** (-0.5 * (beta + 1)), w / w.sum()))


MODELO = "2 angulos (T19)"
CUADRATURAS = {MODELO: F.ANGULOS, "factor 1,66": ((F.DIFUSIVIDAD, 1.0),), "Jacobi-5, 3": jacobi(3), "Jacobi-1, 2": jacobi(2, 1),
               "Legendre 2": MK.angulos(2), "Legendre 4": MK.angulos(4)}


def flujos_bandas(TI, col, angulos):
    """(bandas, 2, niveles): flujos de cada banda con las tablas y una cuadratura en angulos [(1/mu, peso)]."""
    gases = [g for g in R.GASES if g in TI.tablas]
    tau = TI.espesores(col["pm"], col["Tm"], {g: col["vmr"][g] * col["n_aire"] for g in gases}, col["vmr"]["H2O"])
    out = np.zeros((len(TI.bandas), 2, len(col["Th"])))
    for ib, (a, b) in enumerate(TI.bandas):
        ok = TI.pesos[ib] > 0
        w = TI.pesos[ib][ok]
        Bh = TI.fraccion(ib, col["Th"])[ok] * F.planck_integral(a, b, col["Th"])[None, :] / w[:, None]
        Bs = TI.fraccion(ib, col["Ts"])[ok][:, 0] * F.planck_integral(a, b, [col["Ts"]])[0] / w
        out[ib] = F.dos_flujos(tau[ib][ok], w, Bh, Bs, angulos=angulos)
    return out


def main():
    ap = argparse.ArgumentParser(description="Valida las tablas k del infrarrojo frente al linea a linea (Fase 5.2)")
    ap.add_argument("--tablas", default=os.path.expanduser("~/Documentos/B3N/datos/tablas_k_4.5.0"))
    ap.add_argument("--lbl", default=os.path.join("outputs", "metodo_k"))
    ap.add_argument("--capas", type=int, default=30)
    a = ap.parse_args()
    TI = F.TablasInfrarrojo(a.tablas)
    faltan = [g for g in R.GASES if g not in TI.tablas]
    if faltan or len(TI.bandas) != 16:
        sys.exit(f"Tablas incompletas: {len(TI.bandas)} bandas; faltan los gases {faltan}")
    lbl = [dict(np.load(os.path.join(a.lbl, f"banda_{ib:02d}.npz"))) for ib in range(16)]
    cab = f"{'':34s}{'dOLR':>9s}{'dSuelo':>9s}{'peor nivel':>12s}{'dQ rms':>9s}{'dQ max':>9s}   (W/m2; K/dia)"

    def fila(nombre, e):
        return f"  {nombre:32s}{e['OLR']:9.3f}{e['suelo']:9.3f}{e['max']:12.3f}{e['q_rms']:9.3f}{e['q_max']:9.3f}"
    bien = True
    f = os.path.join(a.lbl, "columnas.npz")
    columnas = CC.leer(f) if os.path.exists(f) else {nc: R.columna(a.capas, Ts=v) for nc, v in R.COLUMNAS.items()}
    for nc, col in columnas.items():
        res = {f"{b} {nc}": sum(d[f"{b} {nc}"] for d in lbl) for b in ("LBL", "LBL-ang", "MAPA")}
        print(f"\nColumna {nc}\n{cab}")
        print(fila("metodo solo (medir_metodo_k)", MK.errores(res, "MAPA", nc, columnas)))
        for nombre, ang in CUADRATURAS.items():
            f = flujos_bandas(TI, col, ang)
            res[f"T {nc}"] = f.sum(axis=0)
            e = MK.errores(res, "T", nc, columnas, "LBL-ang")
            print(fila(f"completo, {nombre}", e))
            if nombre == MODELO:
                por_banda = f
                bien = bien and e["max"] < MK.LIMITE_FLUJO and e["q_rms"] < MK.LIMITE_CALENTAMIENTO
            elif nombre == "factor 1,66":
                print(fila("  (solo el error de las tablas)", MK.errores(res, "T", nc, columnas)))
        peor = sorted(((np.abs(por_banda[ib] - lbl[ib][f"LBL-ang {nc}"]).max(), ib) for ib in range(16)), reverse=True)[:4]
        print("  bandas con mas error: " + ", ".join(f"{TI.bandas[ib][0]:.0f}-{TI.bandas[ib][1]:.0f} cm-1: {v:.2f}" for v, ib in peor))
    print(f"\nCRITERIO (el de T9, con las tablas terminadas y los dos angulos): {'SE CUMPLE' if bien else 'NO SE CUMPLE'}")


if __name__ == "__main__":
    main()
