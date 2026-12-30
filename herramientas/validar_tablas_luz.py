# validar_tablas_luz.py -- 4.6.0, Fase 5.2: las tablas de la LUZ terminadas (generar_tablas_k.py --luz) frente a la luz
# directa linea a linea guardada por medir_metodo_luz.py, con la interpolacion en la rejilla (T15, T21) y el descarte de
# lineas (T14). Sin dispersion ni nubes. El criterio es el de medir_metodo_luz.py (DISENO_FASE_5.2.md §7). Diagnostico: no
# cambia nada del modelo. Segundos.
#
# Uso: python herramientas/validar_tablas_luz.py --lbl CARPETA --columnas-de columnas.npz [--solo-columnas-de] [--tablas C]

import argparse
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import fase52_hitran as H            # noqa: E402
import fase52_luz_tablas as LT       # noqa: E402
import medir_metodo_luz as ML        # noqa: E402


def directa(TL, col):
    """{banda: (mu0, niveles)}: fraccion de la luz de cada banda que queda en cada nivel, con las tablas."""
    u = {g: col["vmr"][g] * col["n_aire"] if g in col["vmr"] else col["n_aire"] for g in TL.tablas}
    tau = TL.opticas(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], rayleigh=False)[0]
    cum = np.concatenate([np.zeros(tau.shape[:2] + (1,)), np.cumsum(tau, axis=2)], axis=2)
    out = np.array([(TL.fraccion_estrella[:, :, None] * np.exp(-cum / m)).sum(axis=1) for m in ML.MU0])
    return {H.BANDAS_LUZ.index(tuple(int(x) for x in b)): out[:, j] for j, b in enumerate(TL.bandas)}


def main():
    import parametros as P
    ap = argparse.ArgumentParser(description="Valida las tablas de la luz frente al linea a linea (Fase 5.2)")
    ap.add_argument("--tablas", default=os.path.expanduser("~/Documentos/B3N/datos/tablas_k_4.5.0/luz"))
    ap.add_argument("--lbl", default=os.path.join("outputs", "metodo_luz"))
    ap.add_argument("--columnas-de", default=os.path.join("outputs", "metodo_k_comprobacion", "columnas.npz"))
    ap.add_argument("--solo-columnas-de", action="store_true")
    a = ap.parse_args()
    TL = LT.TablasLuz(a.tablas)
    faltan = [g for g in ML.GASES if g not in TL.tablas]
    if faltan or len(TL.bandas) != len(H.BANDAS_LUZ):
        sys.exit(f"Tablas incompletas: {len(TL.bandas)} bandas; faltan los gases {faltan}")
    S0 = P.S3N_LUMINOSIDAD / (4 * np.pi * P.SEMIEJE_MAYOR ** 2)
    print("\n".join(ML.informe(a.lbl, list(range(len(TL.bandas))), ML.columnas(a.columnas_de, a.solo_columnas_de),
                               TL.fraccion_banda / TL.fraccion_banda.sum(), S0, lambda col: directa(TL, col))))


if __name__ == "__main__":
    main()
