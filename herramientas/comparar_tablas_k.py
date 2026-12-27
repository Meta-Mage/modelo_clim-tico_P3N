# comparar_tablas_k.py -- 4.1.0, Fase 5.2: compara dos carpetas de herramientas/generar_tablas_k.py (mapas y casillas),
# para comprobar que un cambio del codigo (compilarlo, por ejemplo) no cambia las tablas.
#
# Uso (en la carpeta de M3N, con el venv activado):
#     python herramientas/comparar_tablas_k.py REFERENCIA NUEVA [--limite 1e-6]
# Exige las mismas casillas, los mismos mapas (rejilla y grupos identicos) y que cada k difiera menos que el limite, en
# relativo. Sale con codigo 1 si algo no se cumple.

import argparse
import glob
import os
import sys

import numpy as np


def diferencia_relativa(a, b):
    """max |a - b| / max(|a|, |b|); 0 donde los dos son 0; infinito si alguno no es finito o cambia la forma."""
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        return float("inf")
    m = np.maximum(np.abs(a), np.abs(b))
    return float(np.max(np.abs(a - b) / np.where(m > 0, m, 1.0), initial=0.0))


def comparar(ref, nueva, limite=1e-6):
    """(True si todo coincide, lineas del informe)."""
    bien, L = True, []
    for sub in ("mapas", "casillas_mapa"):
        nr, nn = ({os.path.basename(f) for f in glob.glob(os.path.join(c, sub, "*.npz")) if ".tmp" not in f}
                  for c in (ref, nueva))
        if nr != nn or not nr:
            bien = False
            L.append(f"{sub}: no son los mismos archivos ({len(nr)} y {len(nn)}): {sorted(nr ^ nn)[:8]}")
        peor = (0.0, "-")
        for f in sorted(nr & nn):
            with np.load(os.path.join(ref, sub, f)) as a, np.load(os.path.join(nueva, sub, f)) as b:
                if sub == "mapas":
                    ok = all(np.array_equal(a[k], b[k]) for k in ("nu", "dnu", "grupo", "pesos"))
                    if not ok:
                        bien = False
                        L.append(f"{f}: el mapa no es identico")
                    continue
                peor = max(peor, *((diferencia_relativa(a[k], b[k]), f"{f} ({k})") for k in ("k", "perdida")))
        L.append(f"{sub}: {len(nr & nn)} comparados" + (f"; diferencia relativa maxima {peor[0]:.1e} en {peor[1]} "
                                                        f"(limite {limite:g})" if sub != "mapas" else ""))
        bien = bien and peor[0] <= limite
    return bien, L


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Compara dos carpetas de tablas k")
    ap.add_argument("referencia")
    ap.add_argument("nueva")
    ap.add_argument("--limite", type=float, default=1e-6)
    args = ap.parse_args()
    ok, informe = comparar(args.referencia, args.nueva, args.limite)
    print("\n".join(informe))
    print("IGUALES dentro del limite" if ok else "DISTINTAS")
    sys.exit(0 if ok else 1)
