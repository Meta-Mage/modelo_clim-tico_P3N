# fase52_generador_nb.py -- 4.1.0, Fase 5.2: los bucles sobre lineas de fase52_generador.k_rapido compilados (numba).
#
# Por que: en las casillas de presion alta cada linea ocupa cientos de miles de puntos de la rejilla fina, y la version
# de numpy recorre los arrays enteros varias veces por linea, casi siempre fuera de la memoria cache del procesador.
# Aqui se hace la MISMA cuenta (T12-T14, mismas formulas, mismas lineas y mismo orden de suma en cada punto), en un solo
# recorrido y por BLOQUES de la rejilla que caben en esa memoria.
#
# El perfil de Voigt es el de scipy (scipy.special.voigt_profile, que usa la misma funcion de Faddeeva, wofz, que
# fase52_lineas.voigt), llamado desde el codigo compilado: no hay ninguna aproximacion nueva. El resultado no es identico
# bit a bit (cambia el orden de alguna multiplicacion), pero coincide al nivel del redondeo: lo comprueban
# test_fase52_generador.py y herramientas/comparar_tablas_k.py.

import ctypes
import math

import numpy as np

try:
    from numba import njit
    from numba.extending import get_cython_function_address
    # double voigt_profile(double x, double sigma, double gamma, int __pyx_skip_dispatch)
    _voigt = ctypes.CFUNCTYPE(ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int)(
        get_cython_function_address("scipy.special.cython_special", "voigt_profile"))
    HAY_NUMBA = True
except (ImportError, ValueError):       # sin numba (o sin esa funcion en scipy), fase52_generador usa numpy
    HAY_NUMBA = False

BLOQUE = 4096       # puntos de la rejilla por bloque (32 kB por array)

if HAY_NUMBA:
    @njit(error_model="numpy")
    def _nucleos(k, nu, S, c, gL, sigma, ped, i0, i1, v0, v1):
        """Suma a k el nucleo de cada linea: Lorentz en [i0, i1) y la diferencia Voigt - Lorentz en [v0, v1)."""
        n, nl = len(nu), len(c)
        for b0 in range(0, n, BLOQUE):
            b1 = min(b0 + BLOQUE, n)
            for l in range(nl):
                j0, j1 = max(i0[l], b0), min(i1[l], b1)
                if j1 <= j0:
                    continue
                ci, si, gl, pl = c[l], S[l], gL[l], ped[l]
                if gl > 0.0:
                    a, g2 = gl / math.pi, gl * gl
                    for j in range(j0, j1):
                        x = nu[j] - ci
                        k[j] += si * (a / (x * x + g2)) - pl
                else:                       # solo Doppler: su parte de Lorentz es 0
                    a, g2 = 0.0, 1.0
                    for j in range(j0, j1):
                        k[j] -= pl
                for j in range(max(v0[l], b0), min(v1[l], b1)):
                    x = nu[j] - ci
                    k[j] += si * (_voigt(x, sigma[l], gl, 0) - a / (x * x + g2))

    @njit(error_model="numpy")
    def _ala(x, si, gl, nucleo, corte, ped):
        ax = abs(x)
        if ax < nucleo or ax >= corte:
            return 0.0
        return (si * (gl / math.pi / (x * x + gl * gl)) if gl > 0.0 else 0.0) - ped

    @njit(error_model="numpy")
    def _alas(k_alas, gruesa, S, c, gL, nucleo, ped, corte, j0, j1):
        for l in range(len(c)):
            for j in range(j0[l], j1[l]):
                k_alas[j] += _ala(gruesa[j] - c[l], S[l], gL[l], nucleo[l], corte, ped[l])

    @njit(error_model="numpy")
    def _bordes(out, nu, gruesa, S, c, gL, nucleo, ped, corte, paso):
        """fase52_generador._corregir_bordes."""
        n_g = len(gruesa)
        f = np.empty(4)
        for l in range(len(c)):
            ci, si, gl, nl, pl = c[l], S[l], gL[l], nucleo[l], ped[l]
            for borde in (ci - nl, ci + nl, ci - corte, ci + corte):
                jb = int(math.floor((borde - gruesa[0]) / paso))
                ja, jz = max(jb - 1, 0), min(jb + 3, n_g)          # nodos gruesos [ja, jz)
                if jz - ja < 2:
                    continue
                i0, i1 = np.searchsorted(nu, gruesa[ja]), np.searchsorted(nu, gruesa[jz - 1])
                if i1 <= i0:
                    continue
                for j in range(ja, jz):
                    f[j - ja] = _ala(gruesa[j] - ci, si, gl, nl, corte, pl)
                j = ja
                for i in range(i0, i1):
                    while j < jz - 2 and nu[i] >= gruesa[j + 1]:
                        j += 1
                    pend = (f[j + 1 - ja] - f[j - ja]) / (gruesa[j + 1] - gruesa[j])
                    out[i] += _ala(nu[i] - ci, si, gl, nl, corte, pl) - (pend * (nu[i] - gruesa[j]) + f[j - ja])


def k_rapido(nu, gruesa, S, c, gL, aD, nucleo, ped, corte, paso, voigt_dopplers):
    """k(nu) en la rejilla fina, con las lineas ya filtradas (las que llegan a la banda). Ver fase52_generador."""
    S, c, gL, aD, nucleo, ped = (np.ascontiguousarray(x, dtype=np.float64) for x in (S, c, gL, aD, nucleo, ped))
    k, k_alas = np.zeros_like(nu), np.zeros_like(gruesa)
    cv = np.minimum(voigt_dopplers * aD, nucleo)
    _nucleos(k, nu, S, c, gL, aD / math.sqrt(2.0 * math.log(2.0)), ped, np.searchsorted(nu, c - nucleo),
             np.searchsorted(nu, c + nucleo), np.searchsorted(nu, c - cv), np.searchsorted(nu, c + cv))
    _alas(k_alas, gruesa, S, c, gL, nucleo, ped, corte, np.searchsorted(gruesa, c - corte),
          np.searchsorted(gruesa, c + corte))
    out = k + np.interp(nu, gruesa, k_alas)
    _bordes(out, nu, gruesa, S, c, gL, nucleo, ped, corte, paso)
    return out
