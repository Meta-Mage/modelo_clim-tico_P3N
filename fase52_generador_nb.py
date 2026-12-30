# fase52_generador_nb.py -- 4.1.0, Fase 5.2: los bucles sobre lineas de fase52_generador.k_rapido compilados (numba).
#
# Por que: en las casillas de presion alta cada linea ocupa cientos de miles de puntos de la rejilla fina, y la version
# de numpy recorre los arrays enteros varias veces por linea, casi siempre fuera de la memoria cache del procesador.
# Aqui se hace la MISMA cuenta (T12-T14, mismas formulas, mismas lineas y mismo orden de suma en cada punto), en un solo
# recorrido y por BLOQUES de la rejilla que caben en esa memoria.
#
# El perfil de Voigt es la funcion de Faddeeva, como en fase52_lineas.voigt (hasta la 4.5.0, llamando a la de scipy). 4.6.0: para
# hacer varios puntos a la vez (wofz era casi todo el tiempo de las tablas de la luz), la misma funcion se calcula a mas de
# Z_SERIE anchuras del centro con su serie asintotica (_voigt_lejos) y mas cerca con la serie racional de Weideman (1994,
# SIAM J. Numer. Anal. 31, 1497; la formula ✅ en Al Azah y Chandler-Wilde, arXiv:2010.05659, ec. 79) de 40 terminos (_voigt_cerca). La diferencia con
# scipy es de ~1e-15 del pico de la linea (test_fase52_generador). Asi no hace falta llamar a scipy. El resultado no es identico
# bit a bit (cambia el orden de alguna multiplicacion), pero coincide al nivel del redondeo: lo comprueban
# test_fase52_generador.py y herramientas/comparar_tablas_k.py.

import math

import numpy as np

try:
    from numba import njit
    HAY_NUMBA = True
except ImportError:                     # sin numba, fase52_generador usa numpy
    HAY_NUMBA = False

BLOQUE = 4096       # puntos de la rejilla por bloque (32 kB por array)
Z_SERIE = 8.0       # |x| / (sigma raiz(2)) desde el que se usa la serie: con 14 terminos, el primero que falta es < 1e-15

if HAY_NUMBA:
    N_W = 40
    L_W = math.sqrt(N_W / math.sqrt(2.0))

    def _coeficientes_weideman():
        t = L_W * np.tan(np.arange(-2 * N_W + 1, 2 * N_W) * math.pi / (4 * N_W))
        f = np.concatenate([[0.0], np.exp(-t ** 2) * (L_W ** 2 + t ** 2)])
        return np.real(np.fft.fft(np.fft.fftshift(f)))[1:N_W + 1][::-1] / (4 * N_W)
    A_W = _coeficientes_weideman()                               # del termino de mayor grado al independiente

    @njit(error_model="numpy")
    def _voigt_cerca(k, nu, ci, si, sigma, gl, a, g2, j0, j1, tmp):
        """Como _voigt_lejos, para los puntos cercanos: w(z) = 2 p(Z) / (L - iz)² + 1 / (raiz(pi) (L - iz)), con Z = (L + iz) /
        (L - iz) y p un polinomio de N_W terminos. tmp: (4, 256), de trabajo."""
        r = 1.0 / (sigma * math.sqrt(2.0))
        y, f = gl * r, si * r / math.sqrt(math.pi)
        c0 = 1.0 / math.sqrt(math.pi)
        zr, zi, pr, pi_ = tmp[0], tmp[1], tmp[2], tmp[3]
        dr = L_W + y                                             # L - iz = (L + y) - i t
        for b0 in range(j0, j1, 256):
            n = min(256, j1 - b0)
            for i in range(n):
                t = (nu[b0 + i] - ci) * r
                d = 1.0 / (dr * dr + t * t)
                nr = L_W - y                                     # L + iz = (L - y) + i t
                zr[i], zi[i] = (nr * dr - t * t) * d, t * (nr + dr) * d
                pr[i], pi_[i] = A_W[0], 0.0
            for m in range(1, N_W):
                am = A_W[m]
                for i in range(n):
                    pr[i], pi_[i] = pr[i] * zr[i] - pi_[i] * zi[i] + am, pr[i] * zi[i] + pi_[i] * zr[i]
            for i in range(n):
                x = nu[b0 + i] - ci
                t = x * r
                d = 1.0 / (dr * dr + t * t)
                ur, ui = dr * d, t * d                           # 1 / (L - iz)
                qr, qi = 2.0 * (pr[i] * ur - pi_[i] * ui) + c0, 2.0 * (pr[i] * ui + pi_[i] * ur)
                k[b0 + i] += f * (qr * ur - qi * ui) - si * (a / (x * x + g2))

    @njit(error_model="numpy")
    def _voigt_lejos(k, nu, ci, si, sigma, gl, a, g2, j0, j1):
        """Suma a k si (Voigt - Lorentz) en [j0, j1), todos a mas de Z_SERIE del centro: Voigt = Re w(z) / (sigma raiz(2 pi)),
        z = (x + i gl) / (sigma raiz(2)), con w(z) = i / (raiz(pi) z) Σ_m (2m-1)!! / (2 z²)^m (NIST DLMF 7.12.1 con w(z) =
        e^(-z²) erfc(-iz)), por Horner (desenrollado: asi el compilador lo vectoriza); lo que falta, e^(-z²), es < e^-64."""
        r = 1.0 / (sigma * math.sqrt(2.0))
        y, f = gl * r, si * r / math.pi
        for j in range(j0, j1):
            x = nu[j] - ci
            t = x * r
            d = 1.0 / (t * t + y * y)
            zr, zi = t * d, -y * d                              # 1/z
            qr, qi = 0.5 * (zr * zr - zi * zi), zr * zi         # 1/(2 z²)
            sr, s_i = 1.0, 0.0
            sr, s_i = 1.0 + 27.0 * (qr * sr - qi * s_i), 27.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 25.0 * (qr * sr - qi * s_i), 25.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 23.0 * (qr * sr - qi * s_i), 23.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 21.0 * (qr * sr - qi * s_i), 21.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 19.0 * (qr * sr - qi * s_i), 19.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 17.0 * (qr * sr - qi * s_i), 17.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 15.0 * (qr * sr - qi * s_i), 15.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 13.0 * (qr * sr - qi * s_i), 13.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 11.0 * (qr * sr - qi * s_i), 11.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 9.0 * (qr * sr - qi * s_i), 9.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 7.0 * (qr * sr - qi * s_i), 7.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 5.0 * (qr * sr - qi * s_i), 5.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 3.0 * (qr * sr - qi * s_i), 3.0 * (qr * s_i + qi * sr)
            sr, s_i = 1.0 + 1.0 * (qr * sr - qi * s_i), 1.0 * (qr * s_i + qi * sr)
            k[j] += f * -(zr * s_i + zi * sr) - si * (a / (x * x + g2))

    @njit(error_model="numpy")
    def _nucleos(k, nu, S, c, gL, sigma, ped, i0, i1, v0, v1):
        """Suma a k el nucleo de cada linea: Lorentz en [i0, i1) y la diferencia Voigt - Lorentz en [v0, v1)."""
        n, nl, tmp = len(nu), len(c), np.empty((4, 256))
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
                w0, w1 = max(v0[l], b0), min(v1[l], b1)
                if w1 <= w0:
                    continue
                cerca = Z_SERIE * math.sqrt(2.0) * sigma[l]
                m0 = w0 + np.searchsorted(nu[w0:w1], ci - cerca)
                m1 = w0 + np.searchsorted(nu[w0:w1], ci + cerca)
                _voigt_lejos(k, nu, ci, si, sigma[l], gl, a, g2, w0, m0)
                _voigt_lejos(k, nu, ci, si, sigma[l], gl, a, g2, m1, w1)
                _voigt_cerca(k, nu, ci, si, sigma[l], gl, a, g2, m0, m1, tmp)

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
