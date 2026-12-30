# fase52_optica_nubes.py -- Fase 5.2 (BORRADOR, 13/10/2026; DISENO_FASE_5.2.md §3.4 y §7, decision tecnica T18): las
# propiedades opticas de las GOTAS DE AGUA de las nubes POR BANDA, a partir de la teoria de Mie propia
# (fase52_mie.py) y de los indices de refraccion medidos (fase52_indices.py, T17). No se usa todavia en el modelo.
# El hielo no es esferico y tendra su propio tratamiento (T16).
#
# Para una poblacion de gotas (gamma de Hansen y Travis, radio efectivo r_e y varianza efectiva v_e) a la temperatura
# T, en la banda [nu1, nu2] (cm^-1), devuelve:
#   - el coeficiente de extincion MASICO beta (m^2 por kg de agua liquida): el espesor optico de una capa con LWP kg/m^2
#     de agua es tau = beta * LWP, con beta = 3 Q_ext / (4 rho_agua r_e) (Stephens 1978 ⚠️; fase52_mie.optica_poblacion);
#   - el albedo de dispersion simple omega y el factor de asimetria g.
#
# T18 (provisional): promedio "fino" en la banda (thin averaging, Edwards y Slingo 1996, Q. J. R. Meteorol. Soc. 122,
# 689 ⚠️), pesado con la fuente de la banda S(nu): la luz de la estrella en la onda corta, Planck a la temperatura de
# la nube en el infrarrojo:
#     beta = Σ S beta(nu) / Σ S;   omega = Σ S beta omega / Σ S beta;   g = Σ S beta omega g / Σ S beta omega.
# Es exacto en el limite de capa fina. Con nubes gruesas, en la LUZ, un solo valor por banda da hasta 15,6 W/m^2 de error
# (medido, 4.7.0): ahi se usa cada grupo de las tablas en N_SUB partes (promedio_grupos). En el infrarrojo
# basta un valor por banda (medido, 4.8.0).

import numpy as np

import fase52_indices as IND
import fase52_mie as MIE

RHO_AGUA = 1000.0            # kg/m^3
C2 = 1.438776877             # cm K (CODATA 2018)


def planck_nu(nu, T):
    """Forma espectral de Planck por numero de onda (sin constantes: solo sirve de peso)."""
    nu = np.asarray(nu, dtype=float)
    return nu ** 3 / np.expm1(C2 * nu / T)


def puntos_banda(nu1, nu2, n):
    """n numeros de onda en el centro de n tramos iguales de la banda (regla del punto medio)."""
    d = (nu2 - nu1) / n
    return nu1 + d * (np.arange(n) + 0.5)


def optica_monocromatica_agua(nu, r_e_um, T, v_e=0.1, n_radios=400):
    """(beta en m^2/kg, omega, g) de la poblacion de gotas al numero de onda nu (cm^-1)."""
    lam_um = 1e4 / nu
    m = complex(IND.indice_agua(lam_um, T))
    q_ext, omega, g = MIE.optica_poblacion(m, lam_um, r_e_um, v_e=v_e, n_radios=n_radios)
    beta = 3.0 * q_ext / (4.0 * RHO_AGUA * r_e_um * 1e-6)
    return beta, omega, g


def optica_banda_agua(nu1, nu2, r_e_um, T, peso=None, n_nu=20, v_e=0.1, n_radios=400):
    """(beta, omega, g) de la banda [nu1, nu2] (cm^-1) con el promedio de T18. peso: funcion S(nu) de la fuente
    (por defecto, Planck a la temperatura T de la nube)."""
    nu = puntos_banda(nu1, nu2, n_nu)
    S = planck_nu(nu, T) if peso is None else np.asarray(peso(nu), dtype=float)
    if np.any(S < 0) or S.sum() <= 0:
        raise ValueError("el peso de la banda tiene que ser positivo")
    res = np.array([optica_monocromatica_agua(x, r_e_um, T, v_e, n_radios) for x in nu])
    b, w, g = res[:, 0], res[:, 1], res[:, 2]
    beta = np.sum(S * b) / np.sum(S)
    omega = np.sum(S * b * w) / np.sum(S * b)
    gg = np.sum(S * b * w * g) / np.sum(S * b * w)
    return beta, omega, gg


# 4.7.0: las bandas de la LUZ. El peso es la luz de la estrella INTEGRADA en cada tramo de numero de onda. Donde el agua
# casi no absorbe (visible y ultravioleta), 1 - omega (1e-7 a 1e-5) lo ponen en buena parte resonancias muy estrechas de
# la gota; con los mismos radios en todos los numeros de onda no converge (errores de hasta el 70 %, medido). Por eso la
# rejilla de radios se desplaza en cada numero de onda una fraccion distinta de su paso (sucesion de la razon aurea).
R_MAX_LUZ = 3.5              # en r_e: con v_e = 0,1, mas alla queda 2e-7 de la seccion geometrica de la poblacion
AUREA = (5 ** 0.5 - 1) / 2


def puntos_luz(banda):
    """(numeros de onda, radios) para que beta, 1 - omega y g converjan (medido; DISENO_FASE_5.2.md §7)."""
    nu1, nu2 = banda
    if nu1 >= 16000:                      # 1 - omega ~ 1e-6: solo aqui hacen falta tantas gotas
        return 640, 8400
    if nu1 >= 12850:
        return 640, 2100
    return (320, 1050) if nu1 >= 8050 else (160, 520)


def optica_banda_luz(nu1, nu2, r_e_um, T, nu_bordes, S, n_nu=None, n_radios=None, v_e=0.1, fase=0.0):
    """(beta, omega, g) de la banda con el promedio de T18, pesado con el espectro de la estrella (S: luz por cm^-1 en los
    tramos de nu_bordes, de preparar_espectro_s3n). fase (0 a 1): otro escalonado, para medir la convergencia."""
    n0, r0 = puntos_luz((nu1, nu2))
    n_nu, n_radios = n_nu or n0, n_radios or r0
    if nu1 < nu_bordes[0] or nu2 > nu_bordes[-1]:
        raise ValueError("la banda se sale del espectro de la estrella")
    acum = np.concatenate([[0.0], np.cumsum(S * np.diff(nu_bordes))])
    w = np.diff(np.interp(np.linspace(nu1, nu2, n_nu + 1), nu_bordes, acum))
    nu = puntos_banda(nu1, nu2, n_nu)
    m = IND.indice_agua(1e4 / nu, T)
    dr = R_MAX_LUZ * r_e_um / n_radios
    ext = absor = sca_g = 0.0
    for i in range(n_nu):
        r = (np.arange(n_radios) + (fase + i * AUREA) % 1.0) * dr
        area = r ** 2 * MIE.distribucion_gamma(r, r_e_um, v_e)
        area = area / area.sum()
        q = MIE.mie_varios(m[i], 2.0 * np.pi * r * nu[i] * 1e-4)
        ext += w[i] * np.sum(area * q[:, 0])
        absor += w[i] * np.sum(area * (q[:, 0] - q[:, 1]))
        sca_g += w[i] * np.sum(area * q[:, 1] * q[:, 2])
    beta = 3.0 * ext / w.sum() / (4.0 * RHO_AGUA * r_e_um * 1e-6)
    return beta, 1.0 - absor / ext, sca_g / (ext - absor)


N_SUB = 4                    # partes de cada grupo de las tablas de la luz (medido; DISENO_FASE_5.2.md §7, D)


def promedio_grupos(beta, omega, g, W, n_sub=N_SUB):
    """(beta, 1 - omega, g), cada uno (grupos, n_sub), de las gotas en una banda, a partir de sus tramos de numero de onda
    (beta, omega, g: (tramos,)). W (tramos, grupos): luz de la estrella de cada tramo que cae en cada grupo.
    Cada grupo se parte en n_sub partes con la misma luz, ordenando los tramos por lo que absorben las gotas,
    (1 - omega) / (1 - omega g); en cada parte, el promedio fino de T18. Asi una nube gruesa y una fina valen a la vez: un
    solo valor por grupo mezcla numeros de onda donde el agua absorbe mucho y otros donde casi no absorbe.
    Un grupo sin luz lleva los valores de la banda (no pesa)."""
    W = np.asarray(W, dtype=float)
    W = np.where(W.sum(0) > 0, W, W.sum(1, keepdims=True))
    o = np.argsort((1.0 - omega) / (1.0 - omega * g), kind="stable")
    c = np.vstack([np.zeros(W.shape[1]), np.cumsum(W[o], axis=0)])
    c /= c[-1]
    V = np.stack([np.diff(np.clip(c, m / n_sub, (m + 1) / n_sub), axis=0) for m in range(n_sub)], axis=-1)
    V *= n_sub                                                 # (tramos ordenados, grupos, partes): suma 1 en tramos

    def media(x):
        return np.tensordot(V, x[o], (0, 0))
    b, ba, bw = media(beta), media(beta * (1.0 - omega)), media(beta * omega)
    return np.array([b, ba / b, media(beta * omega * g) / bw])


class TablaGotas:
    """La tabla de herramientas/generar_optica_gotas.py (datos/optica_gotas_infrarrojo.npz; para la luz, optica_gotas_luz.npz,
    por banda, y optica_gotas_luz_grupos.npz, por grupo de las tablas de la luz y sus N_SUB partes) y su interpolacion:
    lineal en ln r_e y en T, de beta * r_e (casi constante: Q_ext / rho es lo que varia), de omega y de g. Fuera de la
    rejilla, el extremo (limitacion: por debajo de 2 µm o por encima de 40 µm de radio efectivo)."""

    def __init__(self, ruta=None):
        import os
        ruta = ruta or os.path.join(os.path.dirname(os.path.abspath(__file__)), "datos", "optica_gotas_infrarrojo.npz")
        with np.load(ruta) as d:
            self.beta, self.g = d["beta_m2_kg"].astype(float), d["g"].astype(float)      # (bandas, r_e, T[, grupos, partes])
            self.omega = d["omega"] if "omega" in d else 1.0 - d["coalbedo"].astype(float)
            self.fraccion_estrella = d["fraccion_estrella"] if "fraccion_estrella" in d else None
            self.r_e, self.T = d["r_e_um"], d["T_K"]
            self.bandas = [tuple(b) for b in d["bandas"]]

    @staticmethod
    def _peso(x, nodos):
        x = float(np.clip(x, nodos[0], nodos[-1]))
        i = int(np.clip(np.searchsorted(nodos, x) - 1, 0, len(nodos) - 2))
        return i, (x - nodos[i]) / (nodos[i + 1] - nodos[i])

    def propiedades(self, r_e_um, T):
        """(beta m^2/kg, omega, g), cada uno (bandas,) o (bandas, grupos, partes), para un radio efectivo y una temperatura."""
        ir, fr = self._peso(np.log(r_e_um), np.log(self.r_e))
        it, ft = self._peso(T, self.T)
        r_eff = float(np.clip(r_e_um, self.r_e[0], self.r_e[-1]))

        def bil(a):
            return ((1 - fr) * (1 - ft) * a[:, ir, it] + fr * (1 - ft) * a[:, ir + 1, it]
                    + (1 - fr) * ft * a[:, ir, it + 1] + fr * ft * a[:, ir + 1, it + 1])
        br = bil(self.beta * self.r_e.reshape((-1,) + (1,) * (self.beta.ndim - 2)))
        return br / r_eff, bil(self.omega), bil(self.g)


# ---------------------------------------------------------------------------------------------------- hielo (4.10.0)
class Hielo:
    """Los cristales de hielo: mezcla de 9 formas muy rugosas de Baum et al. 2014, en el archivo de ecRad (datos/hielo_ecrad,
    Apache 2.0; aprobado por Carlos el 30/12/2026). Un dato, como HITRAN. No depende de la temperatura."""

    def __init__(self, ruta=None):
        import os

        from scipy.io import netcdf_file
        ruta = ruta or os.path.join(os.path.dirname(os.path.abspath(__file__)), "datos", "hielo_ecrad",
                                    "baum-general-habit-mixture_ice_scattering.nc")
        with netcdf_file(ruta, mmap=False) as f:
            v = {k: np.array(x[...], dtype=float) for k, x in f.variables.items()}
        o = np.argsort(v["wavenumber"])
        self.nu, self.r_e = v["wavenumber"][o], v["effective_radius"] * 1e6
        self.beta, self.omega, self.g = (v[k][:, o] for k in ("mass_extinction_coefficient", "single_scattering_albedo",
                                                              "asymmetry_factor"))

    def propiedades(self, nu, r_e_um):
        """(beta m^2/kg, omega, g) en cada numero de onda: lineal en el (beta r_e, como TablaGotas) y en el radio; fuera de los
        datos (menos de 101 cm^-1, menos de 5 µm o mas de 60 µm), el extremo."""
        r = float(np.clip(r_e_um, self.r_e[0], self.r_e[-1]))
        i = int(np.clip(np.searchsorted(self.r_e, r) - 1, 0, len(self.r_e) - 2))
        f = (r - self.r_e[i]) / (self.r_e[i + 1] - self.r_e[i])
        x = [np.interp(nu, self.nu, (1 - f) * a[i] + f * a[i + 1]) for a in (self.beta * self.r_e[:, None], self.omega, self.g)]
        return x[0] / r, x[1], x[2]


# ------------------------------------------------------------------------------------------- radio efectivo (T24)
# T24 (provisional): el radio efectivo de las gotas segun Martin, Johnson y Spice 1994 (J. Atmos. Sci. 51, 1823 ✅t:
# r_e = (3 LWC / (4 pi rho_w N k))^(1/3), con k = (r_vol/r_e)^3), con las constantes que usa el IFS del ECMWF
# (ecRad, ifs/liquid_effective_radius.F90 y yoerad.F90, Apache 2.0, leidos el 13/10/2026 ✅):
#   - gotas por cm^3 a partir de los nucleos de condensacion: oceano N = -1,15e-3 CCN^2 + 0,963 CCN + 5,30, con
#     CCN = 50 cm^-3 (N ≈ 51) y k = 0,77; tierra N = -2,10e-4 CCN^2 + 0,568 CCN - 27,9, con CCN = 900 cm^-3
#     (N ≈ 313) y k = 0,69;
#   - la correccion por la lluvia de Wood 2000 (ec. 19), como el IFS;
#   - r_e entre 4 y 30 µm.
# ⚠️ Son valores de la Tierra ACTUAL (calibracion terrestre, c). P3N tiene aire natural preindustrial (ficha §6.4):
# sobre tierra, GOTAS_TIERRA_P3N en lugar de 313 cm^-3 (gotas mas grandes). El modo Tierra sigue con las del IFS.
CCN_OCEANO, CCN_TIERRA = 50.0, 900.0
RE_MIN_UM, RE_MAX_UM = 4.0, 30.0


GOTAS_TIERRA_P3N = 100.0     # cm^-3, aprobado por Carlos el 30/12/2026 (DISENO_FASE_5.2.md §7); probar 80 y 130


def gotas_por_cm3(tierra, ccn=None):
    """Numero de gotas (cm^-3) a partir de los nucleos de condensacion (formulas del IFS)."""
    if tierra:
        c = CCN_TIERRA if ccn is None else ccn
        return -2.10e-4 * c * c + 0.568 * c - 27.9
    c = CCN_OCEANO if ccn is None else ccn
    return -1.15e-3 * c * c + 0.963 * c + 5.30


def radio_efectivo_um(lwc_gm3, tierra, rwc_gm3=0.0, ccn=None, n_gotas=None):
    """Radio efectivo (µm) de las gotas de una nube con agua liquida lwc (g/m^3, dentro de la nube) y lluvia rwc."""
    k = 0.69 if tierra else 0.77
    N = gotas_por_cm3(tierra, ccn) if n_gotas is None else n_gotas          # en P3N, sobre tierra, GOTAS_TIERRA_P3N
    lwc = np.asarray(lwc_gm3, dtype=float)
    rwc = np.asarray(rwc_gm3, dtype=float)
    ratio = (0.222 / k) ** 0.333
    lluvia = np.where(lwc > 1e-6, rwc / np.maximum(lwc, 1e-30), 0.0)
    wood = (1.0 + lluvia) ** 0.666 / (1.0 + 0.2 * ratio * lluvia)
    r3 = 3.0 * (lwc + rwc) / (4.0 * np.pi * N * k)          # g/m^3 y cm^-3 con rho_w = 1e6 g/m^3: en (100 µm)^3
    re = wood * 100.0 * np.cbrt(np.maximum(r3, 0.0))
    return np.clip(np.where(r3 > 1e-30, re, RE_MIN_UM), RE_MIN_UM, RE_MAX_UM)


# T24, hielo (4.10.0; aprobado por Carlos el 30/12/2026): Sun y Rikus 1999, corregida por Sun 2001 ⚠️, con las constantes de ecRad
# (ifs/ice_effective_radius.F90 y yoerad.F90, Apache 2.0, leidos el 30/12/2026 ✅). El IFS usa ademas un diametro minimo de
# 20 + 40 cos(latitud) µm: aqui NO, solo el de 20 µm, porque la latitud no es una causa fisica y en P3N no vale suponerla.
# El maximo son los 60 µm de los datos del hielo (la formula puede dar hasta ~100): limitacion.
RE2DE_HIELO = 0.64952
RE_MIN_HIELO_UM, RE_MAX_HIELO_UM = 20.0 * RE2DE_HIELO, 60.0


def radio_efectivo_hielo_um(iwc_gm3, T):
    """Radio efectivo (µm) de los cristales con iwc g/m^3 de hielo (dentro de la nube) a T kelvin."""
    q = np.maximum(np.asarray(iwc_gm3, dtype=float), 0.0)
    T = np.asarray(T, dtype=float)
    d = (1.2351 + 0.0105 * (T - 273.15)) * (45.8966 * q ** 0.2214 + 0.7957 * q ** 0.2535 * (T - 83.15))
    return np.clip(d * RE2DE_HIELO, RE_MIN_HIELO_UM, RE_MAX_HIELO_UM)
