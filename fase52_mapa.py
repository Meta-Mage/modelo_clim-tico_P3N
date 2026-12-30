# fase52_mapa.py -- Fase 5.2 (BORRADOR, 13/10/2026; DISENO_FASE_5.2.md §7, decision tecnica T9): las tablas k del
# infrarrojo con un MAPA ESPECTRAL FIJO por banda, como ecCKD (Hogan y Matricardi 2022, JAMES 14, e2022MS003033 ✅t;
# codigo Apache 2.0 leido el 13/10/2026). Lo usa herramientas/generar_tablas_k.py. No se usa todavia en el modelo.
#
# Idea: en cada banda, cada numero de onda se asigna UNA vez a un grupo ("punto g") segun lo hondo que llega su luz en
# una columna de referencia de P3N (fase52_referencia: el nivel donde el espesor optico desde arriba llega a 1;
# fase52_infrarrojo.tabla_mapa). Para cada gas, presion, temperatura (y fraccion de vapor), su coeficiente en cada
# grupo es el que da la misma transmision difusa media del grupo, pesada con Planck a esa temperatura, para la cantidad
# de ese gas que tiene una capa de la columna de referencia a esa presion (el promedio "transmission" de ecCKD); para el
# vapor, que cambia mucho de un sitio a otro, la cantidad es la de la fraccion molar de esa casilla de la tabla. En el
# modelo, el espesor optico de cada grupo es la SUMA de los gases (u_gas * k_gas), y la emision de cada grupo, su
# fraccion de Planck, que con grupos fijos es exacta.
#
# Por que (T9, medido con herramientas/medir_solapamiento.py; DISENO_FASE_5.2.md §7): con el mismo numero de puntos g,
# el error frente al linea a linea es tan pequeño como el de la mejor alternativa (la mezcla ordenada capa a capa), pero
#   - sirve para cualquier composicion (el CO2 se puede cambiar por worldbuilding sin rehacer las tablas: se suman los
#     gases), al contrario que la mezcla ordenada;
#   - cuesta lo mismo que un solo gas, al contrario que el solapamiento aleatorio con reordenacion (que habria que
#     ordenar en cada capa y cada llamada);
#   - la fraccion de Planck de cada grupo es exacta, lo que en las bandas anchas reduce el error del flujo al espacio
#     de -0,75 W/m2 a -0,04 W/m2 (banda de 10-350 cm^-1, columna de referencia).

import numpy as np

import fase52_generador as G
import fase52_infrarrojo as F
import fase52_k as K
import fase52_referencia as R


# 4.5.0 (aprobado por Carlos el 29/12/2026; medido con herramientas/medir_grupos.py, DISENO_FASE_5.2.md §7): el reparto en
# grupos de cada banda del infrarrojo; las que no estan, K16. K16, K32: por profundidad (la clave de clave_mapa), con los
# pesos de fase52_k.nodos_g y, en K32, cada grupo partido en dos. G16, G32: 8 o 16 por profundidad, y cada uno en dos
# segun el gas que mas absorbe hasta esa profundidad sea o no el principal de la banda (el que lo es en mas anchura).
# Separar por gas es la idea de ecCKD (Hogan y Matricardi 2022, §2.7 ✅). 352 grupos en las 16 bandas (antes, 256).
REPARTO_IR = {(500, 630): "G32", (700, 820): "K32", (980, 1080): "G32", (1080, 1180): "G32", (1180, 1390): "K32",
              (1800, 2080): "K32", (2390, 2600): "G16"}


def repartir(clave, dnu, reparto="K16", gas=None, n_gases=1):
    """(grupo de cada numero de onda, cuantos grupos). gas: el indice del que mas absorbe en cada uno (solo G16 y G32)."""
    _, pesos = K.nodos_g()
    n = int(reparto[1:])
    if reparto == "K16":
        return F.agrupar_mapa(clave, dnu, pesos), n
    if reparto not in ("K32", "G16", "G32"):
        raise ValueError(f"reparto desconocido: {reparto}")
    prof = F.agrupar_mapa(clave, dnu, np.repeat(pesos / 2, 2))               # 32 partes
    if reparto == "K32":
        return prof, n
    principal = int(np.bincount(gas, weights=dnu, minlength=n_gases).argmax())
    return (prof // (64 // n)) * 2 + (gas != principal), n


def repartir_cortes(clave, dnu, reparto, gas, nombres):
    """(grupo, cuantos grupos) con cortes a medida (4.6.0, la luz: fase52_reparto_luz). reparto: "H2O:0,12,128;O2:0,128": por
    cada gas que domina (el que mas absorbe hasta la profundidad de la clave; gas: su indice en 'nombres'), los bordes
    de sus grupos en celdas de profundidad: los 16 grupos de fase52_k.nodos_g, cada uno en 8 partes iguales. Un numero
    de onda dominado por un gas sin cortes (solo si se cambian los gases) va con los del primero."""
    pesos = np.repeat(K.nodos_g()[1] / 8, 8)
    celda = F.agrupar_mapa(clave, dnu, pesos)
    grupo, n, hechos = np.zeros(len(celda), dtype=np.int64), 0, []
    for parte in reparto.split(";"):
        g, bordes = parte.split(":")
        bordes = np.array([int(x) for x in bordes.split(",")])
        if bordes[0] != 0 or bordes[-1] != len(pesos) or np.any(np.diff(bordes) <= 0):
            raise ValueError(f"cortes mal escritos: {parte}")
        s = gas == nombres.index(g) if g in nombres else np.zeros(len(celda), dtype=bool)
        if not hechos:
            primero = bordes
        grupo[s] = n + np.searchsorted(bordes, celda[s], side="right") - 1
        n += len(bordes) - 1
        hechos.append(s)
    resto = ~np.any(hechos, axis=0)
    grupo[resto] = np.searchsorted(primero, celda[resto], side="right") - 1
    return grupo, n


def _lineas_cerca(par, a, b):
    """Las lineas de un gas con centro a menos de 25 cm^-1 del tramo [a, b] (las demas no llegan: corte T13)."""
    lineas, iso = par
    if lineas is None:
        return par
    m = (lineas["nu0"] > a - 25.0) & (lineas["nu0"] < b + 25.0)
    return {k: v[m] for k, v in lineas.items()}, iso


def mapa_banda(datos, banda, mtckd, n_capas=30, umbral_tau=1.0, k_extra=None, trozo=None,
               reparto="K16"):
    """El mapa de la banda con la columna de referencia: dict con nu, dnu (la rejilla comun, T12 con las anchuras de la
    capa de arriba de todos los gases), grupo de cada nu, pesos de cada grupo (fraccion de la banda), y la presion y la
    cantidad de cada gas de cada capa de la columna (para el promedio).
    umbral_tau: el espesor optico desde arriba que define lo hondo que llega cada numero de onda (1 en el infrarrojo;
    0,25 en la luz, como ecCKD: test/reorder_spectrum_sw.sh, threshold_optical_depth=0.25, leido el 13/10/2026 ✅).
    k_extra: {gas: funcion (nu, T, p_hPa) -> k por molecula del gas} que se suma (el ozono en el ultravioleta y el
    visible; "CIA", por molecula de aire). trozo: si se da, la rejilla se recorre en tramos de ese numero de puntos (la
    clave de cada numero de onda solo depende de el; el reparto en grupos se hace al final con toda la banda): para
    las bandas anchas de la luz, que no caben enteras en memoria. reparto: el de 'repartir' o, si lleva ":", el de
    'repartir_cortes'; los que separan por gas necesitan trozo."""
    col = R.columna(n_capas, Ts=R.COLUMNAS["ref"])
    nu, dnu = R.rejilla_comun(datos, banda, col)
    k_extra = k_extra or {}

    por_gas = reparto[0] == "G" or ":" in reparto
    nombres = list(datos) + [g for g in k_extra if g not in datos]
    if por_gas and trozo is None:
        raise ValueError("los repartos por gas se hacen por trozos")

    def tau_de(nu_t, datos_t, k_extra=k_extra):
        tau = np.zeros((n_capas, len(nu_t)))           # la suma de los gases, gas a gas (asi cabe en memoria)
        for gas, par in datos_t.items():
            tau += sum(R.espesores({gas: par}, nu_t, col, mtckd).values(), np.zeros((n_capas, len(nu_t))))
        for gas, fn in k_extra.items():
            u = col["vmr"][gas] * col["n_aire"] if gas in col["vmr"] else col["n_aire"]
            for c in range(n_capas):
                tau[c] += np.maximum(fn(nu_t, col["Tm"][c], col["pm"][c]), 0.0) * u[c]
        return tau

    gas_max = np.zeros(len(nu), dtype=np.int64) if por_gas else None
    if trozo is None:
        tau = tau_de(nu, datos)
        clave = F.clave_mapa(np.vstack([np.zeros(len(nu)), np.cumsum(tau, axis=0)]) / umbral_tau)
    else:
        clave = np.empty(len(nu))
        for i0 in range(0, len(nu), trozo):
            sl = slice(i0, min(i0 + trozo, len(nu)))
            a, b = nu[sl][0] - dnu[sl][0], nu[sl][-1] + dnu[sl][-1]
            cerca = {g: _lineas_cerca(par, a, b) for g, par in datos.items()}
            if por_gas:
                acum = np.zeros((len(nombres), n_capas + 1, len(nu[sl])))
                for ig, g in enumerate(nombres):
                    uno = tau_de(nu[sl], {g: cerca[g]} if g in cerca else {}, {g: k_extra[g]} if g in k_extra else {})
                    np.cumsum(uno, axis=0, out=acum[ig, 1:])
                total = acum.sum(axis=0) / umbral_tau
                llega = total >= 1.0
                nivel = np.where(llega.any(axis=0), llega.argmax(axis=0), n_capas)      # donde se mide la profundidad
                gas_max[sl] = acum[:, nivel, np.arange(total.shape[1])].argmax(axis=0)
                clave[sl] = F.clave_mapa(total)
                continue
            tau = tau_de(nu[sl], cerca)
            clave[sl] = F.clave_mapa(np.vstack([np.zeros(tau.shape[1]), np.cumsum(tau, axis=0)]) / umbral_tau)
    if not np.all(np.isfinite(clave)):            # un NaN se iria a un grupo cualquiera sin avisar
        raise ValueError(f"mapa de la banda {banda}: espesores no finitos")
    if ":" in reparto:
        grupo, n_g = repartir_cortes(clave, dnu, reparto, gas_max, nombres)
    else:
        grupo, n_g = repartir(clave, dnu, reparto, gas_max, len(nombres))
    pesos_mapa = np.bincount(grupo, weights=dnu, minlength=n_g) / dnu.sum()
    u_ref = {gas: col["vmr"][gas] * col["n_aire"] for gas in list(R.GASES) + ["O2"]}
    u_ref["aire"] = col["n_aire"]
    return {"banda": banda, "nu": nu, "dnu": dnu, "grupo": grupo.astype(np.int16), "pesos": pesos_mapa,
            "pm_ref": col["pm"], "u_ref": u_ref}


def u_referencia(mapa, gas, p_hPa):
    """Cantidad del gas (moleculas/cm^2) de una capa de la columna de referencia a la presion p (interpolada en ln p y
    en ln u; fuera de la columna, la de la capa del extremo)."""
    lp = np.log(mapa["pm_ref"])
    lu = np.log(np.maximum(mapa["u_ref"][gas], 1e-300))
    return float(np.exp(np.interp(np.log(p_hPa), lp, lu)))


def k_grupos(lineas, isotopos, mapa, gas, p_hPa, T, vmr_self, u_max, umbral, mtckd=None, peso_fn=None, k_extra=None):
    """k (cm^2/molecula) de un gas en cada grupo del mapa a (p, T, vmr_self), y la cota de lo descartado (T14).
    Vapor: lineas sin pedestal (T4) mas el continuo MT_CKD. peso_fn(nu): el peso del promedio (por defecto, Planck a
    la temperatura T: el infrarrojo; en la luz, el espectro de la estrella). k_extra(nu, T, p_hPa): se suma (ozono)."""
    nu, dnu, grupo = mapa["nu"], mapa["dnu"], mapa["grupo"]
    n_g = len(mapa["pesos"])
    p = p_hPa / 1013.25
    k = np.zeros_like(nu)
    perdida = 0.0
    es_vapor = gas == "H2O"
    if lineas is not None:
        a, b = mapa["banda"]
        for iso, inf in isotopos.items():
            m = (lineas["iso"] == iso) & (lineas["nu0"] > a - 25.0) & (lineas["nu0"] < b + 25.0)
            if not m.any():
                continue
            sub = {kk: v[m] for kk, v in lineas.items()}
            Q_T, Q_ref = G.q_de(inf["T"], inf["Q"], T), G.q_de(inf["T"], inf["Q"], G.T_REF)
            S, c, gL, aD = G.parametros(sub, T, p, vmr_self * p, Q_T, Q_ref, inf["masa_u"])
            q, per = G.descartar(S, u_max, umbral)
            perdida += per
            if len(q):
                k += G.k_rapido(nu, S[q], c[q], gL[q], aD[q], quitar_pedestal=es_vapor)
    if es_vapor:
        k = np.maximum(k, 0.0)
        if mtckd is not None:
            from fase52_continuo import k_continuo
            k += k_continuo(nu, T, p_hPa, vmr_self, mtckd)
    if k_extra is not None:
        k = k + np.maximum(k_extra(nu, T, p_hPa), 0.0)
    if es_vapor:        # el vapor varia mucho: la cantidad del promedio es la de su propia fraccion molar (la de la tabla)
        u = max(vmr_self, 1e-12) * u_referencia(mapa, "aire", p_hPa)
    else:
        u = u_referencia(mapa, gas if gas in mapa["u_ref"] else "aire", p_hPa)
    peso = (nu ** 3 / np.expm1(F.C2 * nu / T) if peso_fn is None else np.asarray(peso_fn(nu), dtype=float)) * dnu
    kg = F.media_transmision_por_grupo((k * u)[None, :], peso, grupo, n_g)[0] / u
    return kg, perdida


def k_grupos_por_tramos(lineas, isotopos, mapa, gas, p_hPa, T, vmr_self, u_max, umbral, mtckd, peso_fn, k_extra, trozo):
    """Como k_grupos (la misma cuenta), con la banda por tramos de 'trozo' puntos: solo hay un tramo en memoria (4.6.0,
    las bandas anchas de la luz; el mapa puede venir de archivos .npy sin cargar)."""
    n_g, es_vapor, perdida = len(mapa["pesos"]), gas == "H2O", 0.0
    if lineas is not None:                           # la cota de lo descartado (T14), con las lineas de toda la banda
        a, b = mapa["banda"]
        for iso, inf in isotopos.items():
            m = (lineas["iso"] == iso) & (lineas["nu0"] > a - 25.0) & (lineas["nu0"] < b + 25.0)
            if m.any():
                S = G.parametros({kk: v[m] for kk, v in lineas.items()}, T, p_hPa / 1013.25, vmr_self * p_hPa / 1013.25,
                                 G.q_de(inf["T"], inf["Q"], T), G.q_de(inf["T"], inf["Q"], G.T_REF), inf["masa_u"])[0]
                perdida += G.descartar(S, u_max, umbral)[1]
    if lineas is None and k_extra is None and not (es_vapor and mtckd is not None):
        return np.zeros(n_g), 0.0
    n = len(mapa["nu"])
    u = max(vmr_self, 1e-12) * u_referencia(mapa, "aire", p_hPa) if es_vapor else \
        u_referencia(mapa, gas if gas in mapa["u_ref"] else "aire", p_hPa)
    absor, trans, total = np.zeros(n_g), np.zeros(n_g), np.zeros(n_g)
    cortes = [slice(i, min(i + trozo, n)) for i in range(0, n, trozo)]
    if len(cortes) > 1 and cortes[-1].stop - cortes[-1].start < 1000:
        cortes[-2:] = [slice(cortes[-2].start, n)]
    for sl in cortes:
        nu, dnu, grupo = (np.array(mapa[x][sl]) for x in ("nu", "dnu", "grupo"))
        lin, _ = _lineas_cerca((lineas, isotopos), nu[0] - dnu[0], nu[-1] + dnu[-1])
        k = np.zeros(len(nu))
        for iso, inf in isotopos.items() if lin is not None else ():
            m = lin["iso"] == iso
            if not m.any():
                continue
            S, c, gL, aD = G.parametros({kk: v[m] for kk, v in lin.items()}, T, p_hPa / 1013.25, vmr_self * p_hPa / 1013.25,
                                        G.q_de(inf["T"], inf["Q"], T), G.q_de(inf["T"], inf["Q"], G.T_REF), inf["masa_u"])
            q, _ = G.descartar(S, u_max, umbral)
            if len(q):
                k += G.k_rapido(nu, S[q], c[q], gL[q], aD[q], quitar_pedestal=es_vapor)
        if es_vapor:
            k = np.maximum(k, 0.0)
            if mtckd is not None:
                from fase52_continuo import k_continuo
                k += k_continuo(nu, T, p_hPa, vmr_self, mtckd)
        if k_extra is not None:
            k = k + np.maximum(k_extra(nu, T, p_hPa), 0.0)
        peso, t = np.asarray(peso_fn(nu), dtype=float) * dnu, -F.DIFUSIVIDAD * k * u
        absor -= np.bincount(grupo, weights=peso * np.expm1(t), minlength=n_g)
        trans += np.bincount(grupo, weights=peso * np.exp(t), minlength=n_g)
        total += np.bincount(grupo, weights=peso, minlength=n_g)
    s = np.where(total > 0, total, 1.0)                                      # fase52_infrarrojo.media_transmision_por_grupo
    a, tr = absor / s, np.where(total > 0, trans / s, 1.0)
    return np.where(a < 0.5, -np.log1p(-np.minimum(a, 0.5)), -np.log(np.maximum(tr, 1e-300))) / F.DIFUSIVIDAD / u, perdida


def fracciones_planck(mapa, T):
    """(grupos, len(T)): fraccion de la emision de la banda que cae en cada grupo, a cada temperatura (exacta: los
    grupos son conjuntos fijos de numeros de onda; la suma de los grupos es 1)."""
    nu, dnu, grupo = mapa["nu"], mapa["dnu"], mapa["grupo"]
    T = np.atleast_1d(np.asarray(T, dtype=float))
    out = np.zeros((len(mapa["pesos"]), len(T)))
    for i, t in enumerate(T):
        B = nu ** 3 / np.expm1(F.C2 * nu / t) * dnu
        out[:, i] = np.bincount(grupo, weights=B, minlength=len(mapa["pesos"])) / B.sum()
    return out


def fracciones_estrella(mapa, peso_fn):
    """(grupos,): fraccion de la luz de la estrella de la banda que cae en cada grupo (peso_fn(nu): el espectro)."""
    nu, dnu, grupo = mapa["nu"], mapa["dnu"], mapa["grupo"]
    S = np.asarray(peso_fn(nu), dtype=float) * dnu
    return np.bincount(grupo, weights=S, minlength=len(mapa["pesos"])) / S.sum()


def rayleigh_grupos(mapa, peso_fn, seccion_fn):
    """(grupos,): seccion eficaz de Rayleigh por molecula de aire en cada grupo, media pesada con la luz de la estrella
    (seccion_fn(lambda_um) en cm^2; en una capa fina, el espesor optico de Rayleigh del grupo es esa media por la
    columna de aire)."""
    nu, dnu, grupo = mapa["nu"], mapa["dnu"], mapa["grupo"]
    S = np.asarray(peso_fn(nu), dtype=float) * dnu
    sig = seccion_fn(1e4 / nu)
    n_g = len(mapa["pesos"])
    num = np.bincount(grupo, weights=S * sig, minlength=n_g)
    den = np.bincount(grupo, weights=S, minlength=n_g)
    return np.where(den > 0, num / np.maximum(den, 1e-300), 0.0)
