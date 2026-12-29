# fase52_luz.py -- Fase 5.2 (BORRADOR, 13/10/2026; DISENO_FASE_5.2.md §3.2, §3.3 y §7): LECTORES Y PRIMEROS CALCULOS
# de los datos de la luz que descarga herramientas/descargar_luz.py (en el PC de Carlos). No se usa todavia en el
# modelo.
#   - El espectro de S3N con los modelos PHOENIX (Husser et al. 2013): lector propio de FITS (sin astropy: solo hace
#     falta el primer bloque de datos, un vector), interpolacion en la temperatura de la estrella y el reparto de su
#     luz entre las bandas de la luz de M3N.
#   - Las secciones eficaces del ozono de Serdyuchenko et al. 2014.
#   - La absorcion inducida por colisiones (CIA) en el formato de HITRAN (Richard et al. 2012, J. Quant. Spectrosc.
#     Radiat. Transf. 113, 1276 ⚠️: cabecera de 100 caracteres por bloque y despues "numero de onda, coeficiente").

import numpy as np

C2_UM_K = 14387.769          # h c / k en µm K (CODATA 2018)


# ---------------------------------------------------------------------------------------------------- FITS minimo
def leer_fits_1d(ruta):
    """El vector del primer bloque (HDU primario) de un FITS: cabecera en bloques de 2880 bytes de tarjetas de 80
    caracteres hasta END; datos en big-endian con BITPIX (-32, -64, 16 o 32), con BSCALE y BZERO si los hay."""
    with open(ruta, "rb") as f:
        tarjetas = {}
        fin = False
        while not fin:
            bloque = f.read(2880)
            if len(bloque) < 2880:
                raise ValueError(f"{ruta}: cabecera FITS incompleta")
            for i in range(0, 2880, 80):
                t = bloque[i:i + 80].decode("ascii", errors="replace")
                clave = t[:8].strip()
                if clave == "END":
                    fin = True
                    break
                if t[8:10] == "= ":
                    valor = t[10:].split("/")[0].strip()
                    tarjetas[clave] = valor
        bitpix = int(tarjetas["BITPIX"])
        naxis = int(tarjetas["NAXIS"])
        n = 1
        for k in range(1, naxis + 1):
            n *= int(tarjetas[f"NAXIS{k}"])
        tipo = {-32: ">f4", -64: ">f8", 16: ">i2", 32: ">i4"}[bitpix]
        datos = np.frombuffer(f.read(n * abs(bitpix) // 8), dtype=tipo).astype(float)
    if len(datos) != n:
        raise ValueError(f"{ruta}: faltan datos")
    escala = float(tarjetas.get("BSCALE", 1.0))
    cero = float(tarjetas.get("BZERO", 0.0))
    return datos * escala + cero


# ---------------------------------------------------------------------------------------------------- la estrella
def espectro_phoenix(ruta_onda, modelos, T):
    """(longitud de onda en µm, flujo) a la temperatura T interpolando el logaritmo del flujo linealmente en la
    temperatura entre los dos modelos que la rodean. modelos: {Teff: ruta del FITS}. La longitud de onda de PHOENIX
    viene en Å (vacio) y el flujo en erg/s/cm^2/cm; aqui solo importa la FORMA (se normaliza despues)."""
    lam = leer_fits_1d(ruta_onda) * 1e-4
    ts = sorted(modelos)
    if not ts[0] <= T <= ts[-1]:
        raise ValueError(f"T = {T} fuera de los modelos ({ts[0]}-{ts[-1]} K)")
    i = max(j for j in range(len(ts) - 1) if ts[j] <= T) if T < ts[-1] else len(ts) - 2
    t0, t1 = ts[i], ts[i + 1]
    f0, f1 = leer_fits_1d(modelos[t0]), leer_fits_1d(modelos[t1])
    w = (T - t0) / (t1 - t0)
    flujo = np.exp((1 - w) * np.log(np.maximum(f0, 1e-300)) + w * np.log(np.maximum(f1, 1e-300)))
    return lam, flujo


def integral_acumulada(lam_um, flujo_lam, T_cola):
    """(funcion I(l), total): I(l) = integral del flujo por longitud de onda desde el principio del modelo hasta l (µm),
    por trapecios; lo que queda mas alla del ultimo punto del modelo (5,5 µm en PHOENIX) se completa con la cola de
    cuerpo negro a T_cola, escalada para coincidir con el flujo medio del ultimo 1 % del modelo. total = I(infinito).
    I admite vectores."""
    lam = np.asarray(lam_um, dtype=float)
    F = np.asarray(flujo_lam, dtype=float)
    orden = np.argsort(lam)
    lam, F = lam[orden], F[orden]
    acumulado = np.concatenate([[0.0], np.cumsum(0.5 * (F[1:] + F[:-1]) * np.diff(lam))])

    def planck(l):
        return l ** -5 / np.expm1(C2_UM_K / (l * T_cola))
    sel = lam > lam[-1] * 0.99
    escala = np.mean(F[sel]) / np.mean(planck(lam[sel]))
    l_cola = np.geomspace(lam[-1], lam[-1] * 1e3, 20001)
    p = planck(l_cola) * escala
    acum_cola = acumulado[-1] + np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(l_cola))])
    total = float(acum_cola[-1])

    def integral_hasta(l):
        l = np.asarray(l, dtype=float)
        return np.where(l <= lam[-1], np.interp(l, lam, acumulado), np.interp(l, l_cola, acum_cola))
    return integral_hasta, total


def fracciones_bandas(lam_um, flujo_lam, bandas_cm1, T_cola):
    """Fraccion de la luz de la estrella en cada banda (cm^-1), con integral_acumulada. Devuelve (fracciones por banda,
    fraccion total cubierta por las bandas)."""
    I, total = integral_acumulada(lam_um, flujo_lam, T_cola)
    fr = np.array([(float(I(1e4 / a)) - float(I(1e4 / b))) / total for a, b in bandas_cm1])
    return fr, float(fr.sum())


def espectro_numero_de_onda(lam_um, flujo_lam, bordes_cm1, T_cola):
    """La luz de la estrella en tramos de numero de onda (bordes crecientes, cm^-1): fraccion del flujo TOTAL de la
    estrella por cm^-1 en cada tramo (el flujo integrado en el tramo, dividido por su anchura). Mas alla del ultimo
    punto del modelo, la cola de cuerpo negro de integral_acumulada; por debajo del primero (≈ 0,05 µm en PHOENIX),
    nada."""
    I, total = integral_acumulada(lam_um, flujo_lam, T_cola)
    bordes = np.asarray(bordes_cm1, dtype=float)
    acum = I(1e4 / bordes)                     # decreciente con nu
    return (acum[:-1] - acum[1:]) / total / np.diff(bordes)


# ---------------------------------------------------------------------------------------------------- el ozono
def leer_serdyuchenko(ruta):
    """(longitud de onda en nm (vacio), temperaturas en K (293 ... 193), secciones (temperaturas, longitudes) en
    cm^2/molecula). Las lineas que no empiezan por un numero (cabeceras) se saltan."""
    filas = []
    with open(ruta, encoding="latin-1") as f:
        for linea in f:
            p = linea.split()
            if not p:
                continue
            try:
                v = [float(x) for x in p]
            except ValueError:
                continue
            if len(v) == 12:
                filas.append(v)
    a = np.array(filas)
    if a.ndim != 2 or len(a) < 10:
        raise ValueError(f"{ruta}: no tiene las 12 columnas esperadas")
    return a[:, 0], np.arange(293.0, 192.0, -10.0), a[:, 1:].T


def seccion_ozono(lam_nm, T, datos):
    """Seccion eficaz del ozono (cm^2) a la temperatura T, interpolando linealmente en T (fuera, la del extremo) y en
    longitud de onda."""
    l, Ts, s = datos
    T = float(np.clip(T, Ts.min(), Ts.max()))
    i = int(np.clip(np.searchsorted(-Ts, -T) - 1, 0, len(Ts) - 2))       # Ts decreciente
    w = (Ts[i] - T) / (Ts[i] - Ts[i + 1])
    fila = (1 - w) * s[i] + w * s[i + 1]
    return np.interp(lam_nm, l, fila, left=np.nan, right=np.nan)


def k_ozono(datos):
    """Funcion k(nu cm^-1, T, p_hPa) -> cm^2/molecula del ozono de Serdyuchenko (para fase52_mapa: k_extra). Fuera de
    sus datos (213-1100 nm: 9091-46948 cm^-1), 0: por debajo de 213 nm falta el final de la banda de Hartley (la luz
    de la estrella alli es muy poca: se mide en preparar_espectro_s3n) y por encima de 1100 nm el ozono apenas absorbe
    (sus lineas de HITRAN llegan hasta ~6000 cm^-1 y van aparte)."""
    def k(nu, T, p_hPa):
        v = seccion_ozono(1e7 / np.asarray(nu, dtype=float), T, datos)
        return np.where(np.isfinite(v), np.maximum(v, 0.0), 0.0)
    return k


# ---------------------------------------------------------------------------------------------------- colisiones
def leer_cia(ruta):
    """Bloques de un archivo CIA de HITRAN: lista de dicts {par, T, nu (cm^-1), k (cm^5/molecula^2)}. Cabecera de
    cada bloque: simbolo (20 caracteres), numero de onda minimo y maximo, numero de puntos, temperatura, ..."""
    bloques = []
    with open(ruta, encoding="latin-1") as f:
        lineas = f.read().splitlines()
    i = 0
    while i < len(lineas):
        cab = lineas[i]
        if not cab.strip():
            i += 1
            continue
        par = cab[:20].strip()
        campos = cab[20:].split()
        n = int(campos[2])
        T = float(campos[3])
        datos = np.array([[float(x) for x in lineas[i + 1 + j].split()[:2]] for j in range(n)])
        bloques.append({"par": par, "T": T, "nu": datos[:, 0], "k": datos[:, 1]})
        i += 1 + n
    return bloques


# Donde se corta cada serie que HITRAN da mas alla de su tramo (4.4.0; aprobado por Carlos el 28/12/2026). Segun la tabla 1
# de CIA_Readme_2024.pdf (hitran.org/cia ✅), las transiciones dobles del O2-O2 son: 15 290-16 664 y 16 644-19 628 cm^-1 de
# Thalman y Volkamer (2013), y 20 000-33 670 de Finkenzeller y Volkamer (2022); pero el archivo trae la segunda serie hasta
# ~29 800. {par: [(principio minimo y maximo de los bloques, desde, hasta)]}; 16 655 es el centro del solape de 20 cm^-1
# entre las dos primeras, donde las dos valen ~0.
CORTES_CIA = {"O2-O2": [(15200.0, 15400.0, 0.0, 16655.0), (16600.0, 16800.0, 16655.0, 20000.0)]}


def bandas_cia(bloques):
    """Los bloques agrupados por banda (cada una, por temperatura creciente), tras aplicar CORTES_CIA. Dos bloques son la
    misma banda si se solapan en mas de la mitad del mas corto (la misma absorcion a otra temperatura, con otros limites).
    Un solape menor es ambiguo: error, para no sumar dos veces."""
    lista = []
    for b in bloques:
        nu, k = b["nu"], b["k"]
        for p0, p1, desde, hasta in CORTES_CIA.get(b["par"], []):
            if p0 <= nu[0] <= p1:
                m = (nu >= desde) & (nu < hasta)
                nu, k = nu[m], k[m]
                break
        lista.append({**b, "nu": nu, "k": k})
    bandas = []
    for b in sorted(lista, key=lambda b: (b["nu"][0], b["nu"][-1])):
        suyas = []
        for g in bandas:
            for c in g:
                comun = min(b["nu"][-1], c["nu"][-1]) - max(b["nu"][0], c["nu"][0])
                if comun <= 0:
                    continue
                if comun <= 0.5 * min(b["nu"][-1] - b["nu"][0], c["nu"][-1] - c["nu"][0]):
                    raise ValueError(f"bloques CIA solapados: {c['nu'][0]}-{c['nu'][-1]} y {b['nu'][0]}-{b['nu'][-1]} cm^-1")
                if not any(g is x for x in suyas):
                    suyas.append(g)
        if len(suyas) > 1:
            raise ValueError(f"bloque CIA en dos bandas: {b['nu'][0]}-{b['nu'][-1]} cm^-1")
        if suyas:
            suyas[0].append(b)
        else:
            bandas.append([b])
    for g in bandas:
        g.sort(key=lambda b: b["T"])
        if any(x["T"] == y["T"] for x, y in zip(g[:-1], g[1:])):
            raise ValueError(f"dos bloques CIA a la misma temperatura en {g[0]['nu'][0]}-{g[0]['nu'][-1]} cm^-1")
    return bandas


def k_cia(bloques, nu, T):
    """Coeficiente CIA (cm^5/molecula^2) en nu a la temperatura T: en cada banda (bandas_cia), interpolacion lineal en T
    entre los bloques que la rodean y que cubren nu (fuera de sus temperaturas, el extremo); 0 donde no hay datos."""
    nu = np.asarray(nu, dtype=float)
    out = np.zeros_like(nu)
    for banda in bandas_cia(bloques):
        bordes = sorted({x for b in banda for x in (b["nu"][0], b["nu"][-1])})
        for e0, e1 in zip(bordes[:-1], bordes[1:]):               # en cada tramo cubren siempre los mismos bloques
            dentro = (nu >= e0) & ((nu < e1) | ((nu == e1) & (e1 == bordes[-1])))
            cubren = [b for b in banda if b["nu"][0] <= e0 and b["nu"][-1] >= e1]
            if not dentro.any() or not cubren:
                continue
            Ts = np.array([b["T"] for b in cubren])
            Tc = float(np.clip(T, Ts[0], Ts[-1]))
            j = int(np.clip(np.searchsorted(Ts, Tc) - 1, 0, max(len(Ts) - 2, 0)))
            v = np.interp(nu[dentro], cubren[j]["nu"], cubren[j]["k"])
            if len(cubren) > 1:
                w = (Tc - Ts[j]) / (Ts[j + 1] - Ts[j])
                v = (1 - w) * v + w * np.interp(nu[dentro], cubren[j + 1]["nu"], cubren[j + 1]["k"])
            out[dentro] += np.maximum(v, 0.0)
    return out


K_B_CGS = 1.380649e-16       # erg/K (exacta)


def resumen_cia(bloques):
    """Lista de (par, nu_min, nu_max, temperaturas) por tramo distinto de numero de onda, para ver si hay tramos que se
    solapan (medidas distintas del mismo intervalo) antes de usarlos."""
    por = {}
    for b in bloques:
        por.setdefault((b["par"], round(b["nu"][0], 3), round(b["nu"][-1], 3)), []).append(b["T"])
    return [(par, a, c, sorted(Ts)) for (par, a, c), Ts in sorted(por.items(), key=lambda x: (x[0][0], x[0][1]))]


def k_cia_aire(bloques_por_par, fracciones):
    """Funcion k(nu, T, p_hPa) -> cm^2 por molecula de AIRE de la absorcion inducida por colisiones: la de cada par
    (cm^5/molecula^2) por x_a x_b n, con n = p / (k T) moleculas/cm^3 (el espesor optico de una capa es este k por su
    columna de aire). bloques_por_par: {"O2-O2": bloques, ...}; fracciones: {"O2": x, "N2": x}."""
    def k(nu, T, p_hPa):
        n = p_hPa * 1e3 / (K_B_CGS * T)                    # 1 hPa = 1000 dyn/cm^2
        out = np.zeros(np.shape(nu))
        for par, bl in bloques_por_par.items():
            a, b = par.split("-")
            out = out + k_cia(bl, nu, T) * fracciones[a] * fracciones[b] * n
        return out
    return k
