# exportar_clima.py -- Fase 4 de M3N (v2.4): exportacion estructurada del
# clima para H3N y otras herramientas.
#
# Uso (4.0.0, DISENO_FASE_4.md §6):
#     python exportar_clima.py                  # clima OFICIAL: la climatologia con el nucleo dinamico (CLIMATOLOGIA_OFICIAL)
#     python exportar_clima.py --carpeta RUTA   # oficial, desde otra climatologia de clima_dinamico.py
#     python exportar_clima.py --dos-capas      # vista rapida: el modelo de 2 capas, simulado (o de la cache)
#     ... --salida RUTA                         # en otro archivo (admite pruebas exploratorias y de sensibilidad)
#
# Siempre con el MAPA ACTIVO de C3N. Escribe en ~/Documentos/B3N/clima_activo/ (simetrico al puente de
# entrada, ~/Documentos/B3N/mapa_activo/):
#     clima_activo_m3n.json     el clima oficial, el que lee H3N
#     clima_2capas_m3n.json     la vista rapida de 2 capas
#
# ================================================================
# FORMATO "m3n-clima", version_formato 1
# ================================================================
# Un unico JSON (decision de Carlos, 03/10/2026). Las series grandes van
# COMPRIMIDAS dentro del propio JSON, porque en texto plano los datos
# horarios pesarian cientos de MB:
#
#   {"codificacion": "int16-centesimas-zlib-base64",
#    "forma": [dias o horas, 36, 72], "datos": "<base64>"}
#
#   -> base64 -> zlib -> enteros de 16 bits (little-endian, orden C:
#      ultimo indice = columna) -> dividir entre 100 = grados C (o metros
#      en el caso del hielo). El valor -32768 significa "sin dato".
#
# Indices: fila 0 = la mas al norte (87.5 N), columna 0 = 177.5 O (igual
# que la rejilla de M3N). Dia d = indice 0..num_dias-1 (dia d+1 del año; 326 dias con el dia de 19,84 h).
# Hora k = dia*24 + hora, instantanea a la hora en punto del MERIDIANO 0.
# v2.4.3: son HORAS DE P3N (1/24 del dia solar, DURACION_HORA s).
# Hora solar local de una celda = hora del meridiano 0 + longitud/15.
#
# La documentacion completa del formato esta en DISENO_FASE_4.md.
#
# 3.16.0 (DISENO_FASE_4.md §5; DISENO_FASE_6.3.md §6.18): la CLIMATOLOGIA con el nucleo dinamico (I16) va en el
# mismo formato (m3n-clima v1) con CLAVES NUEVAS (las existentes no cambian): medias de N años, lluvia, nieve,
# evaporacion, viento y humedad de la capa baja, extremos absolutos de los N años, desviacion entre años, campos
# anuales y la climatologia (años, error, deriva, procedencia).
# 4.0.0 (Fase 6.4): es el clima oficial. Lleva ademas su incertidumbre por el oceano y lo que tiene de provisional.

import hashlib
import json
import os
import subprocess
import sys
import base64
import zlib
from datetime import datetime

import numpy as np

from parametros import *
from rejilla import LATITUDES_GRADOS, LONGITUDES_GRADOS, FILAS, COLUMNAS
from fase1_geografia import TIERRA, ALBEDO_POR_TIPO, INERCIA_POR_TIPO
from fase2_difusion import D_DIFUSION_REFERENCIA
from orbita import info_estaciones, anomalia_media
from cache_simulacion import precalcular_orbita_cacheada, simular_fase2b_cacheada
import fase2b_atmosfera as F2B

FORMATO = "m3n-clima"
VERSION_FORMATO = 1
SIN_DATO = -32768

CARPETA_SALIDA = os.path.expanduser(os.path.join("~", "Documentos", "B3N", "clima_activo"))
RUTA_SALIDA = os.path.join(CARPETA_SALIDA, "clima_activo_m3n.json")
RUTA_SALIDA_DOS_CAPAS = os.path.join(CARPETA_SALIDA, "clima_2capas_m3n.json")      # 4.0.0: vista rapida
CLIMATOLOGIA_OFICIAL = "p3n_3.21.0"      # 4.0.0: carpeta de outputs/clima_dinamico/ del clima oficial (CRITERIO_4.0.0_P3N.md)

# 4.0.0: la incertidumbre del oceano (criterio D; CRITERIO_4.0.0_P3N.md y DISENO_FASE_6.4.md §8.6 y §9), medida con cuatro
# climatologias de 12 años sobre UN mapa: con otro es solo orientativa (incertidumbre()).
INCERTIDUMBRE_OCEANO = {
    "texto": "Entre 50° S y 50° N, el clima de P3N depende poco de los valores del océano (menos de 1 K). Al polo de 60°, "
             "la incertidumbre es de varios grados, hasta más de 10 K, y el hielo marino del sur es muy incierto: según el "
             "océano, va de no existir a el doble, hasta que M3N tenga corrientes (Fase 6.5). La capa de mezcla cambia la "
             "amplitud de las estaciones en menos de 1 K.",
    "metodo": "difusion del oceano y capa de mezcla a la mitad y al doble; climatologias de 12 años menos la oficial (3.21.0, 30 años)",
    "aire2m_global_K": {"difusion_x0.5": -0.51, "difusion_x2": 0.60, "capa_mezcla_x0.5": -0.04, "capa_mezcla_x2": 0.0},
    "aire2m_50S_50N_max_K": 0.68, "aire2m_polar_max_K": 14.38,      # media anual por filas, todas las filas
    "amplitud_estacional_media_K": {"capa_mezcla_x0.5": 0.71, "capa_mezcla_x2": -0.42},
    "hielo_sur_max_millones_km2": {"oficial": 3.98, "difusion_x0.5": 8.01, "difusion_x2": 0.0},
    "fuente": "M3N: CRITERIO_4.0.0_P3N.md (D) y DISENO_FASE_6.4.md §9",
    "medida_con_mapa": {"nombre": "pizarra1", "huella": "851bc12fc081346f"},
}
PROVISIONAL = ["sin nubes (Fase 5.2): sale unos 7 K más cálido que lo buscado, y la estrella se recalibrará después",
               "sin corrientes oceánicas (Fase 6.5)", "sin arrastre de ondas de gravedad (Fase 6.6)"]

# 3.16.0: unidades de cada clave de las series (las de antes: C, y m en el hielo)
UNIDADES = {
    "aire2m_min": "C", "aire2m_media": "C", "aire2m_max": "C", "superficie_min": "C", "superficie_media": "C",
    "superficie_max": "C", "hielo_espesor_m": "m", "aire2m": "C", "superficie": "C",
    "precipitacion_mm_dia": "mm/dia (kg/m2 por dia terrestre de 86400 s)", "nieve_mm_dia": "mm/dia de agua",
    "evaporacion_mm_dia": "mm/dia", "viento_u_baja_m_s": "m/s (hacia el este +)",
    "viento_v_baja_m_s": "m/s (hacia el norte +)", "viento_rapidez_baja_m_s": "m/s",
    "humedad_especifica_baja_g_kg": "g/kg", "humedad_relativa_baja_pct": "% (respecto al agua liquida)",
    "aire2m_min_absoluta": "C", "aire2m_max_absoluta": "C", "superficie_min_absoluta": "C",
    "superficie_max_absoluta": "C", "viento_rapidez_baja_max_m_s": "m/s",
    "aire2m_media_desviacion_entre_anos": "C", "precipitacion_desviacion_entre_anos_mm_dia": "mm/dia",
    "agua_precipitable_kg_m2": "kg/m2",
    "nieve_suelo_cm_agua": "cm de agua equivalente (= kg/m2 / 10; la nieve en tierra llega hasta 1000 kg/m2)",
}


def serie(array):
    """Codifica un array en centesimas, int16, comprimido y en base64."""
    a = np.asarray(array, dtype=np.float64)
    finito = np.isfinite(a)
    centesimas = np.round(np.where(finito, a, 0.0) * 100)
    if np.any(finito & (np.abs(centesimas) > 32767)):
        raise ValueError("valor fuera del rango de int16 en centesimas (|x| > 327.67)")
    enteros = np.where(finito, centesimas, SIN_DATO)
    datos = enteros.astype("<i2").tobytes()
    return {
        "codificacion": "int16-centesimas-zlib-base64",
        "forma": list(a.shape),
        "datos": base64.b64encode(zlib.compress(datos, 6)).decode("ascii"),
    }


def leer_serie(s):
    """Inversa de serie() -- la usan las pruebas y cualquier lector en Python."""
    crudo = np.frombuffer(zlib.decompress(base64.b64decode(s["datos"])), dtype="<i2").reshape(s["forma"])
    return np.where(crudo == SIN_DATO, np.nan, crudo / 100.0)


def version_git():
    try:
        r = subprocess.run(["git", "describe", "--tags", "--always", "--dirty"],
                           capture_output=True, text=True, timeout=5, cwd=os.path.dirname(os.path.abspath(__file__)))
        return r.stdout.strip() or "sin git"
    except (OSError, subprocess.SubprocessError):
        return "sin git"


def huella_mapa(tipo, altitud):
    """Identifica la geografia exacta con la que se simulo."""
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(tipo, dtype=np.int8).tobytes())
    h.update(np.ascontiguousarray(np.round(altitud, 3), dtype=np.float64).tobytes())
    return h.hexdigest()[:16]


def astronomia_diaria(datos_orbita, num_dias, paso_tiempo):
    """Declinacion solar y flujo en lo alto de la atmosfera a mediodia
    (hora 12 del meridiano 0) de cada dia, y distancia a S3N."""
    pasos_dia = round(ROTACION_PERIODO / paso_tiempo)
    decl, flujo, dist = [], [], []
    for d in range(num_dias):
        toa, de, _ = datos_orbita[d * pasos_dia + pasos_dia // 2]
        decl.append(round(float(np.degrees(de)), 4))
        flujo.append(round(float(toa), 2))
        dist.append(round(float(np.sqrt(S3N_LUMINOSIDAD / (4 * PI * toa)) / 1.495978707e11), 6))
    return decl, flujo, dist


def fechas_clave(num_dias):
    am_inicio = anomalia_media(1, 0)
    t_peri = ((2 * PI - am_inicio) % (2 * PI)) / (2 * PI) * ORBITA_PERIODO
    t_afe = ((PI - am_inicio) % (2 * PI)) / (2 * PI) * ORBITA_PERIODO
    hitos = [
        {"nombre": "Perihelio", "dia": int(t_peri // ROTACION_PERIODO) % num_dias},
        {"nombre": "Afelio", "dia": int(t_afe // ROTACION_PERIODO) % num_dias},
    ]
    # Las estaciones de M3N son las del hemisferio norte: su inicio es un
    # solsticio o un equinoccio.
    nombres = {"Invierno": "Solsticio de invierno (HN)", "Primavera": "Equinoccio de primavera (HN)",
               "Verano": "Solsticio de verano (HN)", "Otoño": "Equinoccio de otoño (HN)"}
    for est in info_estaciones():
        hitos.append({"nombre": nombres.get(est["estacion"], est["estacion"]),
                      "dia": int(np.floor(est["dia_inicio"] - 1)) % num_dias})
    return sorted(hitos, key=lambda h: h["dia"])


def construir_exportacion(r, tipo, altitud, nombre_mapa, datos_orbita, paso_tiempo):
    num_dias = r["reg_media"].shape[0]
    if r.get("horario_aire2m") is None:
        raise ValueError("La simulacion no tiene registro horario (el paso de tiempo no divide una hora de P3N)")
    horas_dia = HORAS_POR_DIA                       # v2.4.3: horas de P3N (1/24 del dia)
    grados_hora = 360 / horas_dia
    decl, flujo, dist = astronomia_diaria(datos_orbita, num_dias, paso_tiempo)
    interruptores = {k: bool(v) for k, v in F2B.INTERRUPTORES_FASE2B.items()}
    return {
        "formato": FORMATO,
        "version_formato": VERSION_FORMATO,
        "generado": datetime.now().isoformat(timespec="seconds"),
        "m3n": {"version": version_git(), "interruptores": interruptores},
        "mapa": {"nombre": nombre_mapa, "huella": huella_mapa(tipo, altitud)},
        "rejilla": {
            "filas": FILAS, "columnas": COLUMNAS,
            "latitudes": [float(x) for x in LATITUDES_GRADOS],
            "longitudes": [float(x) for x in LONGITUDES_GRADOS],
            "nota": "fila 0 = norte; valores en el centro de cada celda",
        },
        "tiempo": {
            "dias": num_dias, "horas_por_dia": horas_dia,
            "duracion_dia_s": ROTACION_PERIODO, "duracion_hora_s": DURACION_HORA,
            "duracion_año_dias": ORBITA_PERIODO / ROTACION_PERIODO,
            "referencia_hora": f"meridiano 0 (hora solar local = hora + longitud/{grados_hora:g})",
            "fechas_clave": fechas_clave(num_dias),
        },
        "astronomia": {
            "declinacion_solar_grados": decl,
            "flujo_toa_W_m2": flujo,
            "distancia_S3N_UA": dist,
            "nota": f"valores a la hora {horas_dia / 2:g} del meridiano 0 de cada dia; "
                    f"longitud subsolar = -(hora - {horas_dia / 2:g}) * {grados_hora:g}",
        },
        "parametros": {
            "masa_S3N_soles": S3N_MASAS_SOLARES, "luminosidad_W": S3N_LUMINOSIDAD,
            "semieje_m": SEMIEJE_MAYOR, "excentricidad": ORBITA_EXCENTRICIDAD,
            "inclinacion_axial_grados": INCLINACION_AXIAL,
            # v3.1: los D que ha usado de verdad la simulacion (escalados con la rotacion)
            "D_atmosfera": r.get("D_usados", {}).get("atmosfera", F2B.D_ATMOSFERA),
            "D_oceano": r.get("D_usados", {}).get("oceano", F2B.D_OCEANO),
            "D_esquema": r.get("D_usados", {}).get("esquema", "desconocido"),
        },
        "simulacion": {
            "anos_hasta_convergencia": int(r["anos"]), "saltos": int(r["saltos"]),
            "balance_energia": float(r["energia"]["diferencia_relativa"]),
            "paso_tiempo_s": paso_tiempo,
        },
        "celdas": {
            "tipo": ["tierra" if t == TIERRA else "agua" for t in np.asarray(tipo).ravel()],
            "altitud_m": [round(float(a), 1) for a in np.asarray(altitud).ravel()],
            "nieve_permanente_posible": [bool(x) for x in np.asarray(r["nieve_permanente_posible"]).ravel()],
        },
        "diario": {
            "aire2m_min": serie(r["reg_min"]), "aire2m_media": serie(r["reg_media"]), "aire2m_max": serie(r["reg_max"]),
            "superficie_min": serie(r["suelo_min"]), "superficie_media": serie(r["suelo_media"]),
            "superficie_max": serie(r["suelo_max"]),
            "hielo_espesor_m": serie(r["hielo_espesor"]),
        },
        "horario": {
            "aire2m": serie(r["horario_aire2m"]),
            "superficie": serie(r["horario_superficie"]),
        },
    }


def incertidumbre(huella):
    """4.0.0: la incertidumbre por el oceano; 'orientativa' si el clima es de otro mapa que el de la medida."""
    return {"oceano": {**INCERTIDUMBRE_OCEANO,
                       "orientativa": huella != INCERTIDUMBRE_OCEANO["medida_con_mapa"]["huella"]}}


def equilibrio_exportado(rc):
    """4.0.0: el equilibrio de la climatologia. Una continuada (--continuar-desde) no lo vuelve a buscar: lo hereda de la
    de origen, y clima_dinamico.py no la deja empezar si esa no lo alcanzo. (Antes salian los años simulados y
    'convergido': false.)"""
    e, o = rc["climatologia"]["equilibrio"], rc.get("origen")
    if o:
        return {"anos": int(o["anos_equilibrio_origen"]), "convergido": True, "heredado": True}
    return {"anos": int(e["anos"]), "convergido": bool(e["convergido"]), "heredado": False}


def motivos_no_oficial(rc):
    """4.0.0: por que una climatologia no puede ser el clima oficial (lista vacia: puede)."""
    c, motivos = rc["climatologia"], []
    if any(v != 1.0 for v in (rc.get("sensibilidad") or {}).values()):
        motivos.append("es una prueba de sensibilidad del oceano (DISENO_FASE_6.4.md §4.2)")
    if c.get("exploratoria") or int(c["anos_promediados"]) < 30:
        motivos.append(f"es exploratoria ({int(c['anos_promediados'])} años; la normal de la OMM son 30)")
    if not equilibrio_exportado(rc)["convergido"]:
        motivos.append("no llego al equilibrio")
    if not c.get("deriva"):
        motivos.append("no tiene la comprobacion de deriva")
    elif c["deriva"].get("hay_deriva"):
        motivos.append("tiene deriva")
    return motivos


def construir_exportacion_dinamica(rc, tipo, altitud, nombre_mapa, datos_orbita, paso_tiempo):
    """3.16.0: la climatologia de clima_dinamico.py (resultado.pkl, media de N años con I16) en m3n-clima v1.
    Las claves de siempre tienen el mismo significado (ahora, medias de N años); las nuevas, en 'diario'
    (lluvia, viento, humedad), 'extremos', 'variabilidad', 'anual', 'climatologia' y 'unidades'."""
    c = rc["climatologia"]
    if rc.get("mapa") is not None and rc["mapa"]["huella"] != huella_mapa(tipo, altitud):
        raise ValueError(f"La climatologia se hizo con otro mapa ({rc['mapa']['nombre']}, huella "
                         f"{rc['mapa']['huella']}); el mapa activo es {nombre_mapa} ({huella_mapa(tipo, altitud)}). "
                         "Vuelve a lanzar clima_dinamico.py con el mapa activo.")
    es_tierra = np.asarray(tipo) == TIERRA
    r = dict(rc)
    equilibrio = equilibrio_exportado(rc)
    r["anos"] = equilibrio["anos"]
    r["saltos"] = 0
    r["nieve_permanente_posible"] = F2B.nieve_permanente_posible(np.asarray(rc["reg_media"]), es_tierra)
    e = rc.get("energia")
    if not isinstance(e, dict) or "diferencia_relativa" not in e:
        ultimo = c["por_ano"][-1]["energia"] if c.get("por_ano") else {}
        r["energia"] = {"diferencia_relativa": float(abs(ultimo.get("cierre_relativo", float("nan"))))}
    out = construir_exportacion(r, tipo, altitud, nombre_mapa, datos_orbita, paso_tiempo)
    # con I16 la atmosfera no difunde (la mueve el nucleo); el oceano, si (D de la Fase 2.3, hasta la 6.5)
    factor_d = float((rc.get("sensibilidad") or {}).get("oceano_difusion", 1.0))     # 4.0.0: prueba de sensibilidad
    out["parametros"].update({"D_atmosfera": None, "D_oceano": float(F2B.D_OCEANO_V30) * factor_d,
                              "D_esquema": "nucleo dinamico (I16); oceano por difusion"})
    a = rc["agua"]
    out["simulacion"].update({
        "nivel_modelo": "completo: nucleo dinamico (I16), 20 capas, ciclo del agua; sin nubes (Fase 5.2)",
        "anos_hasta_convergencia_significado": "años del modelo con nucleo hasta el equilibrio (fase6_equilibrio)",
    })
    diario = out["diario"]
    for clave, origen in (("precipitacion_mm_dia", a.get("diario_precipitacion")),
                          ("nieve_mm_dia", a.get("diario_nieve")),
                          ("evaporacion_mm_dia", a.get("diario_evaporacion")),
                          ("viento_u_baja_m_s", rc.get("viento_u_baja")), ("viento_v_baja_m_s", rc.get("viento_v_baja")),
                          ("viento_rapidez_baja_m_s", rc.get("viento_rapidez_baja")),
                          ("humedad_especifica_baja_g_kg", rc.get("humedad_especifica_baja")),
                          ("humedad_relativa_baja_pct", rc.get("humedad_relativa_baja"))):
        if origen is not None:
            diario[clave] = serie(origen)
    ext = rc.get("extremos", {})
    out["extremos"] = {k: serie(ext[o]) for k, o in (
        ("aire2m_min_absoluta", "reg_min"), ("aire2m_max_absoluta", "reg_max"),
        ("superficie_min_absoluta", "suelo_min"), ("superficie_max_absoluta", "suelo_max"),
        ("viento_rapidez_baja_max_m_s", "viento_rapidez_baja")) if o in ext}
    out["extremos"]["nota"] = "por dia del año, el minimo de los minimos y el maximo de los maximos de los N años"
    d = rc.get("desviacion_entre_anos", {})
    out["variabilidad"] = {"nota": "desviacion tipica entre años (n - 1)"}
    if "reg_media" in d:
        out["variabilidad"]["aire2m_media_desviacion_entre_anos"] = serie(d["reg_media"])
    if "precipitacion" in d:
        out["variabilidad"]["precipitacion_desviacion_entre_anos_mm_dia"] = serie(d["precipitacion"])
    out["anual"] = {k: serie(a[o]) for k, o in (("precipitacion_mm_dia", "precipitacion"), ("evaporacion_mm_dia", "evaporacion"),
                                                  ("agua_precipitable_kg_m2", "agua_precipitable")) if o in a}
    if "nieve_media" in a:          # en cm de agua: en kg/m2 pasaria del rango de las centesimas (|x| <= 327,67)
        out["anual"]["nieve_suelo_cm_agua"] = serie(np.asarray(a["nieve_media"]) / 10.0)
    dv = c.get("deriva") or {}

    def finito(x):      # 3.17.0: NaN -> null (JSON estandar; con pocos años la deriva no tiene pendiente)
        return float(x) if x is not None and np.isfinite(x) else None
    out["climatologia"] = {
        "anos_promediados": int(c["anos_promediados"]), "anos_objetivo": int(c.get("anos_objetivo", c["anos_promediados"])),
        "exploratoria": bool(c.get("exploratoria", False)),
        "error_media_aire2m_max_K": finito(c["error_T_max_K"]), "error_media_precipitacion_max_mm_dia": finito(c["error_P_max_mm_dia"]),
        "deriva": {"hay_deriva": bool(dv.get("hay_deriva", False)), "metodo": dv.get("metodo"),
                   "aire2m_global_K_ano": finito(dv.get("global_T", {}).get("pendiente"))} if dv else None,
        "equilibrio": equilibrio,
        "procedencia": c.get("procedencia", []),
        # 4.0.0 (DISENO_FASE_6.4.md §4.2): factores de la prueba de sensibilidad del oceano (1 y 1 = el modelo tal cual)
        "sensibilidad": {k: float(v) for k, v in (rc.get("sensibilidad") or {}).items()} or None,
    }
    # 3.21.0: corte vertical (medias zonales por nivel y por dia) para la vista Circulacion de H3N, si la
    # climatologia lo tiene (clima_dinamico.py 3.21.0 o posterior)
    z = rc.get("zonal")
    if z is not None:
        out["zonal"] = exportar_zonal(z, num_dias=out["tiempo"]["dias"])
    if rc.get("origen"):
        out["climatologia"]["continuada_desde"] = {k: rc["origen"][k] for k in
                                                   ("carpeta", "ano_simulado", "anos_equilibrio_origen",
                                                    "anos_climatologia_origen", "sha256_estado")}
        # 4.0.0: solo el nombre de la carpeta, no la ruta del PC
        out["climatologia"]["continuada_desde"]["carpeta"] = os.path.basename(os.path.normpath(rc["origen"]["carpeta"]))
    out["incertidumbre"] = incertidumbre(out["mapa"]["huella"])                     # 4.0.0
    out["provisional"] = PROVISIONAL + ([] if np.any(np.asarray(altitud) > 0) else ["mapa sin relieve"])
    out["unidades"] = UNIDADES
    return out


def exportar_zonal(z, num_dias):
    """3.21.0: el corte latitud x altura de la climatologia (fase6_zonal): por dia del año, funcion de corriente de
    masa (10^10 kg/s, en las caras entre filas y las interfaces sigma), viento zonal (m/s) y temperatura (C) en las
    capas, y presion en superficie (kPa) por fila. Medias de los N años registrados."""
    from fase6_zonal import funcion_corriente
    vps = np.asarray(z["vps"])[:num_dias]
    sig = np.asarray(z["sigma_semi"], dtype=float)
    psi = funcion_corriente(np.moveaxis(vps, 0, -1), sig, np.asarray(z["cos_caras"])[:, None], z["radio"],
                            z["gravedad"])                                  # (interfaces, caras, dias)
    psi = np.moveaxis(psi, -1, 0) / 1e10
    return {
        "nota": "medias zonales por nivel del nucleo dinamico, por dia del año (media de los años registrados)",
        "anos": int(z["anos"]),
        "sigma_interfaces": [float(x) for x in sig],
        "sigma_capas": [float(x) for x in 0.5 * (sig[1:] + sig[:-1])],
        "lat_filas": [float(x) for x in z["lat"]],
        "lat_caras": [float(x) for x in z["lat_caras"]],
        "funcion_corriente_1e10_kg_s": serie(psi),
        "viento_zonal_m_s": serie(np.asarray(z["u"])[:num_dias]),
        "temperatura_C": serie(np.asarray(z["T"])[:num_dias] - 273.15),
        "presion_superficie_kPa": serie(np.asarray(z["ps"])[:num_dias] / 1000.0),
        "signo": "funcion de corriente > 0: el aire sube por el lado sur de la celula y baja por el norte "
                 "(como la celula de Hadley del norte); integrada desde el tope",
    }


def sin_nan(x):
    """3.17.0: NaN o infinito -> None (null). El JSON estandar no admite NaN y el navegador (H3N) no
    lo lee; Python lo escribia sin avisar (por ejemplo, la deriva de una climatologia muy corta)."""
    if isinstance(x, float):
        return x if np.isfinite(x) else None
    if isinstance(x, dict):
        return {k: sin_nan(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [sin_nan(v) for v in x]
    return x


def escribir_json_atomico(ruta, contenido):
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    temporal = ruta + ".tmp"
    with open(temporal, "w", encoding="utf-8") as f:
        json.dump(sin_nan(contenido), f, ensure_ascii=False, allow_nan=False)
    os.replace(temporal, ruta)


def carpeta_climatologia(carpeta=None):
    """4.0.0: la carpeta que se pide o, por defecto, la de la climatologia oficial."""
    return os.path.abspath(carpeta) if carpeta else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "outputs", "clima_dinamico", CLIMATOLOGIA_OFICIAL)


def main(argv=None):
    import argparse
    import pickle
    from puente_c3n import cargar_mapa_activo_de_c3n
    from temperatura import PASO_TIEMPO

    ap = argparse.ArgumentParser(description="Exporta el clima de M3N para H3N (formato m3n-clima v1)")
    ap.add_argument("--dos-capas", action="store_true",
                    help="el modelo de 2 capas (vista rapida), en su propio archivo: nunca es el clima oficial")
    ap.add_argument("--carpeta", default=None, help=f"carpeta de clima_dinamico.py (por defecto, {CLIMATOLOGIA_OFICIAL})")
    ap.add_argument("--salida", default=None, help="escribir en este archivo en vez de en el de H3N (admite climatologias "
                                                   "exploratorias y pruebas de sensibilidad)")
    ap.add_argument("--dinamico", action="store_true", help=argparse.SUPPRESS)      # retiradas en la 4.0.0
    ap.add_argument("--activo", action="store_true", help=argparse.SUPPRESS)
    args = ap.parse_args(argv)
    if args.dinamico or args.activo:
        sys.exit("--dinamico y --activo se retiraron en la 4.0.0: el clima del nucleo dinamico ya es el oficial "
                 "(python exportar_clima.py). Para escribir en otro archivo, --salida RUTA.")
    if args.dos_capas and args.carpeta:
        sys.exit("--carpeta es de las climatologias con nucleo dinamico: no se usa con --dos-capas")
    if MODO_TIERRA:
        sys.exit("exportar_clima.py es para P3N (quita M3N_MODO=tierra)")
    if args.dos_capas and args.salida and os.path.realpath(args.salida) == os.path.realpath(RUTA_SALIDA):
        sys.exit("El modelo de 2 capas no puede escribirse en el clima oficial (4.0.0)")
    if args.dos_capas:
        datos_orbita = precalcular_orbita_cacheada(S3N_LUMINOSIDAD, INCLINACION_AXIAL_RAD, SEMIEJE_MAYOR)
        tipo, altitud, nombre_mapa = cargar_mapa_activo_de_c3n()
        print(f"Simulando mapa '{nombre_mapa}' con el modelo de 2 capas (si ya esta en cache, es instantaneo)...")
        r = simular_fase2b_cacheada(datos_orbita, tipo, altitud, EMISIVIDAD, ALBEDO_POR_TIPO, INERCIA_POR_TIPO,
                                    PROFUNDIDAD_OPTICA, float(D_DIFUSION_REFERENCIA), nombre_mapa=nombre_mapa)
        exportacion = construir_exportacion(r, tipo, altitud, nombre_mapa, datos_orbita, PASO_TIEMPO)
        exportacion["simulacion"]["nivel_modelo"] = "vista rapida: modelo de 2 capas (Fases 0-4); no es el clima oficial"
        ruta = args.salida or RUTA_SALIDA_DOS_CAPAS
        escribir_json_atomico(ruta, exportacion)
        print(f"Vista rapida (2 capas) exportada en {ruta} ({os.path.getsize(ruta) / 1e6:.1f} MB)")
        return
    carpeta = carpeta_climatologia(args.carpeta)
    f_res = os.path.join(carpeta, "resultado.pkl")
    if not os.path.exists(f_res):
        sys.exit(f"Falta {f_res}: hay que terminar antes 'python clima_dinamico.py --carpeta {carpeta}', o indicar otra "
                 "climatologia con --carpeta.")
    with open(f_res, "rb") as f:
        rc = pickle.load(f)
    if rc.get("mapa") is None:
        sys.exit("Esta climatologia no dice con que mapa se hizo (es anterior a la 3.16.0): no se puede "
                 "comprobar que sea la del mapa activo. Vuelve a lanzar clima_dinamico.py (si esta terminada, "
                 "solo rehace el resumen y el resultado).")
    ruta = args.salida or RUTA_SALIDA
    if os.path.realpath(ruta) == os.path.realpath(RUTA_SALIDA):
        motivos = motivos_no_oficial(rc)
        if motivos:
            sys.exit(f"La climatologia de {carpeta} no puede ser el clima oficial: " + "; ".join(motivos)
                     + ". Con --salida RUTA se exporta a otro archivo.")
    datos_orbita = precalcular_orbita_cacheada(S3N_LUMINOSIDAD, INCLINACION_AXIAL_RAD, SEMIEJE_MAYOR)
    tipo, altitud, nombre_mapa = cargar_mapa_activo_de_c3n()
    try:
        exportacion = construir_exportacion_dinamica(rc, tipo, altitud, nombre_mapa, datos_orbita, PASO_TIEMPO)
    except ValueError as e:
        sys.exit(f"No se ha exportado nada (el clima anterior sigue igual): {e}")
    escribir_json_atomico(ruta, exportacion)
    print(f"Clima {'oficial ' if os.path.realpath(ruta) == os.path.realpath(RUTA_SALIDA) else ''}con nucleo dinamico "
          f"exportado en {ruta} ({os.path.getsize(ruta) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
