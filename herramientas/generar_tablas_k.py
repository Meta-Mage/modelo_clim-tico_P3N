# generar_tablas_k.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): calcula en el PC las TABLAS k del INFRARROJO de cada
# gas a partir de las lineas de HITRAN descargadas (herramientas/descargar_hitran.py). Calculo largo (horas): con barra
# de avance, usa los hilos del PC y se puede cortar y continuar (guarda cada casilla terminada).
#
# 3.23.0 (decision tecnica T9): tablas con MAPA ESPECTRAL FIJO por banda (fase52_mapa, como ecCKD), en vez de una
# distribucion k ordenada por separado en cada casilla. Primero se hace el mapa de cada banda con una columna de
# referencia de P3N (mapas/mapa_bNN.npz); despues, cada casilla promedia cada gas en los grupos del mapa. Las tablas de
# la luz se hacen con el espectro de S3N desde la 3.24.0 (--luz, abajo); sin --luz, las 16 bandas del infrarrojo.
#
# 3.24.0: --luz calcula las tablas de las 14 bandas de la LUZ (fase52_hitran.BANDAS_LUZ) en la subcarpeta luz/ de la
# salida, con el mismo metodo y estas diferencias (DISENO_FASE_5.2.md §7, T25, provisional):
#   - el mapa agrupa por la altura a la que el espesor optico desde arriba llega a 0,25 (como ecCKD en la onda corta)
#     y se recorre por tramos (bandas anchas);
#   - el promedio de cada grupo se pesa con el espectro de S3N (herramientas/preparar_espectro_s3n.py), no con Planck;
#   - el ozono suma a sus lineas las secciones de Serdyuchenko et al. 2014 (ultravioleta y visible);
#   - el O2 cuenta (bandas A y B, 1,27 µm); la absorcion por colisiones ("CIA": O2-O2, O2-N2, N2-N2, por molecula de
#     aire) solo si se pide con --gases ... CIA (pendiente de ver si sus tramos se solapan: preparar_espectro_s3n);
#   - salida: luz/tabla_k_<GAS>.npz y luz/mapas_luz.npz (peso de cada grupo, fraccion de la luz de la estrella de la
#     banda en cada grupo, fraccion de la estrella en cada banda, y la seccion de Rayleigh de cada grupo con el aire de
#     P3N).
#     python herramientas/generar_tablas_k.py --luz --prueba  # minutos: 4 bandas y 3 alturas; estima el total
#     python herramientas/generar_tablas_k.py --luz
#
# Uso (en la carpeta de M3N, con el venv activado):
#     python herramientas/generar_tablas_k.py --prueba        # minutos: 4 bandas y 3 alturas; estima el total
#     python herramientas/generar_tablas_k.py                 # todo (se puede cortar con Ctrl+C y relanzar)
# Opciones: --hitran CARPETA (por defecto ~/Documentos/B3N/datos/hitran), --salida CARPETA (por defecto
# ~/Documentos/B3N/datos/tablas_k), --gases H2O CO2 ..., --bandas 0 1 ... (solo esas), --hilos N (por defecto, todos
# menos uno).
#
# Rejilla de la tabla (decision tecnica T15, PROVISIONAL; el error de interpolar en ella se mide con
# herramientas/medir_solapamiento.py --interpolar):
#   presion: 36 niveles de 1050 a 0,01 hPa, equiespaciados en log p;
#   temperatura: 150 a 330 K cada 15 K (13). Medido con medir_solapamiento.py --interpolar (banda de 820-980 cm^-1,
#   la del continuo del vapor): cada 30 K, 0,28-0,29 W/m2 de error al suelo interpolando ln k en T; cada 15 K, 0,05-0,13;
#   fraccion molar del vapor (su ensanchamiento consigo mismo, su continuo propio y la cantidad con la que se promedia
#   en cada grupo, fase52_mapa): 1e-6, 1e-5, 1e-4, 1e-3, 4e-3, 1,5e-2 y 6e-2 (se interpola en ln); por encima de
#   100 hPa solo las tres primeras (alli el vapor es < 1e-4) y el resto se copia;
#   bandas: las 16 del infrarrojo de fase52_hitran (T8).
# Vapor: lineas sin el pedestal (T4) MAS el continuo MT_CKD 4.3 (fase52_continuo), en la misma tabla.
# Lineas descartadas (T14): umbral 1e-7 cm^-1 por linea con la columna maxima del gas (U_MAX); la suma de lo
# descartado en cada casilla queda en la tabla.
# Salida: tabla_k_<GAS>.npz con k (bandas, presiones, temperaturas, vapor, grupos) en cm^2/molecula, y
# mapas_infrarrojo.npz con el peso de cada grupo y su fraccion de Planck de 100 a 350 K (cada 1 K).

import argparse
import json
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, AQUI)

GASES = {"H2O": 1, "CO2": 2, "O3": 3, "N2O": 4, "CH4": 6, "O2": 7}
P_HPA = np.logspace(np.log10(1050.0), np.log10(0.01), 36)
T_K = np.arange(150.0, 331.0, 15.0)        # 13 (T15 revisada el 13/10/2026: antes cada 30 K)
VMR_H2O = (1e-6, 1e-5, 1e-4, 1e-3, 4e-3, 1.5e-2, 6e-2)
P_VMR_MIN = 100.0   # hPa
VMR_ARRIBA = 3       # por encima de P_VMR_MIN solo las 3 primeras (hasta 1e-4); el resto se copia
T_FR = np.arange(100.0, 350.5, 1.0)       # temperaturas de la tabla de fracciones de Planck
# columna maxima de cada gas (moleculas/cm^2) para el descarte: aire de 1050 hPa con g = 8 m/s^2 (cota por arriba de
# la columna: P3N tiene g = 9,05, parametros.P3N_GRAVEDAD) por una fraccion molar maxima generosa (mucho mayor que la
# sorteada, para que la tabla sirva tambien si se cambia la composicion por worldbuilding)
N_AIRE = 1050e2 / (28.96e-3 / 6.02214076e23 * 8.0) / 1e4
U_MAX = {"H2O": 0.05 * N_AIRE, "CO2": 2e-3 * N_AIRE, "O3": 2e-5 * N_AIRE, "N2O": 2e-6 * N_AIRE,
         "CH4": 5e-6 * N_AIRE, "O2": 0.3 * N_AIRE}
UMBRAL = 1e-7
BANDAS_PRUEBA = (0, 3, 6, 13)
P_PRUEBA = (0, 18, 35)
# la luz
U_MAX["CIA"] = N_AIRE               # por molecula de aire
GASES_LUZ = ("H2O", "CO2", "O3", "N2O", "CH4", "O2")
BANDAS_PRUEBA_LUZ = (1, 7, 9, 12)   # vapor fuerte; la mas ancha (vapor y O2); ozono de Chappuis; ozono de Hartley
UMBRAL_TAU_LUZ = 0.25
TROZO = 200000                      # puntos de la rejilla por tramo en el mapa de la luz
O2_P3N, CO2_P3N = 0.1888, 174.7e-6  # FICHA_COMPOSICION_P3N.md §6.6 (como fase52_referencia)


def _carpeta(salida, luz):
    return os.path.join(salida, "luz") if luz else salida


def _bandas(luz):
    import fase52_hitran as H
    return H.BANDAS_LUZ if luz else H.BANDAS_IR


_LUZ = {}


def _datos_luz(luz_dir):
    """(peso_fn del espectro de S3N, k del ozono de Serdyuchenko, k de las colisiones o None), una vez por proceso."""
    if luz_dir not in _LUZ:
        import fase52_luz as L
        e = np.load(os.path.join(luz_dir, "espectro_s3n.npz"))
        bordes, S = e["nu_bordes"], e["S"]

        def peso_fn(nu):
            i = np.clip(np.searchsorted(bordes, nu, side="right") - 1, 0, len(S) - 1)
            return S[i]
        k_o3 = L.k_ozono(L.leer_serdyuchenko(os.path.join(luz_dir, "serdyuchenkogorshelev5digits.dat")))
        cia = {}
        for f, par in (("N2-N2_2021.cia", "N2-N2"), ("O2-O2_2024.cia", "O2-O2"), ("O2-N2_2024.cia", "O2-N2")):
            ruta = os.path.join(luz_dir, f)
            if os.path.exists(ruta):
                cia[par] = L.leer_cia(ruta)
        aire = {"O2": O2_P3N, "N2": 1.0 - O2_P3N - CO2_P3N - 0.00934}
        _LUZ[luz_dir] = (peso_fn, k_o3, L.k_cia_aire(cia, aire) if cia else None)
    return _LUZ[luz_dir]


def tareas(gases, bandas, prueba, luz=False):
    out = []
    muestra = BANDAS_PRUEBA_LUZ if luz else BANDAS_PRUEBA
    for g in gases:
        vmrs = VMR_H2O if g == "H2O" else (0.0,)
        for ib in bandas:
            for ip, p in enumerate(P_HPA):
                if prueba and (ib not in muestra or ip not in P_PRUEBA):   # una muestra de bandas y alturas
                    continue
                out.append((g, ib, ip, float(p), vmrs))
    return out


def _isotopos(hitran, gas):
    with open(os.path.join(hitran, "tips.json"), encoding="utf-8") as f:
        tips = json.load(f)
    with open(os.path.join(hitran, "isotopologos.json"), encoding="utf-8") as f:
        iso = json.load(f)
    if gas not in GASES:                     # "CIA": sin lineas
        return {}
    m = GASES[gas]
    out = {}
    for clave, inf in iso.items():
        mm, ii = (int(x) for x in clave.split("_"))
        if mm == m and tips["Q"].get(clave):
            out[ii] = {"masa_u": inf["masa_u"], "T": np.array(tips["T_K"], float), "Q": np.array(tips["Q"][clave])}
    return out


_LINEAS = {}


def _lineas_banda(hitran, gas, banda):
    """Lineas del gas que afectan a la banda (su centro a menos de 25 cm^-1), leidas una vez por proceso."""
    import fase52_hitran as H
    clave = (gas, banda)
    if clave not in _LINEAS:
        ruta = os.path.join(hitran, gas + ".data") if gas in GASES else ""
        lineas = H.leer_par(ruta, banda[0] - 25.0, banda[1] + 25.0) if os.path.exists(ruta) else None
        if lineas is not None and len(lineas["nu0"]) == 0:
            lineas = None
        _LINEAS.clear()                      # una banda cada vez en memoria
        _LINEAS[clave] = (lineas, _isotopos(hitran, gas))
    return _LINEAS[clave]


def _mtckd(hitran):
    import fase52_continuo as C
    ruta = os.path.join(hitran, "absco-ref_wv-mt-ckd.nc")
    return C.leer_mtckd(ruta) if os.path.exists(ruta) else None


def reparto_banda(ib, luz):
    """El reparto en grupos de la banda (fase52_mapa.REPARTO_IR; en la luz, los cortes de fase52_reparto_luz, 4.6.0)."""
    import fase52_mapa as MP
    import fase52_reparto_luz as RL
    return RL.REPARTO_LUZ[tuple(_bandas(True)[ib])] if luz else MP.REPARTO_IR.get(tuple(_bandas(False)[ib]), "K16")


def hacer_mapa(args_tarea):
    """Fase 1: el mapa de una banda (todos los gases, columna de referencia). Se guarda en mapas/mapa_bNN.npz. El
    reparto en grupos, si no se da el sexto argumento, es el de reparto_banda."""
    hitran, salida, gases, ib, luz_dir, *resto = args_tarea
    import fase52_mapa as MP
    luz = luz_dir is not None
    fichero = os.path.join(_carpeta(salida, luz), "mapas", f"mapa_b{ib:02d}.npz")
    banda = _bandas(luz)[ib]
    reparto = resto[0] if resto and resto[0] else reparto_banda(ib, luz)
    if os.path.exists(fichero):
        with np.load(fichero) as d:
            if (str(d["reparto"]) if "reparto" in d.files else "K16") != reparto:
                raise RuntimeError(f"{fichero} tiene otro reparto en grupos (ahora, {reparto}): usa otra carpeta con --salida")
        return fichero, 0.0
    t0 = time.time()
    datos = {}
    for g in gases:
        if g == "CIA" or (g == "O2" and not luz):   # O2: sin lineas que cuenten en el infrarrojo termico de P3N
            continue
        lineas, iso = _lineas_banda(hitran, g, banda)
        datos[g] = (lineas, iso)
        _LINEAS.clear()
    if luz:
        _, k_o3, k_cia = _datos_luz(luz_dir)
        extra = {"O3": k_o3} if "O3" in gases else {}
        if "CIA" in gases and k_cia is not None:
            extra["CIA"] = k_cia
        mp_ = MP.mapa_banda(datos, banda, _mtckd(hitran), umbral_tau=UMBRAL_TAU_LUZ, k_extra=extra, trozo=TROZO,
                            reparto=reparto)
    else:
        mp_ = MP.mapa_banda(datos, banda, _mtckd(hitran), reparto=reparto, trozo=None if reparto == "K16" else TROZO)
    np.savez_compressed(fichero + ".tmp.npz", nu=mp_["nu"], dnu=mp_["dnu"], grupo=mp_["grupo"], pesos=mp_["pesos"],
                        pm_ref=mp_["pm_ref"], banda=np.array(banda, float), reparto=reparto,
                        **{f"u_ref_{g}": v for g, v in mp_["u_ref"].items()})
    os.replace(fichero + ".tmp.npz", fichero)
    return fichero, time.time() - t0


def cargar_mapa(salida, ib, luz=False):
    d = np.load(os.path.join(_carpeta(salida, luz), "mapas", f"mapa_b{ib:02d}.npz"))
    return {"banda": tuple(d["banda"]), "nu": d["nu"], "dnu": d["dnu"], "grupo": d["grupo"], "pesos": d["pesos"],
            "pm_ref": d["pm_ref"], "u_ref": {k[6:]: d[k] for k in d.files if k.startswith("u_ref_")}}


def _plano(salida, ib, campo):
    return os.path.join(_carpeta(salida, True), "mapas", f"plano_b{ib:02d}_{campo}.npy")


def desplegar_mapa(salida, ib):
    """La rejilla y los grupos de un mapa de la luz en .npy sin comprimir: asi todos los procesos comparten la misma copia
    en memoria (la banda mayor tiene 58 millones de puntos)."""
    mapa = cargar_mapa(salida, ib, luz=True)
    for campo in ("nu", "dnu", "grupo"):
        f = _plano(salida, ib, campo)
        np.save(f + ".tmp.npy", mapa[campo])
        os.replace(f + ".tmp.npy", f)


def cargar_mapa_compartido(salida, ib):
    with np.load(os.path.join(_carpeta(salida, True), "mapas", f"mapa_b{ib:02d}.npz")) as d:
        m = {"banda": tuple(d["banda"]), "pesos": d["pesos"], "pm_ref": d["pm_ref"],
             "u_ref": {k[6:]: d[k] for k in d.files if k.startswith("u_ref_")}}
    return {**m, **{c: np.load(_plano(salida, ib, c), mmap_mode="r") for c in ("nu", "dnu", "grupo")}}


def calcular(args_tarea):
    """Fase 2: una casilla (gas, banda, presion) con todas las temperaturas y fracciones de vapor."""
    hitran, salida, (gas, ib, ip, p, vmrs), luz_dir = args_tarea
    import fase52_mapa as MP
    luz = luz_dir is not None
    fichero = os.path.join(_carpeta(salida, luz), "casillas_mapa", f"{gas}_b{ib:02d}_p{ip:02d}.npz")
    if os.path.exists(fichero):
        return fichero, 0.0
    t0 = time.time()
    mapa = cargar_mapa_compartido(salida, ib) if luz else cargar_mapa(salida, ib)
    lineas, isotopos = _lineas_banda(hitran, gas, _bandas(luz)[ib])
    mtckd = _mtckd(hitran) if gas == "H2O" else None
    peso_fn = k_extra = None
    if luz:
        peso_fn, k_o3, k_cia = _datos_luz(luz_dir)
        k_extra = {"O3": k_o3, "CIA": k_cia}.get(gas)
    n_g = len(mapa["pesos"])
    k = np.zeros((len(T_K), len(vmrs), n_g))
    perdida = np.zeros((len(T_K), len(vmrs)))
    for it, T in enumerate(T_K):
        for iv, v in enumerate(vmrs):
            if iv >= VMR_ARRIBA and p < P_VMR_MIN:   # copia de la ultima calculada (ver la rejilla, arriba)
                k[it, iv], perdida[it, iv] = k[it, VMR_ARRIBA - 1], perdida[it, VMR_ARRIBA - 1]
                continue
            if luz:                                       # por tramos: las bandas anchas no caben en cada proceso
                k[it, iv], perdida[it, iv] = MP.k_grupos_por_tramos(lineas, isotopos, mapa, gas, p, float(T), v, U_MAX[gas],
                                                                    UMBRAL, mtckd, peso_fn, k_extra, TROZO)
                continue
            k[it, iv], perdida[it, iv] = MP.k_grupos(lineas, isotopos, mapa, gas, p, float(T), v, U_MAX[gas], UMBRAL,
                                                     mtckd)
    if not np.all(np.isfinite(k)):                 # nunca se guarda una casilla con NaN o infinitos
        raise RuntimeError(f"{gas}, banda {ib}, presion {ip}: k no finito (avisa a Claude)")
    np.savez(fichero + ".tmp.npz", k=k, perdida=perdida, segundos=time.time() - t0)
    os.replace(fichero + ".tmp.npz", fichero)
    return fichero, time.time() - t0


def horas_estimadas(segundos, n_bandas):
    """4.1.0: horas de proceso (de un solo hilo) de todas las casillas a partir de las de la prueba. segundos: dict
    (gas, banda, indice de presion) -> s. En cada gas y banda se interpola en la altura (las casillas de presion alta
    cuestan mucho mas que el resto, y la media de todas engaña); las bandas de la muestra representan a todas."""
    total, bandas = 0.0, sorted({ib for _, ib, _ in segundos})
    for g in sorted({g for g, _, _ in segundos}):
        for ib in bandas:
            ips = sorted(ip for gg, b, ip in segundos if (gg, b) == (g, ib))
            if ips:
                total += float(np.interp(np.arange(len(P_HPA)), ips, [segundos[g, ib, ip] for ip in ips]).sum())
    return total * n_bandas / max(len(bandas), 1) / 3600.0


def _barra(hechas, total, t0, hechas_ahora, que):
    transc = time.time() - t0
    quedan = (total - hechas) * transc / max(hechas_ahora, 1)
    b = "#" * int(25 * hechas / max(total, 1))
    sys.stdout.write(f"\r{que} [{b:25s}] {hechas}/{total} | {transc / 60:6.1f} min | quedan ~{quedan / 3600:5.1f} h ")
    sys.stdout.flush()


def main():
    import fase52_hitran as H
    ap = argparse.ArgumentParser(description="Tablas k del infrarrojo (o de la luz, --luz) de M3N (Fase 5.2)")
    ap.add_argument("--hitran", default=os.path.expanduser("~/Documentos/B3N/datos/hitran"))
    ap.add_argument("--salida", default=os.path.expanduser("~/Documentos/B3N/datos/tablas_k_4.5.0"))
    ap.add_argument("--gases", nargs="+", default=None, help="por defecto, sin O2 en el infrarrojo; en la luz, con O2 y las colisiones (CIA, 4.4.0)")
    ap.add_argument("--bandas", type=int, nargs="+", default=None)
    ap.add_argument("--luz", action="store_true", help="las 14 bandas de la luz (en la subcarpeta luz/)")
    ap.add_argument("--datos-luz", default=os.path.expanduser("~/Documentos/B3N/datos/luz"),
                    help="carpeta de herramientas/descargar_luz.py y preparar_espectro_s3n.py")
    ap.add_argument("--hilos", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--reparto", default=None, help="un mismo reparto en todas las bandas (K16...); por defecto, el del modelo")
    ap.add_argument("--prueba", action="store_true", help="solo 4 bandas y 3 presiones, para medir el tiempo")
    a = ap.parse_args()
    luz = a.luz
    todas = _bandas(luz)
    if a.gases is None:
        a.gases = list(GASES_LUZ) + ["CIA"] if luz else [g for g in GASES if g != "O2"]
    if a.bandas is None:
        a.bandas = list(range(len(todas)))
    luz_dir = a.datos_luz if luz else None
    if luz:
        for falta in ("espectro_s3n.npz", "serdyuchenkogorshelev5digits.dat"):
            if not os.path.exists(os.path.join(luz_dir, falta)):
                sys.exit(f"Falta {falta} en {luz_dir}: herramientas/descargar_luz.py y preparar_espectro_s3n.py")
    for falta in ("isotopologos.json", "tips.json", "absco-ref_wv-mt-ckd.nc"):
        if not os.path.exists(os.path.join(a.hitran, falta)):
            sys.exit(f"Falta {falta}: vuelve a lanzar herramientas/descargar_hitran.py (no repite lo ya descargado).")
    bandas = [b for b in a.bandas if not a.prueba or b in (BANDAS_PRUEBA_LUZ if luz else BANDAS_PRUEBA)]
    dir_sal = _carpeta(a.salida, luz)
    os.makedirs(os.path.join(dir_sal, "mapas"), exist_ok=True)
    os.makedirs(os.path.join(dir_sal, "casillas_mapa"), exist_ok=True)
    import multiprocessing as mp
    # fase 1: mapas
    t0, hechas, ahora = time.time(), 0, 0
    # los mapas necesitan mas memoria (hasta ~2-3 GB por banda): como mucho 3 a la vez
    with mp.get_context("spawn").Pool(max(1, min(a.hilos, len(bandas), 3))) as pool:
        for f, dt in pool.imap_unordered(hacer_mapa, [(a.hitran, a.salida, a.gases, ib, luz_dir, a.reparto) for ib in bandas]):
            hechas += 1
            ahora += dt > 0
            _barra(hechas, len(bandas), t0, ahora, "mapas   ")
    print(flush=True)
    # fase 2: casillas
    lista = tareas(a.gases, bandas, a.prueba, luz)
    if luz:
        for ib in bandas:
            if not all(os.path.exists(_plano(a.salida, ib, c)) for c in ("nu", "dnu", "grupo")):
                desplegar_mapa(a.salida, ib)
        tam = {ib: os.path.getsize(_plano(a.salida, ib, "nu")) for ib in bandas}
        lista.sort(key=lambda t: -tam[t[1]] * (3 if t[0] == "H2O" else 1))        # las mas largas primero: acaban a la vez
    hechas = sum(os.path.exists(os.path.join(dir_sal, "casillas_mapa", f"{g}_b{ib:02d}_p{ip:02d}.npz"))
                 for g, ib, ip, _, _ in lista)
    print(f"{len(lista)} casillas ({hechas} ya hechas); {a.hilos} hilos", flush=True)
    t0, hechas, ahora = time.time(), 0, 0           # las ya hechas pasan tambien por el bucle (dt = 0): no contarlas dos veces
    with mp.get_context("spawn").Pool(a.hilos) as pool:
        for f, dt in pool.imap_unordered(calcular, [(a.hitran, a.salida, t, luz_dir) for t in lista]):
            hechas += 1
            if dt > 0:
                ahora += 1
            _barra(hechas, len(lista), t0, ahora, "casillas")
    print()
    if a.prueba:
        n_total = len(tareas(a.gases, list(range(len(todas))), False, luz))
        seg = {}
        for g, ib, ip, _, _ in lista:
            with np.load(os.path.join(dir_sal, "casillas_mapa", f"{g}_b{ib:02d}_p{ip:02d}.npz")) as d:
                if "segundos" in d.files:            # las hechas antes de la 4.1.0 no lo guardan
                    seg[g, ib, ip] = float(d["segundos"])
        if len(seg) < len(lista):
            print("PRUEBA: hay casillas sin su tiempo (hechas con una version anterior): sin estimacion del total.")
            return
        print(f"PRUEBA: casillas de {min(seg.values()):.0f} a {max(seg.values()):.0f} s con {a.hilos} hilos en paralelo; las "
              f"{n_total} del total llevarian del orden de {horas_estimadas(seg, len(todas)) / a.hilos:.1f} h, mas los "
              f"{len(todas)} mapas (orientativo: las bandas difieren).")
        return
    # juntar
    import fase52_mapa as MP
    mapas = [cargar_mapa(a.salida, ib, luz) for ib in bandas]
    # bandas con distinto numero de grupos: se rellena hasta el mayor con grupos de peso 0, que nadie usa
    n_g = max(len(m["pesos"]) for m in mapas)

    def relleno(x):
        return np.pad(x, [(0, n_g - x.shape[0])] + [(0, 0)] * (x.ndim - 1))
    pesos = np.array([relleno(m["pesos"]) for m in mapas])
    if luz:
        import fase52_rayleigh as RY
        peso_fn = _datos_luz(luz_dir)[0]
        aire = RY.composicion(O2_P3N, CO2_P3N)
        e = np.load(os.path.join(luz_dir, "espectro_s3n.npz"))
        np.savez_compressed(os.path.join(dir_sal, "mapas_luz.npz"), bandas=np.array([todas[i] for i in bandas]),
                            indices_banda=np.array(bandas), pesos=pesos,
                            fraccion_estrella=np.array([relleno(MP.fracciones_estrella(m, peso_fn)) for m in mapas]),
                            fraccion_banda=e["fraccion_bandas_luz"][bandas], T_estrella=e["T"],
                            rayleigh_cm2=np.array([relleno(MP.rayleigh_grupos(m, peso_fn, lambda l: RY.seccion_aire(l, aire)))
                                                   for m in mapas]),
                            metodo="mapa (T9, luz T25)")
    else:
        fr = np.array([relleno(MP.fracciones_planck(m, T_FR)) for m in mapas])
        np.savez_compressed(os.path.join(a.salida, "mapas_infrarrojo.npz"), bandas=np.array([todas[i] for i in bandas]),
                            indices_banda=np.array(bandas), pesos=pesos, T_fr=T_FR, fraccion_planck=fr,
                            metodo="mapa (T9)")
    for g in a.gases:
        vmrs = VMR_H2O if g == "H2O" else (0.0,)
        k = np.zeros((len(bandas), len(P_HPA), len(T_K), len(vmrs), n_g), dtype=np.float64)
        perd = np.zeros((len(bandas), len(P_HPA), len(T_K), len(vmrs)))
        for jb, ib in enumerate(bandas):
            for ip in range(len(P_HPA)):
                d = np.load(os.path.join(dir_sal, "casillas_mapa", f"{g}_b{ib:02d}_p{ip:02d}.npz"))
                k[jb, ip, ..., :d["k"].shape[-1]], perd[jb, ip] = d["k"], d["perdida"]
        np.savez_compressed(os.path.join(dir_sal, f"tabla_k_{g}.npz"), k=k, perdida_cm1=perd,
                            bandas=np.array([todas[i] for i in bandas]), indices_banda=np.array(bandas),
                            p_hPa=P_HPA, T_K=T_K, vmr=np.array(vmrs), umbral=UMBRAL, u_max=U_MAX[g],
                            metodo="mapa (T9, luz T25)" if luz else "mapa (T9)")
        print(f"{g}: tabla_k_{g}.npz | absorcion descartada maxima en una casilla {perd.max():.2e} cm^-1", flush=True)
    print(f"Listo en {dir_sal}. Pasale a Claude lo que ha salido en la terminal.")


if __name__ == "__main__":
    main()
