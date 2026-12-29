# descargar_luz.py -- Fase 5.2 de M3N (DISENO_FASE_5.2.md §7): descarga, UNA vez y en el PC de Carlos (desde el entorno
# de la IA no se llega a estas webs), los datos de la LUZ que no son lineas de HITRAN. No forma parte del modelo.
#
# Uso (con el venv de M3N activado):
#     python herramientas/descargar_luz.py                       # en ~/Documentos/B3N/datos/luz
#     python herramientas/descargar_luz.py --carpeta OTRA
# Si se corta, se vuelve a lanzar: lo que ya esta descargado no se repite.
#
# Que descarga (~50 MB):
#   1. EL ESPECTRO DE LA ESTRELLA: modelos de atmosfera estelar PHOENIX (Husser et al. 2013, A&A 553, A6; la web pide
#      citarlo), version ACES-AGSS-COND-2011, alta resolucion, de 0,05 a 5,5 µm: la rejilla de longitudes de onda y los
#      modelos de 5300, 5400 y 5500 K con log g = 4,5 y [Fe/H] = -0,5 (la estrella de referencia de S3N es tau Ceti,
#      G8 V, pobre en metales: FICHA_COMPOSICION_P3N.md §6.3; Teff de tau Ceti entre 5264 y 5525 K segun la fuente,
#      Tang y Gai 2011, A&A 526, A35, tabla 1; S3N, ~5420 K). De ftp.gwdg.de (el servidor de los datos de PHOENIX).
#   2. EL OZONO EN EL ULTRAVIOLETA Y EL VISIBLE: secciones eficaces de Serdyuchenko et al. 2014 (Atmos. Meas. Tech. 7,
#      625; IUP Bremen), 11 temperaturas de 193 a 293 K, de 213 a 1100 nm (longitud de onda en el vacio), version del
#      25/07/2012.
#   3. LA ABSORCION INDUCIDA POR COLISIONES de HITRAN2024 (Terragni et al. 2025, J. Quant. Spectrosc. Radiat. Transf.
#      347, 109631): N2-N2, O2-O2 y O2-N2 (carpeta "main" de hitran.org/cia).
#   4. (3.25.0) EL SOL, para el modo Tierra (decision de Carlos del 13/10/2026: el mismo tipo de modelo que S3N, para que
#      la validacion pruebe la misma cadena): PHOENIX de 5700 y 5800 K con log g = 4,5 y metalicidad solar
#      ([Fe/H] = 0,0), que rodean los 5772 K del Sol. Nombres segun la convencion de la biblioteca (la misma que la de
#      los de S3N, con "-0.0" y la carpeta Z-0.0); si no estuvieran, el programa lo dice.
# Escribe procedencia.json con la fecha, la direccion y la huella sha256 de cada archivo (para la trazabilidad).

import argparse
import hashlib
import json
import os
import sys
import time
import urllib.request

PHOENIX = "https://ftp.gwdg.de/pub/misc/phoenix/HiResFITS/"
MODELOS = [f"lte0{t}-4.50-0.5.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits" for t in (5300, 5400, 5500)]
MODELOS_SOL = [f"lte0{t}-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits" for t in (5700, 5800)]
ARCHIVOS = (
    [("WAVE_PHOENIX-ACES-AGSS-COND-2011.fits", PHOENIX + "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits", "estrella")]
    + [(m, PHOENIX + "PHOENIX-ACES-AGSS-COND-2011/Z-0.5/" + m, "estrella") for m in MODELOS]
    + [(m, PHOENIX + "PHOENIX-ACES-AGSS-COND-2011/Z-0.0/" + m, "sol (modo Tierra)") for m in MODELOS_SOL]
    + [("serdyuchenkogorshelev5digits.dat",
        "https://www.iup.uni-bremen.de/gruppen/molspec/downloads/serdyuchenkogorshelev5digits.dat", "ozono")]
    + [(f, "https://hitran.org/data/CIA/main/" + f, "colisiones")
       for f in ("N2-N2_2021.cia", "O2-O2_2024.cia", "O2-N2_2024.cia")]
)


# Huellas de los archivos descargados el 13/10/2026 (y los dos del Sol, el 28/12/2026; procedencia.json). Si el servidor cambiara un archivo,
# la huella no coincidiria y se avisa (los calculos de M3N se hicieron con estos).
HUELLAS = {
    "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits": "9befb317a6d37bf8cf031e9ef1ba8a942f2f13786c953348f437aaffadf60f73",
    MODELOS[0]: "974b2083f1ba803293bca5324bf86c576286045cb9c0ebeb87fa8e17c3de1f47",
    MODELOS[1]: "a7588ce0217d139539dcab89cf17a1e9e07f2fdbb32ed320e76d4baadd15ef71",
    MODELOS[2]: "278f2a77c10eb96df04566b9eed3aa1daeddf68fb8d542417715093edef20072",
    MODELOS_SOL[0]: "f4974d362cb4939b8fd3109729c150105e0b642e1245c4af502e5a5c158bb66b",      # bajados el 28/12/2026
    MODELOS_SOL[1]: "cf182e56ee493b722f376f2a53a50ced00ed5e17898374aa29522ab48b9f95d3",
    "serdyuchenkogorshelev5digits.dat": "4dfbf021b746512c192df5f0d43c54cee6ea3b4365bb490bcf6ed347f0ce7092",
    "N2-N2_2021.cia": "f0525f75c667802e8dbbfd7054a0a7e07863d8a4ffdb449fe80666bc658c849d",
    "O2-O2_2024.cia": "0146acfe5c1414b8deaa56be9a63159154479d5804d1615855888a2e1efd4961",
    "O2-N2_2024.cia": "90851fbfae226d7ecda93efc0de16105f72966a532adc7f1bc234cb13833799f",
}


def sha256(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for bloque in iter(lambda: f.read(1 << 20), b""):
            h.update(bloque)
    return h.hexdigest()


def bajar(url, destino, intentos=3):
    tmp = destino + ".tmp"
    for i in range(intentos):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "M3N-descargar_luz/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            if os.path.getsize(tmp) == 0:
                raise IOError("archivo vacio")
            os.replace(tmp, destino)
            return
        except Exception as e:                       # se reintenta; al final, se dice cual fallo y por que
            if os.path.exists(tmp):
                os.remove(tmp)
            if i == intentos - 1:
                raise RuntimeError(f"no se pudo descargar {url}: {e}")
            time.sleep(5)


def main():
    ap = argparse.ArgumentParser(description="Descarga los datos de la luz para la Fase 5.2 de M3N")
    ap.add_argument("--carpeta", default=os.path.expanduser(os.path.join("~", "Documentos", "B3N", "datos", "luz")))
    a = ap.parse_args()
    os.makedirs(a.carpeta, exist_ok=True)
    ruta_proc = os.path.join(a.carpeta, "procedencia.json")
    proc = {"archivos": {}}
    if os.path.exists(ruta_proc):
        with open(ruta_proc, encoding="utf-8") as f:
            proc = json.load(f)
    fallos = []
    for nombre, url, que in ARCHIVOS:
        destino = os.path.join(a.carpeta, nombre)
        if os.path.exists(destino) and nombre in proc["archivos"]:
            print(f"{nombre}: ya descargado, no se repite", flush=True)
            continue
        print(f"{nombre} ({que}): descargando...", flush=True)
        try:
            bajar(url, destino)
        except RuntimeError as e:
            fallos.append(str(e))
            print(f"  FALLO: {e}", flush=True)
            continue
        proc["archivos"][nombre] = {"que": que, "url": url, "bytes": os.path.getsize(destino),
                                    "sha256": sha256(destino), "fecha": time.strftime("%Y-%m-%d %H:%M:%S")}
        print(f"  {os.path.getsize(destino) / 1e6:.1f} MB", flush=True)
        if nombre in HUELLAS and proc["archivos"][nombre]["sha256"] != HUELLAS[nombre]:
            print(f"  AVISO: {nombre} no es el que se uso en M3N (huella distinta): avisa a Claude", flush=True)
        with open(ruta_proc, "w", encoding="utf-8") as f:
            json.dump(proc, f, indent=1, ensure_ascii=False)
    if fallos:
        sys.exit("No se pudo descargar todo (lo demas queda guardado; vuelve a lanzarlo):\n  " + "\n  ".join(fallos))
    print(f"\nListo en {a.carpeta}. Pasale a Claude el archivo procedencia.json.")


if __name__ == "__main__":
    main()
