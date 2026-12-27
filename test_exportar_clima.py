# test_exportar_clima.py -- 4.0.0: que se exporta por defecto, que puede ser el clima oficial y con que incertidumbre.
#
# Uso:  python -m pytest test_exportar_clima.py      (segundos; no simula ni toca los archivos de clima)

import copy
import json
import pickle

import numpy as np
import pytest

import exportar_clima as X

BUENA = {"mapa": {"nombre": "m", "huella": "h"}, "sensibilidad": {"oceano_difusion": 1.0, "oceano_capa_mezcla": 1.0},
         "origen": None,
         "climatologia": {"anos_promediados": 30, "exploratoria": False, "deriva": {"hay_deriva": False},
                          "equilibrio": {"anos": 15, "convergido": True}}}
CONTINUADA = dict(copy.deepcopy(BUENA), origen={"anos_equilibrio_origen": 15, "carpeta": "/x/p3n_a"})
CONTINUADA["climatologia"]["equilibrio"] = {"anos": 45, "convergido": False}


@pytest.fixture
def entorno(tmp_path, monkeypatch):
    """Rutas de salida temporales y las partes lentas sustituidas (devuelve la carpeta y como guardar una climatologia)."""
    import puente_c3n
    for nombre, archivo in (("RUTA_SALIDA", "oficial.json"), ("RUTA_SALIDA_DOS_CAPAS", "dos_capas.json")):
        monkeypatch.setattr(X, nombre, str(tmp_path / archivo))
    monkeypatch.setattr(puente_c3n, "cargar_mapa_activo_de_c3n", lambda: (np.zeros((36, 72)), np.zeros((36, 72)), "m"))
    monkeypatch.setattr(X, "precalcular_orbita_cacheada", lambda *a: None)
    monkeypatch.setattr(X, "simular_fase2b_cacheada", lambda *a, **k: {})
    monkeypatch.setattr(X, "construir_exportacion", lambda *a: {"modelo": "2 capas", "simulacion": {}})
    monkeypatch.setattr(X, "construir_exportacion_dinamica", lambda *a: {"modelo": "nucleo"})

    def guardar(rc):
        (tmp_path / "sim").mkdir(exist_ok=True)
        with open(tmp_path / "sim" / "resultado.pkl", "wb") as f:
            pickle.dump(rc, f)
        return str(tmp_path / "sim")
    return tmp_path, guardar


def test_por_defecto_el_oficial_es_el_nucleo(entorno, monkeypatch):
    tmp, guardar = entorno
    carpeta = guardar(CONTINUADA)
    monkeypatch.setattr(X, "carpeta_climatologia", lambda c=None: c or carpeta)
    X.main([])
    assert json.load(open(tmp / "oficial.json"))["modelo"] == "nucleo"
    assert not (tmp / "dos_capas.json").exists()


def test_la_climatologia_por_defecto():
    assert X.carpeta_climatologia().endswith("outputs/clima_dinamico/" + X.CLIMATOLOGIA_OFICIAL)


def test_dos_capas_nunca_es_el_oficial(entorno):
    tmp, _ = entorno
    X.main(["--dos-capas"])
    d = json.load(open(tmp / "dos_capas.json"))
    assert d["modelo"] == "2 capas" and "no es el clima oficial" in d["simulacion"]["nivel_modelo"]
    with pytest.raises(SystemExit, match="no puede escribirse"):
        X.main(["--dos-capas", "--salida", str(tmp / "oficial.json")])
    assert not (tmp / "oficial.json").exists()


@pytest.mark.parametrize("cambio, motivo", [
    (lambda r: r["sensibilidad"].update(oceano_difusion=2.0), "sensibilidad"),
    (lambda r: r["climatologia"].update(exploratoria=True, anos_promediados=12), "exploratoria"),
    (lambda r: r["climatologia"]["equilibrio"].update(convergido=False), "equilibrio"),
    (lambda r: r["climatologia"].update(deriva={"hay_deriva": True}), "tiene deriva"),
    (lambda r: r["climatologia"].update(deriva=None), "comprobacion de deriva"),
])
def test_lo_que_no_puede_ser_oficial(entorno, cambio, motivo):
    tmp, guardar = entorno
    rc = copy.deepcopy(BUENA)
    assert X.motivos_no_oficial(rc) == []
    cambio(rc)
    carpeta = guardar(rc)
    with pytest.raises(SystemExit, match=motivo):
        X.main(["--carpeta", carpeta])
    with pytest.raises(SystemExit, match=motivo):          # tampoco dando a mano la ruta del oficial
        X.main(["--carpeta", carpeta, "--salida", str(tmp / "oficial.json")])
    assert not (tmp / "oficial.json").exists()
    X.main(["--carpeta", carpeta, "--salida", str(tmp / "aparte.json")])      # en otro archivo, si
    assert (tmp / "aparte.json").exists()


def test_otro_mapa_no_toca_el_oficial(entorno, monkeypatch):
    tmp, guardar = entorno
    (tmp / "oficial.json").write_text("anterior")

    def otro_mapa(*a):
        raise ValueError("La climatologia se hizo con otro mapa")
    monkeypatch.setattr(X, "construir_exportacion_dinamica", otro_mapa)
    with pytest.raises(SystemExit, match="otro mapa"):
        X.main(["--carpeta", guardar(BUENA)])
    assert (tmp / "oficial.json").read_text() == "anterior"


@pytest.mark.parametrize("opciones", (["--dinamico"], ["--dinamico", "--activo"]))
def test_opciones_retiradas(entorno, opciones):
    with pytest.raises(SystemExit, match="se retiraron en la 4.0.0"):
        X.main(opciones)


def test_equilibrio_de_una_climatologia_continuada():
    assert X.equilibrio_exportado(CONTINUADA) == {"anos": 15, "convergido": True, "heredado": True}
    assert X.equilibrio_exportado(BUENA) == {"anos": 15, "convergido": True, "heredado": False}


def test_incertidumbre_del_oceano():
    """El texto es el del criterio aprobado, y con otro mapa se dice que es orientativa."""
    import os
    criterio = open(os.path.join(os.path.dirname(os.path.abspath(X.__file__)), "CRITERIO_4.0.0_P3N.md"),
                    encoding="utf-8").read().replace("**", "")
    assert X.INCERTIDUMBRE_OCEANO["texto"] in criterio
    assert not X.incertidumbre("851bc12fc081346f")["oceano"]["orientativa"]
    assert X.incertidumbre("otra")["oceano"]["orientativa"]


def test_el_analisis_no_compara_el_nucleo_consigo_mismo(tmp_path, monkeypatch):
    monkeypatch.setattr("sys.argv", ["analizar_p3n.py"])
    import analizar_p3n as A
    ruta = tmp_path / "c.json"
    ruta.write_text(json.dumps({"mapa": {"huella": "h"}, "climatologia": {}}))
    L = []
    A.seccion_c(L, np.zeros(36), str(ruta), "h")
    assert any("no el de 2 capas: no se compara" in x for x in L)
