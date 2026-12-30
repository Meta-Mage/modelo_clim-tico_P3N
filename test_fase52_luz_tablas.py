# test_fase52_luz_tablas.py -- las tablas de la LUZ (generar_tablas_k.py --luz, T25) y la luz de una columna con ellas
# (fase52_luz_tablas), con lineas sinteticas, un espectro de cuerpo negro y un ozono sintetico.
import os
import subprocess
import sys

import numpy as np
import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "herramientas"))

import fase52_continuo as C        # noqa: E402
import fase52_luz_tablas as LT      # noqa: E402
import fase52_mapa as MP            # noqa: E402
import fase52_onda_corta as OC      # noqa: E402
import fase52_rayleigh as RY        # noqa: E402
import fase52_referencia as R       # noqa: E402
from test_generar_tablas_k import _escribir_carpeta, _iso, _lineas      # noqa: E402

T_S3N = 5420.0
BANDA = 6                            # 7700-8050 cm^-1 (fase52_hitran.BANDAS_LUZ)


def _planck_nu(nu, T):
    return nu ** 3 / np.expm1(1.438776877 * nu / T)


def _carpeta_luz(carpeta):
    """espectro_s3n.npz de cuerpo negro a 5420 K y un ozono de Serdyuchenko sintetico (constante)."""
    import fase52_hitran as H
    carpeta.mkdir()
    bordes = np.arange(500.0, 50000.5, 1.0)
    nu = 0.5 * (bordes[1:] + bordes[:-1])
    S = _planck_nu(nu, T_S3N)
    S = S / S.sum()
    fr = np.array([S[(nu > a) & (nu < b)].sum() for a, b in H.BANDAS_LUZ])
    np.savez(carpeta / "espectro_s3n.npz", nu_bordes=bordes, S=S, T=T_S3N, bandas_luz=np.array(H.BANDAS_LUZ, float),
             fraccion_bandas_luz=fr)
    lam = np.arange(213.0, 1100.0, 0.5)
    filas = [f"{x:.2f} " + " ".join(f"{3e-21:.5e}" for _ in range(11)) for x in lam]
    (carpeta / "serdyuchenkogorshelev5digits.dat").write_text("\n".join(filas) + "\n")


@pytest.fixture(scope="module")
def datos():
    rng = np.random.default_rng(7)
    return {"H2O": (_lineas(rng, 150, 7720, 8030, 1e-21), _iso(18.0)),
            "CO2": (_lineas(rng, 100, 7750, 8000, 1e-23), _iso(44.0))}


# ----------------------------------------------------------------------------------------------------- el mapa
def test_mapa_por_tramos_es_el_mismo(datos):
    """Recorrer la rejilla por tramos (para que quepa en memoria) da el mismo mapa salvo en los pocos numeros de onda
    donde las alas lejanas se interpolan en otra rejilla gruesa (medido: 0,03 % de los puntos)."""
    a = MP.mapa_banda(datos, (7700, 8050), None, n_capas=8, umbral_tau=0.25)
    b = MP.mapa_banda(datos, (7700, 8050), None, n_capas=8, umbral_tau=0.25, trozo=5003)
    assert (a["grupo"] != b["grupo"]).mean() < 1e-3
    assert np.abs(a["pesos"] - b["pesos"]).max() < 1e-3


def test_umbral_de_la_luz_agrupa_por_tau_025(datos):
    """Con umbral 0,25 el mapa es el del infrarrojo con los espesores multiplicados por 4."""
    import fase52_infrarrojo as F
    a = MP.mapa_banda(datos, (7700, 8050), None, n_capas=8, umbral_tau=0.25)
    col = R.columna(8)
    tau = sum(R.espesores(datos, a["nu"], col, None).values())
    acum = np.vstack([np.zeros(len(a["nu"])), np.cumsum(tau, axis=0)])
    import fase52_k as K
    assert np.array_equal(a["grupo"], F.tabla_mapa(4.0 * acum, a["dnu"], K.nodos_g()[1]))


def test_k_extra_y_peso_de_la_estrella():
    """Un gas sin lineas con k_extra constante: k de cada grupo = esa constante (cualquiera que sea el peso); y las
    fracciones de la estrella y la seccion de Rayleigh por grupo son medias pesadas con el espectro."""
    nu = np.linspace(20000.0, 20100.0, 1001)
    dnu = np.full(len(nu), nu[1] - nu[0])
    grupo = (np.arange(len(nu)) * 16 // len(nu)).astype(np.int16)
    mapa = {"banda": (20000.0, 20100.0), "nu": nu, "dnu": dnu, "grupo": grupo, "pesos": np.full(16, 1 / 16),
            "pm_ref": np.array([1.0, 1000.0]), "u_ref": {"O3": np.array([1e17, 1e17]), "aire": np.array([1e24, 1e24])}}
    kg, per = MP.k_grupos(None, {}, mapa, "O3", 100.0, 250.0, 0.0, 1e20, 1e-7,
                          peso_fn=lambda x: x ** 2, k_extra=lambda n, T, p: np.full(np.shape(n), 4e-21))
    assert np.allclose(kg, 4e-21, rtol=1e-9) and per == 0.0
    fe = MP.fracciones_estrella(mapa, lambda x: x)
    assert fe.sum() == pytest.approx(1.0, abs=1e-14)
    assert fe[0] == pytest.approx((nu[grupo == 0] * dnu[grupo == 0]).sum() / (nu * dnu).sum(), rel=1e-12)
    ray = MP.rayleigh_grupos(mapa, lambda x: np.ones_like(x), lambda lam: lam ** -4)
    s = grupo == 3
    assert ray[3] == pytest.approx(np.mean((1e4 / nu[s]) ** -4), rel=1e-12)


# ---------------------------------------------------------------------------------------------- de punta a punta
@pytest.fixture(scope="module")
def tablas(tmp_path_factory, datos):
    base = tmp_path_factory.mktemp("luz")
    _escribir_carpeta(base / "hitran", datos, continuo=1e-28)     # un continuo debil (no tapa la banda)
    _carpeta_luz(base / "datos_luz")
    prog = os.path.join(AQUI, "herramientas", "generar_tablas_k.py")
    r = subprocess.run([sys.executable, prog, "--luz", "--hitran", str(base / "hitran"), "--salida", str(base / "tablas"),
                        "--datos-luz", str(base / "datos_luz"), "--bandas", str(BANDA), "--gases", "H2O", "CO2",
                        "--reparto", "K16", "--hilos", "2"], capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stderr + r.stdout
    return base / "tablas" / "luz"


def test_salida_del_generador(tablas):
    th = np.load(tablas / "tabla_k_H2O.npz")
    assert th["k"].shape == (1, 36, 13, 7, 16) and np.all(th["k"] >= 0) and th["k"].max() > 0
    assert str(th["metodo"]) == "mapa (T9, luz T25)"
    m = np.load(tablas / "mapas_luz.npz")
    assert np.allclose(m["pesos"].sum(axis=1), 1.0) and np.allclose(m["fraccion_estrella"].sum(axis=1), 1.0)
    # Rayleigh del grupo ~ la seccion del aire de P3N a 1,27 µm (casi constante en una banda tan estrecha)
    s = RY.seccion_aire(1e4 / 7875.0, RY.composicion(0.1888, 174.7e-6))
    assert np.all(np.abs(m["rayleigh_cm2"][0] / s - 1) < 0.1)
    assert not (tablas.parent / "tabla_k_H2O.npz").exists()      # la luz va en su subcarpeta (no se mezcla)


def test_haz_directo_frente_al_linea_a_linea(tablas, datos):
    """Sin dispersion, la luz directa que llega al suelo con las tablas frente a la del linea a linea en la columna de
    referencia y en la tropical (sol a 60°, mu0 = 0,5). Es una MEDIDA del error del metodo, no un ajuste:
    medido el 13/10/2026 con estas lineas sinteticas (muy extremas a proposito: intensidades lognormales con sigma 2):
      - columna de referencia: 0,1191 con las tablas frente a 0,1298 (-0,0106 de la luz de la banda); con el promedio
        exacto en cada capa, sin tablas, 0,1217 (-0,008): casi todo el error es del AGRUPAMIENTO (16 grupos; los dos
        mas transparentes mezclan espesores de ~0 a ~1), y ~0,003 de la interpolacion en la tabla;
      - con mu0 = 0,25, sin tablas, -0,018; con mu0 = 1, -0,003;
      - columna tropical (2,2 veces mas vapor que la de referencia): 0,0630 frente a 0,0879 (-0,025); sin tablas,
        -0,019; columna polar (0,07 veces el vapor), sin tablas, -0,003.
    Es decir: con el mapa fijo de 16 grupos, la luz directa sale de menos, y mas cuanto mas se aleja el vapor de la
    columna de referencia. Los limites de abajo son esas medidas con algo de margen (vigilan que no empeore; NO son
    un criterio de aceptacion). El error con las lineas de verdad se mide en el PC con herramientas/medir_luz.py."""
    TL = LT.TablasLuz(str(tablas))
    mt = C.leer_mtckd(str(tablas.parent.parent / "hitran" / "absco-ref_wv-mt-ckd.nc"))
    for Ts in (288.0, 300.0):
        col = R.columna(12, Ts=Ts)
        u = {g: col["vmr"][g] * col["n_aire"] for g in ("CO2", "H2O")}
        r = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.5, 0.0, rayleigh=False)
        nu, dnu = R.rejilla_comun(datos, (7700, 8050), col)
        tau = sum(R.espesores(datos, nu, col, mt).values()).sum(axis=0)
        w = _planck_nu(nu, T_S3N) * dnu
        lbl = float((w * np.exp(-tau / 0.5)).sum() / w.sum())
        assert r["directa_suelo"] == pytest.approx(r["abajo_suelo"], rel=1e-9)        # sin dispersion: solo directa
        tope = {288.0: -0.013, 300.0: -0.030}[Ts]
        assert tope < r["directa_suelo"] - lbl < 0.0, (Ts, r["directa_suelo"], lbl)


def test_energia_se_conserva_con_rayleigh_y_nubes(tablas):
    """Lo que llega = lo reflejado + lo absorbido en las capas + lo absorbido por el suelo; con nubes y Rayleigh."""
    TL = LT.TablasLuz(str(tablas))
    col = R.columna(10)
    u = {g: col["vmr"][g] * col["n_aire"] for g in ("CO2", "H2O")}
    tc = np.zeros((1, 10)); tc[0, 6:8] = 8.0
    nubes = (tc, np.full((1, 10), 0.999), np.full((1, 10), 0.85))
    for nb, alb in ((None, 0.1), (nubes, 0.3)):
        r = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.6, alb, nubes=nb)
        assert r["R"] + r["A_capas"].sum() + r["A_suelo"] == pytest.approx(1.0, abs=1e-9)
        assert np.all(r["A_capas"] > -1e-12)
    claro = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.6, 0.3)
    nublado = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.6, 0.3, nubes=nubes)
    assert nublado["R"] > claro["R"] + 0.2 and nublado["abajo_suelo"] < claro["abajo_suelo"]


def test_una_banda_un_grupo_es_onda_corta_columna(tablas):
    """Con un solo grupo con peso, el resultado es exactamente el de fase52_onda_corta.columna con sus opticas."""
    TL = LT.TablasLuz(str(tablas))
    col = R.columna(6)
    u = {"CO2": col["vmr"]["CO2"] * col["n_aire"]}
    tau, om, g = TL.opticas(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"])
    TL.peso_luz = np.zeros_like(TL.peso_luz); TL.peso_luz[0, 5] = 1.0
    r = TL.flujos(col["pm"], col["Tm"], u, col["vmr"]["H2O"], col["n_aire"], 0.7, 0.2)
    ref = OC.columna(tau[0, 5], om[0, 5], g[0, 5], 0.7, 0.2)
    assert r["R"] == pytest.approx(ref["R"], rel=1e-12) and np.allclose(r["A_capas"], ref["A_capas"], rtol=1e-12)
    assert np.allclose(om[0, 5], RY_omega(tau[0, 5], TL.rayleigh[0, 5] * col["n_aire"]), rtol=1e-12)


def RY_omega(tau, tau_ray):
    return tau_ray / tau


def test_medir_luz_de_punta_a_punta(tablas, datos):
    """herramientas/medir_luz.py con las tablas sinteticas: corre, guarda y su linea a linea es el del test de arriba
    (con 30 capas)."""
    import json
    base = tablas.parent.parent
    prog = os.path.join(AQUI, "herramientas", "medir_luz.py")
    r = subprocess.run([sys.executable, prog, "--hitran", str(base / "hitran"), "--tablas", str(tablas),
                        "--datos-luz", str(base / "datos_luz"), "--columnas", "ref", "polar", "--hilos", "2"],
                       capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stderr + r.stdout
    assert "Peor diferencia" in r.stdout and "7700-  8050 ref" in r.stdout
    d = json.load(open(base / "tablas" / "medidas_luz" / f"lbl_b{BANDA:02d}_ref.json"))
    col = R.columna(30)
    mt = C.leer_mtckd(str(base / "hitran" / "absco-ref_wv-mt-ckd.nc"))
    nu, dnu = R.rejilla_comun(datos, (7700, 8050), col)
    tau = sum(R.espesores(datos, nu, col, mt).values()).sum(axis=0)
    w = _planck_nu(nu, T_S3N) * dnu
    # el espectro del archivo va en tramos de 1 cm^-1 (escalones): casi lo mismo que Planck continuo
    assert d["transmision"][1] == pytest.approx(float((w * np.exp(-tau / 0.5)).sum() / w.sum()), rel=2e-3)

    # 4.4.0: medir_metodo_luz (capa a capa) da el mismo linea a linea; y sin interpolar, sus grupos se quedan cortos
    import medir_metodo_luz as ML
    col30 = R.columna(30)
    fichero, = ML.medir(str(base / "hitran"), str(base / "datos_luz"), str(base / "tablas"), [BANDA], {"ref": col30}, 2, 30000)
    with np.load(fichero) as m:
        assert np.allclose(m["lbl"][:, -1], d["transmision"], rtol=1e-6)
        assert np.all(m["lbl"][:, 0] == 1.0) and np.all(np.diff(m["lbl"], axis=1) <= 0)
        assert -0.03 < m["tab"][1, -1] - m["lbl"][1, -1] < 0.0
        e = ML.errores(m["lbl"], m["tab"], 1000.0, col30)
        assert e[1]["suelo"] == pytest.approx((m["tab"][1, -1] - m["lbl"][1, -1]) * 500.0) and e[1]["max"] >= abs(e[1]["suelo"])


def test_medir_grupos(tablas, datos, tmp_path):
    """4.4.0: medir_grupos con K16 da lo mismo que medir_metodo_luz; con la correccion de ecCKD §2.9, la luz directa de la
    columna de referencia con mu0 = 0,5 es la del linea a linea; y con 64 grupos el error es menor que con 16."""
    import medir_grupos as MG
    import medir_metodo_luz as ML
    base, col = tablas.parent.parent, R.columna(30)
    a = (str(base / "hitran"), str(base / "datos_luz"))
    (_, _, igual, _, _), = MG.medir(*a, str(tablas / "mapas"), str(tmp_path), True, [BANDA], {"ref": col}, 2, 30000)
    assert igual > 0.9999
    os.makedirs(tmp_path / "luz", exist_ok=True)
    os.symlink(tablas / "mapas", tmp_path / "luz" / "mapas")
    fichero, = ML.medir(*a, str(tmp_path), [BANDA], {"ref": col}, 2, 30000)
    d, n_g = dict(np.load(MG._fichero(str(tmp_path), True, BANDA, "ref"))), len(MG.gases(True))
    e = {}
    for o in ("K16", "K64"):
        g = MG.reparto(o, MG.dominante(d, n_g), n_g)
        lbl, tab = MG.directa(d, g, g.max() + 1, col)
        e[o] = np.abs(tab - lbl).max()
        f = MG.correccion(d, g, g.max() + 1, col)
        lbl, corr = MG.directa(d, g, g.max() + 1, col, f, col["pm"])
        assert np.allclose(corr[1], lbl[1], atol=1e-9)
        if o == "K16":
            with np.load(fichero) as m:
                assert np.allclose(m["lbl"], lbl, atol=1e-9) and np.allclose(m["tab"], tab, atol=1e-6)
    assert e["K64"] < e["K16"]


# ------------------------------------------------------------------------------------- cortes a medida (4.6.0, 409 grupos)
def test_repartir_cortes():
    """Los cortes de las 14 bandas suman 409 grupos; cada grupo es un tramo de profundidad de un gas dominante; y uno mal
    escrito da error."""
    import fase52_hitran as H
    import fase52_reparto_luz as RL
    import medir_grupos as MG
    assert list(RL.REPARTO_LUZ) == list(H.BANDAS_LUZ)
    assert sum(p.count(",") for t in RL.REPARTO_LUZ.values() for p in t.split(";")) == 409
    rng = np.random.default_rng(5)
    clave, dnu, gas = rng.random(4000) * 30, rng.random(4000) + 0.1, rng.integers(0, 3, 4000)
    g, n = MP.repartir_cortes(clave, dnu, "O3:0,40,128;H2O:0,8,64,128", gas, ["H2O", "CO2", "O3"])
    celda = MG.celdas_finas(clave, dnu, MP.K.nodos_g()[1])
    assert n == 5
    assert np.array_equal(g[gas == 2], (celda[gas == 2] >= 40).astype(int))
    c = celda[gas == 0]
    assert np.array_equal(g[gas == 0], 2 + (c >= 8) + (c >= 64))
    assert np.array_equal(g[gas == 1], (celda[gas == 1] >= 40).astype(int))       # el CO2, sin cortes: con el primero
    with pytest.raises(ValueError):
        MP.repartir_cortes(clave, dnu, "H2O:0,64", gas, ["H2O", "CO2", "O3"])


def test_k_por_tramos_es_el_mismo(datos):
    """La misma cuenta por tramos (las bandas anchas no caben enteras en cada proceso) y de una vez."""
    corte = "H2O:0,30,90,128;CO2:0,64,128"
    mapa = MP.mapa_banda(datos, (7700, 8050), None, n_capas=8, umbral_tau=0.25, trozo=20011, reparto=corte,
                         k_extra={"CO2": lambda nu, T, p: np.full(len(nu), 1e-25)})
    assert len(mapa["pesos"]) == 5 and mapa["pesos"].sum() == pytest.approx(1.0) and np.all(mapa["pesos"] > 0)
    for gas, v in (("H2O", 4e-3), ("CO2", 0.0)):
        for p in (900.0, 5.0):
            a = (*datos[gas], mapa, gas, p, 260.0, v, 1e24, 1e-7, None)
            k0, per0 = MP.k_grupos(*a, peso_fn=lambda nu: nu ** 2)
            k1, per1 = MP.k_grupos_por_tramos(*a, lambda nu: nu ** 2, None, 20011)
            assert np.allclose(k1, k0, rtol=2e-4) and per1 == pytest.approx(per0, rel=1e-12)
    assert np.all(MP.k_grupos_por_tramos(None, {}, mapa, "O2", 5.0, 260.0, 0.0, 1e24, 1e-7, None, lambda nu: nu, None, 20011)[0] == 0)


def test_generador_y_validador_con_los_cortes(tablas, datos, tmp_path):
    """De punta a punta con el reparto del modelo: el generador lo guarda, la luz directa con las tablas es la de los
    mismos grupos sin interpolar salvo el error de la rejilla, y se niega a seguir en una carpeta con otro reparto. (No se
    compara con K16: los cortes estan elegidos con las lineas de verdad, no con estas.)"""
    import fase52_reparto_luz as RL
    import medir_metodo_luz as ML
    import validar_tablas_luz as VL
    base = tablas.parent.parent
    orden = [sys.executable, os.path.join(AQUI, "herramientas", "generar_tablas_k.py"), "--luz", "--hitran", str(base / "hitran"),
             "--datos-luz", str(base / "datos_luz"), "--bandas", str(BANDA), "--gases", "H2O", "CO2", "--hilos", "2", "--salida"]
    r = subprocess.run(orden + [str(tmp_path)], capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stderr + r.stdout
    corte = RL.REPARTO_LUZ[(7700, 8050)]
    with np.load(tmp_path / "luz" / "mapas" / f"mapa_b{BANDA:02d}.npz") as m:
        assert str(m["reparto"]) == corte and len(m["pesos"]) == sum(p.count(",") for p in corte.split(";"))
    r = subprocess.run(orden + [str(tablas.parent)], capture_output=True, text=True, timeout=1800)
    assert r.returncode != 0 and "otro reparto" in r.stderr
    col = {"ref": R.columna(30)}
    ML_a = (str(base / "hitran"), str(base / "datos_luz"))
    fichero, = ML.medir(*ML_a, str(tmp_path), [BANDA], col, 2, 30000)
    con_tablas = VL.directa(LT.TablasLuz(str(tmp_path / "luz")), col["ref"])[BANDA]
    assert np.abs(con_tablas - np.load(fichero)["tab"]).max() < 0.01
    texto = "\n".join(ML.informe(str(tmp_path), [BANDA], col, {BANDA: 1.0}, 1000.0, lambda c: VL.directa(LT.TablasLuz(str(tmp_path / "luz")), c)))
    assert "faltan bandas" in texto
