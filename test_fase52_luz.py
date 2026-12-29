# test_fase52_luz.py -- lectores y primeros calculos de los datos de la luz (Fase 5.2), con archivos sinteticos.
import numpy as np
import pytest

import fase52_hitran as H
import fase52_infrarrojo as F
import fase52_luz as L


def _fits(ruta, datos, bitpix=-32):
    """FITS minimo: cabecera de tarjetas de 80 caracteres en bloques de 2880 bytes, datos big-endian."""
    tarj = [f"{'SIMPLE':8s}= {'T':>20s}", f"{'BITPIX':8s}= {bitpix:>20d}", f"{'NAXIS':8s}= {1:>20d}",
            f"{'NAXIS1':8s}= {len(datos):>20d}", "END"]
    cab = "".join(t.ljust(80) for t in tarj)
    cab = cab.ljust(((len(cab) + 2879) // 2880) * 2880)
    d = np.asarray(datos, dtype=">f4" if bitpix == -32 else ">f8").tobytes()
    d = d + b"\0" * ((-len(d)) % 2880)
    with open(ruta, "wb") as f:
        f.write(cab.encode("ascii") + d)


def _planck_lam(lam_um, T):
    return lam_um ** -5 / np.expm1(L.C2_UM_K / (lam_um * T))


def test_fits_y_espectro_interpolado(tmp_path):
    lam_A = np.geomspace(500.0, 55000.0, 40000)
    _fits(tmp_path / "w.fits", lam_A, -64)
    for T in (5300, 5400):
        _fits(tmp_path / f"m{T}.fits", _planck_lam(lam_A * 1e-4, T) * 1e20)
    lam, fl = L.espectro_phoenix(tmp_path / "w.fits", {5300: tmp_path / "m5300.fits", 5400: tmp_path / "m5400.fits"},
                                 5340.0)
    assert np.allclose(lam, lam_A * 1e-4, rtol=1e-12)
    a, b = _planck_lam(lam, 5300) * 1e20, _planck_lam(lam, 5400) * 1e20
    assert np.allclose(fl, np.exp(0.6 * np.log(a) + 0.4 * np.log(b)), rtol=1e-6)
    with pytest.raises(ValueError):
        L.espectro_phoenix(tmp_path / "w.fits", {5300: tmp_path / "m5300.fits", 5400: tmp_path / "m5400.fits"}, 6000.0)


def test_fracciones_de_bandas_de_un_cuerpo_negro():
    """Con un espectro de cuerpo negro de 0,05 a 5,5 µm (como PHOENIX) y la cola completada, las fracciones de cada
    banda de la luz son las de Planck (< 1e-4) y todas las bandas (de 820 a 50 000 cm^-1) recogen casi toda la luz."""
    T = 5420.0
    lam = np.geomspace(0.05, 5.5, 200000)
    bandas = sorted(set(H.BANDAS_LUZ) - {(2600, 3250)}) + [(2600, 3250)]
    bandas = sorted(bandas)
    fr, tot = L.fracciones_bandas(lam, _planck_lam(lam, T), bandas, T)
    sT4 = F.SIGMA * T ** 4
    exactas = np.array([F.planck_integral(a, b, T) for a, b in bandas]) / sT4
    assert np.allclose(fr, exactas, atol=1e-4)
    assert 0.98 < tot < 1.0


def test_ozono_serdyuchenko(tmp_path):
    lam = np.arange(213.0, 1100.0, 0.5)
    filas = []
    for x in lam:
        filas.append(f"{x:.2f} " + " ".join(f"{(1e-18 + 1e-21 * k) * np.exp(-((x - 255) / 20) ** 2):.5e}"
                                             for k in range(11)))
    (tmp_path / "o3.dat").write_text("cabecera\nWavelength 293K ...\n" + "\n".join(filas))
    d = L.leer_serdyuchenko(tmp_path / "o3.dat")
    assert d[2].shape == (11, len(lam)) and d[1][0] == 293.0 and d[1][-1] == 193.0
    s288 = L.seccion_ozono(np.array([255.0]), 288.0, d)[0]
    assert s288 == pytest.approx(1e-18 + 0.5e-21, rel=1e-9)            # a medio camino de 293 y 283 K
    assert L.seccion_ozono(np.array([255.0]), 400.0, d)[0] == pytest.approx(1e-18, rel=1e-12)
    assert np.isnan(L.seccion_ozono(np.array([200.0]), 250.0, d)[0])


def test_cia(tmp_path):
    def bloque(par, a, b, n, T, f):
        nu = np.linspace(a, b, n)
        cab = f"{par:>20s}{a:10.3f}{b:10.3f}{n:7d}{T:7.1f}{f(nu).max():10.3E}{0.5:6.3f}{'sintetico':>27s}{1:3d}"
        return [cab] + [f"{x:10.3f} {f(x):10.3E}" for x in nu]
    lin = (bloque("O2-O2", 7500, 8500, 101, 200.0, lambda x: 1e-46 + 0 * x)
           + bloque("O2-O2", 7500, 8500, 101, 300.0, lambda x: 3e-46 + 0 * x)
           + bloque("O2-O2", 9000, 9500, 51, 296.0, lambda x: 5e-47 + 0 * x))
    (tmp_path / "o2.cia").write_text("\n".join(lin) + "\n")
    b = L.leer_cia(tmp_path / "o2.cia")
    assert len(b) == 3 and b[0]["par"] == "O2-O2" and b[1]["T"] == 300.0
    k = L.k_cia(b, np.array([8000.0, 9200.0, 8800.0]), 250.0)
    assert k[0] == pytest.approx(2e-46) and k[1] == pytest.approx(5e-47) and k[2] == 0.0
    solapado = b + [{"par": "O2-O2", "T": 296.0, "nu": np.array([8400.0, 8600.0]), "k": np.array([1e-46, 1e-46])}]
    with pytest.raises(ValueError):
        L.k_cia(solapado, np.array([8000.0]), 250.0)


def test_descargar_luz_con_archivos_locales(tmp_path, monkeypatch):
    """El programa de descarga (con direcciones file:// en lugar de las webs): baja, apunta la huella, no repite lo
    ya bajado y dice claramente lo que falla."""
    import json
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "herramientas"))
    import descargar_luz as D
    origen = tmp_path / "web"
    origen.mkdir()
    (origen / "a.dat").write_bytes(b"uno")
    (origen / "b.dat").write_bytes(b"dos")
    monkeypatch.setattr(D, "ARCHIVOS", [("a.dat", (origen / "a.dat").as_uri(), "ozono"),
                                        ("b.dat", (origen / "b.dat").as_uri(), "estrella")])
    monkeypatch.setattr(D.time, "sleep", lambda s: None)
    destino = tmp_path / "luz"
    monkeypatch.setattr(sys, "argv", ["x", "--carpeta", str(destino)])
    D.main()
    p = json.loads((destino / "procedencia.json").read_text())
    assert p["archivos"]["a.dat"]["sha256"] == D.sha256(str(origen / "a.dat")) and (destino / "b.dat").exists()
    monkeypatch.setattr(D, "ARCHIVOS", D.ARCHIVOS + [("c.dat", (origen / "no_existe.dat").as_uri(), "colisiones")])
    with pytest.raises(SystemExit) as e:
        D.main()
    assert "no_existe" in str(e.value)


# ------------------------------------------------------------------------------------- 3.24.0: espectro, O3, CIA
def test_espectro_por_numero_de_onda_de_un_cuerpo_negro():
    """Los tramos de 1 cm^-1 de un cuerpo negro: suman lo mismo que fracciones_bandas en cada banda y son Planck."""
    T = 5420.0
    lam = np.geomspace(0.05, 5.5, 200000)
    F_l = _planck_lam(lam, T)
    bordes = np.arange(500.0, 50000.5, 1.0)
    S = L.espectro_numero_de_onda(lam, F_l, bordes, T)
    fr, _ = L.fracciones_bandas(lam, F_l, H.BANDAS_LUZ[:13], T)
    for (a, b), f in zip(H.BANDAS_LUZ[:13], fr):
        sel = (bordes[:-1] >= a) & (bordes[1:] <= b)
        assert S[sel].sum() == pytest.approx(f, rel=1e-9)
    nu = 0.5 * (bordes[1:] + bordes[:-1])
    exacta = nu ** 3 / np.expm1(F.C2 * nu / T)
    i = np.searchsorted(nu, 15000.0)
    assert S[i] / S[i - 5000] == pytest.approx(exacta[i] / exacta[i - 5000], rel=1e-4)
    assert S.sum() == pytest.approx(1.0, abs=2e-3)       # lo que falta: por debajo de 500 y por encima de 50 000 cm^-1


def test_k_ozono_cero_fuera_de_los_datos(tmp_path):
    lam = np.arange(213.0, 1100.0, 0.5)
    filas = [f"{x:.2f} " + " ".join("1.00000e-19" for _ in range(11)) for x in lam]
    (tmp_path / "o3.dat").write_text("\n".join(filas))
    k = L.k_ozono(L.leer_serdyuchenko(tmp_path / "o3.dat"))
    v = k(np.array([1e7 / 500.0, 1e7 / 210.0, 1e7 / 1200.0]), 250.0, 100.0)
    assert v[0] == pytest.approx(1e-19) and v[1] == 0.0 and v[2] == 0.0


def test_cia_por_molecula_de_aire_y_resumen(tmp_path):
    bl = [{"par": "O2-O2", "T": 296.0, "nu": np.array([7000.0, 9000.0]), "k": np.array([1e-46, 1e-46])}]
    k = L.k_cia_aire({"O2-O2": bl}, {"O2": 0.2, "N2": 0.8})
    n = 1013.25e3 / (L.K_B_CGS * 296.0)                    # moleculas/cm^3 a 1013,25 hPa y 296 K
    assert k(np.array([8000.0]), 296.0, 1013.25)[0] == pytest.approx(1e-46 * 0.04 * n, rel=1e-12)
    assert k(np.array([8000.0]), 296.0, 506.625)[0] == pytest.approx(0.5e-46 * 0.04 * n, rel=1e-12)
    dos = bl + [{"par": "O2-O2", "T": 296.0, "nu": np.array([8500.0, 9500.0]), "k": np.array([1e-46, 1e-46])}]
    r = L.resumen_cia(dos)
    assert len(r) == 2 and r[0][1] == 7000.0 and r[1][1] == 8500.0


def test_preparar_espectro_s3n_con_modelos_de_cuerpo_negro(tmp_path, capsys):
    """El programa con 'modelos' de cuerpo negro a 5300, 5400 y 5500 K: el espectro de 5420 K sale (casi) el de
    Planck y el reparto entre bandas, el de Planck (la interpolacion en log del flujo no es exacta para Planck, pero
    entre 5400 y 5500 K el error es < 1e-3 de cada fraccion)."""
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "herramientas"))
    import descargar_luz as DL
    import preparar_espectro_s3n as PE
    lam_A = np.geomspace(500.0, 55000.0, 60000)
    _fits(tmp_path / "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits", lam_A, -64)
    for T, m in zip((5300, 5400, 5500), DL.MODELOS):
        _fits(tmp_path / m, _planck_lam(lam_A * 1e-4, T) * 1e20)
    with pytest.raises(SystemExit):                       # no son los archivos descargados
        PE.calcular(str(tmp_path), 5420.0)
    r = PE.calcular(str(tmp_path), 5420.0, comprobar=False)
    sT4 = F.SIGMA * 5420.0 ** 4
    exactas = np.array([F.planck_integral(a, b, 5420.0) for a, b in H.BANDAS_LUZ]) / sT4
    assert np.allclose(r["fraccion_bandas_luz"], exactas, rtol=1e-3, atol=1e-5)
    assert r["fuera_por_arriba"] < 1e-3 and r["S"].shape == (49500,)
    assert "tramos solapados" not in PE.resumen_otros(str(tmp_path))      # sin archivos de colisiones: nada


def test_preparar_espectro_del_sol(tmp_path):
    """3.25.0: con --sol usa los modelos de 5700 y 5800 K de metalicidad solar (decision del 13/10/2026); a 5772 K
    reparte la luz como Planck (con modelos de cuerpo negro)."""
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "herramientas"))
    import descargar_luz as DL
    import preparar_espectro_s3n as PE
    assert [n for n, _, q in DL.ARCHIVOS if q == "sol (modo Tierra)"] == DL.MODELOS_SOL
    assert all("/Z-0.0/" in u for n, u, _ in DL.ARCHIVOS if n in DL.MODELOS_SOL)
    lam_A = np.geomspace(500.0, 55000.0, 60000)
    _fits(tmp_path / "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits", lam_A, -64)
    for T, m in zip((5700, 5800), DL.MODELOS_SOL):
        _fits(tmp_path / m, _planck_lam(lam_A * 1e-4, T) * 1e20)
    with pytest.raises(SystemExit):              # la rejilla de longitudes de onda SI tiene huella: la sintetica no vale
        PE.calcular(str(tmp_path), PE.T_SOL, sol=True)
    assert set(DL.MODELOS_SOL) <= set(DL.HUELLAS)             # apuntadas el 28/12/2026: se exigen, como las demas
    r = PE.calcular(str(tmp_path), PE.T_SOL, comprobar=False, sol=True)
    sT4 = F.SIGMA * PE.T_SOL ** 4
    exactas = np.array([F.planck_integral(a, b, PE.T_SOL) for a, b in H.BANDAS_LUZ]) / sT4
    assert np.allclose(r["fraccion_bandas_luz"], exactas, rtol=1e-3, atol=1e-5)


def _bloque(a, b, T, k, par="O2-N2", n=1001):
    nu = np.linspace(a, b, n)
    return {"par": par, "T": T, "nu": nu, "k": np.full(n, k)}


def test_cia_misma_banda_con_otros_limites():
    """4.4.0: bloques de la misma banda a otras temperaturas y con otros limites no se suman: se interpola en T entre los
    que cubren cada numero de onda."""
    bl = [_bloque(7583, 8355, 236.0, 2e-46), _bloque(7670, 8139, 246.0, 1e-46)]
    k = L.k_cia(bl, np.array([7600.0, 7900.0, 8300.0, 8355.0, 9000.0]), 241.0)
    assert np.allclose(k, [2e-46, 1.5e-46, 2e-46, 2e-46, 0.0], rtol=1e-12)
    with pytest.raises(ValueError):
        L.k_cia(bl + [_bloque(7583, 8355, 236.0, 2e-46)], np.array([7900.0]), 241.0)      # dos a la misma temperatura


def test_cia_oxigeno_en_20000():
    """4.4.0: la serie de Thalman y Volkamer (2013), hasta 20 000 cm^-1; desde ahi, la de Finkenzeller y Volkamer (2022)."""
    bl = [_bloque(15290, 16664, 233.0, 1e-46, "O2-O2", 1375), _bloque(16645, 29784, 293.0, 2e-46, "O2-O2", 13140),
          _bloque(20000, 33670, 293.0, 4e-46, "O2-O2", 13671)]
    k = L.k_cia(bl, np.array([16000.0, 16650.0, 16660.0, 19000.0, 20000.0, 25000.0, 33000.0]), 260.0)
    assert np.allclose(k, [1e-46, 1e-46, 2e-46, 2e-46, 4e-46, 4e-46, 4e-46], rtol=1e-12)
    otro = [dict(b, par="N2-N2") for b in bl[1:]]                    # sin el corte: una sola banda, no se suma
    with pytest.raises(ValueError):
        L.k_cia(otro, np.array([25000.0]), 260.0)
