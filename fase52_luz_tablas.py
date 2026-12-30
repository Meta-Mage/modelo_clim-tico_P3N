# fase52_luz_tablas.py -- Fase 5.2 (BORRADOR, 13/10/2026; DISENO_FASE_5.2.md §7, T25): LA LUZ DE UNA COLUMNA con las
# tablas de la luz (herramientas/generar_tablas_k.py --luz). No se usa todavia en el modelo.
#
# En cada banda de la luz y cada grupo del mapa (fase52_mapa):
#   - gases: espesor optico = suma de los gases (u k), igual que en el infrarrojo (fase52_infrarrojo.TablasInfrarrojo);
#   - aire: dispersion de Rayleigh, seccion del grupo (media pesada con la luz de S3N, en mapas_luz.npz) por la columna
#     de aire de la capa (omega = 1, g = 0);
#   - nubes (opcional): espesor, omega y g de cada capa y banda (o tambien de cada grupo y parte), ya dentro de la nube (la cobertura parcial se trata
#     fuera, con subcolumnas: fase52_nubes_solape);
#   - se juntan como se juntan las mezclas: tau = tau_gas + tau_ray + tau_nube; omega = (tau_ray + omega_n tau_nube) /
#     tau; g = omega_n g_n tau_nube / (tau_ray + omega_n tau_nube);
#   - la columna con los dos flujos de fase52_onda_corta.columnas (exacto para las ecuaciones de dos flujos, con
#     escalado delta; 4.7.0: compilado, todos los grupos a la vez; antes, columna() grupo a grupo).
# El resultado de cada grupo pesa su fraccion de la luz de la estrella (fraccion de la banda por fraccion del grupo en
# la banda). Las 14 bandas cubren casi toda la luz de S3N; lo poco que queda fuera (< 0,2 µm y > 12,2 µm, medido en
# preparar_espectro_s3n) se reparte en proporcion (los pesos se normalizan a 1) para que la energia que llega sea la
# de S3N. Los flujos salen normalizados por la luz que llega arriba (mu0 S0).

import numpy as np

import fase52_infrarrojo as F
import fase52_onda_corta as OC


class TablasLuz(F.TablasInfrarrojo):
    """Las tablas de la luz (carpeta luz/ de generar_tablas_k.py --luz). Hereda de TablasInfrarrojo la lectura y la
    interpolacion de k (k, espesores)."""

    def __init__(self, carpeta, gases=None, interpolacion="log"):
        import os
        m = np.load(os.path.join(carpeta, "mapas_luz.npz"))
        self.bandas = [tuple(b) for b in m["bandas"]]
        self.pesos = m["pesos"]                                   # (bandas, grupos): anchura
        self.fraccion_estrella = m["fraccion_estrella"]           # (bandas, grupos): luz de la banda en cada grupo
        self.fraccion_banda = m["fraccion_banda"]                 # (bandas,): luz de la estrella en cada banda
        self.rayleigh = m["rayleigh_cm2"]                         # (bandas, grupos)
        w = self.fraccion_banda[:, None] * self.fraccion_estrella
        self.cubierta = float(w.sum())
        self.peso_luz = w / w.sum()                               # (bandas, grupos), suma 1
        self._cargar_tablas(carpeta, gases, interpolacion)

    def opticas(self, p_hPa, T, u, vmr_h2o, n_aire, nubes=None, rayleigh=True):
        """(tau, omega, g), cada uno (bandas, grupos, capas). nubes: None o (tau, omega, g), cada uno (bandas, capas),
        (bandas, grupos, capas) o (bandas, grupos, partes, capas): con partes (fase52_optica_nubes.promedio_grupos), la
        salida lleva grupos * partes en lugar de grupos, y cada parte tiene la misma luz y el gas de su grupo."""
        tg = self.espesores(p_hPa, T, u, vmr_h2o)
        tg = np.broadcast_to(tg, (len(self.bandas), self.pesos.shape[1], len(np.atleast_1d(p_hPa)))) \
            if np.ndim(tg) else np.zeros((len(self.bandas), self.pesos.shape[1], len(np.atleast_1d(p_hPa))))
        tr = self.rayleigh[:, :, None] * np.asarray(n_aire, dtype=float)[None, None, :] if rayleigh else 0.0 * tg
        if nubes is None:
            tc = wc = gc = np.zeros((len(self.bandas), 1, tg.shape[2]))
        else:
            nubes = [np.asarray(x, dtype=float) for x in nubes]
            if nubes[0].ndim == 4:
                n_sub = nubes[0].shape[2]
                tg, tr = np.repeat(tg, n_sub, axis=1), np.repeat(tr, n_sub, axis=1)
                nubes = [x.reshape(tg.shape) for x in nubes]
            tc, wc, gc = (x[:, None, :] if x.ndim == 2 else x for x in nubes)
        tau = tg + tr + tc
        disp = tr + wc * tc
        omega = np.where(tau > 0, disp / np.maximum(tau, 1e-300), 0.0)
        g = np.where(disp > 0, wc * gc * tc / np.maximum(disp, 1e-300), 0.0)
        return tau, omega, g

    def flujos(self, p_hPa, T, u, vmr_h2o, n_aire, mu0, albedo_suelo, nubes=None, rayleigh=True, delta=True):
        """La luz de la columna (capas de arriba abajo), normalizada por la que llega arriba: dict con
        R (reflejada al espacio), A_capas (absorbida en cada capa), A_suelo, abajo_suelo (directa + difusa que llega al
        suelo), directa_suelo, y arriba / abajo (difusa + directa) en los seminiveles. albedo_suelo: un numero o uno
        por banda."""
        tau, omega, g = self.opticas(p_hPa, T, u, vmr_h2o, n_aire, nubes, rayleigh)
        alb = np.broadcast_to(np.asarray(albedo_suelo, dtype=float), (len(self.bandas),))
        n = tau.shape[2]
        n_sub = tau.shape[1] // self.peso_luz.shape[1]                   # partes de cada grupo (1 sin ellas)
        w = np.repeat(self.peso_luz / n_sub, n_sub, axis=1).ravel()
        s = w > 0
        plano = [x.reshape(-1, n)[s] for x in (tau, omega, g)]
        arriba, difusa, directa, suelo_dir = OC.columnas(*plano, mu0, np.repeat(alb, tau.shape[1])[s], w[s], delta)
        abajo = difusa + directa
        neto = abajo - arriba
        return {"R": arriba[0], "A_capas": neto[:-1] - neto[1:], "A_suelo": neto[-1], "abajo_suelo": abajo[-1],
                "directa_suelo": suelo_dir, "arriba": arriba, "abajo": abajo}
