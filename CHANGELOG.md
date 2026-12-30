# Registro de cambios de M3N

Formato [Keep a Changelog](https://keepachangelog.com/es-ES/1.1.0/), con versiones [SemVer](https://semver.org/lang/es/). Las reglas y las correspondencias con los nombres antiguos están en `NOMENCLATURA.md`. Va de la versión más reciente a la más antigua.

En cada entrada:
- **Fase** es la del plan de trabajo (NOMENCLATURA §2).
- **Clima exportado** dice si cambia el clima que M3N exporta por defecto para H3N.
- **Pruebas** es el número de pruebas automáticas que pasan; "no consta" si no está documentado.

## [4.10.0] — 2026-12-30

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 403 (4 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar.

### Añadido
- `datos/hielo_ecrad/`: los cristales de hielo de Baum et al. 2014 (mezcla de 9 formas rugosas), del archivo de ecRad (ECMWF, Apache 2.0), con su licencia, procedencia y sha256. Forma aprobada por Carlos el 30/12/2026.
- `fase52_optica_nubes.Hielo` y `radio_efectivo_hielo_um` (Sun 2001, sin el mínimo por latitud del IFS; aprobado por Carlos el 30/12/2026).
- `herramientas/generar_optica_hielo.py` y sus tablas, `datos/optica_hielo_infrarrojo.npz` y `datos/optica_hielo_luz_grupos.npz`.
- `--juego hielo` en `medir_dispersion_luz.py`, `medir_nubes_ir.py` y `medir_dispersion_ir.py`; `herramientas/medir_forma_hielo.py`.

### Medido (sin conectar nada)
- **Las nubes de hielo cumplen** el criterio de 2 W/m² fijado antes: peor, 1,59 en la luz y 0,97 en el infrarrojo.
- La forma del cristal cambia el efecto neto bajo la nube entre −4,9 y +7,7 W/m².
- **Limitación:** los datos acaban en 60 µm de radio y la fórmula da hasta ~100. Ninguna de las cuatro extensiones probadas cumplió, así que se corta en 60 (error de hasta 37,5 W/m² con cristales de 100 µm).

## [4.9.0] — 2026-12-30

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 399 (6 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar.

### Añadido
- `fase52_infrarrojo.dos_flujos_dispersion` y `TablasInfrarrojo.flujos(retro_nube=...)`: las gotas de nube también dispersan el infrarrojo.
- `herramientas/medir_dispersion_ir.py`: mide cuánto importa esa dispersión y el error de cada forma de tratarla.
- `fase52_optica_nubes.GOTAS_TIERRA_P3N`: 100 gotas por cm³ sobre tierra en P3N, aprobado por Carlos el 30/12/2026.

### Medido (sin conectar nada)
- **La dispersión importa:** sin tratarla (como en la 4.8.0) el error llega a 6,3 W/m². Con el dos flujos con dispersión, a 1,61: cumple el criterio de 2 W/m², con tres casos de validación aparte.

## [4.8.0] — 2026-12-30

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 393 (2 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar.

### Añadido
- Nubes de agua en el infrarrojo por bandas: `TablasInfrarrojo.flujos(tau_nube=...)`. La nube absorbe y emite, sin dispersión.
- `herramientas/medir_nubes_ir.py`: las tablas del infrarrojo con nubes de agua frente a línea a línea.

### Medido (sin conectar nada)
- **Las nubes de agua en el infrarrojo cumplen el criterio** (2 W/m² y 0,15 K/día) con un valor por banda: peor, 1,00 W/m² y 0,032 K/día, con tres casos de validación aparte.

## [4.7.0] — 2026-12-30

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 391 (20 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar.

### Añadido
- La óptica de las gotas de nube en las 14 bandas de la luz: `datos/optica_gotas_luz.npz` (por banda) y `datos/optica_gotas_luz_grupos.npz` (por grupo de las tablas de la luz, cada uno en 4 partes; `fase52_optica_nubes.promedio_grupos`). Se rehacen con `generar_optica_gotas.py --luz [--grupos]`.
- `herramientas/validar_optica_gotas_luz.py` y `validar_optica_gotas_grupos.py`: comprueban esas tablas.
- `herramientas/medir_dispersion_luz.py`: la luz con Rayleigh y nubes de agua frente al mismo dos flujos línea a línea.

### Cambiado
- `fase52_mie.py`, compilado con numba: unas 85 veces más rápido, con el mismo resultado (2e-15).
- `fase52_onda_corta.columnas`: el dos flujos de todos los grupos a la vez, compilado. La luz de una columna pasa de ~200 ms a 2,7 ms (4,9 con nubes).
- `TablasLuz.flujos` admite las gotas por grupo y parte.

### Corregido
- **Índice del agua (T17) por encima de 273 K:** entre 0,667 y 2,6 µm, Hale y Querry se salta las bandas de 1,45 y 1,94 µm (absorción 3–4 veces menor). Ahí se usan solo los datos de Rowe et al. La tabla del infrarrojo no cambia.

### Medido (sin conectar nada)
- **La luz con dispersión cumple el criterio** (2 W/m² y 0,10 K/día) con cielo despejado (peor, 1,69 W/m²) y con nubes de agua (peor, 1,51), también en tres casos nuevos. Con un solo valor por banda no cumplía (hasta 15,6 W/m²).

## [4.6.0] — 2026-12-30

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 371 (11 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar. El reparto lo aprobó Carlos el 29/12/2026.

### Añadido
- `fase52_reparto_luz.py`: los 409 grupos de la luz, con cortes a medida según el gas que domina (`medir_grupos.py --luz --cortes`), y `fase52_mapa.repartir_cortes`.
- `herramientas/validar_tablas_luz.py`: las tablas de la luz terminadas frente a línea a línea.
- `medir_metodo_luz.py --solo-columnas-de`: medir solo unas columnas dadas.

### Cambiado
- `generar_tablas_k.py --luz` usa ese reparto y calcula las bandas anchas por tramos (`k_grupos_por_tramos`), para que quepan en memoria.
- `fase52_generador_nb.py`: el perfil de Voigt con dos series propias en lugar de llamar a scipy. En una banda real, el vapor va 2,6 veces más rápido; diferencia máxima, 1e-10 relativo.

### Medido (sin conectar nada)
- **Las tablas de la luz cumplen el criterio** (2 W/m² y 0,10 K/día, luz directa) en siete columnas nuevas (peor, 1,55 W/m² y 0,060 K/día) y en las diez de antes (1,57 y 0,058).

## [4.5.0] — 2026-12-29

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 360 (1 nueva).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar. El reparto lo aprobó Carlos el 29/12/2026.

### Añadido
- `fase52_mapa.REPARTO_IR` y `repartir`: 352 grupos en el infrarrojo en lugar de 256, con siete bandas repartidas de otra forma; en cuatro de ellas, también según el gas que domina.
- `columnas_comprobacion.py --segundo-juego`: otras siete columnas para comprobarlo, distintas de las usadas para elegir.

### Cambiado
- `generar_tablas_k.py` admite bandas con distinto número de grupos, guarda el reparto en cada mapa y se niega a mezclar repartos en una carpeta. Las tablas nuevas van en `tablas_k_4.5.0`.

### Medido (sin conectar nada)
- **Las tablas de 352 grupos cumplen el criterio** (2 W/m² y 0,15 K/día) en siete columnas nuevas, no usadas para elegir el reparto (peor, 1,51 W/m² y 0,092 K/día), y en las diez de antes (1,68 y 0,098). El infrarrojo tarda un 7 % más.
- Los repartos de la luz: ninguno de los previstos llega al objetivo; uno a medida de 409 grupos, sí (1,499 W/m²; solo el método). Aprobado por Carlos el 29/12/2026; sus tablas y su comprobación van aparte.

## [4.4.0] — 2026-12-29

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 359 (3 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar.

### Añadido
- `fase52_luz.bandas_cia`: une los tramos solapados de las colisiones de HITRAN (aprobado por Carlos el 28/12/2026). `k_cia` interpola en temperatura dentro de cada banda; en el O₂-O₂, desde 20 000 cm⁻¹, la serie de Finkenzeller y Volkamer (2022), como en la tabla de HITRAN.
- `herramientas/medir_metodo_luz.py`: el error del método de las tablas de la luz (T25) antes de calcularlas, con su criterio fijado antes de medir (`DISENO_FASE_5.2.md` §7).
- `herramientas/medir_grupos.py`: evalúa repartos en grupos a partir de una sola pasada línea a línea (`DISENO_FASE_5.2.md` §7).
- Las huellas de los dos modelos del Sol en `descargar_luz.py`.

### Cambiado
- `generar_tablas_k.py --luz` incluye las colisiones por defecto.

### Medido (sin cambiar nada del modelo ni de las tablas)
- **Infrarrojo, siete columnas nuevas:** el criterio NO SE CUMPLE. Seis cumplen; la del suelo más caliente (335 K) llega a 2,58 W/m² con un límite de 2. La radiación sigue sin conectar.
- **Luz:** el método de 16 grupos NO cumple su criterio (hasta 8,3 W/m² de menos en el suelo). No se han calculado sus tablas.
- **Repartos en grupos del infrarrojo:** con 352 grupos en lugar de 256 el error del método baja de 2,28 a 1,45 W/m². Aprobado por Carlos (29/12/2026); se hará en la versión siguiente.

## [4.3.0] — 2026-12-28

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 356 (7 nuevas).
- MENOR (NOMENCLATURA §3): capacidad nueva, sin conectar. Los dos cambios los aprobó Carlos el 28/12/2026.

### Añadido
- `herramientas/validar_tablas_ir.py`: las tablas del infrarrojo terminadas (2880 casillas) frente al línea a línea. Tal como se iban a usar no cumplían el criterio (hasta 4,66 W/m² al suelo); con los dos cambios de abajo, sí (1,66 como mucho). Detalle y fuentes en `DISENO_FASE_5.2.md` §7.
- `herramientas/columnas_comprobacion.py` y `medir_metodo_k.py --columnas-de`: siete columnas nuevas (cuatro del clima de P3N y tres extremas) para comprobarlo antes de conectar la radiación, con el criterio fijado antes de medir.

### Cambiado
- `fase52_infrarrojo.TablasInfrarrojo` (y `TablasLuz`, que la hereda): el vapor se interpola en línea recta en su fracción molar, no en su logaritmo (T21).
- `TablasInfrarrojo.flujos`: dos ángulos por hemisferio, Gauss-Jacobi-5 (Hogan 2023, tabla 1), en lugar del factor de difusividad 1,66 (T19). El infrarrojo tarda un 27 % más.
- `medir_solapamiento.flujos_lbl` admite un suelo a distinta temperatura que el aire.

### Corregido
- `herramientas/generar_tablas_k.py`: al reanudar, la barra contaba dos veces las casillas ya hechas. Las tablas no estaban afectadas.

## [4.2.0] — 2026-12-27

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 349 (2 nuevas).
- MENOR (NOMENCLATURA §3): herramienta nueva.

### Añadido
- `herramientas/medir_metodo_k.py`: el error del método de las tablas k (T9) y del factor de difusividad (T19) frente al línea a línea, con todos los gases. Trabaja capa a capa: `medir_solapamiento.py` necesitaba hasta 18 GB por columna.
- `DISENO_FASE_5.2.md` §7: el criterio, fijado antes de medir, y el resultado. T9 lo cumple (peor error de flujo, 1,34 W/m²). El factor 1,66 llega a 1,87 W/m² al suelo en la columna tropical y queda por revisar.

## [4.1.0] — 2026-12-27

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (todo lo de la 5.2 sigue sin conectar).
- Pruebas: 347 (14 nuevas).
- MENOR (NOMENCLATURA §3): herramienta nueva. Las tablas k no cambian, salvo redondeo.

### Añadido
- `fase52_generador_nb.py`: los bucles sobre líneas del generador de tablas k, compilados con numba. Medido en el PC de Carlos con la prueba entera: casillas en 18 min en vez de 69, y diferencia relativa máxima de 1,9·10⁻¹⁵ con la versión de numpy, que se conserva como referencia (`DISENO_FASE_5.2.md` §7).
- `herramientas/comparar_tablas_k.py`: compara dos carpetas de tablas k.

### Cambiado
- `herramientas/generar_tablas_k.py`: cada casilla guarda lo que tarda, y `--prueba` estima el total interpolando en la altura en vez de con la media de todas.

## [4.0.0] — 2026-12-27

- Fase: 6.4 (P3N con el núcleo dinámico; con esta versión se cierra).
- Clima exportado: **cambia.** El oficial pasa del modelo de 2 capas (14,45 °C de media global) a la climatología de 30 años con el núcleo dinámico (21,58 °C), con lluvia, viento, humedad y circulación. Provisional: sin nubes, corrientes ni arrastre de ondas de gravedad. Las simulaciones no cambian: es la climatología de la 3.21.0.
- Pruebas: 333 (14 nuevas).
- MAYOR (NOMENCLATURA §3): cambia el modelo que produce el clima oficial. Aprobado por Carlos el 27/12/2026 (`CRITERIO_4.0.0_P3N.md`). Necesita H3N v0.2.5.

### Añadido
- `exportar_clima.py`: `--dos-capas` (vista rápida, en `clima_2capas_m3n.json`) y `--salida RUTA`.
- Exportación: `incertidumbre` (el océano, con el texto y las cifras del criterio) y `provisional` (`DISENO_FASE_4.md` §6).
- `test_exportar_clima.py`.

### Cambiado
- `exportar_clima.py` exporta por defecto la climatología con el núcleo como clima oficial, y rechaza las que no pueden serlo (exploratorias, de sensibilidad, sin equilibrio, con deriva o de otro mapa).
- `analizar_p3n.py`: la sección C compara con el archivo de 2 capas, no con el oficial (que ya es el del núcleo).
- `NOMENCLATURA.md`: los paquetes `.sh` quedan retirados y las fases, al día. `CLAUDE.md`: modo automático.

### Corregido
- La exportación de una climatología continuada decía «45 años, no convergido»; ahora, el equilibrio heredado (15 años). Ya no lleva la ruta del PC de la climatología de origen.
- Las cifras de la incertidumbre del océano, con todas las filas y frente a la climatología oficial (`DISENO_FASE_6.4.md` §9).

### Retirado
- `exportar_clima.py --dinamico` y `--activo` (un mensaje dice qué usar).

## [3.25.1] — 2026-12-27

- Fase: 6.4 (criterio de la 4.0.0) y documentación general.
- Clima exportado: no cambia (el modelo no cambia).
- Pruebas: 319 (ninguna nueva).
- ARREGLO (NOMENCLATURA §3): solo documentación.

### Añadido
- `CRITERIO_4.0.0_P3N.md`: el criterio de `DISENO_FASE_6.4.md` §4.7 aplicado a P3N, con las cifras de la climatología de la 3.21.0. Aprobado por Carlos el 27/12/2026. El trabajo de la 4.0.0 (§4.8) está pendiente: el clima oficial sigue siendo el del modelo de 2 capas.
- `ESTADO_M3N.md`: estado del proyecto, siguientes pasos y preguntas abiertas.
- `CLAUDE.md`: instrucciones para trabajar en el repositorio con Claude Code.

### Corregido
- `README.md`: la tabla de documentación incluye `DISENO_FASE_6.4.md`, que faltaba (NOMENCLATURA §7), y los tres documentos nuevos.

## [3.25.0] — 2026-10-21

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia.
- Pruebas: 319 (1 nueva).
- MENOR (NOMENCLATURA §3): capacidad nueva (el espectro del Sol para el modo Tierra).

### Añadido
- `herramientas/descargar_luz.py`: también los modelos PHOENIX del Sol para el modo Tierra (5700 y 5800 K, log g 4,5, metalicidad solar), por la decisión de Carlos del 13/10/2026. Lo ya descargado no se repite.
- `herramientas/preparar_espectro_s3n.py --sol`: el espectro del Sol a 5772 K en `espectro_sol.npz`. Muestra las huellas de los modelos usados.

### Cambiado
- `DISENO_FASE_5.2.md` §7: lo investigado el 21/10 (la base de datos del hielo con licencia CC BY 4.0, el estado de la búsqueda del número de gotas preindustrial sobre tierra y los modelos del Sol).

## [3.24.0] — 2026-10-13

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (el modelo no cambia: todo lo nuevo está sin conectar).
- Pruebas: 318 (13 nuevas; se saltan las mismas que en la 3.23.0 si faltan sus paquetes o datos).
- MENOR (NOMENCLATURA §3): módulos y herramientas nuevos; las tablas del infrarrojo no cambian.

### Añadido
- `herramientas/preparar_espectro_s3n.py`: el espectro de S3N en el PC a partir de los modelos PHOENIX descargados (comprueba sus huellas): interpolado a la temperatura de S3N, en tramos de 1 cm⁻¹, con el reparto de su luz entre las 14 bandas de la luz y un resumen de los archivos del ozono y de las colisiones. Escribe `espectro_s3n.npz` junto a los datos.
- `herramientas/generar_tablas_k.py --luz`: las tablas k de las 14 bandas de la luz con el mapa espectral fijo (decisión técnica T25, provisional; `DISENO_FASE_5.2.md` §7):
  - agrupamiento por la altura a la que τ llega a 0,25, como ecCKD en la onda corta;
  - promedio pesado con el espectro de S3N;
  - el ozono de Serdyuchenko sumado a sus líneas, y el O₂;
  - las colisiones como seudogás «CIA», solo si se piden;
  - en la subcarpeta `luz/`, con `mapas_luz.npz` (pesos, luz de la estrella en cada grupo y en cada banda, y la sección de Rayleigh de cada grupo con el aire de P3N).
- `fase52_luz_tablas.py`: `TablasLuz`, la luz de una columna con esas tablas (gases, Rayleigh y nubes, con el dos flujos exacto de `fase52_onda_corta.columna` en cada grupo).
- `herramientas/medir_luz.py`: mide en el PC el error de las tablas de la luz frente al línea a línea (luz directa al suelo, banda a banda, tres columnas y tres alturas del sol).
- `fase52_luz.py`: `integral_acumulada`, `espectro_numero_de_onda`, `k_ozono`, `k_cia_aire` y `resumen_cia`.
- `fase52_mapa.py`: el umbral del agrupamiento (`umbral_tau`); términos que se suman a un gas o seudogases sin líneas (`k_extra`); el mapa por tramos para las bandas anchas (`trozo`); `k_grupos` con otro peso (`peso_fn`) y `k_extra`; `fracciones_estrella` y `rayleigh_grupos`.
- `fase52_infrarrojo.py`: `clave_mapa` y `agrupar_mapa` (las dos mitades de `tabla_mapa`, que da lo mismo que antes).
- `herramientas/descargar_luz.py`: las huellas de los archivos descargados el 13/10/2026 (avisa si alguno vuelve a bajar distinto).
- Pruebas nuevas: `test_fase52_luz_tablas.py` y 4 en `test_fase52_luz.py`.

### Corregido
- `fase52_generador.k_rapido`: las líneas de HITRAN sin ensanchamiento de presión (`gamma_air` = 0, sin ensanchamiento propio) daban NaN (0/0) en su centro exacto, que es un punto de la rejilla adaptada, y el NaN se extendía a todo su grupo en la tabla. Visto en el PC de Carlos el 13/10/2026 en `generar_tablas_k.py --prueba` (avisos «invalid value encountered in divide»). Ahora esas líneas son solo Doppler, como dicen sus datos. Además, el generador ya no guarda una casilla ni un mapa con valores no finitos: se para y lo dice. Lo calculado con la 3.23.0 (solo la prueba) se borra y se rehace.

### Cambiado
- `DISENO_FASE_5.2.md` §7: las decisiones de Carlos del 13/10 (ozono, espectro del Sol, hielo, gotas y nubes).
- `fase52_referencia.py`: las columnas de prueba llevan O₂ (18,88 %, el sorteado); no cambia nada del infrarrojo.
- `DISENO_FASE_5.2.md` §7: los datos de la luz descargados (huellas), T25, el error del mapa en la luz medido con líneas sintéticas y lo pendiente de la luz (colisiones, por debajo de 213 nm y espectro del Sol para el modo Tierra).

## [3.23.0] — 2026-10-13

- Fase: 5.2 (radiación por bandas y nubes).
- Clima exportado: no cambia (el modelo no cambia: todo lo nuevo está sin conectar).
- Pruebas: 305 (75 nuevas; se saltan, como en la 3.22.0, las que necesitan miepython, PythonicDISORT, hitran-api o el archivo de MT_CKD si no están).
- MENOR (NOMENCLATURA §3): módulos, datos y herramientas nuevos.

### Añadido
- `fase52_indices.py` y `datos/indices_refraccion_agua_hielo.npz` (0,8 MB, dominio público): índices de refracción del agua líquida con la temperatura (Rowe et al. 2020, de 240 a 273 K, y Hale y Querry 1973 como nodo de 298 K) y del hielo (Warren y Brandt 2008); decisión técnica T17 (`DISENO_FASE_5.2.md` §7). `herramientas/preparar_indices_refraccion.py` rehace el archivo, byte a byte, desde la base de refractiveindex.info con el commit y las huellas fijados.
- `fase52_optica_nubes.py`: propiedades ópticas de las gotas de las nubes por banda (β, ω, g) con el Mie propio y los índices de T17; promedio de banda pesado con la fuente (T18).
- `fase52_infrarrojo.py`: el infrarrojo por bandas: emisión de Planck por bandas (las colas, a la primera y la última: T20), el dos flujos de M3N para un conjunto de términos (T5; difusividad 1,66: T19), el agrupamiento fijo de números de onda y el promedio de la transmisión de ecCKD (T9), el solapamiento aleatorio con reordenación (para comparar) y `TablasInfrarrojo`, que calcula los flujos de una columna con las tablas.
- `fase52_referencia.py`: columnas de prueba de P3N («ref», «tropical» y «polar») y el cálculo línea a línea de una columna.
- `fase52_mapa.py`: las tablas k con mapa espectral fijo (decisión T9): el mapa de cada banda, el k de cada gas en cada grupo y las fracciones de Planck.
- `herramientas/medir_solapamiento.py`: mide, banda a banda y en las tres columnas, el error de cada forma de tratar el solapamiento de gases frente al línea a línea, y con `--interpolar` el de interpolar en la rejilla de las tablas; `--hilos` reparte las bandas.
- `fase52_rayleigh.py`: la dispersión de Rayleigh gas a gas (N₂, O₂, Ar, CO₂) con índices de refracción medidos y factores de King (T22); comprobada frente a Bodhaine et al. 1999 y Peck y Reeder 1972.
- `herramientas/descargar_luz.py` y `fase52_luz.py`: descarga en el PC y lectores de los datos de la luz: espectro de la estrella (PHOENIX), ozono en el ultravioleta y el visible (Serdyuchenko et al. 2014) y absorción inducida por colisiones (HITRAN2024).
- `fase52_ozono.py`: el ozono prescrito de P3N (propuesta, pendiente de Carlos): forma de la Tierra y columna de ~180 DU.
- `fase52_nubes_solape.py`: solapamiento exponencial-aleatorio de las nubes entre capas (Hogan e Illingworth 2000; longitud de decorrelación de Shonk et al. 2010) y subcolumnas McICA (Pincus et al. 2003) con el algoritmo del generador de ecRad (T23).
- `datos/optica_gotas_infrarrojo.npz` y `herramientas/generar_optica_gotas.py`: la óptica de las gotas en las 16 bandas del infrarrojo (radio efectivo de 2 a 40 µm, de 240 a 298 K); `fase52_optica_nubes.TablaGotas` la interpola.
- `fase52_optica_nubes.radio_efectivo_um`: el radio efectivo de las gotas (Martin et al. 1994 con las constantes del IFS y la corrección de Wood 2000; T24).
- `DISENO_FASE_5.2.md` §7: el diseño de las nubes, con las propuestas que decide Carlos.
- Pruebas nuevas: `test_fase52_indices.py`, `test_fase52_infrarrojo.py`, `test_medir_solapamiento.py`, `test_generar_tablas_k.py`, `test_fase52_rayleigh.py`, `test_fase52_luz.py`, `test_fase52_ozono.py`, `test_fase52_nubes_solape.py`.

### Corregido
- `analizar_p3n.py` y `herramientas/criterio_cierre_6_3.py` con una climatología continuada (`--continuar-desde`): los bloqueantes daban «resumen incompleto» porque no hay fase de equilibrio propia, y la cabecera decía «equilibrio tras 45 años: False». Ahora A3 y A5 se leen como heredados de la climatología de partida (solo se puede continuar desde un equilibrio sin deriva) y la cabecera dice de dónde continúa. Visto en el análisis de la 3.21.0 (PC de Carlos, 13/10/2026).

### Cambiado
- `herramientas/generar_tablas_k.py`: las tablas del infrarrojo se hacen con el mapa espectral fijo (T9), en dos fases (mapas de las bandas y casillas). La rejilla de la tabla cambia: temperaturas cada 15 K (13; antes 7, cada 30 K: medido, el error de interpolar baja de 0,28 a 0,05–0,13 W/m² en la banda del continuo) y la fracción del vapor en 7 valores logarítmicos de 10⁻⁶ a 6·10⁻² (T21; antes 0, 0,01 y 0,04). Solo las 16 bandas del infrarrojo: las de la luz esperan al espectro de S3N. Las tablas de la 3.22.0 no se llegaron a calcular.
- `DISENO_FASE_5.2.md` §7: T9 (medida y decisión), T15 revisada, T17 a T21.
- `FICHA_COMPOSICION_P3N.md`: el rango del metano (Loulergue et al. 2008) queda comprobado en el artículo y en sus datos; el valor sorteado no cambia.

## [3.22.0] — 2026-10-12

- Fase: 6.4 (análisis de P3N) y 5.2 (tablas k y dos flujos de la luz).
- Clima exportado: no cambia (el modelo no cambia).
- Pruebas: 230 (se saltan: una sin miepython; dos sin PythonicDISORT, las que recalculan las referencias de la luz; una sin hitran-api; y una sin el archivo de MT_CKD, que en el PC está tras volver a lanzar descargar_hitran.py).
- MENOR y no ARREGLO (NOMENCLATURA §3): el análisis gana capacidades nuevas y la 5.2, módulos y herramientas nuevos.

### Cambiado
- `analizar_p3n.py`: los vientos del núcleo (células, chorros, bandas en superficie) salen de las medias zonales por nivel de los años de la climatología (30) si la simulación las tiene (3.21.0), en vez de un solo año extra, y también con `--sin-ano-extra`; el año extra queda para el balance de radiación y el perfil vertical. El hielo marino sale de la climatología. Las secciones se renumeran: 4 hielo, 5 radiación, 6 perfil, 7 vientos.
- `analizar_p3n.py`, parte 1: la diferencia de temperatura entre la tierra y el mar, separada en lo que se debe a **dónde** está la tierra (sus latitudes) y el contraste **a la misma latitud**, con la tabla de las filas con tierra (rasgo 5 de `DISENO_FASE_6.4.md` §8.3).
- `analizar_p3n.py`, D: por cada simulación comparada, el hielo marino de cada hemisferio (máximo y mínimo), el cambio de la amplitud estacional por filas y el **error de la diferencia** por filas y global (σ/√N_eff de las dos, el del resumen), con `*` donde la diferencia supera dos veces su error. Con el mismo océano lo dice: así sirve también para comparar dos climatologías de la misma configuración.
- `DISENO_FASE_6.4.md` §8.6: el resultado de las cuatro sensibilidades del océano (PC de Carlos, 12/10/2026).

### Corregido
- `fase6_clima.registrar_procedencia`: al continuar una climatología desde otra (`--continuar-desde`), salía en la terminal un falso "AVISO: esta simulacion empezo antes de la 3.14.0"; ahora dice de qué carpeta y versión son los años anteriores (`origen.json`). El resumen ya lo decía bien.

### Añadido
- `fase52_k.py` (prototipo, sin conectar): de los coeficientes línea a línea a **tablas k** por banda (distribución k correlacionada): ordenar k dentro de la banda, cuadratura de Gauss en tramos de g (16 puntos, decisión técnica T6 provisional), tablas de varias capas con la hipótesis correlacionada y transmisión de la banda línea a línea y con la tabla (`DISENO_FASE_5.2.md` §7).
- `fase52_onda_corta.py` (prototipo, sin conectar): la luz en una capa que absorbe y dispersa (nubes, aerosoles, aire) con dos flujos delta-Eddington (Meador y Weaver 1980; Joseph et al. 1976), resuelta exacta para esas ecuaciones con un sistema de 2×2 y suelo de Lambert; decisión técnica T7 provisional (`DISENO_FASE_5.2.md` §7).
- 21 pruebas del dos flujos (`test_fase52_onda_corta.py`): ley de Beer sin dispersión; conservación de la energía (< 10⁻⁹) con distintos suelos; escalado delta; y 8 casos frente a ordenadas discretas de 32 direcciones (PythonicDISORT 1.8, tabla en la prueba): error ≤ 0,02 con el sol alto o capas finas y ≤ 0,04 con el sol bajo sobre una nube (el conocido del método).
- `fase52_onda_corta.columna`: la columna entera (varias capas) resuelta exacta para las ecuaciones de dos flujos (sistema de 2N ecuaciones, equivalente a "sumar capas"). 9 pruebas: una capa, partir una capa, 40 capas con una nube de espesor 100, y tres columnas frente a ordenadas discretas (hasta 0,034 en la transmisión y 0,013 en la absorción de una capa).
- `herramientas/descargar_hitran.py`: descarga una vez, en el PC, las líneas de HITRAN de H₂O, CO₂, O₃, N₂O, CH₄ y O₂ (0–50 000 cm⁻¹) y la tabla TIPS, con `procedencia.json`. Hecho el 12/10/2026 (390 MB, 2,53 millones de líneas; `DISENO_FASE_5.2.md` §7).
- `fase52_hitran.py` (prototipo): lector propio de las líneas de HITRAN (formato .par), sin depender de hitran-api, y los límites de las bandas (16 del infrarrojo y 14 de la luz, los de RRTMG; decisión técnica T8 provisional). 3 pruebas, una de ellas línea a línea frente al lector oficial (se salta si no está hitran-api).
- `FICHA_COMPOSICION_P3N.md`: la ficha para decidir el aire de P3N y la luz de S3N, con las respuestas de Carlos, los rangos con fuentes y el resultado del sorteo.
- `herramientas/sorteo_composicion.py`: el sorteo de la composición del aire de P3N con la semilla y las reglas fijadas antes (ficha de composición §6, aprobada por Carlos el 12/10/2026): CO₂ 174,7 ppm, CH₄ 358 ppb, N₂O 201,9 ppb, O₂ 18,88 %.
- `herramientas/descargar_hitran.py` guarda también `isotopologos.json` (masa y abundancia de cada isotopólogo).
- `fase52_mie.py` (prototipo): la teoría de Mie propia (BHMIE con arranque holgado, medido) y las propiedades medias de una población de gotas (gamma de Hansen y Travis); decisión técnica T16 provisional. 14 pruebas (`test_fase52_mie.py`): 10 casos frente a miepython (10⁻⁹), Rayleigh, paradoja de la extinción y una nube típica.
- `fase52_continuo.py` (prototipo): el continuo del vapor MT_CKD 4.3 como dato, con las fórmulas del módulo oficial de AER; reproduce su salida de referencia (5·10⁻⁵). El generador lo suma a las líneas del vapor. `descargar_hitran.py` descarga el archivo de AER fijado por su commit y comprobado por su huella. 4 pruebas (`test_fase52_continuo.py`, una se salta sin el archivo, y una en `test_fase52_generador.py`).
- `fase52_generador.py` y `herramientas/generar_tablas_k.py`: el generador de las tablas k desde HITRAN (rejilla adaptada, núcleo de Voigt y alas de Lorentz, descarte de líneas débiles con cota, pedestal del vapor; decisiones técnicas T12–T15 provisionales), con barra de avance, todos los hilos y la posibilidad de cortar y continuar; `--prueba` mide el tiempo. 15 pruebas (`test_fase52_generador.py`): frente al cálculo de referencia (transmisión < 2·10⁻⁴; tabla k < 5·10⁻⁴), la cota del descarte, una casilla con dos isotopólogos y una banda sin líneas.
- 5 pruebas de las tablas k (`test_fase52_k.py`): cuadratura; una capa, exacta salvo la cuadratura (16 puntos: error de la transmisión < 2·10⁻⁴); el cálculo línea a línea de una línea aislada frente a la fórmula exacta de Ladenburg y Reiche (acuerdo de 10⁻⁸ a 10⁻¹¹ en los regímenes débil, intermedio y fuerte); la hipótesis correlacionada exacta con una línea a dos presiones, y su límite conocido con líneas que no se corresponden.
- 6 pruebas nuevas en `test_analizar_p3n.py` (la descomposición tierra-mar, los vientos de la climatología son la media de todos los subpasos y tienen la forma de los del año extra, el hielo de la climatología, el error de la diferencia, la sección D con hielo, amplitud y error, y de dónde salen los vientos) y una comprobación más en `test_fase6_zonal.py` (sin el falso aviso).

## [3.21.0] — 2026-10-12

- Fase: 6.4 (corte vertical de la climatología y climatología continuada) y 5.2 (diseño y primer prototipo).
- Clima exportado: no cambia (el modelo no cambia: con los valores por defecto, idéntico bit a bit; la exportación con el núcleo añade la clave `zonal`).
- Pruebas: 153.

### Añadido
- `fase6_zonal.py`: en los años registrados de la climatología con el núcleo, las medias zonales por nivel y por día del año (viento zonal, v·p_s, temperatura y presión en superficie), solo leyendo el núcleo. Van en `resultado.pkl` (`zonal`) y el resumen dice si están.
- `exportar_clima.py --dinamico`: la clave nueva `zonal` de `m3n-clima` v1 (función de corriente de masa en 10¹⁰ kg/s, viento zonal, temperatura y presión en superficie por día, latitud y nivel σ), para la vista Circulación de H3N; y `climatologia.continuada_desde`.
- `clima_dinamico.py --continuar-desde CARPETA`: una climatología nueva desde el estado final de otra terminada (en equilibrio, sin deriva, misma configuración), sin repetir el arranque ni el equilibrio; `origen.json`, resumen y exportación lo dicen (`DISENO_FASE_6.4.md` §8.5).
- `DISENO_FASE_5.2.md`: investigación de la Fase 5.2 (qué arregla, opciones con fuentes, decisiones de Carlos: la radiación por bandas propia desde las líneas de HITRAN y MT_CKD como dato, aprobadas el 12/10/2026; decisiones técnicas T1–T5).
- `fase52_lineas.py` (prototipo, sin conectar): cálculo línea a línea propio (intensidad con la temperatura, anchuras de presión y Doppler, perfil de Voigt, coeficiente de absorción).
- `DISENO_FASE_6.4.md` §8.4: el resultado de Held y Suarez con la geometría de P3N (la geometría no explica el desplazamiento al polo de los vientos del oeste); §8.5: la climatología oficial se rehace con las medias zonales.
- 9 pruebas: `test_fase6_zonal.py` (4: la misma función de corriente que `validar_i16.py`, el modelo idéntico bit a bit con y sin medias zonales, la continuación y la exportación) y `test_fase52_lineas.py` (5).

### Cambiado
- `README.md` y `NOMENCLATURA.md`: la Fase 5.2, en diseño; commit de la v3.20.0 (`b410f68`); paquete 032.

## [3.20.0] — 2026-10-12

- Fase: 6.4 (resultados de la simulación de P3N e investigación de los vientos del oeste) y 6.3 (lo que la validación no miraba).
- Clima exportado: no cambia (el modelo no cambia: con los valores por defecto, idéntico bit a bit a la 3.19.0).
- Pruebas: 144.

### Añadido
- `held_suarez.py --planeta p3n`: la prueba de Held y Suarez con el radio, la gravedad y la rotación de P3N y el mismo forzamiento (`DISENO_FASE_6.4.md` §8.4); `held_suarez.constantes_planeta`. La salida dice el planeta y su geometría. `analizar_held_suarez.py` dice el planeta de cada simulación y compara P3N con la Tierra de la misma configuración. Por defecto, todo como antes.
- `herramientas/control_tierra_p3n.py`: aplica al modo Tierra las mismas funciones que `analizar_p3n.py` aplica a P3N (todas las células, la función de corriente a σ 0,8 hacia los polos, las bandas de viento de la capa baja y el viento ecuatorial a σ ~0,25).
- `DISENO_FASE_6.4.md` §8: la simulación definitiva de P3N (PC de Carlos, 11–12/10/2026: 7,85 h, equilibrio en 15 años, 30 de climatología): los bloqueantes A1–A6 se cumplen; el clima de P3N; lo que no era lo esperado; el control con el modo Tierra; y la investigación de los vientos del oeste desplazados al polo (decisión de Carlos del 12/10/2026), con cómo se leerá fijado antes.
- `DISENO_FASE_6.3.md` §6.26: sin célula polar y con viento del oeste en la alta troposfera ecuatorial también en el modo Tierra (no lo medía `validar_i16.py`); limitaciones declaradas, sin reabrir el cierre.
- 3 pruebas (`test_held_suarez_planeta.py`).

### Cambiado
- `DISENO_FASE_6.4.md`: el estado, la prueba de arranque (hecha), el "1 bar" y el relieve (decididos el 11/10, §7), el criterio §4.7 (aprobado) y el plan del §5, al día.
- `README.md`: la Fase 6.3, cerrada; la 6.4, en curso; las limitaciones de la circulación del núcleo; las herramientas nuevas.
- `NOMENCLATURA.md`: commit de la v3.19.0 (`2788ad5`, leído de GitHub) y paquete 031.

## [3.19.0] — 2026-10-11

- Fase: 6.3 (cierre) y 6.4 (diseño y herramientas).
- Clima exportado: no cambia (el oficial sigue siendo el modelo de 2 capas; con los valores por defecto, el modelo con I16 es idéntico bit a bit a la 3.18.1).
- Pruebas: 141.

### Añadido
- `herramientas/criterio_cierre_6_3.py`: aplica el criterio de cierre de la Fase 6.3 (`DISENO_FASE_6.3.md` §6.22) a un `resumen.txt` y un `informe.txt`: tabla de bloqueantes, estructura e intensidades, y lo que necesita explicación.
- **Cierre de la Fase 6.3** (`DISENO_FASE_6.3.md` §6.25, aprobado por Carlos el 11/10/2026): el criterio de §6.22 aplicado a la climatología de la 3.18.1 del modo Tierra (PC de Carlos, 9,71 h, equilibrio en 8 años). Los siete bloqueantes se cumplen; 15 de 19 criterios de estructura; cada fallo y cada intensidad fuera de 0,5–2, explicados con fuente y ligados a una limitación declarada.
- `DISENO_FASE_6.4.md`: el diseño de la Fase 6.4 (P3N con el núcleo dinámico, la 4.0.0), con las decisiones de Carlos del 11/10/2026: inclinación 1,7°, océano con valores provisionales y sensibilidad, composición del aire como la Tierra, "1 bar" de aire seco, relieve más adelante, criterio para la 4.0.0 sin resultados exigidos y vista rápida anotada como idea; y la prueba del arranque de P3N (§4.3).
- `analizar_p3n.py`: análisis del clima de P3N con I16 sin suponer su forma (todas las células, chorros, bandas de viento y máximos de lluvia; estaciones por la distancia a la estrella; bloqueantes; orientación de Held y Hou; comparación con el clima oficial de 2 capas; sensibilidades) (`DISENO_FASE_6.4.md` §5.1).
- `clima_dinamico.py --oceano-difusion F --oceano-capa-mezcla F` (con `--anos`): pruebas de sensibilidad del océano en su propia carpeta, sin poder mezclarse con otra configuración ni exportarse como el clima de H3N (`DISENO_FASE_6.4.md` §4.2). `fase6_clima.simular_clima(..., opciones_nucleo=...)`. La exportación da los factores en `climatologia.sensibilidad` y el D_oc usado.
- `validar_i16.ano_extra` acepta otro calendario de temporadas (por defecto, los meses del modo Tierra, como antes).
- 10 pruebas: `test_analizar_p3n.py` (8) y `test_sensibilidad_oceano.py` (2).

### Cambiado
- `NOMENCLATURA.md`: la Fase 6.3, cerrada; la 6.4, en curso; commits de la v3.15.0 a la v3.18.1 (leídos de GitHub); paquete 030.

## [3.18.1] — 2026-10-11

- Fase: 6.3.
- Clima exportado: no cambia (solo cambia el modelo con I16).
- Pruebas: 131.

### Corregido
- El τ fijo del infrarrojo, recalibrado con el código actual por el método de la v3.0 en la columna observada: τ₀ = 2,4450, f = 0,2326 (antes 2,452 y 0,240, que con el esquema actual daban OLR 265,9 W/m² en vez de 267). Solo con I16 y `COLUMNA_OBSERVADA_I16` (decisión de Carlos del 11/10/2026; `DISENO_FASE_6.3.md` §6.24).

### Añadido
- `DISENO_FASE_6.3.md` §6.22: el criterio escrito de cierre de la Fase 6.3 (aprobado por Carlos el 11/10/2026).
- `DISENO_FASE_6.3.md` §6.23: la climatología de la 3.17.0 (efecto de C_E: +0,8 % de precipitación y −0,04 K; cadena limpia de 9,9 h) y una vista previa del criterio.
- 1 prueba (el τ recalibrado da los flujos de Wild et al. 2019).

## [3.18.0] — 2026-10-09

- Fase: 6.3.
- Clima exportado: no cambia (el modelo de 2 capas no usa nada de esto; cambia el modelo con I16).
- Pruebas: 130.

### Cambiado
- Con I16, el vapor es **razón de mezcla** (kg por kg de aire seco) en toda la física, como el núcleo de masa seca que lo transporta: saturación m_s = ε·e_s/(p − e_s) con la presión **total** (la seca más el peso del vapor de encima, como la ec. 66 de Lauritzen et al. 2018), Betts-Miller sin las conversiones q ↔ r de Isca y con la masa seca de cada capa, condensación y evaporación. La exportación sigue dando la humedad específica (m/(1 + m)) y la relativa como e/e_s. Interruptor `VAPOR_RAZON_MEZCLA_I16` (decisión de Carlos del 09/10/2026; `DISENO_FASE_6.3.md` §6.20.1 y §6.21).
- Con I16, los espesores ópticos se normalizan con la **columna media observada** de la Tierra (983,05 hPa de aire seco; Trenberth y Smith 2005) en vez de con 1000 hPa, y el **modo Tierra** tiene esa masa de aire seco (la presión al nivel del mar se calcula con el mapa). P3N sigue con 1 bar al nivel del mar. La antigua `P0` se separa en `P_REF` (referencia de θ, 1000 hPa), `P_NIVEL_MAR` (masa) y `P_COLUMNA_OBSERVADA`. A y B del vapor radiativo (I15, prototipo) recalibrados con la columna observada. Interruptor `COLUMNA_OBSERVADA_I16` (§6.20.2 y §6.21).
- Con los dos interruptores apagados, idéntico bit a bit a la 3.17.0.

### Añadido
- `calibrar_columna_observada.py`: reproduce las calibraciones del infrarrojo con la columna de 1000 hPa y las repite con la observada.
- 7 pruebas (`test_vapor_y_masa.py`). La del punto de control con I16 compara 2 "años" (antes 3): el tercero de ese estado irreal está al borde de la inestabilidad (§6.21).

### Corregido
- `DISENO_FASE_6.3.md` §6.19 y la entrada de la 3.17.0 de este registro daban mal el error de la saturación (+1,15 %): es −1,7 % en los trópicos (§6.20.1).

## [3.17.0] — 2026-10-09

- Fase: 6.3.
- Clima exportado: no cambia (el oficial sigue siendo el modelo de 2 capas, que no usa C_E; cambia el modelo con I16).
- Pruebas: 123.

### Cambiado
- Con I16, la evaporación y la sublimación sobre el agua usan C_E con la rugosidad del vapor del ECMWF (z₀_q = 0,62 ν/u*), algo mayor que C_H (C_E/C_H ≈ 1,04 en neutro); sobre tierra, C_E = C_H exactamente. Interruptor `EVAPORACION_Z0Q_I16` (decisión de Carlos del 09/10/2026; `DISENO_FASE_6.3.md` §6.19). Con el interruptor apagado, idéntico bit a bit a la 3.16.0. Deja anticuada la climatología del modo Tierra hasta la próxima simulación limpia.

### Corregido
- La exportación escribía NaN (no válido en JSON) en la deriva de una climatología muy corta; ahora escribe `null` y nunca NaN (`allow_nan=False`).

### Añadido
- `DISENO_FASE_6.3.md` §6.19: el vapor en la presión y la P₀ del modo Tierra necesitan un diseño previo (la saturación usa la fórmula de la humedad específica con la presión seca, mientras el balance trata q como razón de mezcla: ~~+1,15 % en q_s con e = 30 hPa~~ — cifra errónea, corregida en la 3.18.0: −1,7 % en los trópicos; P₀ tiene a la vez el papel de referencia de θ y de masa de aire, y la calibración del infrarrojo depende de ella).
- 2 pruebas (C_E sobre el agua y la tierra; JSON sin NaN).

## [3.16.0] — 2026-10-09

- Fase: 6.3 (y 4: claves nuevas de `m3n-clima` v1).
- Clima exportado: no cambia (el oficial sigue siendo el modelo de 2 capas; el modelo con I16 es idéntico bit a bit).
- Pruebas: 121.

### Añadido
- `exportar_clima.py --dinamico`: exporta la climatología con el núcleo dinámico (medias de N años, lluvia, nieve, evaporación, viento y humedad de la capa baja, extremos absolutos, desviación entre años, campos anuales, climatología y unidades) en `m3n-clima` v1 con claves nuevas (`DISENO_FASE_4.md` §5). Hasta la 4.0.0 va a `clima_dinamico_m3n.json`; con `--activo`, al oficial. Comprobado que H3N v0.2.1 lo lee sin cambios.
- `clima_dinamico.py` guarda en `resultado.pkl` el nombre y la huella del mapa; la exportación rechaza otro mapa.
- `DISENO_FASE_6.3.md` §6.18: análisis con fuentes de C_E frente a C_H (ECMWF; Large y Yeager 2004), de la masa del vapor (F_ps = 0: ~3,5 hPa, 0,35 % en q_s; Trenberth y Smith; Lauritzen et al. 2018) y de la presión del modo Tierra (~1 % más de aire seco que la Tierra), pendientes del visto bueno de Carlos.
- La validación completa de prueba comprueba también la exportación.

## [3.15.0] — 2026-10-09

- Fase: 6.3.
- Clima exportado: no cambia (el modelo es idéntico bit a bit; climatología, diagnósticos y documentación).
- Pruebas: 121.

### Añadido
- Climatología de 30 años fijos (normal climatológica estándar de la OMM, WMO-No. 1203 §3); `clima_dinamico.py --anos N` (N ≥ 12, WMO-No. 1203 §5.2.3) para una climatología exploratoria en su propia carpeta, marcada en el resumen.
- Comprobación de deriva a posteriori en el resumen (`fase6_clima.deriva_climatologia`): tendencia de Santer et al. (2000) del aire a 2 m global, de cada banda y de la precipitación global, con el contraste múltiple de Benjamini y Hochberg (1995).
- Medias diarias del viento (u, v, rapidez) y la humedad (específica y relativa) de la capa baja con I16, acumuladas en la climatología (`DISENO_FASE_6.3.md` §6.17).
- Fase 6.6 (arrastre de ondas de gravedad que conserva el momento, después de la 5.2) en el plan; sustituye a la capa esponja prevista (Shaw y Shepherd 2007).
- `DISENO_FASE_6.3.md` §6.17: las decisiones del 09/10 (umbrales, estratosfera, 4.0.0 provisional tras la 6.4) y su justificación con fuentes.
- 2 pruebas (tendencia de Santer y Benjamini-Hochberg; deriva) y comprobaciones del viento y la humedad en la de la climatología.

### Cambiado
- El criterio de error de la media ya no decide cuántos años se registran; el error de cada banda se informa.
- Volver a lanzar `clima_dinamico.py` con una climatología terminada rehace el resumen sin simular.

### Corregido
- `DISENO_FASE_6.3.md` §6.16: las cifras del ruido del equilibrio salieron de años sin equilibrar (σ 0,074 K); en equilibrio, σ = 0,036 K (§6.17).
- `NOMENCLATURA.md`: commit de la v3.14.0 y paquete 025.

## [3.14.0] — 2026-10-08

- Fase: 6.3.
- Clima exportado: no cambia (el modelo es idéntico; diagnósticos, trazabilidad y documentación). La caché del modelo de 2 capas se invalida una vez porque la huella del código cubre ahora más módulos: la primera `exportar_clima.py` vuelve a simular y da el mismo clima.
- Pruebas: 119.

### Añadido
- Trazabilidad de las simulaciones largas: `procedencia.json` (versión y huella del código de cada tramo, con aviso si el código cambia a mitad), sección PROCEDENCIA en `resumen.txt` y `r["climatologia"]["procedencia"]` (`DISENO_FASE_6.3.md` §6.16).
- `cache_simulacion.MODULOS_I16`: la huella del código de una simulación con I16.
- `validar_i16.py`: chorros de invierno de cada hemisferio y estratosfera de verano; la huella del código y la procedencia en el informe. `referencias_tierra.REF_ERAI["chorros_temporada"]`, calculado con `herramientas/referencias_era_interim.py`.
- `DISENO_FASE_6.3.md` §6.16: el chorro bien medido, la lectura corregida (el desplazamiento hacia el polo de los vientos de superficie no lo explica la rejilla; hipótesis del vórtice estratosférico, Polvani y Kushner 2002) y los datos de la revisión para los pendientes (ruido del equilibrio, coste, viento sin acumular, difusión del océano, P3N sin probar con I16).
- 3 pruebas: chorro como núcleo, huella del código completa, procedencia.

### Corregido
- `validar_i16.py`: el chorro de la troposfera es un núcleo (máximo local en latitud y altura, con el viento bajando encima; Manney et al. 2011). En M3N la definición anterior medía la cola del chorro de la estratosfera en el borde de la ventana (~112 hPa). Con ERA-Interim da los mismos valores que antes.
- `validar_i16.py`: el año extra se reutiliza solo si coinciden el punto de control y la huella del código.
- `cache_simulacion.MODULOS_FISICA`: faltaban los módulos del núcleo dinámico (`fase6_*`) y los de la Fase 0 que importa `fase1_geografia.py`, y `fase1_mapa_mixto.py`.
- `DISENO_FASE_6.3.md`: el título ya no dice "BORRADOR v1"; §6.15, notas de corrección en el chorro y en "no afecta a la superficie".
- `NOMENCLATURA.md` y `README.md`: la 6.3 abarca hasta la v3.14.0 (la v3.12.1 no tiene fase); commit de la v3.13.1; paquete 024; espesor del hielo con pizarra1.
- `fase30_multicapa.py`: el comentario de `GRADIENTE_CRITICO` (con I12 el ajuste seco usa g/c_p).

## [3.13.1] — 2026-10-08

- Fase: 6.3.
- Clima exportado: no cambia (solo documentación).
- Pruebas: 116.

### Cambiado
- `DISENO_FASE_6.3.md` §6.15 completado con el informe de la 3.13.0: células de Hadley, chorros, vientos de la capa baja y tropopausa frente a ERA-Interim, y su lectura.
- `NOMENCLATURA.md`: commits de la v2.4.1–v2.4.3 y de la v3.13.0.

### Corregido
- §6.15: la alta atmósfera no tenía "causa desconocida": es la limitación declarada de la radiación gris y sin ozono (`DISENO_FASE_2.3.md` §12), con una corrección a lo que allí se esperaba (en los trópicos la estratosfera sale más caliente, no más fría).

## [3.13.0] — 2026-10-08

- Fase: 6.3.
- Clima exportado: no cambia (el modelo es idéntico; solo diagnósticos, referencias y documentación).
- Pruebas: 116.

### Añadido
- Referencias de ERA-Interim 1979–2016 (Dee et al. 2011, vía TropD) en `referencias_tierra.py`: células de Hadley, chorros, vientos de la capa baja, viento zonal por filas y tropopausa por bandas, medidas con las mismas funciones que M3N y en su rejilla. Transporte de energía a través del ecuador (Donohoe et al. 2013).
- `herramientas/referencias_era_interim.py`: el programa que calcula esas referencias, con la huella de cada archivo.
- `validar_i16.py`: tropopausa interpolada entre niveles y punto más frío; chorro de la estratosfera aparte; transporte a través del ecuador.
- `DISENO_FASE_6.3.md` §6.15: resultado de la validación en el PC de Carlos y su lectura.
- 3 pruebas en `test_validar_i16.py`.

### Corregido
- `validar_i16.py`: cada célula de Hadley se busca en su lado (en diciembre–febrero, la "del sur" era la célula de Ferrel del norte); el chorro de la troposfera ya no es el nivel más alto del modelo.
- Los 18 avisos "Mean of empty slice" de las pruebas (`nieve_permanente_posible` con menos de 12 días), con el mismo resultado.
- `NOMENCLATURA.md`: commits de todas las etiquetas; la `v2.0` nunca se etiquetó; la `v2.2` está en c67729d; las etiquetas se suben una a una (también en `herramientas/etiquetas_canonicas.sh`).

## [3.12.1] — 2026-10-08

- Fase: ninguna (nomenclatura).
- Clima exportado: no cambia (el modelo es idéntico).
- Pruebas: 113.

### Añadido
- `NOMENCLATURA.md`: la norma de fases (numeración jerárquica sin letras), versiones (SemVer), etiquetas, commits, paquetes, interruptores y documentos, con todas las correspondencias.
- `CHANGELOG.md` (este archivo), con toda la historia.
- `test_nomenclatura.py`: comprueba que el repositorio cumple la norma.
- `herramientas/etiquetas_canonicas.sh`: crea las etiquetas canónicas como alias de las antiguas.
- `herramientas/diagnostico_tierra.py`: el diagnóstico del 07/10, antes suelto en Descargas.

### Cambiado
- Documentos de diseño renombrados a `DISENO_FASE_<id>.md` (tabla en NOMENCLATURA §7), con las referencias actualizadas en todo el repositorio.
- Fases: 2b → 2.2; la antigua 8 (atmósfera de N capas) → 2.3; 5a → 5.1; 5b → 5.2; 6b → 6.5; 7 y 7b → 7.1 y 7.2; el barrido final → 9.
- Versiones citadas en documentos y comentarios con su número canónico (v3.1-pre12 → v3.10.0, etc.).
- `VERSION` sin la "v" (formato SemVer); README actualizado (plan de fases, documentos, herramientas y pruebas).

### Corregido
- La cabecera de `fase2b_atmosfera.py` hablaba de "diez interruptores"; son dieciséis.
- El factor de rotación de D aparecía como 0,684 en tres sitios; el valor es 0,683 (0,68294).

## [3.12.0] — 2026-10-08 (antes: v3.1-pre16)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 106.

### Añadido
- `validar_i16.py`: validación del modo Tierra con I16 frente a la Tierra real (temperatura CRU 1961–1990, precipitación GPCP, radiación CERES, transporte de Trenberth y Caron, hielo NSIDC, vientos y células de Hadley del modelo).
- `referencias_tierra.py`: los valores observados, cada uno con su fuente.
- `DISENO_FASE_6.3.md` §6.14: primera climatología del modo Tierra (equilibrio en el año 30, 30 años).

### Cambiado
- La versión de las cabeceras de `clima_dinamico.py` sale de una sola constante.
- Documentación: las decisiones de Carlos que constaban como abiertas (estrella hasta las nubes; rejilla de 5° por ahora) y el README al día.

## [3.11.0] — 2026-10-07 (antes: v3.1-pre15)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 101.

### Añadido
- Corrector global de energía de la dinámica (como CAM; Lauritzen y Williamson 2019), `CORRECTOR_ENERGIA_I16`. Medido en modo Tierra: la dinámica perdía −1,31 ± 0,29 W/m² en equilibrio (§6.13).

## [3.10.2] — 2026-10-07 (antes: v3.1-pre14)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 100.

### Corregido
- Inestabilidad en la meseta antártica durante la noche polar. La corrección de presión de la hiperdifusión pasa a ser una interpolación vertical sin extrapolar, con peso ≤ 0,5 (§6.12). Sustituye a la 3.10.1.

## [3.10.1] — 2026-10-07 (antes: v3.1-pre13)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 100.

### Corregido
- Inestabilidad junto a los escalones de la Antártida: corrección de presión limitada a media capa (§6.11).

## [3.10.0] — 2026-10-07 (antes: v3.1-pre12)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 99.

### Añadido
- Equilibrio (`fase6_equilibrio.py`), arranque caliente y climatología de N años (`fase6_clima.py`).
- `clima_dinamico.py`: la cadena completa, con barra de progreso y punto de control (§6.10).

## [3.9.0] — 2026-10-07 (antes: v3.1-pre11)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 95.

### Añadido
- Modelo acoplado física–núcleo: interruptor I16 `nucleo_dinamico`, apagado (§6.9).

## [3.8.0] — 2026-10-07 (antes: v3.1-pre10)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 91.

### Añadido
- Opciones del núcleo (calor de rozamiento, corrección de presión).
- `fase6_superficie.py`: rugosidad del océano del ECMWF y albedo de Cox-Munk con viento local, sin conectar (§6.8).

## [3.7.0] — 2026-10-07 (antes: v3.1-pre9)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 85.

### Añadido
- Columna con presión en superficie variable y presión de capa de Simmons y Burridge.
- `fase6_acoplamiento.py`.

### Corregido
- Caché de la geometría de la convección (§6.7).

## [3.6.0] — 2026-10-07 (antes: v3.1-pre8)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 79.

### Añadido
- Núcleo compilado con numba (`fase6_nucleo_nb.py`): idéntico bit a bit y 1,4 veces más rápido (§6.6).

## [3.5.0] — 2026-10-07 (antes: v3.1-pre7)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 76.

### Añadido
- Capa límite en columna (`fase6_capa_limite.py`: arrastre de Louis y mezcla de Frierson), sin conectar.
- Perfil del coste del núcleo (§6.5–6.6).

## [3.4.0] — 2026-10-06/07 (antes: v3.1-pre6)

- Fase: 6.3.
- Clima exportado: no cambia.
- Pruebas: 69.

### Añadido
- `held_suarez.py --niveles m3n`. Con los niveles de M3N no hace falta capa esponja (§6.4).
- Decisiones §1.1–1.8 de la 6.3, con sus fuentes (§6).

## [3.3.0] — 2026-10-06 (antes: v3.1-pre5)

- Fase: 6.2 (cierre) y 6.3 (inicio).
- Clima exportado: no cambia.
- Pruebas: 69.

### Añadido
- Cierre de la 6.2: Held y Suarez a 5° y 2,5°.
- Borrador de la 6.3 y transporte del vapor positivo y conservativo (`fase6_trazadores.py`).
- ⚠️ El reparto exacto entre las versiones 3.1.0, 3.2.0 y 3.3.0 no consta entrega a entrega en los documentos. Se comprueba con `git show --stat v3.1.0 v3.2.0 v3.3.0`.

## [3.2.0] — 2026-10-05/06 (antes: v3.1-pre4)

- Fase: 6.2.
- Clima exportado: no cambia.
- Pruebas: no consta.

### Añadido
- `held_suarez.py --filas 72`, para la prueba a 2,5° (DISENO_FASE_6.2 §10).

## [3.1.0] — 2026-10-05 (antes: v3.1-pre3; incluye los borradores v3.0-pre2, v3.1-pre1 y v3.1-pre2, nunca etiquetados)

- Fase: 2.3 (revisión), 5.1, 6.1 y 6.2 (inicio).
- Clima exportado: **sí**, por la corrección de la capa de mezcla del océano: medía 43,3 m sin querer desde la v2.4.3 y ahora ~48,7 m fijos (DISENO_FASE_2.3 §14). ⚠️ Según los documentos, la corrección entró con la revisión del 05/10 (borrador v3.0-pre2), incluida aquí.
- Pruebas: no consta.

### Añadido
- Ciclo del agua (I11–I14) y prototipo de vapor radiativo (I15), apagados (DISENO_FASE_5.1).
- Fase 6.1 (aguas someras, Williamson et al. 1992) y núcleo seco de la 6.2.

### Corregido
- Revisión del código de la 3.0.0 (DISENO_FASE_2.3 §14): la capa de mezcla, la huella de la caché, la escritura atómica y diagnósticos.

## [3.0.0] — 2026-10-05 (antes: v3.0-pre1)

- Fase: 2.3 (antes "Fase 8", adelantada).
- Clima exportado: no cambia (I10 apagado).
- Pruebas: no consta.

### Añadido
- Atmósfera de N capas en sigma (I10), modo Tierra, `calibrar_v30.py` y `validar_v30.py` (DISENO_FASE_2.3).

## [2.4.3] — 2026-10-04

- Fase: ninguna (parámetros del mundo).
- Clima exportado: **sí**.

### Cambiado
- Día solar de 19,84 h (Carlos y Ozan); hora de P3N = 1/24 del día; paso de 992 s; D de la atmósfera escalado con la rotación (factor 0,683).

## [2.4.2] — 2026-10-04

- Fase: ninguna.
- Clima exportado: no cambia (la duración del día se generaliza sin cambiar su valor).

### Cambiado
- Sin "24 h" escondidas en el código; borrador del diseño del agua (DISENO_FASE_5).

## [2.4.1] — 2026-10-03

- Fase: 4.

### Corregido
- Revisión general: hitos del año, codificación, agua a 0 m, huella del código en la caché, océano profundo y salto del hielo (DISENO_FASE_4, DISENO_FASE_3 §2.3).

## [2.4.0] — 2026-10-03 (sin etiqueta propia: incluida en la v2.4.1)

- Fase: 4.

### Añadido
- Exportación `m3n-clima` v1 y registro horario (DISENO_FASE_4).

## [2.3.0] — 2026-10-02 (antes: v2.3)

- Fase: 3.
- Clima exportado: **sí** (15,30 °C con hielo).

### Añadido
- Hielo marino termodinámico (I9) (DISENO_FASE_3).

## [2.2.2] — 2026-10-02 (antes: v2.2c; sin etiqueta propia, incluida en la v2.3)

- Fase: 2.2.
- Clima exportado: **sí**.

### Corregido
- Auditoría:
  - umbral convectivo de 40,5 K;
  - albedo del océano según el sol (I8);
  - D_atm 2,4 y D_oc 0,12;
  - masa de S3N 0,874 (DISENO_FASE_2.2 §12).

## [2.2.1] — 2026-10-02 (antes: v2.2b)

- Fase: 2.2.
- Clima exportado: **sí**.

### Añadido
- Atmósfera de 2 capas, calor sensible, convección y aire a 2 m (I1–I7) (DISENO_FASE_2.2).

## [2.2.0] — (antes: v2.2; etiqueta en c67729d: el commit a0b5059 más el arreglo del solsticio)

- Fase: 2.1.

### Añadido
- Transporte horizontal de calor (difusión) y columna de suelo.

## [2.1.0] — (antes: v2.1)

- Fase: 1.

### Añadido
- Geografía real del mapa de C3N.

## [2.0.0] — 2026-09-20 (antes: v2.0; nunca se etiquetó)

- Fase: 0.

### Añadido
- Reescritura vectorizada en una rejilla de 72 × 36 a partir del modelo original de un punto (DISENO_FASE_0).
