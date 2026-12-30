# M3N — Modelo climático de P3N (proyecto B3N)

Modelo físico del clima de **P3N**, el planeta del proyecto de worldbuilding **B3N**, que orbita la estrella **S3N**. Calcula la temperatura en cualquier punto del planeta a lo largo del año a partir de la órbita, la geografía y la atmósfera.

Desarrollado por Carlos (Meta-Mage) y Ozan. Forma parte del ecosistema técnico de B3N:

- **M3N**: este modelo climático.
- **C3N**: el editor de mapas (app web local), en su propio repositorio.
- **H3N**: el espacio de trabajo que une los dos, en su propio repositorio.

**Versión actual: `4.10.0`** (diciembre de 2026). Versiones con [SemVer](https://semver.org/lang/es/) y fases con numeración jerárquica: la norma está en `NOMENCLATURA.md` y la historia en `CHANGELOG.md`.

El **clima oficial**, el que se exporta para H3N, es desde la 4.0.0 la climatología de 30 años con el **núcleo dinámico propio** (`clima_dinamico.py`; criterio y cifras en `CRITERIO_4.0.0_P3N.md`). Es **provisional**: no tiene nubes (Fase 5.2), corrientes (6.5) ni arrastre de ondas de gravedad (6.6). El modelo de 2 capas (fases 0–4) sigue disponible como **vista rápida** (`exportar_clima.py --dos-capas`), y es el que usan por defecto las demás herramientas. `clima_dinamico.py` enciende sobre él:
- la atmósfera de 20 capas (Fase 2.3, interruptor I10);
- el ciclo del agua (Fase 5.1, I11–I14; el I15 es un prototipo y sigue apagado);
- el **núcleo dinámico propio** (Fase 6, I16), validado en modo Tierra en la Fase 6.3 (tabla de cierre en `DISENO_FASE_6.3.md` §6.25) y aplicado a P3N en la 6.4 (`DISENO_FASE_6.4.md`). La climatología del modo Tierra se valida con `validar_i16.py`.

---

## Qué hace el modelo (en una página)

- **Rejilla** de 72 × 36 celdas (5° × 5°). Cada celda es tierra o agua y tiene una altitud. La geografía la dibuja C3N.
- **Órbita kepleriana** de P3N alrededor de S3N: excentricidad, estaciones y solsticio calculado.
- **Luz** de la estrella según la hora, el día y la latitud, atenuada por la atmósfera. El albedo del océano depende de la altura del sol.
- **Suelo** con una columna de 6 capas que conduce el calor hacia abajo; **océano** con una capa de mezcla de unos 48 m.
- **Atmósfera de dos capas** (Fase 2.2):
  - capa límite (el primer kilómetro) y troposfera;
  - efecto invernadero de dos capas;
  - calor sensible entre la superficie y el aire;
  - ajuste convectivo.
- **Transporte de calor** hacia los polos por el aire y por el océano (difusión).
- **Hielo marino** con espesor real (Fase 3): se forma, crece y se funde con energía real, y refleja más luz que el agua. La nieve en tierra es solo un diagnóstico hasta que haya precipitación.
- **Resultado principal:** temperatura del **aire a 2 m**, la de un parte meteorológico. También se guardan la de la superficie, la del aire, el hielo y el **registro hora a hora** del año (Fase 4).

Lo que **todavía no** tiene el clima exportado (ver el plan de fases): evaporación, humedad, nubes, lluvia, vientos, corrientes oceánicas y biomas. La evaporación, la humedad, la lluvia (v3.1) y los vientos (núcleo dinámico de la Fase 6) están programados y probados, pero apagados hasta validarlos.

---

## Instalación (Linux, probado en Pop!_OS)

Necesitas `git` y Python 3.12 o superior (Pop!_OS los trae).

```
git clone https://github.com/Meta-Mage/modelo_clim-tico_P3N.git M3N
cd M3N
python3 -m venv venv
source venv/bin/activate
pip install numpy scipy matplotlib pytest numba global-land-mask
```

- `numba` compila el ajuste convectivo de la v3.0 (unas 20 veces más rápido) y, desde la v3.6.0, las tendencias del núcleo dinámico. Sin él funciona igual (mismo resultado), más lento. `global-land-mask` da el mapa de la Tierra del modo Tierra.

- `venv` es un entorno virtual: una carpeta con las librerías solo de este proyecto. **Cada vez que abras una terminal nueva**, actívalo con `source venv/bin/activate` (verás `(venv)` al principio de la línea).
- Editor recomendado: **VSCodium** (`codium .` dentro de la carpeta).

### Los puentes con C3N y H3N

M3N lee el mapa activo de C3N y escribe el clima para H3N en dos carpetas compartidas:

```
~/Documentos/B3N/mapa_activo/mapa_activo_m3n.json     C3N → M3N  (geografía; C3N lo escribe al activar o guardar el mapa activo)
~/Documentos/B3N/clima_activo/clima_activo_m3n.json   M3N → H3N  (clima oficial; lo escribe python exportar_clima.py)
~/Documentos/B3N/clima_activo/clima_2capas_m3n.json   M3N → H3N  (vista rápida; python exportar_clima.py --dos-capas)
```

Si el mapa puente no existe, las herramientas avisan con un error que lo explica.

---

## Cómo usarlo

Las herramientas de esta tabla, salvo la exportación del clima oficial, usan **la misma simulación** (el modelo de 2 capas) y la guardan en caché (`outputs/cache/`).

- La primera vez con un mapa, unos parámetros o un código nuevos tarda **unos 6 minutos** en el PC de Carlos (unos 25–30 en el entorno de la IA); después, segundos.
- La caché detecta sola cualquier cambio: del mapa, de los parámetros y, desde la v2.4.1, también del **código** de la física.

| Comando | Qué da |
|---|---|
| `python analisis_global.py` | Estado de todo el planeta: medias globales, tierra y agua, perihelio y afelio, hielo marino, tabla por bandas de latitud y gráfico anual |
| `python exportar_clima.py` | Exporta para H3N el clima oficial: la climatología con el núcleo dinámico (`p3n_3.21.0`; otra, con `--carpeta RUTA`). Rechaza las de otro mapa, las exploratorias y las pruebas de sensibilidad (`DISENO_FASE_4.md` §6) |
| `python exportar_clima.py --dos-capas` | La vista rápida de H3N: el modelo de 2 capas con el mapa activo, en su propio archivo |
| `python consulta_punto.py LAT LON` | Clima de un punto a lo largo del año: aire a 2 m, superficie y hielo. Sin argumentos, pregunta las coordenadas |
| `python analisis_latitudes.py` | Tabla y gráfico por latitud |
| `python mapa_calor.py` | Mapa de la temperatura media anual, con la costa y el hielo marino |
| `python -m pytest` | Pruebas automáticas (ver más abajo) |

Los resultados se guardan en `outputs/`, que **no se sube a GitHub**.

---

## Archivos

### Núcleo actual

| Archivo | Qué hace |
|---|---|
| `parametros.py` | Parámetros físicos: estrella, planeta, órbita. **Aquí se cambian** |
| `orbita.py` | Órbita: anomalías, distancia a S3N, estaciones |
| `geometria.py` | Geometría solar: declinación, ángulo horario, ángulo cenital |
| `rejilla.py` | La rejilla de 72 × 36 celdas (fila 0 = norte) |
| `fase1_geografia.py` | Tierra y agua: albedo, inercia, luz absorbida por celda |
| `fase2_inercia_multicapa.py` | Columna de suelo de varias capas (conducción) |
| `fase2_difusion.py` | Transporte horizontal de calor (difusión) |
| `fase2b_atmosfera.py` | **Modelo actual**: atmósfera de dos capas, hielo marino y registro horario, con 16 interruptores (I1–I9 encendidos; I10–I16 apagados: N capas, ciclo del agua, vapor radiativo y núcleo dinámico) |
| `fase30_multicapa.py` | v3.0: atmósfera de N capas en coordenada sigma (infrarrojo gris de dos flujos, ajuste convectivo exacto, diagnóstico del transporte) |
| `fase31_agua.py` | v3.1: física del agua (saturación, convección húmeda de Betts-Miller, condensación, lluvia/nieve, albedo según la estrella, suelo según su agua) |
| `modo_tierra.py` | v3.0: mapa de la Tierra para el **modo Tierra** (`M3N_MODO=tierra`, ver `parametros.py`) |
| `fase2_combinado.py` | Modelo de la Fase 2 (sin atmósfera con cuerpo). Se conserva como referencia de validación |
| `cache_simulacion.py` | Caché de resultados y punto de entrada de las herramientas |
| `puente_c3n.py` | Lectura del mapa activo de C3N |
| `exportar_clima.py` | Exportación del clima para H3N (formato `m3n-clima`, ver `DISENO_FASE_4.md`) |
| `fase6_aguas_someras.py` | Fase 6.1: aguas someras en la esfera (rejilla C, filtro polar, leapfrog + RAW) y casos de Williamson et al. (1992) |
| `fase6_nucleo.py` | Fase 6.2: núcleo dinámico seco de 20 capas (Simmons y Burridge, semiimplícito, hiperdifusión, puntos de control). Aún sin conectar a la física |
| `fase6_nucleo_nb.py` | v3.6.0: las tendencias del núcleo compiladas con numba, idénticas bit a bit a las de numpy (~1,4 veces más rápido el paso completo) |
| `fase6_forzamientos.py` | Fase 6.2: estado de Jablonowski y Williamson (2006) y forzamiento de Held y Suarez (1994) |
| `fase6_trazadores.py` | Fase 6.3: transporte del vapor positivo y conservativo (forma de flujo, Courant zonal arbitrario) |
| `fase6_acoplamiento.py` | Fase 6.3: piezas del acoplamiento física–núcleo (viento de las caras a los centros y vuelta; diagnóstico del calor por rozamiento). Aún sin conectar |
| `fase6_superficie.py` | Fase 6.3: intercambio con la superficie con viento real (rugosidad del océano del ECMWF, coeficientes a la altura de la capa baja, albedo de Cox y Munk según el viento). Aún sin conectar |
| `fase6_zonal.py` | 3.21.0: medias zonales por nivel del núcleo (viento, v·p_s, temperatura, presión) por día del año durante la climatología, para el corte vertical de H3N; solo lee el núcleo, el modelo no cambia |
| `fase52_lineas.py` | Fase 5.2 (prototipo, sin conectar): cálculo línea a línea propio de la absorción de los gases con los datos de HITRAN (`DISENO_FASE_5.2.md` §7) |
| `fase52_generador_nb.py` | 4.1.0, Fase 5.2 (sin conectar): los bucles sobre líneas del generador de tablas k compilados con numba; el mismo resultado al nivel del redondeo |
| `fase52_indices.py` | 3.23.0, Fase 5.2 (sin conectar): índices de refracción del agua líquida (con la temperatura) y del hielo, de `datos/indices_refraccion_agua_hielo.npz` (decisión T17) |
| `fase52_optica_nubes.py` | 3.23.0, Fase 5.2 (sin conectar): propiedades ópticas de las gotas de las nubes por banda con Mie (decisión T18) |
| `fase52_infrarrojo.py` | 3.23.0, Fase 5.2 (sin conectar): infrarrojo por bandas: Planck por bandas, dos flujos por términos y formas de tratar el solapamiento de gases (T5, T9, T19, T20) |
| `fase52_referencia.py` | 3.23.0, Fase 5.2: columnas de prueba de P3N y cálculo línea a línea de una columna (para medir y validar) |
| `fase52_mapa.py` | 3.23.0, Fase 5.2 (sin conectar): tablas k con mapa espectral fijo, como ecCKD (decisión T9) |
| `fase52_rayleigh.py` | 3.23.0, Fase 5.2 (sin conectar): dispersión de Rayleigh gas a gas (T22) |
| `fase52_luz.py` | 3.23.0, Fase 5.2: lectores del espectro de la estrella (PHOENIX), del ozono y de la absorción por colisiones |
| `fase52_ozono.py` | 3.23.0, Fase 5.2 (sin conectar): ozono prescrito de P3N (propuesta) |
| `fase52_nubes_solape.py` | 3.23.0, Fase 5.2 (sin conectar): solapamiento de las nubes entre capas y subcolumnas McICA (T23) |
| `fase52_luz_tablas.py` | 3.24.0, Fase 5.2 (sin conectar): la luz de una columna con las tablas de la luz: gases, Rayleigh y nubes con el dos flujos (T25) |
| `fase6_capa_limite.py` | Fase 6.3: capa límite en columna (arrastre de Louis a la altura real de la capa más baja, mezcla vertical de Frierson et al. 2006 implícita, calor por rozamiento exacto y positivo). Aún sin conectar |

### Herramientas

`analisis_global.py`, `consulta_punto.py`, `analisis_latitudes.py`, `mapa_calor.py`, `exportar_clima.py`, `prueba_paso.py` (sensibilidad al paso de tiempo), `calibrar_v30.py` (v3.0: calibración de la difusión en modo Tierra y convergencia en el número de capas; se lanza con `M3N_MODO=tierra python calibrar_v30.py`), `validar_v30.py` (v3.0: validación en modo Tierra frente a observaciones, o en P3N frente a la v2.4.3; con `--v31`, la v3.1 con el ciclo del agua). `calibrar_v30.py` acepta `--d-atm`, `--d-oc` y `--v31`. `calibrar_tau_vapor.py` (v3.1, prototipo I15: calibración del infrarrojo con vapor; necesita `pip install pyrtlib`). `calibrar_columna_observada.py` (3.18.0: reproduce las calibraciones del infrarrojo con la columna de 1000 hPa y las repite con la columna media observada, 983,05 hPa de aire seco; `DISENO_FASE_6.3.md` §6.20.2; la parte de A y B necesita `pyrtlib`). `validar_fase6_1.py` (Fase 6.1: casos de Williamson; unos minutos, `--rapido` sin el estudio de convergencia). `clima_dinamico.py` (v3.10.0: simulación larga con el núcleo dinámico, I16: arranque caliente, equilibrio y climatología de N años; barra de progreso y punto de control; desde la 3.14.0 apunta la versión y la huella del código de cada tramo en `procedencia.json` y avisa si el código cambia a mitad; desde la 3.15.0, 30 años fijos de climatología (la normal de la OMM), `--anos N` (N ≥ 12) para una climatología exploratoria en su propia carpeta, comprobación de deriva a posteriori en el resumen y medias diarias del viento y la humedad de la capa baja; si la climatología ya está terminada, volver a lanzarlo solo rehace el resumen; `--tierra` para el modo Tierra, `--arranque v31` como alternativa, `--dias N` solo para probar; desde la 3.19.0, `--oceano-difusion F` y `--oceano-capa-mezcla F` con `--anos 12` para las pruebas de sensibilidad del océano de la Fase 6.4, `DISENO_FASE_6.4.md` §4.2; desde la 3.21.0 guarda también las medias zonales por nivel para el corte vertical de H3N, y `--continuar-desde CARPETA` hace una climatología nueva desde el estado final de otra ya terminada, sin repetir el equilibrio). `analizar_p3n.py` (3.19.0, Fase 6.4: análisis del clima de P3N con I16 después de `clima_dinamico.py`, sin suponer su forma: bloqueantes, todas las células, chorros, bandas de viento y máximos de lluvia, estaciones por la distancia a la estrella, orientación de Held y Hou, comparación con el modelo de 2 capas y sensibilidades; `DISENO_FASE_6.4.md` §5.1; desde la 3.22.0, los vientos y el hielo salen de los 30 años de la climatología si tiene medias zonales, también con `--sin-ano-extra`, y las sensibilidades comparan además el hielo y la amplitud estacional, con el error de cada diferencia). `validar_i16.py` (v3.12.0: validación del modo Tierra con I16 frente a la Tierra real, después de `clima_dinamico.py --tierra`; ~15 min por el año extra, que se guarda y se reutiliza; `--sin-ano-extra` solo la parte rápida; desde la 3.13.0, vientos, células de Hadley y tropopausa frente a ERA-Interim; desde la 3.14.0, el chorro de la troposfera como núcleo, los chorros de invierno y la estratosfera de verano, y el año extra se rehace si cambia el código). En `herramientas/`: `criterio_cierre_6_3.py` (aplica el criterio de cierre de la Fase 6.3, `DISENO_FASE_6.3.md` §6.22, a un `resumen.txt` y un `informe.txt`: tabla de bloqueantes, estructura e intensidades, y lo que necesita explicación), `diagnostico_tierra.py` (repite el año 1 del modo Tierra con I16 y guarda los últimos subpasos si algo se rompe) `etiquetas_canonicas.sh` (crea las etiquetas de versión canónicas, `NOMENCLATURA.md` §4.1; se suben una a una) y `referencias_era_interim.py` (3.13.0: rehace las referencias de ERA-Interim de `referencias_tierra.py` a partir de los datos de TropD; no hace falta para validar). `held_suarez.py` (Fase 6.2–6.3: prueba de Held y Suarez con el núcleo; barra de progreso y punto de control; opciones `--tau`, `--dias`, `--filas 72` para 2,5° y `--niveles m3n` para los niveles de M3N; desde la 3.20.0, `--planeta p3n` para la misma prueba con el radio, la gravedad y la rotación de P3N, `DISENO_FASE_6.4.md` §8.4) y `analizar_held_suarez.py` (su informe y sus figuras; desde la 3.20.0 compara P3N con la Tierra de la misma configuración). En `herramientas/`, desde la 3.22.0, `sorteo_composicion.py` (el sorteo de la composición del aire de P3N con la semilla y las reglas fijadas antes; ficha de composición §6) y `generar_tablas_k.py` (Fase 5.2: calcula en el PC las tablas k de cada gas desde HITRAN; `--prueba` mide el tiempo antes; se puede cortar y continuar; desde la 3.23.0, solo el infrarrojo y con mapa espectral fijo, decisión T9), y `descargar_hitran.py` (Fase 5.2: descarga una sola vez, en el PC, las líneas de HITRAN y la tabla TIPS a `~/Documentos/B3N/datos/hitran`, con `procedencia.json`; necesita `pip install hitran-api`). En `herramientas/`, desde la 3.23.0, `preparar_indices_refraccion.py` (rehace el archivo de índices de refracción desde la base de refractiveindex.info, con huellas), `generar_optica_gotas.py` (Fase 5.2: rehace la tabla de la óptica de las gotas en el infrarrojo, ~30 min), `descargar_luz.py` (Fase 5.2: descarga una vez, en el PC, el espectro de la estrella, el ozono y la absorción por colisiones a `~/Documentos/B3N/datos/luz`, con `procedencia.json`) y `medir_solapamiento.py` (Fase 5.2, T9: mide, banda a banda, el error de cada forma de tratar el solapamiento de gases frente al línea a línea en tres columnas de prueba; con las líneas de HITRAN del PC). En `herramientas/`, desde la 3.24.0, `preparar_espectro_s3n.py` (Fase 5.2: el espectro de S3N desde PHOENIX y el reparto de su luz entre las bandas, en el PC), `medir_luz.py` (Fase 5.2, T25: mide el error de las tablas de la luz frente al línea a línea, en el PC) y `generar_tablas_k.py --luz` (las tablas de las 14 bandas de la luz); desde la 3.25.0, `preparar_espectro_s3n.py --sol` (el espectro del Sol para el modo Tierra). En `herramientas/`, desde la 4.2.0, `medir_metodo_k.py` (error del método de las tablas k frente al línea a línea, con todos los gases y capa a capa para que quepa en memoria). En `herramientas/`, desde la 4.1.0, `comparar_tablas_k.py` (compara dos carpetas de tablas k, para comprobar que un cambio del código no las cambia). En `herramientas/`, desde la 3.20.0, `control_tierra_p3n.py` (aplica al modo Tierra las mismas funciones de `analizar_p3n.py` que a P3N: células, bandas de viento y viento ecuatorial en altura; `DISENO_FASE_6.3.md` §6.26).

### Pruebas

| Archivo | Qué comprueba | Tiempo |
|---|---|---|
| `test_modelo.py` | Formato de exportación, calendario y estaciones, clave de la caché (desde la 3.14.0, que la huella del código cubra todos los módulos de la física), puente con C3N, conservación de la energía del océano profundo | Segundos |
| `test_fase0.py` | La rejilla de la Fase 0 frente al modelo original de un punto | Medio minuto |
| `test_v30.py` | v3.0: conservación de la energía del infrarrojo y del ajuste convectivo, estabilidad tras el ajuste, cierre del diagnóstico de transporte, I10 apagado, valores del modo Tierra | Segundos |
| `test_v31.py` | v3.1: conservación de energía y agua (convección, condensación, simulación corta con todo encendido), saturación, espectro, suelo | Medio minuto |
| `test_fase6_1.py` | Fase 6.1: masa y energía exactas, casos 2 y 6 de Williamson, orden de convergencia, filtro polar, estabilidad de RAW | ~15 s |
| `test_fase6_2.py` | Fase 6.2: energía exacta, reposo sobre montañas, onda de Lamb, equilibrio de JW06, semiimplícito, hiperdifusión, puntos de control | ~10 s |
| `test_fase6_3.py` | Fase 6.3: transporte del vapor (positivo, conservativo, polos) | Segundos |
| `test_fase6_acoplamiento.py` | Fase 6.3: columna con p_s variable, presión de capa de SB81, caché de la convección, conversión caras–centros, calor por rozamiento | ~10 s |
| `test_fase6_superficie.py` | Fase 6.3: rugosidad del océano, coeficientes, albedo con viento (la primera vez construye una tabla, ~10–40 s) | Segundos |
| `test_vapor_y_masa.py` | 3.18.0: razón de mezcla de saturación, presión total, convección y condensación en razón de mezcla (conservan), masa de aire del modo Tierra, columna observada | Segundos |
| `test_fase6_capa_limite.py` | Fase 6.3: capa límite (Louis, Monin-Obukhov, energía, momento y vapor exactos, calor por rozamiento positivo, perfil logarítmico) | ~15 s |
| `test_fase6_i16.py` | Fase 6.3: modelo acoplado (I16): agua y energía exactas, corrector de energía, punto de control, reposo sobre montañas, criterio de equilibrio, arranque caliente, climatología (con viento y humedad), corrección de presión, procedencia, tendencia de Santer y Benjamini-Hochberg, deriva | ~2 min |
| `test_validar_i16.py` | v3.12.0: validación del modo Tierra (tablas de referencia, calendario, transporte, función de corriente, validación de prueba completa); 3.13.0: células de Hadley cada una en su lado, tropopausa interpolada y referencias de ERA-Interim frente a otras fuentes; 3.14.0: chorro de la troposfera como núcleo, chorros de cada temporada y trazabilidad | ~1–2 min |
| `test_exportar_clima.py` | 4.0.0: qué se exporta por defecto, qué puede ser el clima oficial y su incertidumbre | Segundos |
| `test_nomenclatura.py` | La norma de `NOMENCLATURA.md`: versión única, CHANGELOG ordenado, documentos y referencias, nombres antiguos, interruptores | Segundos |

Las validaciones de cada fase que exigen simular un clima completo (por ejemplo, "con todo apagado, el modelo da lo mismo que la versión anterior") están documentadas, con sus resultados, en los `DISENO_FASE*.md`.

### Documentación de diseño

Uno por fase o etapa (`NOMENCLATURA.md` §7). Además: `NOMENCLATURA.md` (la norma de nombres y versiones) y `CHANGELOG.md` (qué trae cada versión).

| Archivo | Qué contiene |
|---|---|
| `DISENO_FASE_0.md` | Fase 0: decisiones de la reescritura vectorizada |
| `DISENO_FASE_2.2.md` | Fase 2.2: atmósfera de dos capas: diseño, fuentes, calibración, validación y **valores vigentes** (§13) |
| `DISENO_FASE_2.3.md` | Fase 2.3: atmósfera de N capas: diseño, pruebas, modo Tierra, calibración, validación y revisión del código |
| `DISENO_FASE_3.md` | Fase 3: hielo marino: física, fuentes, validación |
| `DISENO_FASE_4.md` | Fase 4: exportación, formato `m3n-clima` y validación; §5, las claves de la climatología con el núcleo dinámico (3.16.0) |
| `DISENO_FASE_5.md` | Fase 5: plan del agua y las nubes (borrador de la 5.1 y división 5.1/5.2) |
| `DISENO_FASE_5.1.md` | Fase 5.1: ciclo del agua sobre las N capas: implementación y validación |
| `DISENO_FASE_5.2.md` | Fase 5.2: nubes y radiación por bandas: investigación, opciones con fuentes y decisiones (borrador) |
| `DISENO_FASE_6.md` | Fase 6: plan del núcleo dinámico propio, por etapas validadas |
| `DISENO_FASE_6.1.md` | Fase 6.1: aguas someras, validación con Williamson et al., límite de estabilidad de RAW |
| `DISENO_FASE_6.2.md` | Fase 6.2: núcleo seco: Simmons y Burridge, semiimplícito, pruebas, hiperdifusión, Held y Suarez |
| `DISENO_FASE_6.3.md` | Fase 6.3: acoplamiento con la física, equilibrio y climatología, modo Tierra, corrector de energía, validación y trazabilidad (§6) |
| `DISENO_FASE_6.4.md` | Fase 6.4: P3N con el núcleo dinámico: criterio para la 4.0.0 (§4.7), decisiones, simulación y sensibilidad al océano (§8) |
| `CRITERIO_4.0.0_P3N.md` | El criterio de la 4.0.0 aplicado a P3N, con sus cifras: aprobado por Carlos el 27/12/2026 |
| `ESTADO_M3N.md` | Estado del proyecto y siguientes pasos |
| `CLAUDE.md` | Instrucciones para Claude Code en este repositorio |

### Histórico

`temperatura.py`, `main.py`, `atmosfera.py`, `radiacion.py`, `fase0_*.py`, `fase1_altitud.py`, `fase1_mapa_mixto.py` y `fase2_inercia_estacional.py` son el **modelo original de un solo punto**, su paso a rejilla y pruebas de entonces. Se conservan porque el modelo actual reutiliza parte de sus funciones (`temperatura.py` aporta el paso de tiempo y el precálculo de la órbita) y porque sirven de referencia. **No** incluyen la geografía ni la atmósfera actuales.

---

## Plan de fases

Numeración y reglas: `NOMENCLATURA.md` §2. Qué versión trae cada cosa: `CHANGELOG.md`.

| Fase | Contenido | Estado | Versiones |
|---|---|---|---|
| 0 | Rejilla vectorizada (72 × 36) | ✅ en uso | v2.0.0 |
| 1 | Geografía real | ✅ en uso | v2.1.0 |
| 2.1 | Transporte horizontal de calor y suelo | ✅ en uso | v2.2.0 |
| 2.2 | Atmósfera de 2 capas, aire a 2 m | ✅ en uso | v2.2.1–v2.2.2 |
| 2.3 | Atmósfera de 20 capas (antigua Fase 8, adelantada) | ✅ en uso con el núcleo (I10; sin él, polos demasiado cálidos, `DISENO_FASE_2.3.md` §13 bis) | v3.0.0 |
| 3 | Hielo marino | ✅ en uso | v2.3.0 |
| 4 | Exportación `m3n-clima` y registro horario | ✅ en uso | v2.4.0–v2.4.1 |
| — | Día de 19,84 h, hora de P3N, paso de 992 s (parámetros, sin fase) | ✅ en uso | v2.4.2–v2.4.3 |
| 5.1 | Ciclo del agua | ✅ en uso con el núcleo (I11–I14); I15, prototipo apagado | v3.1.0 |
| 6.1 | Núcleo: una capa sobre la esfera | 🔧 cerrada | v3.1.0 |
| 6.2 | Núcleo seco de 20 capas | ✅ en uso | v3.1.0–v3.3.0 |
| 6.3 | Núcleo + física de M3N (I16) y validación en modo Tierra | ✅ cerrada (11/10/2026, `DISENO_FASE_6.3.md` §6.25) | v3.3.0–v3.19.0 |
| 6.4 | P3N con el núcleo (clima oficial provisional, sin nubes; decisión del 09/10/2026) | ✅ en uso (27/12/2026, `CRITERIO_4.0.0_P3N.md`) | v3.19.0–v4.0.0 |
| 5.2 | Nubes y radiación; después, recalibrar la estrella | 🟡 investigación y diseño (`DISENO_FASE_5.2.md`); prototipos del cálculo línea a línea, las tablas k y su generador, el continuo MT_CKD, el dos flujos de la luz con dispersión y Mie para las gotas | v3.21.0– |
| 6.6 | Arrastre de ondas de gravedad que conserva el momento (después de la 5.2; sustituye a la capa esponja) | ⏳ | — |
| 6.5 | Corrientes oceánicas | ⏳ | — |
| 7.1 | Clasificación del clima y biomas | ⏳ | — |
| 7.2 | Efecto del bioma en la superficie | ⏳ | — |
| 9 | Calibración final del mundo (barrido de parámetros) | ⏳ | — |

La tabla sigue el orden de trabajo acordado; los números son identificadores y no se cambian al reordenar. La Fase 8 está retirada: se absorbió en la 2.3 y, la radiación por bandas, en la 5.2.

Al terminar M3N está previsto el **barrido final de parámetros** (Fase 9: masa de la estrella, órbita, presión, emisividades) para fijar el mundo definitivo. Los valores actuales son provisionales.

## Limitaciones conocidas

Están documentadas para que nadie las tome por resultados:

- **Duración del día (v2.4.2 / v2.4.3).** `ROTACION_PERIODO` (en `parametros.py`) es el día **solar** de P3N: **19,84 h** desde la v2.4.3 (día sideral 19 h 46 min 46 s; año de 326,75 días). La **hora de P3N** es 1/24 del día (2976 s) y el registro horario y la exportación van en horas de P3N. El paso de tiempo es de **992 s** (72 por día, 3 por hora). **Prueba de sensibilidad del paso superada** (06/10/2026, PC de Carlos, mapa pizarra1: 14,451 °C con 992 s frente a 14,436 °C con 496 s; diferencia +0,015 °C de media global y 0,022 °C como máximo en una banda, con límites de 0,1 y 0,3 °C). El coeficiente de difusión de la atmósfera se escala con la rotación (D ∝ 1/Ω², Williams y Kasting 1997; factor 0,683); el del océano no. Los archivos históricos (`temperatura.py` en sus funciones de gráficas, `main.py`) siguen suponiendo 24 h y 270 días: no los usa el modelo actual.

- **(Modelo de 2 capas) La superficie sale más caliente que el aire, sobre todo en el océano** (unos 13 °C en el ecuador). Falta la evaporación: en la Tierra, la superficie pierde unos 82 W/m² evaporando agua (Wild et al. 2019). La tiene el clima oficial (Fase 5.1), no la vista rápida.
- **La presión no varía con la altitud** y el aire de la capa límite sobre las montañas se trata como si estuviera a nivel del mar en el infrarrojo y la convección. Pendiente.
- **El aire a 2 m se interpola sin tener en cuenta la estabilidad** (perfil neutro), aunque `DISENO_FASE_2.2.md` §2.7 la contemplaba. Pendiente.
- **Cada simulación en caché ocupa unos 185 MB** (`outputs/cache/`), porque guarda también el registro hora a hora. Se pueden borrar sin miedo: se recalculan cuando hagan falta.
- **Núcleo dinámico (I16), circulación** (`DISENO_FASE_6.3.md` §6.25–§6.26 y `DISENO_FASE_6.4.md` §8): sin célula polar (también en el modo Tierra); viento del oeste en la alta troposfera ecuatorial (+2 a +5 m/s en el modo Tierra, frente a −3 a +0,3 observados); vientos del oeste de superficie desplazados hacia el polo (modo Tierra ~5°; en P3N mucho más, en investigación); vórtice estratosférico varias veces más fuerte que el real (sin arrastre de ondas de gravedad, Fase 6.6). Sin nubes: ~5 K más cálido y ~25 % más lluvioso en el modo Tierra (Fase 5.2).
- **El hielo polar es muy grueso** (unos 19 m de media y hasta unos 25 m con el mapa pizarra1, 06/10/2026), porque los polos de P3N casi no tienen verano y el modelo no tiene dinámica del hielo. Ver `DISENO_FASE_3.md` §4.1.

---

## Trabajar con Git

```
git pull                               # bajar lo que haya subido el otro
git add archivo1.py archivo2.py        # añadir solo lo que has cambiado
git commit -m "Qué has cambiado"
git push
```

Mejor añadir los archivos por nombre que con `git add .`, para no subir resultados o archivos temporales por error.

Cada versión nueva: commit `M3N X.Y.Z: <resumen>`, etiqueta anotada `vX.Y.Z` y entrada en `CHANGELOG.md` (`NOMENCLATURA.md` §4–5).

---

## Contacto

- Carlos: **Meta-Mage** en GitHub.
