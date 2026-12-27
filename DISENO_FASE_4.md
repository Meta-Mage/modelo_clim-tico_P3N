# M3N — Fase 4: exportación de datos estructurados

> **Nomenclatura (08/10/2026, M3N 3.12.1):** este documento se llamaba `DISENO_FASE4.md`. Fases y versiones van con la numeración normalizada; la correspondencia con los nombres anteriores está en `NOMENCLATURA.md` y `CHANGELOG.md`.

**Estado:** implementado en `exportar_clima.py` y en el registro horario de `fase2b_atmosfera.py`.
**Fecha:** 03/10/2026 · **Versión:** `v2.4` (correcciones en la `v2.4.1`: hitos del año en el día correcto, codificación de valores extremos, altitud 0 en las celdas de agua, huella documentada)

---

## 0. Resumen

La Fase 4 es el **punto donde M3N empieza a hablar con C3N y H3N**. Hasta ahora el puente iba en un solo sentido: C3N escribía el mapa activo y M3N lo leía. Ahora M3N escribe su clima en un archivo que cualquier herramienta puede leer sin saber nada de Python ni de la física:

```
~/Documentos/B3N/mapa_activo/mapa_activo_m3n.json    C3N → M3N   (geografía)
~/Documentos/B3N/clima_activo/clima_activo_m3n.json  M3N → H3N   (clima)
```

Uso:

```
python exportar_clima.py
```

Simula el mapa activo de C3N, o lo recupera de la caché si ya estaba simulado, y escribe el archivo. Con la rejilla actual ocupa del orden de 40–60 MB.

---

## 1. Decisiones (Carlos, 03/10/2026)

| Decisión | Detalle |
|---|---|
| Solo JSON | Un único archivo `.json`. Las series grandes van **comprimidas dentro** (si no, los datos horarios pesarían cientos de MB) |
| Sin calendario | El tiempo se expresa como "día N / 270". Los hitos del año (perihelio, afelio, solsticios y equinoccios) van en el archivo |
| Día de 24 horas | `ROTACION_PERIODO = 86400` s. La hora de referencia es la del **meridiano 0** |
| Datos horarios en todas las celdas | Aire a 2 m y superficie, cada hora de los 270 días |
| Rejilla | 72 × 36 (5°) por ahora |

---

## 2. Registro horario (cambio en el modelo)

En el año final, el que se registra, `simular_fase2b` guarda además del resumen diario el valor **instantáneo** a cada hora en punto (hora del meridiano 0), en todas las celdas:

- `horario_aire2m`: aire a 2 m, °C, forma (270 × 24, 36, 72);
- `horario_superficie`: la temperatura real de la superficie (suelo, agua o la del hielo donde lo hay), °C.

**Detalles:**
- "Instantáneo a la hora en punto" es el criterio de las observaciones meteorológicas sinópticas: el valor en ese momento, no la media de la hora.
- El registro horario no cambia la física ni ningún otro resultado.
- Necesita que el paso de tiempo divida una hora exacta (900 s sí). Si no, los campos horarios valen `None` y la exportación avisa.
- **Caché:** la clave pasó de `simular_fase2b_v1` a `simular_fase2b_v2` en la v2.4, porque las simulaciones guardadas antes no tienen el registro horario. En la v2.4.1 pasa a `v3` e incluye además la huella del código fuente de la física. La primera simulación tras actualizar es completa (unos 20 minutos).

---

## 3. Formato `m3n-clima`, versión 1

```jsonc
{
  "formato": "m3n-clima",
  "version_formato": 1,
  "generado": "2026-10-03T19:30:00",
  "m3n":   { "version": "v2.4", "interruptores": { "...": true } },
  "mapa":  { "nombre": "prueba1", "huella": "3f2a…" },      // huella de la geografía simulada
  "rejilla": { "filas": 36, "columnas": 72, "latitudes": [...], "longitudes": [...] },
  "tiempo": {
    "dias": 270, "horas_por_dia": 24, "duracion_dia_s": 86400, "duracion_año_dias": 270.11,
    "referencia_hora": "meridiano 0 (hora solar local = hora + longitud/15)",
    "fechas_clave": [ { "nombre": "Perihelio", "dia": 255 }, … ]   // dia: índice 0..269
  },
  "astronomia": {                  // a la hora 12 del meridiano 0 de cada día
    "declinacion_solar_grados": [...270], "flujo_toa_W_m2": [...270], "distancia_S3N_UA": [...270]
  },
  "parametros": { "masa_S3N_soles": 0.874, … },
  "simulacion": { "anos_hasta_convergencia": 22, "saltos": 0, "balance_energia": 1.7e-5, "paso_tiempo_s": 900 },
  "celdas": { "tipo": ["agua", …], "altitud_m": [...], "nieve_permanente_posible": [...] },  // 2592, fila a fila
  "diario":  { "aire2m_min": SERIE, "aire2m_media": SERIE, "aire2m_max": SERIE,
               "superficie_min": SERIE, "superficie_media": SERIE, "superficie_max": SERIE,
               "hielo_espesor_m": SERIE },                       // forma [270, 36, 72]
  "horario": { "aire2m": SERIE, "superficie": SERIE }            // forma [6480, 36, 72]
}
```

**SERIE** (las series grandes):

```json
{ "codificacion": "int16-centesimas-zlib-base64", "forma": [270, 36, 72], "datos": "<base64>" }
```

Para leerla:
1. Descodificar el base64.
2. Descomprimir con zlib.
3. Leer enteros de 16 bits (little-endian), en orden C: el último índice es la columna.
4. Dividir entre 100. El resultado está en °C, o en metros en el caso del hielo.

El valor −32768 significa "sin dato". La precisión es de 0,01 °C, más que suficiente para el modelo. El lector de referencia en Python es `leer_serie()`, dentro de `exportar_clima.py`.

**Índices:**
- Fila 0 = la más al norte (87,5° N); columna 0 = 177,5° O. Es la misma rejilla de M3N y el mismo orden que C3N.
- Día `d` = 0…269, es decir, el día d+1.
- Hora `k = d·24 + h`, a las h:00 del meridiano 0. La hora solar local de una celda es `h + longitud/15`, y la longitud subsolar es `−(h − 12)·15`.

**Huella del mapa:** identifica la geografía exacta simulada. H3N la compara con la del mapa activo **actual** para saber si el clima está al día. Receta (`huella_mapa()` en `exportar_clima.py`):
1. SHA-256 de los bytes del tipo de celda (36 × 72, enteros de 8 bits, orden C),
2. seguidos de los bytes de la altitud en metros redondeada a 3 decimales (36 × 72, float64 little-endian, orden C),
3. los 16 primeros caracteres hexadecimales del resultado.

La altitud es la que lee `puente_c3n.py`, es decir, con las celdas de agua a 0 m (v2.4.1).

**Momentos del registro:**
- El **registro horario** toma el valor a las h:00 en punto (antes del paso que empieza a esa hora): de 00:00 a 23:00.
- El **registro diario** (mín., media, máx.) se calcula con los valores al final de cada paso: de 00:15 a 24:00.

La diferencia, un paso de 15 minutos, es despreciable, pero se documenta.

**Fin del año:** el año de P3N dura 270,11 días: 270 días completos más 11 pasos de 15 minutos (2 h 45 min). Esos pasos se simulan, pero no se registran como un día 271. Al empezar el año siguiente, el ángulo horario vuelve a la hora 0 del meridiano 0, así que cada año "repite" unas 2,75 horas. Es un efecto despreciable de la discretización en días enteros.

**Versión del formato:** si en el futuro se añaden variables (precipitación en la Fase 5, biomas en la Fase 7), se añaden claves nuevas sin cambiar las existentes y la versión sigue igual. Si cambia algo que ya existía, sube la versión, y los lectores rechazan las versiones que no conocen.

---

## 4. Validación

| Prueba | Criterio | Resultado |
|---|---|---|
| El registro horario no cambia el resto | Resultados diarios idénticos a la v2.3 con el mismo mapa | ✅ Diferencia 0,0 en mínima, media y máxima del aire, suelo y hielo (mapa `prueba1`, 22 años en los dos casos) |
| Ida y vuelta del formato | `leer_serie(serie(x))` = x con error ≤ 0,005 | ✅ Error máximo 0,005 (el redondeo a centésimas) |
| Coherencia hora/día | La media de las 24 horas ≈ la media diaria registrada | ✅ Diferencia media 0,001 °C, máxima 0,07 °C (24 muestras frente a 96 pasos) |
| Ciclo diario | En tierra, la máxima horaria cae por la tarde en hora solar local | ✅ Mediana a las 15,8 h solares locales (entre 15,5 y 16,2 h), como en la Tierra, donde suele darse entre las 14 y las 16 h |
| Tamaño | Manejable | 49,4 MB con la rejilla actual |
| Hitos del año (v2.4.1) | Cada hito cae en el registro del día que lo contiene | ✅ Solsticio de verano en el día 138 (índice 137) y equinoccio de otoño en el 208 (índice 207); en la v2.4 salían un día tarde. Los otros cuatro no cambian |
| Exportación completa (v2.4.1) | Con todas las correcciones, el clima sigue siendo el mismo | ✅ Mapa `prueba1`: aire a 2 m medio 15,29 °C (15,30 en la v2.4), océano helado 8,75–9,1 %, convergencia en 25 años; huella del mapa `2a6fe3e0cef76ac6` (cambia respecto a la v2.4 porque el agua tiene ahora altitud 0) |

## 5. Claves nuevas de la climatología con el núcleo dinámico (M3N 3.16.0, 09/10/2026)

`python exportar_clima.py --dinamico` exporta la climatología de `clima_dinamico.py` (Fase 6.3, I16) con **el mismo formato** (`m3n-clima`, versión 1). Las claves de siempre tienen el mismo significado, pero ahora son **medias de N años** (30, la normal de la OMM). Las nuevas **solo se añaden**, como prevé la regla de versiones del §3, así que la versión del formato no cambia. **Comprobado:** H3N v0.2.1 lee el archivo nuevo sin cambios (`clima.cargar`, `resumen`, `dia`, `celda`).

*(Hasta la 4.0.0; desde ella, §6.)* **Mientras no sea el clima oficial** (la 4.0.0, con la Fase 6.4; decisión de Carlos del 09/10/2026), se escribe en `~/Documentos/B3N/clima_activo/clima_dinamico_m3n.json`, no en el oficial (`clima_activo_m3n.json`). Con `--activo` se escribe en el oficial. **Desde H3N v0.2.2** (con M3N 3.17.0), H3N muestra este archivo como segunda fuente, marcada como provisional, con vistas de precipitación, viento y humedad. La 3.17.0 garantiza además que el JSON no lleva NaN (`null` en su lugar). La exportación **rechaza** una climatología hecha con otro mapa: `resultado.pkl` guarda desde la 3.16.0 la huella del mapa con el que se simuló.

| Bloque | Clave | Forma | Unidad |
|---|---|---|---|
| `diario` | `precipitacion_mm_dia`, `nieve_mm_dia`, `evaporacion_mm_dia` | [días, 36, 72] | mm/día (kg/m² por día terrestre de 86 400 s; la nieve, en agua) |
| `diario` | `viento_u_baja_m_s`, `viento_v_baja_m_s` | [días, 36, 72] | m/s (u hacia el este, v hacia el norte), capa más baja (~200 m) |
| `diario` | `viento_rapidez_baja_m_s` | [días, 36, 72] | m/s (media de \|v\|) |
| `diario` | `humedad_especifica_baja_g_kg`, `humedad_relativa_baja_pct` | [días, 36, 72] | g/kg; % respecto al agua líquida |
| `extremos` | `aire2m_min_absoluta`, `aire2m_max_absoluta`, `superficie_min_absoluta`, `superficie_max_absoluta`, `viento_rapidez_baja_max_m_s` | [días, 36, 72] | °C; m/s. Por día del año, el mínimo de los mínimos o el máximo de los máximos de los N años |
| `variabilidad` | `aire2m_media_desviacion_entre_anos` | [días, 36, 72] | °C (desviación típica entre años, n − 1) |
| `variabilidad` | `precipitacion_desviacion_entre_anos_mm_dia` | [36, 72] | mm/día (de la media anual) |
| `anual` | `precipitacion_mm_dia`, `evaporacion_mm_dia`, `agua_precipitable_kg_m2`, `nieve_suelo_cm_agua` | [36, 72] | mm/día; kg/m²; cm de agua (= kg/m² / 10, porque la nieve llega a 1000 kg/m² y en kg/m² pasaría del rango de las centésimas) |
| `climatologia` | años promediados y objetivo, si es exploratoria, error máximo de la media, deriva, equilibrio, procedencia; desde la 3.19.0, `sensibilidad` (los factores del océano de una prueba de sensibilidad, `DISENO_FASE_6.4.md` §4.2; 1 y 1 = el modelo tal cual) | — | — |
| `unidades` | la unidad de cada clave de serie | — | — |

Además, en `simulacion` van `nivel_modelo` (núcleo dinámico, 20 capas, ciclo del agua, sin nubes) y en `parametros` los D que se usan de verdad: la atmósfera no difunde (D_atmosfera = null) y el océano sí (D de la Fase 2.3, hasta la 6.5; en una prueba de sensibilidad, multiplicado por su factor). Desde la 3.19.0, una prueba de sensibilidad del océano no se puede exportar con `--activo`.

**Rango:** todas las series siguen en centésimas en int16 (|x| ≤ 327,67). Un valor fuera de rango **no se recorta**: la exportación para con un error. En un clima real no pasa con estas unidades. En las simulaciones de prueba de un día, que son irreales y muy calientes, sí puede pasar, y la prueba automática escala sus campos de agua.

**Validación (3.16.0, entorno de la IA):** con una climatología de prueba del modo Tierra:
- las series se leen con `leer_serie` igual que los valores redondeados a la centésima (aire a 2 m, viento, extremos);
- las claves obligatorias están todas;
- la exportación rechaza otro mapa;
- H3N v0.2.1 la carga y sirve el resumen, los días y las celdas (con las claves nuevas en `dia` y `celda`).

---

## 6. El clima oficial es el del núcleo (M3N 4.0.0, 27/12/2026)

Decisión de Carlos del 27/12/2026 (`CRITERIO_4.0.0_P3N.md`). El formato sigue siendo `m3n-clima` versión 1: solo se añaden claves.

| Orden | Qué escribe | Dónde (`~/Documentos/B3N/clima_activo/`) |
|---|---|---|
| `python exportar_clima.py` | **Clima oficial:** la climatología de `outputs/clima_dinamico/p3n_3.21.0` (constante `CLIMATOLOGIA_OFICIAL`) | `clima_activo_m3n.json` |
| `… --carpeta RUTA` | Oficial, desde otra climatología | `clima_activo_m3n.json` |
| `… --dos-capas` | **Vista rápida:** el modelo de 2 capas | `clima_2capas_m3n.json` |
| `… --salida RUTA` | Lo mismo, en otro archivo | RUTA |

**Qué no puede ser oficial** (`motivos_no_oficial`): una prueba de sensibilidad, una climatología exploratoria (menos de 30 años), sin equilibrio, con deriva o sin comprobarla, o de otro mapa. En esos casos el archivo anterior no se toca. El modelo de 2 capas tampoco se puede escribir en el oficial. `--dinamico` y `--activo` se retiran: si se usan, un mensaje lo explica.

**Claves nuevas y cambiadas en el clima con el núcleo:**
- `incertidumbre.oceano`: el texto aprobado (criterio, apartado D) y sus cifras. `orientativa` es `true` si el clima es de otro mapa que el de la medida (pizarra1).
- `provisional`: la lista de lo que falta (nubes, corrientes, ondas de gravedad y, si el mapa no tiene, relieve).
- `climatologia.equilibrio`: en una climatología continuada es el **heredado** de la de origen (15 años, convergido, `heredado: true`). Antes salían los 45 años simulados y `convergido: false`, porque la continuada no lo vuelve a buscar. Lo mismo en `simulacion.anos_hasta_convergencia`.
- `climatologia.continuada_desde.carpeta`: solo el nombre, no la ruta del PC.
- `simulacion.nivel_modelo`: también en la vista rápida, que dice que no es el clima oficial.
