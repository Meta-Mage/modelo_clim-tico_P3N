# ¿Pasa M3N a la 4.0.0? El criterio §4.7 aplicado a P3N

**Para Carlos · 12/10/2026, puesto al día el 21/10 y el 27/12/2026 · Fase 6.4 de M3N**
**Estado: APROBADO por Carlos el 27/12/2026.** Ya están todos los resultados (análisis de la climatología de la 3.21.0 en tu PC el 13/10, con los bloqueantes de la 3.23.0). **Cifras comprobadas el 27/12/2026** contra tu `informe.txt` de la 3.21.0 (`outputs/analisis_p3n_3.21.0/informe.txt`, del 13/10 a las 16:25): todas coinciden. Al comprobarlas apareció un matiz que el borrador no recogía (la capa de mezcla también mueve el hielo del sur, apartado D), y ya está añadido.

## Qué se decide

Si el clima que M3N exporta como **oficial** para H3N pasa a ser el del **núcleo dinámico** (con lluvia, viento y humedad) en lugar del modelo de 2 capas. Es provisional hasta tener nubes (Fase 5.2; decisión del 09/10). El modelo de 2 capas sigue disponible.

El criterio lo aprobaste el 11/10, **antes** de ver los resultados (`DISENO_FASE_6.4.md` §4.7). P3N no tiene observaciones, así que no se exige ninguna forma concreta del clima. Se exige:
- **A:** que el modelo funcione igual de bien que en el modo Tierra;
- **B:** que lo que sale se entienda;
- **C:** que la comparación con los climas anteriores esté explicada;
- **D:** que la sensibilidad al océano quede escrita como incertidumbre.

Al final, **lo apruebas tú**.

---

## A. Bloqueantes (los mismos de la 6.3)

| | Qué se exige | 3.19.0 (11–12/10) | 3.21.0 (13/10; bloqueantes con la 3.23.0) |
|---|---|---|---|
| A1 | Toda la climatología con un solo código | ✅ | ✅ (los 30 años con la 3.21.0; el estado de partida, de la 3.19.0, con la física idéntica bit a bit) |
| A2 | Sin inestabilidades, cadena completa | ✅ 30 de 30 años | ✅ |
| A3 | Equilibrio | ✅ en 15 años | ✅ heredado (parte del final de la 3.19.0, en equilibrio) |
| A4 | Energía y agua cerradas cada año | ✅ 4,5·10⁻⁸ y 3,2·10⁻¹³ kg/m² | ✅ |
| A5 | Error numérico de la dinámica controlado | ✅ −0,047 W/m², sin tendencia | ✅ sin tendencia |
| A6 | Sin deriva en 30 años | ✅ −0,0002 ± 0,0011 K/año | ✅; y las dos climatologías seguidas coinciden: diferencia global −0,01 ± 0,01 K ✅ |
| A7 | Análisis y exportación sin errores | ✅ análisis, exportación y lectura en H3N | ✅ análisis (`informe.txt`), exportación (114,8 MB) y lectura en H3N (vista Circulación) |

**Resultado de A: los siete bloqueantes se cumplen.** (Los de la 3.21.0 dieron «resumen incompleto» la primera vez por un fallo del programa de análisis con las climatologías continuadas, no del clima: se corrigió en la 3.23.0 y, con ella, salieron todos en verde.)

---

## B. ¿Se entiende lo que sale?

### Lo que se entiende (con su explicación)

| Rasgo | Valor | Por qué |
|---|---|---|
| Luz que llega | 349,2 W/m² | Coincide con la fórmula orbital (349,25) |
| Temperatura media | 21,6 °C (N 21,1; S 22,1); 3.21.0: 21,58 °C ✅ | Sin nubes (5.2) y con la estrella calibrada para el modelo de 2 capas: más cálido, como se esperaba |
| Polos mucho más templados que con 2 capas | +23 a +38 K | El viento transporta calor hacia los polos, que es lo que aporta el núcleo (igual que en el modo Tierra) |
| Agua en el aire | 44 kg/m² | La del modo Tierra escalada por el calor extra (Clausius-Clapeyron) |
| Estaciones | periastro 1,3 K más cálido que el apoastro, en los dos hemisferios a la vez | Con 1,7° de inclinación manda la distancia a S3N |
| Banda de lluvias | en el ecuador (7,3 mm/día); secos a ±22,5°; máximos a ±42,5° | Estructura de tipo terrestre |
| Transporte de calor hacia los polos (total) | 2,8 PW | El de la Tierra escalado por el área de P3N (~3,0) |
| Células de Hadley | bordes a ±28° | Held y Hou orientaban a ±30–31°; 2–4° más estrechas, en el sentido de girar más rápido |
| Tropopausa tropical demasiado cálida | −46,5 °C | Radiación gris, sin ozono: lo arregla la 5.2 |

### Lo que no era lo esperado, y en qué queda

| # | Rasgo | Estado |
|---|---|---|
| 1 | Sin célula polar (dos células por hemisferio) | **Es del código:** el modo Tierra tampoco la forma. Limitación declarada (rejilla, filtro polar u ondas de gravedad; 6.6) |
| 2 | Vientos del oeste en superficie desplazados hacia el polo (máximo a 82,5° N y 72,5° S) | **Investigado (decisión «A»):** con Held y Suarez, la geometría de P3N solo los mueve 0,5–2°. La causa está en la física, y el sospechoso principal es el vórtice estratosférico. Limitación declarada, ligada a la 6.6 y la 5.2 |
| 3 | Vórtice estratosférico muy fuerte (~90 m/s, todo el año) | Limitación declarada: sin arrastre de ondas de gravedad (6.6) y con radiación gris (5.2) |
| 4 | Viento del oeste en la alta troposfera ecuatorial | **Es del código:** el modo Tierra ya lo tiene (+2 a +5 m/s); en P3N es mayor. Causa abierta, limitación declarada |
| 5 | Tierra más cálida que el mar en la media | **Medido (3.21.0):** de los +3,80 K de diferencia, **2,07 K se deben a dónde está la tierra** (sus latitudes en pizarra1) y **1,73 K son de verdad a la misma latitud** ✅. Explicación probable, **hipótesis no medida**: sin nubes, la tierra recibe toda la luz y, con el suelo más seco que el mar, se enfría menos evaporando. Se revisa con nubes (5.2). Queda como rasgo **entendido en su mayor parte, con una hipótesis declarada** |

---

## C. Comparación con los climas anteriores

Medias anuales del aire a 2 m por bandas de latitud (°C). La v3.1 y la v2.4.3 son de `validar_v30.py --v31` (PC de Carlos, 13/10/2026, 04:13; 60 años, mapa pizarra1). Las del núcleo son las filas de `analizar_p3n.py` (3.19.0) promediadas por área en las mismas bandas.

| Banda | 2 capas (v2.4.3, oficial hoy) | v3.1 (capas + ciclo del agua, atmósfera difusiva) | Núcleo (3.19.0) |
|---|---|---|---|
| 90°–60° N | −24,7 | **+7,9** | −4,2 |
| 60°–30° N | 10,1 | 18,5 | 17,5 |
| 30°–10° N | 26,9 | 24,9 | 29,6 |
| 10° N–10° S | 31,1 | 26,6 | 32,1 |
| 10°–30° S | 25,7 | 24,9 | 29,7 |
| 30°–60° S | 10,2 | 18,9 | 17,9 |
| 60°–90° S | −23,5 | **+9,5** | 1,6 |
| **Global** | **14,45** | **20,77** | **21,57** (3.21.0: 21,58 ✅) |
| Hielo marino (millones de km², máx. y mín.) | N 5,8–5,9 · S 10,1–11,0 | **ninguno** | 3.21.0, 30 años: N 4,88 y 4,13 · S 3,98 y 2,82 ✅ (la 3.19.0 con el mismo método: N 4,88 y 4,33 · S 4,12 y 3,00) |
| Transporte de calor de la atmósfera (máx., N / S) | — | 3,6 / 3,4 PW | 2,44 / 2,23 PW ✅ (total 2,81 / 2,72) |
| Precipitación global · agua precipitable | — | 3,50 mm/día · 42,9 kg/m² | 3,484 mm/día ✅ · 44,0 kg/m² |
| Tropopausa tropical | — | 11,4 km | ~15,8 km |

**Lectura:**
1. **Casi todo el calentamiento respecto al clima oficial (+6,3 de los +7,1 K) llega ya con la v3.1,** sin núcleo. Viene de la atmósfera por capas con su ciclo del agua y su vapor, y **sin nubes**. El núcleo solo añade +0,8 K a la media global. La causa más probable es la falta de nubes: la v3.1 refleja solo el 14 % de la luz (49,5 de 349 W/m²), frente a un ~29 % en la Tierra (Loeb et al. 2018 ⚠️). Es una hipótesis, no una medida: se comprobará cuando haya nubes (Fase 5.2). Lo que sí está medido es que **el núcleo dinámico no es la causa** del calentamiento global.
2. **Lo que cambia el núcleo es el reparto.**
   - La atmósfera difusiva de la v3.1 lleva demasiado calor a los polos (3,5 PW): polos a +8 y +9,5 °C de media, **sin nada de hielo marino**, y el ecuador enfriado a 26,6 °C. El contraste ecuador–polo queda en solo ~17–19 K.
   - Con el núcleo, el transporte lo hacen los vientos y los remolinos que salen del propio cálculo (2,4 PW). El ecuador queda a 32 °C, los polos a −4 y +2 °C, hay hielo marino y el contraste ecuador–polo es de ~30–36 K.
   - El modelo de 2 capas está en el otro extremo: ~55 K de contraste.
   - El núcleo queda entre los dos. Es además el único de los tres cuyo transporte no depende de un coeficiente de difusión calibrado en la Tierra: se validó en el modo Tierra (6.3).
3. **El agua apenas cambia** (precipitación −0,6 %, agua precipitable +2,6 %): en conjunto, el ciclo del agua es casi igual en la v3.1 y con el núcleo (su reparto por latitudes se verá en la sección de lluvias del informe).
4. **La tropopausa** sube de ~11 a ~16 km en los trópicos con el núcleo. Las dos versiones tienen radiación gris, así que la cifra no es fiable hasta la 5.2 (limitación declarada).

**Conclusión para C:** las diferencias grandes con los climas anteriores están explicadas. La de la media global (+7 K) ya está en la v3.1, sin núcleo: lo más probable es que venga de la falta de nubes (por comprobar en la 5.2). La del reparto entre el ecuador y los polos es el paso de un transporte difusivo calibrado en la Tierra a uno calculado con la dinámica, que es justo lo que pretendía la Fase 6.

---

## D. Incertidumbre por el océano

Hasta la Fase 6.5, M3N no tiene corrientes: el océano lleva calor con una «difusión» de valor supuesto (terrestre) y una capa de mezcla de profundidad supuesta. Se ha medido cuánto cambia el clima con cada valor a la mitad y al doble (`DISENO_FASE_6.4.md` §8.6):

| | Global | Entre 50° S y 50° N | Al polo de ~60° | Estaciones y hielo (3.22.0) |
|---|---|---|---|---|
| Capa de mezcla (×0,5 y ×2) | −0,04 / −0,00 K | dentro del ruido | dentro del ruido (≤ 0,4 K) | **amplitud estacional +0,71 K (×0,5) y −0,42 K (×2)** ✅: más capa, estaciones más suaves, como se espera. **También mueve el hielo del sur:** máximo 5,01 (×0,5) y 3,72 (×2) frente a 3,98 millones de km² ✅ |
| Difusión del océano (×0,5 y ×2) | −0,5 / +0,6 K | menos de 0,8 K | **de varios K a más de 10 K** | **con ×2 desaparece el hielo del sur; con ×0,5 el máximo del sur sube a 8,01 millones de km²** ✅ |

**Así quedaría escrito en la 4.0.0:** «Entre 50° S y 50° N, el clima de P3N depende poco de los valores del océano (menos de 1 K). Al polo de 60°, la incertidumbre es de varios grados, hasta más de 10 K, y **el hielo marino del sur es muy incierto: según el océano, va de no existir a el doble**, hasta que M3N tenga corrientes (Fase 6.5). La capa de mezcla cambia la amplitud de las estaciones en menos de 1 K.»

Comprobaciones:
- ✅ la **capa de mezcla** y las estaciones: menos de 1 K (arriba);
- ⏳ **abierta, no bloqueante:** si la **asimetría** entre los polos se debe al hielo (la hipótesis del albedo). Que el hielo del sur dependa tanto de la difusión del océano encaja con esa hipótesis, pero no la demuestra. Se propone escribirla como pregunta abierta de la 6.5.

---

## Lo que falta antes de decidir

1. ✅ La climatología de la 3.21.0: los siete bloqueantes, y coincide con la de la 3.19.0 dentro del ruido.
2. ✅ La comparación con la v3.1 (13/10, apartado C).
3. ✅ Tierra frente a mar a la misma latitud (rasgo 5): medido, con una hipótesis declarada.
4. ✅ La sección D: amplitud estacional e hielo de las sensibilidades.
5. ✅ Las cifras, comprobadas con tu `informe.txt` (27/12/2026). **Ya no falta nada técnico: queda tu decisión.**

**Valoración de la IA (no es la decisión):** con lo que hay, los cuatro apartados del criterio se cumplen. A, sin excepciones; B, con cuatro limitaciones declaradas (1–4, ligadas a la 5.2 y la 6.6) y una hipótesis (5); C, explicada; D, escrita. Lo que más pesa al decidir no es técnico: **la 4.0.0 cambia el clima que ves en H3N** (de 14,5 °C a ~21,6 °C de media, polos mucho más templados y menos hielo), y ese clima seguirá siendo provisional hasta las nubes.

## Lo que implica aprobar la 4.0.0 (`DISENO_FASE_6.4.md` §4.8)

- **En M3N:**
  - `exportar_clima.py` exporta por defecto el clima del núcleo como oficial;
  - la exportación lleva la incertidumbre del océano;
  - el modelo de 2 capas sigue disponible.
- **En H3N:** el selector de clima cambia, porque «oficial» y «núcleo» pasan a ser lo mismo. El oficial trae ya lluvia, viento, humedad y la vista Circulación.
- **Lo que sigue siendo provisional:** sin nubes (5.2), sin corrientes (6.5), sin ondas de gravedad (6.6), pizarra1 sin relieve. Las estaciones y la estrella se recalibran después de la 5.2.
- **Al cambiar el mapa en C3N:** un clima nuevo del núcleo son ~6,5–8 h, una noche (idea anotada: una «vista rápida» con 2 capas mientras tanto).

**Decisión de Carlos (27/12/2026, 10:39): APROBADA.** Literal: «sí, acepto tu recomendación para aprobar la 4.0.0». Siguiente paso: el trabajo de la 4.0.0 (§4.8 de `DISENO_FASE_6.4.md`), con Claude Code.
