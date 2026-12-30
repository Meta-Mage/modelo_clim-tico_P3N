# Estado de M3N y siguientes pasos

**Puesto al día: 30/12/2026** (con la 4.10.0). **El siguiente paso exacto está al principio del §5.** Leer junto con `CLAUDE.md`.
Si algo de aquí contradice a un `DISENO_FASE_*.md` o al código, mandan ellos.
**Convención:** ✅ comprobado (con dónde); ⚠️ sin comprobar; 🔶 propuesta de la IA pendiente de Carlos.

## 1. Versiones (M3N, comprobada el 30/12/2026; H3N y C3N, el 27/12)

| Repo | Carpeta | Versión | Cómo se comprobó |
|---|---|---|---|
| M3N | `~/Documentos/B3N/github/M3N` | **4.10.0** | Pruebas pasadas en el PC con Claude Code (30/12) |
| H3N | `~/Documentos/B3N/github/H3N` | **v0.2.5** | Probada en Firefox con los climas reales (27/12) |
| C3N | `~/Documentos/B3N/github/C3N` | v0.9.5 ⚠️ | El último dato es del 11/10; no se miró el 27/12 |

- La 3.24.0 **no tiene commit ni etiqueta propios**: los paquetes 037 (3.24.0) y 038 (3.25.0) se aplicaron seguidos
  el 27/12 y se guardaron en un solo commit, como ya pasó con la 2.4.0.
- El repositorio de M3N en GitHub (`Meta-Mage/modelo_clim-tico_P3N`, con «clim-tico») es **público**; C3N y H3N son
  privados. Que M3N sea público es una **pregunta abierta para Carlos** (los briefings antiguos lo llaman «privado»).
- Paquetes `.sh` entregados del 12/10 al 21/10: 031 (3.20.0), 032 (3.21.0), 033 (H3N v0.2.3), 034 (H3N v0.2.4),
  035 (3.21.1: **nunca se aplicó**, lo sustituyó otro 035 que dio la 3.22.0; el número se repitió por error),
  036 (3.23.0), 037 (3.24.0) y 038 (3.25.0). **Desde el 27/12 ya no hay paquetes**: se trabaja en el repositorio.

## 2. Qué hace el modelo hoy

- **Vista rápida** (`clima_2capas_m3n.json`): el modelo de 2 capas, mapa pizarra1, 14,45 °C.
- **Clima oficial desde la 4.0.0** (`clima_activo_m3n.json`, 114,8 MB): el del núcleo dinámico (I16), la climatología de la 3.21.0 (30 años, continuada desde la de la 3.19.0),
  **21,58 °C**. Análisis: `outputs/analisis_p3n_3.21.0/informe.txt` (13/10, 16:25).
- **P3N** (DISENO_FASE_6.4.md §2): día de 19,84 h (71 424 s), año de 326,75 días de P3N, e = 0,046, inclinación 1,7°
  (las estaciones las manda la distancia a S3N, en los dos hemisferios a la vez), 1 bar de aire seco, S3N 0,874 M☉,
  5420 K. Rejilla de 5° (72×36). pizarra1 sin relieve.
- **Aire de P3N** (sorteado y aprobado el 12/10, `FICHA_COMPOSICION_P3N.md`): CO₂ 174,7 ppm, CH₄ 358 ppb,
  N₂O 201,9 ppb, O₂ 18,88 %.

## 3. Fases

| Fase | Contenido | Estado |
|---|---|---|
| 6.3 | Acoplamiento física–núcleo (I16) + validación Tierra | ✅ cerrada (11/10) |
| 6.4 | P3N con el núcleo → **4.0.0** (clima oficial provisional, sin nubes) | ✅ cerrada (27/12): la 4.0.0 (§4) |
| 5.2 | Nubes y radiación por bandas; después, recalibrar la estrella | 🟡 piezas hechas y probadas, sin conectar (§5) |
| 6.6 | Arrastre de ondas de gravedad | ⏳ después de la 5.2 |
| 6.5 | Corrientes oceánicas | ⏳ |
| 7.1 / 7.2 | Clima y bioma de cada celda; su efecto en la superficie | ⏳ |
| 9 | Barrido final de parámetros | ⏳ |

Orden acordado: 6.4 (4.0.0, hecha) → **5.2 (la siguiente)** → recalibrar S3N (5.0.0) → 6.6 → 6.5 → 7.1/7.2 → 9.

## 4. La 4.0.0 (hecha el 27/12/2026)

- Criterio aprobado por Carlos el 27/12/2026 (`CRITERIO_4.0.0_P3N.md`). Qué cambió: `DISENO_FASE_6.4.md` §9 y
  `DISENO_FASE_4.md` §6.
- El clima oficial anterior (2 capas, 05/10) está copiado en `~/Documentos/B3N/clima_activo/copias/`.
  `clima_dinamico_m3n.json` (13/10) ya no lo lee nadie: Carlos puede borrarlo.
- **Con un mapa nuevo:** `clima_dinamico.py --carpeta …` (varias horas) y `exportar_clima.py --carpeta …`; mientras
  tanto, `exportar_clima.py --dos-capas` (minutos).
- **Lo que sigue siendo provisional** y debe decirse: sin nubes (5.2), sin corrientes (6.5), sin ondas de gravedad
  (6.6), pizarra1 sin relieve; P3N sale ~7 K más cálido que lo buscado, y se corrige en la 5.2 recalibrando S3N.

## 5. Fase 5.2 (radiación por bandas y nubes)

**EL SIGUIENTE PASO: las nubes dentro del modelo** (3).

1. ✅ **Decidido por Carlos (30/12):** 100 gotas por cm³ sobre tierra en P3N; sensibilidad con 80 y 130 (`DISENO_FASE_5.2.md` §7).
2. ✅ **Hecho (4.10.0, 30/12):** la óptica del hielo, **CUMPLE** (peor, 1,59 W/m² en la luz y 0,97 en el infrarrojo). Cristal y
   tamaño aprobados por Carlos. Ya no hace falta descargar los 26,5 GB. Detalle justo debajo.
3. Las nubes dentro del modelo: agua de nube, fracción y nubes convectivas (ya decididas el 13/10).
4. ✅ Las nubes de agua en el **infrarrojo** (4.8.0–4.9.0, 30/12) **CUMPLEN** con un valor por banda y con dispersión (peor,
   1,61 W/m²). Sin la dispersión el error llegaba a 6,3: hay que usar siempre `retro_nube`.
5. ✅ **Hecho (4.7.0, 30/12):** la óptica de las gotas en la luz; la luz con Rayleigh y nubes de agua **CUMPLE** (peor, 1,69 W/m²
   despejado y 1,51 con nubes; límite, 2); la luz de una columna, de ~200 ms a 2,7 ms (4,9 con nubes). El infrarrojo sigue
   en 14 ms.
6. Conectar la radiación al modelo, **solo si Carlos lo aprueba**; validar en modo Tierra con el criterio fijado antes.
7. Recalibrar S3N y simular P3N (5.0.0). Tener en cuenta que los errores van siempre hacia el mismo lado: el infrarrojo que
   sale al espacio se queda corto en 0,3–1,6 W/m², y la luz directa que llega al suelo, en 0,2–1,6 W/m².

### El hielo (4.10.0)

**Aprobado por Carlos el 30/12/2026:**
- ✅ **La forma del cristal: la mezcla de 9 formas muy rugosas** (Baum et al. 2014 ⚠️), del archivo de 128 KB de ecRad (commit
  `9b938af`, Apache 2.0). Por qué: de las tres comparadas es la única hecha a partir de medidas de campañas en nubes reales
  (las otras son columnas hexagonales idealizadas, rugosa y lisa, de la parametrización de Fu), y es rugosa.
  Cubre de 0,2 a 99 µm y radios de 5 a 60 µm. Límite: son cristales de la Tierra.
- ✅ **El tamaño del cristal: Sun 2001 ⚠️** (constantes leídas en ecRad ✅) **sin su mínimo por latitud.** El IFS pone un diámetro
  mínimo de 20 + 40·cos(latitud) µm; aquí, 20 µm fijos (radio de 13 µm) en todas partes, porque la latitud no es una causa física y en P3N no
  vale suponerla. El máximo es 60 µm de radio, por los datos.

**Límites que hay que recordar:**
- **El tope de 60 µm.** La fórmula da hasta ~100 en nubes cálidas y densas. Se probaron cuatro formas de extender los datos y ninguna
  cumplió el criterio fijado antes (2 W/m²), así que no se extiende. Error de cortar: hasta 17,5 W/m² con cristales de 75 µm y
  37,5 con 100. Al meter las nubes en el modelo hay que contar cuántas veces se llega al tope.
- **La forma** cambia el efecto neto bajo la nube entre −4,9 y +7,7 W/m² (`medir_forma_hielo.py`; pide los archivos de Fu, de ecRad).

**La condición de Carlos para conectar la radiación** (28/12: comprobarla con columnas distintas de las usadas para decidir)
**se cumple desde el 30/12, con el aire sin nubes** (infrarrojo y luz directa: puntos 2 y 4 de la lista de abajo) **y, en la
luz, también con dispersión y nubes de agua** (4.7.0; tres columnas de aire, con tres casos de nubes nuevos).

**Piezas hechas (3.21.0–4.10.0, sin conectar; detalle en `DISENO_FASE_5.2.md` §7 y CHANGELOG):** línea a línea propio desde
HITRAN; continuo MT_CKD 4.3; generador de tablas k con mapa espectral fijo (T9, medido) e infrarrojo por bandas
(`TablasInfrarrojo`); Mie propio, índices de refracción (T17) y óptica de las gotas en el infrarrojo y en la luz; Rayleigh (T22);
dos flujos de la luz; datos de la luz (PHOENIX, ozono de Serdyuchenko, colisiones de HITRAN2024); espectro de S3N y del
Sol; tablas de la luz (T25) y `TablasLuz`; solapamiento de nubes y McICA (T23); radio efectivo (T24); ozono prescrito.

**Decisiones de Carlos vigentes** (citadas en `DISENO_FASE_5.2.md` §7):
- 12/10: radiación por bandas propia desde las líneas de HITRAN (opción B); MT_CKD como dato; el sorteo del aire.
- 13/10: ozono 180 DU (rango 180–230, con prueba de sensibilidad; fotoquímica solo como *posible* fase futura);
  espectro del Sol para el modo Tierra con PHOENIX 5800 K; hielo con una base de datos medida; gotas sobre tierra con
  una cifra preindustrial publicada (que aprueba él); agua de nube como trazador nuevo; fracción de nube por humedad
  relativa; nubes convectivas a partir de la lluvia convectiva.
- La decisión 8 (cuánto tiempo de cálculo se acepta) se toma cuando haya algo conectado que medir.

**Lo hecho desde el 27/12 y lo pendiente de investigar, con detalle:**
1. ✅ La prueba de las tablas del infrarrojo (27/12, `DISENO_FASE_5.2.md` §7) y el generador compilado (4.1.0). El
   cálculo completo **terminó el 28/12** (8 h 49 min; 2880 casillas): `~/Documentos/B3N/datos/tablas_k`. La
   prueba del 13/10 está apartada en `~/Documentos/B3N/datos/tablas_k_prueba_3.23.0`: Carlos puede borrarla.
2. ✅ El error real de T9 con las líneas de verdad (27/12, `herramientas/medir_metodo_k.py`; `DISENO_FASE_5.2.md` §7):
   cumple el criterio fijado antes. ✅ Las tablas terminadas, validadas (28/12, `validar_tablas_ir.py`): cumplen con dos
   cambios aprobados por Carlos (4.3.0): vapor interpolado en línea recta (T21) y dos ángulos en lugar del 1,66 (T19).
   La primera comprobación con otras siete columnas, con 256 grupos, no se cumplió
   (28/12): seis cumplen y la del suelo más caliente (335 K) llega a 2,58 W/m² con un límite de 2; casi todo es del
   mapa de 16 grupos (T9). Sin retocar nada. **Carlos aprobó (28/12) medir cómo mejorar el reparto en grupos**. Medido (29/12,
   `herramientas/medir_grupos.py`): con 352 grupos en lugar de 256 baja a 1,45 W/m². **Aprobado por
   Carlos (29/12)**. ✅ **Hecho (4.5.0): las tablas de 352 grupos CUMPLEN** en siete columnas nuevas (peor, 1,51 W/m²) y en las
   diez de antes (1,68). Están en `~/Documentos/B3N/datos/tablas_k_4.5.0`; las de `tablas_k` son las viejas.
3. ✅ Los modelos del Sol, sus huellas, los dos espectros y los tramos solapados de las colisiones (28/12, 4.4.0).
4. El método de las tablas de la luz con 16 grupos por banda (29/12) NO cumple: hasta 8,3 W/m² de error (límite, 2).
   Ninguno de los repartos previstos llega al objetivo. **Carlos aprobó (29/12) uno a medida de 409 grupos.** ✅ **Hecho
   (4.6.0, 30/12): sus tablas CUMPLEN** en siete columnas nuevas (peor, 1,55 W/m²) y en las diez de antes (1,57); solo luz
   directa, sin dispersión. Están en `~/Documentos/B3N/datos/tablas_k_4.5.0/luz`.
5. Pendientes de investigación:
   - gotas sobre tierra en aire preindustrial: 100 cm⁻³, **aprobado (30/12)**. La medida directa que faltaba ya
     está (Cecchini et al. 2016 ✅, Amazonia limpia: 127 ± 131 cerca de la base y 82 ± 77 en la zona media);
   - óptica del hielo: ver «El hielo (4.10.0)», arriba (la base de Bi y Yang 2017, de 26,5 GB, ya no hace falta);
   - lo que falta por debajo de 213 nm (ozono de Hartley, O₂);
     las tablas de la luz del modo Tierra.
6. Carpetas de datos, en `~/Documentos/B3N/datos`: la buena es `tablas_k_4.5.0` (4,7 GB). `tablas_k` es la anterior; se conserva
   hasta que Carlos decida.

## 6. Fase 7 (biomas), adelantado el 15/10

Ideas de la IA, nada decidido: dos capas (clima Köppen-Geiger y bioma); Köppen «adaptado» porque el verano de P3N no
va por hemisferios (definirlo como los 6 meses más cálidos de cada celda, fijado antes de mirar); bioma tipo
Whittaker, Holdridge o bioclimático tipo BIOME (que tiene en cuenta el CO₂ bajo); validar con el modo Tierra frente a
un mapa de Köppen observado. Tres decisiones de Carlos cuando toque: esquema de bioma, si las plantas son terrestres,
y si se baja la temperatura con el relieve fino de C3N dentro de cada celda. (Ojo: en esa conversación la IA dijo por
error «año de 270 días y meses de 22,5 días»; el año de P3N son 326,75 días de P3N.)

## 7. Preguntas abiertas

- `AUDITORIA_H3N_EXPLORAR.md`, que cita el README de H3N, no está en el PC (buscado en `~/Documentos/B3N` el 27/12).
- ¿Debe ser público el repositorio de M3N?
- Las de la Fase 5.2 (§5) y las heredadas de los briefings del 08/10 y 11/10 (sección 5), entre ellas: relieve de
  pizarra1 en C3N; desglose del error de la dinámica; humedad relativa de la troposfera libre.
- Actualizar el documento para Ozan («M3N — Fases del modelo climático de P3N») cuando Carlos lo pida.

## 8. Órdenes útiles

```bash
cd ~/Documentos/B3N/github/M3N && source venv/bin/activate     # siempre, antes de nada
python -m pytest -q                                              # pruebas (~4 min; 403 pasan y 3 se saltan)
systemd-inhibit --what=idle:sleep --who=M3N --why="simulacion" python clima_dinamico.py --carpeta outputs/clima_dinamico/p3n_<version>
python analizar_p3n.py --carpeta outputs/clima_dinamico/p3n_<version>
```
