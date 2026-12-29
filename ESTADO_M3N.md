# Estado de M3N y siguientes pasos

**Puesto al día: 28/12/2026** (traspaso de la conversación de claude.ai a Claude Code). Leer junto con `CLAUDE.md`.
Si algo de aquí contradice a un `DISENO_FASE_*.md` o al código, mandan ellos.
**Convención:** ✅ comprobado (con dónde); ⚠️ sin comprobar; 🔶 propuesta de la IA pendiente de Carlos.

## 1. Versiones (comprobadas el 27/12/2026)

| Repo | Carpeta | Versión | Cómo se comprobó |
|---|---|---|---|
| M3N | `~/Documentos/B3N/github/M3N` | **4.4.0** | Pruebas pasadas en el PC con Claude Code (28/12) |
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

**Hecho (3.21.0–3.25.0, sin conectar; detalle en `DISENO_FASE_5.2.md` §7 y CHANGELOG):** línea a línea propio desde
HITRAN; continuo MT_CKD 4.3; generador de tablas k con mapa espectral fijo (T9, medido) e infrarrojo por bandas
(`TablasInfrarrojo`); Mie propio, índices de refracción (T17) y óptica de las gotas en el infrarrojo; Rayleigh (T22);
dos flujos de la luz; datos de la luz (PHOENIX, ozono de Serdyuchenko, colisiones de HITRAN2024); espectro de S3N y del
Sol; tablas de la luz (T25) y `TablasLuz`; solapamiento de nubes y McICA (T23); radio efectivo (T24); ozono prescrito.

**Decisiones de Carlos vigentes** (citadas en `DISENO_FASE_5.2.md` §7):
- 12/10: radiación por bandas propia desde las líneas de HITRAN (opción B); MT_CKD como dato; el sorteo del aire.
- 13/10: ozono 180 DU (rango 180–230, con prueba de sensibilidad; fotoquímica solo como *posible* fase futura);
  espectro del Sol para el modo Tierra con PHOENIX 5800 K; hielo con una base de datos medida; gotas sobre tierra con
  una cifra preindustrial publicada (que aprueba él); agua de nube como trazador nuevo; fracción de nube por humedad
  relativa; nubes convectivas a partir de la lluvia convectiva.
- La decisión 8 (cuánto tiempo de cálculo se acepta) se toma cuando haya algo conectado que medir.

**Siguientes pasos, en orden (casi todos son cálculos largos en el PC, por las noches):**
1. ✅ La prueba de las tablas del infrarrojo (27/12, `DISENO_FASE_5.2.md` §7) y el generador compilado (4.1.0). El
   cálculo completo **terminó el 28/12** (8 h 49 min; 2880 casillas): `~/Documentos/B3N/datos/tablas_k`. La
   prueba del 13/10 está apartada en `~/Documentos/B3N/datos/tablas_k_prueba_3.23.0`: Carlos puede borrarla.
2. ✅ El error real de T9 con las líneas de verdad (27/12, `herramientas/medir_metodo_k.py`; `DISENO_FASE_5.2.md` §7):
   cumple el criterio fijado antes. ✅ Las tablas terminadas, validadas (28/12, `validar_tablas_ir.py`): cumplen con dos
   cambios aprobados por Carlos (4.3.0): vapor interpolado en línea recta (T21) y dos ángulos en lugar del 1,66 (T19).
   ⚠️ **La comprobación con siete columnas nuevas (condición de Carlos para conectar la radiación) NO SE CUMPLE**
   (28/12): seis cumplen y la del suelo más caliente (335 K) llega a 2,58 W/m² con un límite de 2; casi todo es del
   mapa de 16 grupos (T9). Sin retocar nada. **Carlos aprobó (28/12) medir cómo mejorar el reparto en grupos**. Medido (29/12,
   `herramientas/medir_grupos.py`): con 352 grupos en lugar de 256 baja a 1,45 W/m². **Aprobado por
   Carlos (29/12)**; falta rehacer las tablas de siete bandas y comprobarlas con columnas nuevas (`DISENO_FASE_5.2.md` §7).
3. ✅ Los modelos del Sol, sus huellas, los dos espectros y los tramos solapados de las colisiones (28/12, 4.4.0).
4. ⚠️ El método de las tablas de la luz (`herramientas/medir_metodo_luz.py`, 29/12) NO cumple: hasta 8,3 W/m² de menos
   en el suelo (límite, 2). Sus tablas no se han lanzado; hay que decidir cómo mejorarlo. Después, `generar_tablas_k.py --luz --prueba` → completo → `herramientas/medir_luz.py`. Con líneas sintéticas extremas, el
   mapa fijo de 16 grupos da de menos la luz directa (−0,011 de la luz de la banda en la columna de referencia, −0,025
   en la tropical): lo que vale es la medida con las líneas de verdad; si es grande, las opciones (más grupos, otro
   reparto, optimizar como ecCKD) se deciden entonces.
5. Pendientes de investigación:
   - gotas sobre tierra en aire preindustrial: **sin cerrar**; propuesta provisional ~100 cm⁻³ (Andreae 2009: en zonas
     remotas, el doble de núcleos sobre tierra que sobre el mar), sin aprobar; falta una medida directa (Amazonia en
     la estación húmeda ⚠️; el resumen de Hamilton et al. 2014, *PNAS*, no se pudo leer);
   - óptica del hielo: Bi y Yang 2017 (Zenodo `10.5281/zenodo.10807525`, CC BY 4.0, 26,5 GB): herramienta para extraer
     solo lo necesario y elegir forma de cristal (decisión de Carlos);
   - la óptica de las gotas en las bandas de la luz; lo que falta por debajo de 213 nm (ozono de Hartley, O₂);
     las tablas de la luz del modo Tierra.
6. Las nubes dentro del modelo; acoplar la radiación nueva y **acelerarla** (hoy `TablasLuz` resuelve grupo a grupo en
   Python: demasiado lento para todo el planeta); validar en modo Tierra con el criterio fijado antes; recalibrar S3N
   (5.0.0).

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
python -m pytest -q                                              # pruebas (~4 min)
systemd-inhibit --what=idle:sleep --who=M3N --why="simulacion" python clima_dinamico.py --carpeta outputs/clima_dinamico/p3n_<version>
python analizar_p3n.py --carpeta outputs/clima_dinamico/p3n_<version>
```
