# Estado de M3N y siguientes pasos

**Puesto al día: 27/12/2026** (traspaso de la conversación de claude.ai a Claude Code). Leer junto con `CLAUDE.md`.
Si algo de aquí contradice a un `DISENO_FASE_*.md` o al código, mandan ellos.
**Convención:** ✅ comprobado (con dónde); ⚠️ sin comprobar; 🔶 propuesta de la IA pendiente de Carlos.

## 1. Versiones (comprobadas el 27/12/2026)

| Repo | Carpeta | Versión | Cómo se comprobó |
|---|---|---|---|
| M3N | `~/Documentos/B3N/github/M3N` | **3.25.1** (solo documentación; el modelo es el de la 3.25.0, commit `acef532`, etiqueta `v3.25.0`) | La 3.25.0: salida pegada por Carlos (316 passed, 3 skipped) y push a GitHub. La 3.25.1: pruebas pasadas con Claude Code en el PC |
| H3N | `~/Documentos/B3N/github/H3N` | **v0.2.4** | `git describe --tags` en el PC, sin cambios pendientes |
| C3N | `~/Documentos/B3N/github/C3N` | v0.9.5 ⚠️ | El último dato es del 11/10; no se miró el 27/12 |

- La 3.24.0 **no tiene commit ni etiqueta propios**: los paquetes 037 (3.24.0) y 038 (3.25.0) se aplicaron seguidos
  el 27/12 y se guardaron en un solo commit, como ya pasó con la 2.4.0.
- El repositorio de M3N en GitHub (`Meta-Mage/modelo_clim-tico_P3N`, con «clim-tico») es **público**; C3N y H3N son
  privados. Que M3N sea público es una **pregunta abierta para Carlos** (los briefings antiguos lo llaman «privado»).
- Paquetes `.sh` entregados del 12/10 al 21/10: 031 (3.20.0), 032 (3.21.0), 033 (H3N v0.2.3), 034 (H3N v0.2.4),
  035 (3.21.1: **nunca se aplicó**, lo sustituyó otro 035 que dio la 3.22.0; el número se repitió por error),
  036 (3.23.0), 037 (3.24.0) y 038 (3.25.0). **Desde el 27/12 ya no hay paquetes**: se trabaja en el repositorio.

## 2. Qué hace el modelo hoy

- **Clima oficial exportado** (`clima_activo_m3n.json`): todavía el modelo de 2 capas, mapa pizarra1, 14,45 °C.
- **Clima del núcleo dinámico (I16)**, exportado aparte (`clima_dinamico_m3n.json`, 114,8 MB, con las medias zonales
  para la vista Circulación de H3N): la climatología de la 3.21.0 (30 años, continuada desde la de la 3.19.0),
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
| 6.4 | P3N con el núcleo → **4.0.0** (clima oficial provisional, sin nubes) | 🟡 criterio aprobado el 27/12; falta el trabajo de la 4.0.0 (§4) |
| 5.2 | Nubes y radiación por bandas; después, recalibrar la estrella | 🟡 piezas hechas y probadas, sin conectar (§5) |
| 6.6 | Arrastre de ondas de gravedad | ⏳ después de la 5.2 |
| 6.5 | Corrientes oceánicas | ⏳ |
| 7.1 / 7.2 | Clima y bioma de cada celda; su efecto en la superficie | ⏳ |
| 9 | Barrido final de parámetros | ⏳ |

Orden acordado: 6.4 (4.0.0) → 5.2 → recalibrar S3N (5.0.0) → 6.6 → 6.5 → 7.1/7.2 → 9.

## 4. SIGUIENTE TAREA: la 4.0.0

- **Criterio aprobado** por Carlos el 27/12/2026, 10:39, siguiendo la recomendación de la IA:
  `CRITERIO_4.0.0_P3N.md` (las cifras, comprobadas contra el informe de la 3.21.0 el 27/12).
- **Qué hay que hacer** (`DISENO_FASE_6.4.md` §4.8):
  1. `exportar_clima.py`: la exportación **por defecto** pasa a ser la del núcleo (hoy, con `--dinamico --activo`); el
     modelo de 2 capas sigue disponible. La exportación lleva la incertidumbre del océano (la sensibilidad, §8.6, y el
     texto del criterio, apartado D).
  2. Versión MAYOR **4.0.0**: CHANGELOG, README, NOMENCLATURA y los documentos de la 6.4 lo dicen.
  3. **H3N**: el selector de fuente (defecto 6 de `AUDITORIA_H3N_EXPLORAR.md`, en el repo de H3N) pasa a «oficial
     (núcleo)»; el modelo de 2 capas, si se ofrece, como «vista rápida» marcada (idea anotada, no prioritaria, §7.7).
  4. Exportar de verdad el clima oficial nuevo en el PC y comprobarlo en H3N.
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
1. **Borrar la prueba vieja de las tablas** (`~/Documentos/B3N/datos/tablas_k`: la hizo la 3.23.0, con el fallo de
   los NaN que corrige la 3.24.0) y repetir `python herramientas/generar_tablas_k.py --prueba` (~1 h; los mapas de
   4 bandas tardaron 36 min). Su última línea («PRUEBA: …») estima el total; el cálculo completo del infrarrojo
   probablemente ocupe varias noches (se puede cortar con Ctrl+C y relanzar: sigue donde lo dejó).
2. `python herramientas/medir_solapamiento.py --interpolar --hilos 4`: el error real de T9 con las líneas de verdad.
3. `python herramientas/descargar_luz.py` otra vez (bajará los dos modelos del Sol; sus nombres no se pudieron
   comprobar en el servidor ⚠️) y apuntar sus huellas en `descargar_luz.HUELLAS`; después
   `python herramientas/preparar_espectro_s3n.py` y `--sol`. Su salida dice si los tramos de las colisiones se solapan
   (hay que decidir qué hacer si es así).
4. `generar_tablas_k.py --luz --prueba` → completo → `herramientas/medir_luz.py`. Con líneas sintéticas extremas, el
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
