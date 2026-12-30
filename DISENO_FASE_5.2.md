# DISENO_FASE_5.2.md — Fase 5.2: nubes y radiación por bandas (y, después, la estrella)

**Estado:** BORRADOR DE INVESTIGACIÓN (12/10/2026). Recoge qué tiene que resolver la fase, qué hay hoy en M3N, las opciones con sus fuentes y las decisiones que tocan a Carlos. **Decidido el 12/10/2026 (Carlos, 07:38): la opción (B) del §3.1, por recomendación técnica, y MT_CKD como dato declarado (§2).** Lo demás del §5 sigue abierto.
**Convención:** ✅ = comprobado en la fuente (se dice qué se comprobó); ✅t = comprobados solo el título, la revista y los autores; ⚠️ = por comprobar; 🔶 = propuesta de la IA pendiente de Carlos; (a) física universal, (b) propiedad de P3N, (c) calibración terrestre.

---

## 0. Qué es la Fase 5.2 y por qué es la más importante de las que quedan

- **Qué añade:** (1) la radiación **por bandas** de longitud de onda, en lugar de la radiación gris de hoy; (2) el **ozono** y su calentamiento de la estratosfera; (3) las **nubes**: dónde se forman, cuánta agua tienen y cómo reflejan la luz y atrapan el infrarrojo. Después, **la estrella se recalibra** (decisión del 05/10/2026, reafirmada el 08/10).
- **Por qué es la más importante:** casi todos los sesgos medidos en las fases 6.3 y 6.4 apuntan aquí:

| Sesgo medido | Valor | Dónde | Lo que lo explica (lectura ya escrita) |
|---|---|---|---|
| Modo Tierra demasiado cálido | +5,16 K (19,13 °C frente a 13,97, CRU) | 3.18.1, `DISENO_FASE_6.3.md` §6.25 | sin nubes |
| P3N más cálido que el clima oficial | +7,1 K (21,57 frente a 14,45 °C) | `DISENO_FASE_6.4.md` §8.3 | sin nubes; estrella calibrada para el modelo de 2 capas |
| Albedo planetario | 0,139 (Tierra) y 0,144 (P3N), frente a 0,291 observado | §6.15 y §8.3 | sin nubes |
| Tropopausa tropical baja y caliente | 13,3 km y −44 °C (obs. 16,5 km y −80 °C) | §6.15 | radiación gris, sin ozono (`DISENO_FASE_2.3.md` §12) |
| Estratosfera de verano con el signo cambiado | +65 y +71 m/s (obs. −7 y −6) | §6.25 punto 5 | sin ozono |
| Vórtice estratosférico | 2–5 veces el real; en P3N 91 m/s | §6.25, §8.3 | radiación gris y sin ozono (5.2) + sin ondas de gravedad (6.6) |
| Banda de lluvias al sur, hielo antártico escaso | — | §6.25 puntos 3 y 7 | sin nubes del océano Austral (Hwang y Frierson 2013) |
| Ciclo del agua +25 % | 3,47 mm/día (obs. 2,67) | §6.25 | +5 K por Clausius-Clapeyron |

## 1. Qué hay hoy en M3N (leído en el código y los documentos, 3.20.0)

- **Infrarrojo:** dos flujos **gris**, τ(p) = τ₀·[f·(p/p₀) + (1 − f)·(p/p₀)⁴] (Frierson et al. 2006), con τ₀ y f (c) calibrados para dar los flujos **sin nubes** de Wild et al. (2019) en la columna media terrestre (3.18.1: τ₀ = 2,4450, f = 0,2326). El vapor del modelo **no** entra en el infrarrojo (I15, prototipo, no recomendado).
- **Luz:** transmisión media con τ_sw = 0,18 y el 73 % de lo atenuado absorbido por el aire (Wild et al. 2019), repartido en la vertical con peso ∝ Δ[(p/p₀)⁴]. Sin dependencia de la longitud de onda, salvo el albedo de la nieve y el hielo (I14), que usa dos bandas de Planck a 5420 K (44,2 % de la luz por debajo de 0,7 µm; el Sol, 48,8 %; `DISENO_FASE_5.1.md`).
- **Sin ozono, sin nubes, sin aerosoles.**
- **Agua condensada:** la condensación y la convección (Betts-Miller) precipitan **al instante**: no hay agua de nube en el modelo. Es la pieza que falta para unas nubes con agua propia.
- **Composición del aire:** como la Tierra (decisión del 11/10/2026, `DISENO_FASE_6.4.md` §7.3), con el aviso de que **vuelve a importar en la 5.2**.

## 2. El principio que condiciona todo: modelo propio (05/10/2026)

"El objetivo no es usar otros modelos, es construir el nuestro propio de manera exhaustiva y rigurosa." Aplicado a la radiación, la línea que propongo 🔶:
- **Datos de laboratorio y de observación** (posiciones e intensidades de las líneas de absorción, secciones eficaces del ozono, el continuo del vapor, el espectro de una estrella): **sí**. Son medidas del mundo, como CRU o ERA-Interim para validar o las constantes del CLM5 que ya se usan.
- **Las tablas precalculadas de otro esquema de radiación** (por ejemplo, los coeficientes de RRTMG): **no**, porque serían la física de otro modelo dentro de M3N.
- **El continuo del vapor (MT_CKD)** está en medio: es un modelo semiempírico, pero es la referencia con la que se ajustan todos y no hay alternativa medida completa. Propuesta: usarlo como dato, declarado (§3.1). **Decisión de Carlos.**

## 3. Las piezas, con sus opciones

### 3.1 Los gases en el infrarrojo y en la luz (la "radiación por bandas")

**El problema:** la absorción de un gas cambia miles de veces en pocos números de onda (las líneas). Calcularla línea a línea en cada columna y cada paso es inabordable; los modelos agrupan.

**Opciones:**
- **(A) Semi-gris de pocas bandas** (ventana atmosférica + resto; una o dos bandas de luz), con espesores calibrados (c). Barato; sigue siendo una calibración terrestre y no da bien la estratosfera ni el efecto del vapor de P3N.
- **(B) Distribución k correlacionada propia, calculada por M3N a partir de las líneas de HITRAN.** El método estándar de los modelos de clima: en cada banda, la absorción se reordena por intensidad (la función de distribución k) y se integra con unos pocos puntos de cuadratura ("puntos g"); cada punto se calcula como si fuera monocromático, con dos flujos. Método: Lacis y Oinas (1991, *J. Geophys. Res.* 96, 9027 ⚠️), Fu y Liou (1992, *J. Atmos. Sci.* 49, 2139 ⚠️). Datos: HITRAN2020 (Gordon et al. 2022, *J. Quant. Spectrosc. Radiat. Transf.* 277, 107949 ✅t) y el continuo MT_CKD (Mlawer et al. 2012, *Phil. Trans. R. Soc. A* 370 ✅t; código y coeficientes en `github.com/AER-RC/MT_CKD`, versiones v3.5 y v3.6 ✅, alcanzable desde el entorno de la IA).
- **(C) Usar tablas k de otro esquema** (RRTMG: Mlawer et al. 1997, *J. Geophys. Res.* 102, 16663 ⚠️). Más rápido de montar, pero choca con el principio del §2.

**Propuesta 🔶: (B).** Es la única coherente con "modelo propio" y la única que funciona igual de bien para P3N (otra estrella, otro vapor) que para la Tierra. Es también la más cara de construir:
1. **Cálculo línea a línea propio** (perfil de Voigt) de H₂O, CO₂, O₃ (y, si se decide, CH₄, N₂O, O₂) en una rejilla de presión y temperatura, más el continuo. Una sola vez, en el PC de Carlos (horas).
2. **Tablas k** por banda y punto g, con la mezcla de gases resuelta (método a elegir, ⚠️).
3. **Validación del cálculo línea a línea y de las tablas** frente a cálculos de referencia publicados: RFMIP (Pincus, Forster y Stevens 2016, *Geosci. Model Dev.*, flujos línea a línea de referencia en 100 perfiles ✅t) y CIRC (Oreopoulos et al. 2012, *J. Geophys. Res.* 117, D06118 ✅t, casos observados con cálculos de referencia). Criterio a fijar antes (orientativo: error en flujos sin nubes de unos pocos W/m² y en tasas de calentamiento de ~0,1–0,2 K/día).
4. **Dos flujos con dispersión** para la luz (nubes y Rayleigh): Toon et al. (1989, *J. Geophys. Res.* 94, 16287 ⚠️) o Meador y Weaver (1980 ⚠️).

**Coste del cálculo en el modelo (estimación propia, por medir):** con ~16 bandas de infrarrojo y ~14 de luz y ~8–16 puntos g por banda, del orden de 200–400 cálculos monocromáticos por columna. Con la radiación cada hora de P3N (cada 3 pasos, como hacen muchos modelos con la radiación cada hora ⚠️), y numba, el coste por año podría parecerse al del núcleo. **Hay que medirlo con un prototipo antes de comprometer el presupuesto** de "2 h, techo una noche" (06/10/2026).

**Requisito práctico:** HITRAN se descarga desde hitran.org con una cuenta gratuita, y desde el entorno de la IA no se llega (solo GitHub y PyPI). La descarga la haría Carlos en su PC.

### 3.2 La luz de S3N

- Hoy: cuerpo negro de 5420 K (solo para el albedo de la nieve). Con bandas, **el espectro de la estrella entra en todo**: el reparto de la luz entre el ultravioleta (ozono), el visible (Rayleigh, nubes) y el infrarrojo cercano (vapor).
- **Opciones:** (a) cuerpo negro de Planck; (b) un **espectro sintético** de una atmósfera estelar real con esa temperatura, por ejemplo la biblioteca PHOENIX (Husser et al. 2013, *Astron. Astrophys.* 553, A6 ✅t). Una estrella real tiene **mucho menos ultravioleta** que un cuerpo negro de su temperatura (absorción de sus propias líneas), y el ultravioleta es lo que fabrica el ozono.
- **El ultravioleta lejano** depende de la **actividad** de la estrella (cromosfera), que no sale de la temperatura. Es una decisión de worldbuilding. Rugheimer et al. (2013) muestran que el ozono no varía de forma monótona con la temperatura de la estrella precisamente por eso (§3.3).
- **Propuesta 🔶:** (b) para el visible y el infrarrojo, más una decisión explícita sobre el ultravioleta de S3N (estrella "tranquila como el Sol" u otra cosa).
- Rayleigh: Bucholtz (1995, *Appl. Opt.* 34, 2765 ⚠️).

### 3.3 El ozono

- **Por qué importa:** calienta la estratosfera absorbiendo ultravioleta. Sin él, la tropopausa y la estratosfera salen mal (§0), y probablemente el vórtice.
- **Qué dice la literatura para una estrella como S3N** (Rugheimer et al. 2013, *Astrobiology*, doi:10.1089/ast.2012.0888, arXiv:1212.2638 ✅, leído el 12/10/2026):
  - modelo 1D con fotoquímica (55 especies, 220 reacciones), 1 bar, 21 % de O₂ y 355 ppm de CO₂, estrellas de 4250 a 7000 K;
  - **columna de ozono** (Tabla 2): Sol 5,3·10¹⁸ cm⁻²; **5500 K (G8V), la más parecida a S3N (5420 K): 3,2·10¹⁸ cm⁻²**, el 60 % de la del Sol; 5250 K (K0V): 4,1·10¹⁸;
  - con estrellas frías, estratosferas casi isotermas (sin la inversión fuerte de la Tierra) y tropopausa y estratopausa más altas;
  - el ozono **no** sigue la temperatura de forma monótona, porque depende del ultravioleta de cada estrella concreta (se usaron espectros observados con IUE).
  - Ojo: en su modelo, la Tierra con el Sol tiene ~197 unidades Dobson (cálculo propio de la conversión), por debajo de las ~300 reales. Vale la **proporción**, no la cifra.
- Segura et al. (2003, *Astrobiology* 3(4), 689–708, doi:10.1089/153110703322736024 ✅t) es el trabajo de referencia anterior (F2V, G2V, K2V).
- **Opciones:**
  - (a) **ozono prescrito**: un perfil vertical con su columna, escalado para S3N a partir de esa literatura; la forma vertical, de la misma fuente. Barato y declarado.
  - (b) **fotoquímica propia**: Chapman más los ciclos catalíticos (NOx, HOx, ClOx). Chapman solo da demasiado ozono; los ciclos exigen decidir la química de P3N (nitrógeno, vida, volcanes). Es un proyecto en sí mismo.
  - (c) esquema lineal interactivo (tipo Cariolle ⚠️): derivado de un modelo químico de la Tierra; choca con el principio.
- **Propuesta 🔶:** (a) en la 5.2, con la decisión de worldbuilding sobre el O₂ y el ultravioleta de S3N; (b) como posible fase futura.

### 3.4 Las nubes

**Cuatro piezas:**
1. **Agua de nube.** Hoy no existe (todo precipita al instante). Propuesta 🔶: agua de nube (líquida y hielo) como trazador nuevo del núcleo, con la condensación de gran escala que la forma y una conversión a lluvia (autoconversión, tipo Sundqvist et al. 1989 ⚠️).
2. **Fracción de nube.** Opciones: (a) diagnóstica por humedad relativa (Sundqvist et al. 1989, *Mon. Weather Rev.* 117 ⚠️; Slingo 1987, *Q. J. R. Meteorol. Soc.* 113, 899 ⚠️); (b) pronóstica (Tiedtke 1993, *Mon. Weather Rev.* 121, 3040 ⚠️); (c) basada en la distribución de la humedad dentro de la celda (Tompkins 2002 ⚠️). Con celdas de 5° (400–550 km), cualquier esquema es una parametrización fuerte.
3. **Nubes convectivas:** Betts-Miller no da agua de nube; hay que diagnosticarlas (por ejemplo, a partir de la lluvia convectiva, Slingo 1987 ⚠️) o cambiar de convección (no propuesto).
4. **Óptica y solapamiento:** gotas (Slingo 1989, *J. Atmos. Sci.* 46, 1419 ⚠️) y hielo (Fu 1996, *J. Climate* 9, 2058 ⚠️; Fu et al. 1998 ⚠️) por banda; **radio efectivo** de las gotas (depende de los aerosoles: decisión, porque los aerosoles de P3N no están definidos); solapamiento exponencial-aleatorio (Hogan e Illingworth 2000, *Q. J. R. Meteorol. Soc.* 126, 2903 ✅t) y McICA para combinar nubes parciales con las bandas sin multiplicar el coste (Pincus, Barker y Morcrette 2003, *J. Geophys. Res.* 108(D13) ✅t).

**Riesgo declarado:** las nubes son la mayor fuente de incertidumbre de los modelos de clima reales. Habrá parámetros (c) que se calibran en el modo Tierra (por ejemplo, el umbral de humedad o la autoconversión). La regla de siempre: se fijan con la Tierra **antes** de mirar P3N, y nunca para "arreglar" P3N.

### 3.5 Acoplamiento

- Nuevos trazadores del núcleo: agua líquida y hielo de nube (el transporte positivo y conservativo de la 6.3 ya existe).
- Radiación cada N pasos (a decidir con lo medido) y calentamiento constante entre llamadas, con el cierre de energía de siempre.
- Interruptores nuevos I17 en adelante; con todos apagados, idéntico bit a bit a la versión anterior (norma de siempre).

## 4. Validación (modo Tierra, criterio a fijar antes)

| Qué | Referencia | Valor (estado) |
|---|---|---|
| Flujos en el tope, todo cielo | CERES EBAF Ed4.0 (Loeb et al. 2018, *J. Climate* 31, 895, doi:10.1175/JCLI-D-17-0208.1), Tabla 5, julio 2005–junio 2015 | reflejada 99,1; OLR 240,1 W/m² ✅ (leído en el artículo el 12/10 y coincide con `referencias_tierra.REF_CERES`) |
| Flujos en el tope, cielo despejado | ídem | reflejada 53,3; OLR 268,1 W/m² ✅ |
| Efecto radiativo de las nubes | derivado de las dos filas anteriores | luz −45,8; infrarrojo +28,0; neto −17,8 W/m² (cálculo propio con valores ✅) |
| Radiación sin nubes, perfiles | RFMIP (Pincus et al. 2016) y CIRC (Oreopoulos et al. 2012) | por leer ⚠️ |
| Agua líquida de las nubes | MAC-LWP (Elsaesser et al. 2017, *J. Climate* 30 ✅t) | por leer ⚠️ |
| Fracción de nubes y su altura | CALIPSO-GOCCP, ISCCP | fuente y cifras por elegir y comprobar ⚠️ |
| Tropopausa, vientos, Hadley | ERA-Interim (ya en `referencias_tierra.py`) | ✅ |
| Lo de la 6.3 que debería mejorar | temperatura, banda de lluvias, hielo, estratosfera | §6.25 |

## 5. Decisiones que tocarán a Carlos (para cuando se diseñe en firme)

1. **Método de los gases:** (A), (B) propuesta o (C) (§3.1).
2. **MT_CKD como dato** (§2).
3. **Gases de P3N:** cuánto CO₂ (y si hay CH₄, N₂O) y cuánto O₂. Worldbuilding; hoy "como la Tierra", sin cifra fijada.
4. **Espectro de S3N:** cuerpo negro o espectro sintético, y **su ultravioleta** (actividad) (§3.2).
5. **Ozono:** prescrito escalado (propuesta) o fotoquímica propia (§3.3).
6. **Aerosoles y radio de las gotas** (§3.4).
7. **Ambición de las nubes:** diagnósticas o pronósticas (§3.4).
8. **Presupuesto de coste**, cuando el prototipo lo mida (§3.1).

## 6. Siguientes pasos de la investigación (sin código todavía)

1. Leer y comprobar las fuentes marcadas ⚠️, empezando por las que deciden: Lacis y Oinas 1991, Fu y Liou 1992, Mlawer et al. 1997 (como método, no como tablas), RFMIP y CIRC (qué datos de referencia se pueden descargar y en qué formato).
2. Medir en el PC el coste de un cálculo línea a línea pequeño (un gas, una banda) para dimensionar (B).
3. Elegir las referencias de nubes del modo Tierra con cifras comprobadas.
4. Con eso, el diseño en firme y las decisiones del §5.

## Referencias citadas

✅ = leído o comprobado el 12/10/2026 (se dice qué); ✅t = título, revista y autores; ⚠️ = de memoria, por comprobar.
- Bucholtz 1995 ⚠️ · Elsaesser et al. 2017 ✅t · Frierson, Held y Zurita-Gotor 2006 (ya verificada en la Fase 2.3) · Fu 1996 ⚠️ · Fu y Liou 1992 ⚠️ · Fu et al. 1998 ⚠️ · Gordon et al. 2022 (HITRAN2020) ✅t · Hogan e Illingworth 2000 ✅t · Husser et al. 2013 ✅t · Hwang y Frierson 2013 (ya citada en la 6.3) · Lacis y Oinas 1991 ⚠️ · Loeb et al. 2018 ✅ (Tabla 5) · Meador y Weaver 1980 ⚠️ · Mlawer et al. 1997 ⚠️ · Mlawer et al. 2012 (MT_CKD) ✅t · Oreopoulos et al. 2012 ✅t · Pincus, Barker y Morcrette 2003 ✅t · Pincus, Forster y Stevens 2016 ✅t · Rugheimer et al. 2013 ✅ (métodos y Tabla 2) · Segura et al. 2003 ✅t · Slingo 1987 ⚠️ · Slingo 1989 ⚠️ · Sundqvist et al. 1989 ⚠️ · Tiedtke 1993 ⚠️ · Tompkins 2002 ⚠️ · Toon et al. 1989 ⚠️ · Wild et al. 2019 (ya verificada).

## 7. Decisiones técnicas tomadas y lo construido (12/10/2026)

Carlos delega las decisiones técnicas que no son de worldbuilding ni de principio, siempre con fuentes (06/10 y 09/10/2026). Las de esta lista son de ese tipo; las del §5 siguen siendo suyas. Dependían de la opción (B) del §3.1, **aprobada por Carlos el 12/10/2026**.

| # | Decisión técnica | Por qué | Fuente |
|---|---|---|---|
| T1 | Perfil de línea de **Voigt**, calculado con la función de Faddeeva (`scipy.special.wofz`) | Es el perfil estándar de los cálculos línea a línea en la troposfera y la estratosfera (Doppler + presión) | definición de HITRAN ⚠️ |
| T2 | Dependencia de las líneas con la temperatura y la presión **como la define HITRAN** (intensidad con la energía del nivel bajo y la función de partición; anchura con n_air; desplazamiento con δ_air) | Es el convenio con el que están medidos los datos: usar otro mezclaría convenios | Šimečková et al. 2006 ⚠️ |
| T3 | Funciones de partición **TIPS** como tabla de datos (no como librería dentro de M3N) | Son datos calculados de constantes moleculares; comprobado hoy, sin red: Q(H₂O, 296 K) = 174,58, Q(CO₂) = 286,09, Q(O₃) = 3475 | Gamache et al. 2017 ⚠️; valores leídos con `hitran-api` 1.3.0.0 (licencia MIT, PyPI) |
| T4 | Para el vapor, líneas cortadas a ±25 cm⁻¹ y sin el "pedestal" (su valor de Lorentz a ±25 cm⁻¹), como exige MT_CKD | Tiene que ser el mismo convenio con el que se definió el continuo, o se contaría dos veces | ✅ hitran.org/mtckd (comprobado el 12/10/2026); en el generador de tablas k, encendido para el vapor |
| T5 | Infrarrojo de cada punto g con el **mismo solucionador de dos flujos que ya tiene M3N** (fuente de Planck lineal en τ, `DISENO_FASE_2.3.md` §2) | Ya está verificado (isotermo exacto, convergencia con las capas); se reutiliza en lugar de escribir otro | ya verificado en la 2.3 |

**Construido (prototipo; en el repositorio desde la 3.21.0, sin conectar al modelo):** `fase52_lineas.py`, el cálculo línea a línea:
- intensidad a cualquier temperatura;
- anchuras de presión y Doppler;
- perfil de Voigt;
- coeficiente de absorción de una lista de líneas.

**Probado** (`test_fase52_lineas.py`, 5 pruebas, todas pasan), con casos de solución conocida:
- el perfil tiene área 1;
- en el pico coincide con el de Lorentz cuando el Doppler es despreciable, y con el de Gauss cuando lo es la presión (error < 10⁻⁶);
- la semianchura de Gauss es exacta;
- la anchura total coincide con la fórmula de Olivero y Longbothum (1977), dentro del 0,05 %;
- la intensidad no cambia a la temperatura de referencia y sigue la ley de Boltzmann;
- la anchura Doppler del CO₂ es la de la fórmula;
- integrado, el coeficiente devuelve la suma de las intensidades, salvo las alas cortadas (< 0,4 %).

**Construido el 12/10/2026 (3.22.0, sin conectar):** `fase52_k.py`, las **tablas k** por banda:
- ordenar los coeficientes dentro de la banda;
- la cuadratura en g;
- tablas de varias capas con la hipótesis correlacionada;
- la transmisión de la banda, línea a línea y con la tabla.

**Decisión técnica T6 (provisional):** 16 puntos de Gauss repartidos en tramos de g cada vez más estrechos hacia g = 1 (donde están los centros de las líneas). Es la práctica habitual. El reparto definitivo se fijará midiendo el error de los flujos frente al cálculo línea a línea (§4), no copiando el de otro modelo.

**Probado** (`test_fase52_k.py`, 5 pruebas):
- **En una capa, la tabla es exacta salvo la cuadratura.** Con los 16 puntos, el error de la transmisión de una línea de Lorentz es < 2·10⁻⁴ en todo el rango, de línea débil a saturada.
- **El cálculo línea a línea reproduce la fórmula exacta de Ladenburg y Reiche** para la anchura equivalente de una línea aislada, con un acuerdo de 10⁻⁸ a 10⁻¹¹ (regímenes débil, intermedio y fuerte), contando las alas que quedan fuera de la banda.
- **La hipótesis correlacionada es exacta** con una línea a dos presiones (el orden de los números de onda es el mismo en las dos capas).
- **Su límite conocido:** con líneas que no se corresponden de una capa a otra, sobreestima la transmisión (0,961 frente a 0,944 en el caso de prueba). Por eso el error se medirá contra el cálculo línea a línea, como pide el §4.

**Construido el 12/10/2026 (3.22.0, sin conectar):** `fase52_onda_corta.py`, la **luz en una capa que absorbe y dispersa** (nubes, aerosoles, aire), con dos flujos delta-Eddington.

**Decisión técnica T7 (provisional):** ecuaciones de dos flujos de Meador y Weaver (1980) con los coeficientes de Eddington y el escalado delta (Joseph, Wiscombe y Weinman 1976) ⚠️. Es el método habitual en los modelos de clima para la luz. La capa se resuelve exacta para esas ecuaciones con un sistema de 2×2, en lugar de copiar fórmulas cerradas. Lo que llega al suelo se reparte en el haz directo de verdad (sin escalar) y el difuso.

**Probado** (`test_fase52_onda_corta.py`, 21 pruebas):
- **Sin dispersión** es exactamente la ley de Beer.
- **La energía se conserva** (reflejada + absorbida en la capa + absorbida en el suelo = 1, con error < 10⁻⁹) con suelo negro, gris y blanco. Sin absorción, la capa no absorbe nada.
- **Frente a un cálculo de referencia de ordenadas discretas** con 32 direcciones (PythonicDISORT 1.8, una implementación en Python de DISORT, licencia MIT ⚠️; convergido: con 16 direcciones cambia < 10⁻⁴), en 8 casos: nubes con el sol alto, medio y bajo; nube fina y gruesa; aerosol; dispersión casi isótropa; capa muy absorbente.
  - El error es el conocido del delta-Eddington (King y Harshvardhan 1986 ⚠️): ≤ 0,02 en la reflexión y la transmisión con el sol alto o capas finas, y hasta **0,038** con el sol bajo sobre una nube (μ0 = 0,2).
  - La tabla de referencia está en la prueba, y se recalcula si PythonicDISORT está instalado (no hace falta para M3N).

**La columna entera (3.22.0):** `fase52_onda_corta.columna`. Todas las capas se resuelven a la vez y de forma exacta para las ecuaciones de dos flujos: en cada capa, su solución general más la del haz que le llega; la continuidad de los flujos en cada separación; y las condiciones de arriba y del suelo. Es un sistema de 2N ecuaciones, equivalente a «sumar capas» pero sin aproximaciones. Probado (9 pruebas más):
- con una capa es exactamente `capa`;
- partir una capa en cinco no cambia nada (10⁻¹²);
- 40 capas con una nube de espesor óptico 100, sin desbordamientos y con la energía conservada;
- tres columnas (aire, nube y aerosol, con suelo negro y gris y con el sol a 53° y a 73°) frente a ordenadas discretas de 32 direcciones: la reflexión y la transmisión, dentro de 0,04 (medido: hasta 0,034 con μ0 = 0,3); la absorción de cada capa, dentro de 0,02 (medido: hasta 0,013).

**Datos de HITRAN descargados (PC de Carlos, 12/10/2026, 20:53; `herramientas/descargar_hitran.py` con hitran-api 1.3.0.0):** en `~/Documentos/B3N/datos/hitran` (390 MB, fuera del repositorio), de 0 a 50 000 cm⁻¹, todos los isotopólogos que conoce hitran-api:

| Gas | Líneas | Hasta (cm⁻¹) | sha256 del .data |
|---|---|---|---|
| H₂O | 490 609 | 41 999,7 | `2b2b6558…a4f552` |
| CO₂ | 544 002 | 17 696,9 | `6bf399eb…6b11ed` |
| O₃ | 487 446 | 6 996,7 | `33c2b392…52d9df` |
| N₂O | 516 124 | 14 017,1 | `fe1da5e3…30c8ad` |
| CH₄ | 473 522 | 13 922,6 | `cc083881…8ea059` |
| O₂ | 22 076 | 49 999,0 | `c4412395…c035d0` |

- Comprobado que ningún gas está cortado: cada uno acaba donde acaban sus líneas en HITRAN, salvo el O₂, que llega al límite pedido; lo que queda por encima de 50 000 cm⁻¹ es ultravioleta lejano, que solo importa en la alta atmósfera.
- Están todos los isotopólogos.
- Las huellas completas están en su `procedencia.json`. La tabla TIPS está en `tips.json`, de 60 a 400 K.

**Datos que faltan** (no son líneas):
- las secciones eficaces del ozono en el ultravioleta y el visible (Hartley-Huggins y Chappuis), que calientan la estratosfera;
- la absorción inducida por colisiones (O₂–O₂, N₂–N₂);
- el continuo MT_CKD del vapor;
- las propiedades ópticas de las gotas y el hielo de las nubes.

**Lector propio y bandas (3.22.0):** `fase52_hitran.py`.
- **Lee los archivos de HITRAN** (formato .par de 160 caracteres) sin depender de hitran-api, como pide T3. Entiende los códigos de isotopólogo ('0' = 10, 'A' = 11…) y el formato raro de algunas intensidades.
- **Probado** (3 pruebas): lee bien cada columna y da exactamente los mismos valores que el lector oficial, línea a línea.
- **Decisión técnica T8 (provisional): bandas.** Se adoptan los **límites** de las bandas de RRTMG: 16 en el infrarrojo, de 10 a 3250 cm⁻¹, y 14 en la luz, de 820 a 50 000 cm⁻¹ (Mlawer et al. 1997; Iacono et al. 2008; comprobados el 12/10 con el código de RRTMG en CESM, `radconstants.F90` ✅: la primera versión ponía 2380 en lugar de 2390 cm⁻¹ entre dos bandas del infrarrojo, ya corregido). Están elegidos por dónde absorbe cada gas y son de los más usados. No se adoptan sus tablas: las de M3N se calculan con HITRAN y para la atmósfera de P3N.
- `herramientas/descargar_hitran.py` guarda además `isotopologos.json`, con la masa de cada isotopólogo (necesaria para la anchura Doppler) y su abundancia terrestre (la que ya llevan dentro las intensidades: P3N se supone con la composición isotópica de la Tierra). Para tenerlo basta volver a lanzar el programa: lo ya descargado no se repite.

**El generador de las tablas k (3.22.0):** `fase52_generador.py` y `herramientas/generar_tablas_k.py`. Hacerlo «a lo bruto» (Voigt en una ventana de ±25 cm⁻¹ con el paso que exige la anchura Doppler en la alta atmósfera) costaba **~9 ms por línea** y serían cientos de horas. Con estas decisiones técnicas provisionales, cada una con su prueba de error, baja a **5–16 s por cálculo de una banda con 40 000 líneas** en el entorno de la IA:
- **T12, rejilla adaptada (no uniforme):**
  - una base de paso 0,01 cm⁻¹;
  - alrededor de cada línea estrecha (semianchura de Voigt < 0,04 cm⁻¹), puntos con paso w/4 hasta 2w, y después cada uno un 10 % más lejos;
  - cada punto pesa lo que mide su celda, y las tablas k usan esos pesos;
  - en la alta atmósfera, de 30 a 50 veces menos puntos que una rejilla uniforme.
- **T13, núcleo y alas:**
  - Voigt a menos de 50 anchuras Doppler del centro;
  - Lorentz en el resto del núcleo, hasta max(50 semianchuras, 0,25 cm⁻¹), en la rejilla fina;
  - las alas, hasta el corte de 25 cm⁻¹, en una rejilla gruesa de 0,02 cm⁻¹ interpolada;
  - junto a cada borde, el ala exacta.
  - Opción del **pedestal** para el vapor (T4). Comprobado ✅ en hitran.org/mtckd: MT_CKD define la contribución local de cada línea como su forma de Lorentz menos su valor a ±25 cm⁻¹ del centro, y el continuo se suma a eso.
- **T14, descarte de líneas débiles:**
  - se descarta una línea si su absorción con la columna máxima posible del gas es < 10⁻⁷ cm⁻¹;
  - la suma de lo descartado, que es una cota de lo perdido, queda guardada en cada casilla de la tabla.
- **T15, rejilla de la tabla:**
  - 36 presiones de 1050 a 0,01 hPa (equiespaciadas en log p);
  - 7 temperaturas de 150 a 330 K;
  - para el vapor, fracciones molares propias 0; 0,01 y 0,04 (por encima de 100 hPa, solo la 0, copiada);
  - las 29 bandas distintas de T8.
  - El error de interpolar en ella se medirá en la validación (§4).

**Probado** (`test_fase52_generador.py`, 15 pruebas):
- **Frente al cálculo de referencia** (Voigt completo en rejilla uniforme fina), con 150 líneas al azar y con y sin pedestal, en seis casos de la superficie a 10⁻⁵ atm: la transmisión de la banda difiere < 2·10⁻⁴ (medido: hasta 10⁻⁴), y la de la tabla k < 5·10⁻⁴ (medido: hasta 3,3·10⁻⁴, incluida la cuadratura).
- **La cota del descarte** es de verdad una cota de lo perdido.
- **Una casilla con dos isotopólogos** coincide con hacerlo a mano.
- **Una banda sin líneas** da k = 0.
- **El programa completo,** probado con datos sintéticos de prueba:
  - avance;
  - cortar y continuar, porque guarda cada casilla terminada;
  - juntar las tablas.

**El continuo del vapor (3.22.0):** `fase52_continuo.py`, MT_CKD 4.3 como dato (decisión de Carlos del 12/10).
- **El archivo:** `absco-ref_wv-mt-ckd.nc` de AER, fijado por su commit (`679f0a4`) y comprobado por su huella sha256 (`69944eb8…`). Lo descarga `descargar_hitran.py`.
- **La licencia de AER** permite el uso científico y redistribuirlo con su aviso de copyright, pero no incorporarlo a software comercial. Por eso no va en el repositorio.
- **Las fórmulas** son las del módulo oficial (`mt_ckd_h2o_module.f90`, leído el 12/10), traducidas sin cambios: escalado con la densidad y la fracción molar, dependencia del propio con la temperatura, término de radiación e interpolación de 4 puntos.
- **Probado** (3 pruebas): reproduce la salida de referencia del propio MT_CKD con un acuerdo de 5·10⁻⁵ (es la precisión con la que está impresa); el término de radiación; la interpolación; y el escalado.
- **En el generador,** el continuo se suma a las líneas del vapor (sin pedestal) antes de ordenar, en la misma tabla.

**Mie propio, para las gotas de las nubes (3.22.0):** `fase52_mie.py`.
- **Decisión técnica T16 (provisional):** las propiedades ópticas de las gotas de agua se calculan con la teoría de Mie y los índices de refracción medidos del agua, en lugar de copiar una parametrización. El hielo no es esférico y tendrá su propio tratamiento.
- **El algoritmo** es BHMIE (Bohren y Huffman 1983) con un arranque más holgado de la recurrencia. Al medirlo, el arranque original no convergía del todo con el agua casi transparente y gotas grandes: 5·10⁻⁵ de error en Q_ext a x = 100.
- **La población de gotas** sigue la distribución gamma de Hansen y Travis (1974) ⚠️, con su radio efectivo y su varianza.
- **Probado** (14 pruebas):
  - 10 casos frente a miepython 3.3 (Prahl, licencia MIT ⚠️; valores en la prueba), con un acuerdo de 10⁻⁹;
  - el límite de Rayleigh;
  - la paradoja de la extinción (Q_ext → 2);
  - una nube de r_e = 10 µm: en el visible da Q_ext ≈ 2,09, ω ≈ 1 y g ≈ 0,865, lo típico de las nubes de agua; a 3 µm el agua absorbe (ω ≈ 0,52).
- ~~Faltan los índices de refracción del agua y del hielo~~: hechos el 13/10 (T17, abajo).

**Índices de refracción del agua y del hielo (3.23.0):** `fase52_indices.py` y el archivo `datos/indices_refraccion_agua_hielo.npz` (0,8 MB, en el repositorio).
- **De dónde salen:** la base de datos de refractiveindex.info (Polyanskiy 2024, *Sci. Data* 11, 94 ⚠️), de **dominio público** (CC0), en GitHub, con el commit fijado (`c5c2f18`) y la huella sha256 de cada archivo. `herramientas/preparar_indices_refraccion.py` rehace el `.npz` y da el mismo archivo, byte a byte.
- **Decisión técnica T17 (provisional):**
  - **Agua líquida:** Rowe, Fergoda y Neshyba 2020 (*J. Geophys. Res. Atmos.* 125, e2020JD032624 ✅: resumen leído el 13/10; índices a 240, 253, 263 y 273 K de 1 a 15 000 cm⁻¹, k de la literatura entre 238 y 298 K y n por Kramers-Kronig). Como nodo de 298 K, Hale y Querry 1973 (*Appl. Opt.* 12, 555 ⚠️), el dato clásico a 25 °C. La temperatura se interpola entre 240 y 298 K.
  - **Por qué con temperatura:** las nubes de agua subfundida son comunes y en el infrarrojo el índice cambia mucho. Medido en los datos: k a 12 µm vale 0,31 a 240 K y 0,20 a 298 K. Rowe et al. muestran que ignorarlo sesga los flujos de esas nubes (hacia arriba entre 250 y 580 cm⁻¹ y hacia abajo entre 710 y 940 cm⁻¹).
  - **Por qué Hale y Querry y no Segelstein 1981 a 298 K:** comparado con los datos de Rowe et al., Hale y Querry sigue su tendencia con la temperatura (por ejemplo, n a 10 µm: 1,202 a 253 K, 1,209 a 273 K y 1,218 a 298 K); Segelstein queda fuera de ella (1,193).
  - **Corregido en la 4.7.0:** entre 0,667 y 2,6 µm no se usa el nodo de 298 K (ver abajo, «La óptica de las gotas en las 14 bandas de la luz»).
  - **Por debajo de 0,667 µm**, donde el agua casi no absorbe, solo Hale y Querry. **Por encima de 200 µm**, solo Rowe et al. (y por encima de 273 K, el valor de 273 K): ahí el salto llega a 0,13 en n, pero por debajo de 50 cm⁻¹ está menos del 0,1 % de la emisión térmica (medido).
  - **Hielo:** Warren y Brandt 2008 (*J. Geophys. Res.* 113, D14220), a 266 K, sin temperatura (limitación declarada ⚠️). Comprobado frente a la tabla impresa de los autores en 9 longitudes de onda: idéntico.
  - Interpolación lineal en log λ para n y log k, y lineal en la temperatura.

**Óptica de las gotas por banda (3.23.0):** `fase52_optica_nubes.py`, con Mie propio y T17.
- Para una población de gotas (gamma de Hansen y Travis), da por banda el coeficiente de extinción másico β (m²/kg; el espesor óptico de una nube es β por su agua líquida), el albedo de dispersión simple ω y el factor de asimetría g.
- **Decisión técnica T18 (provisional):** promedio "fino" en la banda (Edwards y Slingo 1996 ⚠️), pesado con la fuente: la luz de la estrella en la onda corta y Planck a la temperatura de la nube en el infrarrojo. Es exacto para capas finas; el error con nubes gruesas se medirá en la validación (§4).
- **Probado** (18 pruebas, `test_fase52_indices.py`): el archivo de datos; el hielo igual que la tabla de Warren y Brandt; el agua igual que sus datos en los nodos; la interpolación en temperatura; los saltos de las costuras, medidos; en el visible, β ≈ 157 m²/kg con r_e = 10 µm (Q_ext ≈ 2,09, la fórmula de Stephens); las fórmulas del promedio; y que el efecto de la temperatura va en el sentido que describen Rowe et al.
- **Pendiente:** el radio efectivo de las gotas (depende de los aerosoles, ficha §6.4) y el hielo de las nubes (no esférico).

**Coste estimado en el PC (orientativo):** del orden de **una noche** (~6–9 h con 11 hilos), dominada por el vapor. `--prueba` lo mide primero con 4 bandas y 3 alturas. *(Medido el 27/12/2026: ~34–39 h con el código de la 4.0.0 y ~10,5 h más los mapas con el de la 4.1.0; ver abajo.)* Antes hay que volver a lanzar `descargar_hitran.py` para que escriba `isotopologos.json`; no repite la descarga.

**El infrarrojo por bandas y el solapamiento de los gases (3.23.0, 13/10/2026):** `fase52_infrarrojo.py`, `fase52_referencia.py`, `fase52_mapa.py`, `herramientas/medir_solapamiento.py` y el generador nuevo.

- **Decisión técnica T19 (provisional): factor de difusividad 1,66** (Elsasser 1942 ⚠️): el flujo difuso de una capa de espesor óptico vertical τ se transmite como e^(−1,66 τ). Es lo habitual en el infrarrojo (RRTMG, ecRad ⚠️). Su error frente al cálculo con varias direcciones se medirá en la validación (§4).
- **Decisión técnica T20 (provisional):** la emisión que cae fuera de las bandas (por debajo de 10 cm⁻¹ y por encima de 3250 cm⁻¹) se suma a la primera y a la última banda, para que las bandas sumen exactamente σT⁴ y la energía cierre. Medido: fuera queda menos del 0,05 % de σT⁴ entre 150 y 330 K.
- **El dos flujos** es el mismo de M3N (T5): fuente de Planck lineal en τ. Probado: igual que las recurrencias de `fase30_multicapa`; exacto en una atmósfera isoterma; partir cada capa en 7 no cambia nada (10⁻¹²).

**Decisión técnica T9: el solapamiento de los gases, medido.** Cuando varios gases absorben en la misma banda, hay que decidir cómo se combinan sus tablas. Se midieron las opciones de la literatura frente al cálculo línea a línea (`herramientas/medir_solapamiento.py`):
- **Datos de la medida:** líneas reales de HITRAN2016 de H₂O, CO₂ y N₂O (las que trae el repositorio público PyRADS, Koll y Cronin; solo los isotopólogos principales, de 0 a 5000 cm⁻¹; solo para medir, no se distribuyen) y MT_CKD 4.3; en el PC de Carlos se repetirá con HITRAN2020 completo (con O₃ y CH₄).
- **Columnas:** tres columnas de prueba con los niveles de M3N y la composición sorteada de P3N (`fase52_referencia.py`): «ref» (suelo a 288 K, 21 kg/m² de agua precipitable), «tropical» (300 K) y «polar» (255 K, casi seca). Los agrupamientos fijos se hacen siempre con «ref»: las otras dos miden si sirven fuera de ella.
- **Métodos comparados**, todos con 16 puntos g (T6):
  - **PM:** la mezcla ordenada capa a capa (k correlacionado «premezclado»); con **+fr**, con la fracción de Planck de cada punto g;
  - **RORR:** cada gas con su tabla y solapamiento aleatorio con reordenación y reagrupamiento (Lacis y Oinas 1991 ⚠️; formulación de Amundsen et al. 2017, *A&A* 598, A97 ✅);
  - **SUMA:** cada gas con su tabla, sumadas como si estuvieran correlacionadas (lo ingenuo);
  - **MAPA:** cada número de onda se asigna una vez a un grupo según lo hondo que llega su luz en la columna «ref» (el nivel donde τ desde arriba llega a 1), y cada gas se promedia en cada grupo conservando su transmisión difusa media pesada con Planck: es el método de ecCKD (Hogan y Matricardi 2022, *JAMES* 14, e2022MS003033 ✅t; promedio «transmission» leído en su código, Apache 2.0 ✅). La fracción de Planck de cada grupo es exacta.
- **Resultado** (bandas 0 a 7 y 13, las que tienen solapamiento en estos datos; suma de los errores absolutos de cada banda, W/m²; peor error de calentamiento de una banda, K/día):

| Método | «ref»: al espacio · al suelo | «tropical» | «polar» | peor calentamiento |
|---|---|---|---|---|
| SUMA | 4,78 · 3,83 | 5,04 · 1,67 | 2,50 · 6,58 | 0,18 |
| RORR | 1,90 · 1,47 | 2,08 · 1,19 | 1,13 · 1,71 | 0,18 |
| PM | 1,68 · 0,84 | 1,75 · 0,58 | 1,09 · 1,01 | 0,18 |
| PM+fr | 0,81 · 0,30 | 0,93 · 0,15 | 0,27 · 0,61 | 0,03 |
| **MAPA** | **0,35 · 0,21** | **0,33 · 0,32** | 0,61 · 1,10 | **0,04** |

- **Lectura:**
  - Sumar las tablas sin más se equivoca hasta 5 W/m²: el solapamiento hay que tratarlo.
  - La fracción de Planck de cada punto g importa tanto como el solapamiento: sin ella, en la banda ancha de 10–350 cm⁻¹ el flujo al espacio se equivoca en −0,75 W/m² (con ella, −0,04 con MAPA).
  - MAPA y PM+fr son los mejores, del orden de una décima de W/m² por banda. MAPA es mejor en «ref» y «tropical»; en la columna «polar», muy seca, su error crece: el peor caso es la banda de 500–630 cm⁻¹, +0,54 W/m² al suelo, frente a −0,33 de PM+fr (con 32 grupos, +0,48: el número de grupos no lo arregla; es el agrupamiento hecho con una columna húmeda).
- **Decisión T9 (provisional): MAPA.** Con errores del mismo orden que la mejor alternativa:
  - **sirve para cualquier composición**, porque los gases se suman: el CO₂ se puede cambiar por worldbuilding sin rehacer las tablas (con PM habría que rehacerlas: una noche de cálculo cada vez) y el ozono puede variar de un sitio a otro;
  - **cuesta lo mismo que un solo gas** en el modelo (RORR obliga a ordenar en cada capa y en cada llamada: Amundsen et al. lo descartan para modelos 3D por lento);
  - la fracción de Planck de cada grupo es exacta y depende solo de la temperatura.
- **Decisión técnica T21 (provisional): el vapor, con su cantidad.** Para el vapor, que cambia mucho de un sitio a otro, la cantidad con la que se promedia en cada grupo es la de su propia fracción molar en esa casilla de la tabla. Por eso la dimensión del vapor pasa a ser logarítmica: 1·10⁻⁶, 10⁻⁵, 10⁻⁴, 10⁻³, 4·10⁻³, 1,5·10⁻² y 6·10⁻². Medido: promediar el vapor con la cantidad de la columna «ref» empeora la polar (en la banda de 500–630 cm⁻¹, de +0,54 a −1,08 W/m² al suelo); con su propia cantidad queda como MAPA.
- **T15 revisada: temperaturas cada 15 K** (150–330 K, 13 en lugar de 7), interpolando ln k linealmente en T. Medido con `medir_solapamiento.py --interpolar` en la banda de 820–980 cm⁻¹ (la del continuo del vapor, la más sensible a la temperatura), error al suelo por interpolar en la rejilla:

| Rejilla e interpolación | «ref» | «tropical» | «polar» |
|---|---|---|---|
| cada 30 K, lineal en k | 0,62 | 0,82 | 0,02 |
| cada 30 K, ln k lineal en T | 0,28 | 0,29 | 0,00 |
| cada 30 K, ln k lineal en 1/T | 0,19 | 0,17 | 0,01 |
| **cada 15 K, ln k lineal en T** | **0,05** | **0,13** | **0,00** |

  (W/m²; sin interpolar, el mapa solo: 0,01, 0,05 y 0,00). El coste del generador crece en proporción (13/7).
- **Limitaciones declaradas:**
  - con 16 grupos y un solo agrupamiento, el error crece en columnas muy secas (≲ 0,5 W/m² por banda en la peor medida);
  - si hiciera falta, la mejora conocida es la partición en «hipercubo» de ecCKD (cada gas con sus propios grupos) o ajustar las tablas contra el línea a línea, como hace ecCKD.
- **Las tablas de la luz** se harán con el mismo método cuando esté el espectro de S3N (la ponderación es la de la estrella), con el agrupamiento por la profundidad a la que τ llega a 0,25, como ecCKD.

**El generador, adaptado (3.23.0):** `herramientas/generar_tablas_k.py` hace ahora las tablas del infrarrojo con MAPA, en dos fases:
- los mapas de cada banda (`mapas/mapa_bNN.npz`, con la columna «ref»; como mucho 3 a la vez por memoria);
- las casillas: cada gas, presión, temperatura (y fracción de vapor), promediado en los grupos.
- Salida: `tabla_k_<GAS>.npz` y `mapas_infrarrojo.npz` (peso de cada grupo y su fracción de Planck de 100 a 350 K).
- Las tablas de la 3.22.0 (una distribución k por casilla) no se llegaron a calcular: no se pierde nada.
- `fase52_infrarrojo.TablasInfrarrojo` lee las tablas y calcula los flujos de una columna: interpolación en ln p, T y ln de la fracción de vapor, de ln k.
- **Probado de punta a punta** (`test_generar_tablas_k.py`, con líneas sintéticas): tablas del generador → flujos, frente al línea a línea: −0,036 W/m² al espacio y −0,041 al suelo con 288 K (en bandas de ~10 y ~29 W/m²); −0,018 y −0,033 con 255 K.

**La luz: Rayleigh, datos y ozono (3.23.0, 13/10/2026, tarde):**
- **Decisión técnica T22 (provisional): la dispersión de Rayleigh, gas a gas** (`fase52_rayleigh.py`). La sección eficaz de cada gas sale de su índice de refracción medido y su factor de King, y la del aire es la suma pesada por la composición. Así sirve para el aire de P3N, con un 18,9 % de O₂.
  - Fuentes: N₂, Peck y Khanna 1966; O₂, Zhang et al. 2008 y, por debajo de 0,288 µm, la tabla de Smith et al. 1976 (la fórmula de Zhang extrapolada se queda un 3,5 % corta a 0,2 µm); Ar, Peck y Fisher 1964; CO₂, Bideau-Mehu et al. 1973 (de la base de refractiveindex.info, dominio público). Factores de King de Bates 1984 (como Bodhaine et al. 1999).
  - Comprobado: la mezcla de la Tierra reproduce el índice del aire de Peck y Reeder 1972 dentro del 0,1 % de 0,25 a 1,5 µm, y la sección a 550 nm, 4,5112·10⁻²⁷ cm², la de Bodhaine et al. 1999 (4,5105·10⁻²⁷) dentro del 0,02 %.
  - Para P3N, la sección por molécula es un 0,1–0,3 % mayor que en la Tierra (más N₂ en lugar de O₂).
  - El argón de P3N se supone como el de la Tierra (0,934 %): su efecto es despreciable aquí, pero es una suposición ⚠️.
- **Los datos de la luz** (`herramientas/descargar_luz.py`, para el PC de Carlos, ~50 MB) y sus lectores (`fase52_luz.py`):
  - el espectro de la estrella: modelos PHOENIX (Husser et al. 2013) de 5300, 5400 y 5500 K, log g = 4,5 y [Fe/H] = −0,5 (como τ Ceti; S3N tiene ~5420 K), interpolados en la temperatura; con el reparto de la luz entre las bandas. Por debajo de 0,2 µm (fuera de las bandas de M3N) no hace falta el ultravioleta lejano medido;
  - el ozono en el ultravioleta y el visible: Serdyuchenko et al. 2014, 11 temperaturas de 193 a 293 K, de 213 a 1100 nm (de 200 a 213 nm faltan datos: limitación ⚠️);
  - la absorción inducida por colisiones de HITRAN2024: N₂–N₂, O₂–O₂ y O₂–N₂.
  - Lector propio de FITS (sin astropy). Si dos bloques CIA cubren el mismo tramo, el lector se para en lugar de sumarlos a ciegas.
- **El ozono de P3N, propuesta 🔶** (`fase52_ozono.py`; es la decisión 5 del §5, de Carlos):
  - la forma del perfil de la Tierra (atmósfera estándar de EE. UU. 1976, Anderson et al. 1986: máximo de 7,8 ppm hacia 5,7 hPa);
  - escalada a ~180 DU de columna: los ~300 DU de media de la Tierra por el cociente 0,60 entre una estrella G8 V y el Sol de Rugheimer et al. 2013.
  - Limitaciones: sin latitud ni estación; la forma no cambia con la estrella; el efecto del 10 % menos de O₂ está por buscar.

**Las nubes: lo construido y lo que falta decidir (3.23.0, 13/10/2026, tarde).**

*Construido (sin conectar):*
- **Solapamiento entre capas y McICA, decisión técnica T23 (provisional)** (`fase52_nubes_solape.py`):
  - exponencial-aleatorio (Hogan e Illingworth 2000): dos capas nubladas seguidas se solapan con α = e^(−Δz/L), y las separadas por cielo despejado, al azar;
  - L según la latitud, la forma de Shonk et al. 2010 que usa el IFS: L = 0,75 + 2,149 cos²(latitud) km (2,9 km en el ecuador, 0,75 en los polos). Es una calibración terrestre (c), declarada;
  - McICA (Pincus et al. 2003): cada punto g de cada banda ve una subcolumna sorteada con esas reglas (el algoritmo del generador de ecRad, Apache 2.0, leído el 13/10). En media es exacto, con ruido sin sesgo.
  - Sin heterogeneidad del agua dentro de la nube (limitación ⚠️; ecRad la añade).
  - Probado (8 pruebas): los límites aleatorio y máximo; la cobertura entre ellos y decreciente con α; con 40 000 subcolumnas, la frecuencia de nube de cada capa, de cada par y de la columna coincide con la teórica dentro del error del muestreo.
- **La óptica de las gotas en las 16 bandas del infrarrojo** (`datos/optica_gotas_infrarrojo.npz`, de `herramientas/generar_optica_gotas.py`; `fase52_optica_nubes.TablaGotas`): β, ω y g para radios efectivos de 2 a 40 µm y temperaturas de 240 a 298 K (T17, T18). La de la luz espera al espectro de S3N.
- **El radio efectivo de las gotas, decisión técnica T24 (provisional):** Martin et al. 1994, r_e = (3 LWC / (4π ρ_w N k))^(1/3), con las constantes del IFS (ecRad, leído el 13/10):
  - océano: 50 núcleos de condensación por cm³ → ~51 gotas/cm³, k = 0,77;
  - tierra: 900 → ~313 gotas/cm³, k = 0,69;
  - la corrección por la lluvia de Wood 2000, y r_e entre 4 y 30 µm.
  - Con 0,3 g/m³ de agua: 12,3 µm sobre el océano y 6,9 µm sobre tierra (lo típico de la Tierra).
  - ⚠️ Son números de la Tierra actual. P3N tiene aire natural preindustrial (ficha §6.4): sobre tierra seguramente hay menos gotas (y más grandes). La cifra preindustrial está por buscar.

*Lo que falta y decide Carlos (la decisión 7 del §5, «ambición de las nubes»):*
1. **El agua de nube**, propuesta 🔶: dos trazadores nuevos del núcleo (agua líquida y hielo de nube), transportados como el vapor (el transporte positivo y conservativo de la 6.3 ya existe). Se forman por condensación de gran escala y se convierten en lluvia o nieve con una autoconversión (tipo Sundqvist et al. 1989 ⚠️). Hoy todo lo que condensa llueve al instante.
2. **La fracción de nube**:
   - (a) diagnóstica por la humedad relativa, con un umbral calibrado en el modo Tierra (Sundqvist et al. 1989 ⚠️), propuesta 🔶: es la más sencilla y la que mejor casa con (1);
   - (b) pronóstica (Tiedtke 1993 ⚠️): más física, bastante más trabajo y más parámetros.
3. **Las nubes de la convección**, propuesta 🔶: diagnosticadas a partir de la lluvia convectiva del esquema de Betts y Miller (Slingo 1987 ⚠️), porque ese esquema no produce agua de nube.
4. **La óptica del hielo** (no es esférico, así que Mie no sirve), propuesta 🔶: usar como dato una base de propiedades de cristales medidos o calculados (por ejemplo, la de Yang et al. 2013, la de MODIS ⚠️; por comprobar que se pueda descargar), en lugar de copiar una parametrización (Fu 1996 ⚠️). Es el mismo criterio que con HITRAN.
- **Riesgo declarado:** el umbral de humedad y la autoconversión son calibraciones (c). Se fijan en el modo Tierra antes de mirar P3N, como siempre.

**La luz por bandas: espectro de S3N, tablas y columna (3.24.0, 13/10/2026, noche; sin conectar).**

*Datos descargados* (PC de Carlos, 13/10/2026, `herramientas/descargar_luz.py`, en `~/Documentos/B3N/datos/luz`): todos bien. Sus huellas quedan en `descargar_luz.HUELLAS`, y si un archivo vuelve a bajar distinto, el programa avisa.

| Archivo | Bytes | sha256 |
|---|---|---|
| `WAVE_PHOENIX-ACES-AGSS-COND-2011.fits` | 12 556 800 | `9befb317…0f73` |
| `lte05300-4.50-0.5.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | 6 287 040 | `974b2083…1de1f47` |
| `lte05400-4.50-0.5…HiRes.fits` | 6 287 040 | `a7588ce0…15ef71` |
| `lte05500-4.50-0.5…HiRes.fits` | 6 287 040 | `278f2a77…20072` |
| `serdyuchenkogorshelev5digits.dat` | 12 536 265 | `4dfbf021…0ce7092` |
| `N2-N2_2021.cia` | 5 692 968 | `f0525f75…658c849d` |
| `O2-O2_2024.cia` | 4 203 198 | `0146acfe…bd4961` |
| `O2-N2_2024.cia` | 1 775 796 | `90851fbf…33799f` |

(Las huellas completas, en `descargar_luz.py`.)

*Construido:*
- **El espectro de S3N** (`herramientas/preparar_espectro_s3n.py`, para el PC; `fase52_luz.integral_acumulada` y `espectro_numero_de_onda`):
  - interpola PHOENIX a la temperatura de S3N (`parametros.S3N_TEMPERATURA`, 5420 K);
  - lo pasa a tramos de 1 cm⁻¹ de 500 a 50 000 cm⁻¹, como fracción del flujo total de la estrella por cm⁻¹. Más allá de 5,5 µm añade la cola de cuerpo negro;
  - reparte la luz entre las 14 bandas y dice cuánta queda fuera;
  - resume los archivos del ozono y de las colisiones;
  - escribe `espectro_s3n.npz` junto a los datos;
  - probado con «modelos» de cuerpo negro: las fracciones salen las de Planck (< 10⁻³).
- **Decisión técnica T25 (provisional): las tablas de la luz con el mismo mapa fijo que el infrarrojo (T9)**, con estas diferencias:
  - **Agrupamiento:** por la altura a la que τ desde arriba llega a **0,25**, en lugar de 1. Es lo que usa ecCKD en la onda corta (`test/reorder_spectrum_sw.sh`, `threshold_optical_depth=0.25`, leído en su código el 13/10 ✅; el valor por defecto de su programa es 0,5).
  - **Promedio de cada grupo:** pesado con el espectro de S3N en lugar de Planck. Es el mismo promedio de la transmisión (factor 1,66); ecCKD también lo ofrece para la onda corta con la irradiancia del Sol (`find_g_points.cpp`).
  - **Ozono:** a sus líneas se suman las secciones de Serdyuchenko en el ultravioleta y el visible (`fase52_luz.k_ozono`; 0 fuera de 213–1100 nm).
  - **O₂:** cuenta con un 18,88 %, por las bandas A y B y la de 1,27 µm.
  - **Absorción por colisiones:** como seudogás «CIA», por molécula de aire (`fase52_luz.k_cia_aire`: k del par × x_a x_b × n). Solo se calcula si se pide, hasta ver si los tramos de los archivos se solapan (lo dirá `preparar_espectro_s3n.py`).
  - **Rayleigh:** la sección de cada grupo es la media con el espectro de S3N y el aire de P3N (T22).
  - **Mapa por tramos:** las bandas de la luz son anchas (hasta 1,2 millones de puntos de rejilla), así que el mapa se calcula por tramos de 200 000 puntos (`fase52_mapa.mapa_banda(trozo=…)`). Medido: el mismo grupo en el 99,97 % de los puntos; el resto cambia porque las alas lejanas se interpolan en otra rejilla gruesa.
  - **El generador:** `generar_tablas_k.py --luz`, con salida en `tablas_k/luz/` (`tabla_k_<GAS>.npz` y `mapas_luz.npz`) y `--prueba` con las bandas 1, 7, 9 y 12.
- **La luz de una columna** (`fase52_luz_tablas.TablasLuz`):
  - gases (suma de u·k) + Rayleigh + nubes de la capa (τ, ω, g por banda), combinados como mezcla;
  - el dos flujos exacto de `fase52_onda_corta.columna` por grupo, pesado con la fracción de la luz de la estrella;
  - los pesos se normalizan a 1: lo poco que cae fuera de las 14 bandas se reparte en proporción.
  - Probado: la energía se conserva (< 10⁻⁹) con Rayleigh y con nubes; con un solo grupo es exactamente `columna`.
- **`herramientas/medir_luz.py`** (para el PC): la luz directa que llega al suelo (sin dispersión), banda a banda, en las tres columnas de prueba y con μ0 = 1, 0,5 y 0,25. Compara el línea a línea con los mismos datos frente a las tablas. Mide el error del mapa, del promedio y de la interpolación.

*Medido con líneas sintéticas (muy extremas a propósito; `test_fase52_luz_tablas.py`), un aviso, no una conclusión:* con el mapa fijo de 16 grupos, la luz directa al suelo sale **de menos**, y más cuanto más se aleja el vapor de la columna de referencia:

| Columna (vapor respecto de la de referencia) | Sol | Error sin tablas (solo agrupamiento y promedio) | Error con tablas | Luz directa (línea a línea) |
|---|---|---|---|---|
| Referencia (×1) | μ0 = 1 | −0,003 | — | — |
| Referencia (×1) | μ0 = 0,5 | −0,008 | −0,011 | 0,130 |
| Referencia (×1) | μ0 = 0,25 | −0,018 | — | — |
| Tropical (×2,2) | μ0 = 0,5 | −0,019 | −0,025 | 0,088 |
| Polar (×0,07) | μ0 = 0,5 | −0,003 | — | — |

Los errores están en fracción de la luz de la banda. La causa: los dos grupos más transparentes mezclan espesores de ~0 a ~1, y en la luz directa no hay nada que lo suavice. Lo que vale es el error con las líneas de verdad (`medir_luz.py`). Si fuera grande, las opciones conocidas son, para decidir entonces:
1. más grupos en la luz;
2. otro reparto de los grupos, con más resolución en el lado transparente, que es el que llega al suelo;
3. optimizar los k frente a flujos de referencia, como hace ecCKD. Es lo más caro.

*Pendiente de la luz:*
- **Las colisiones (CIA):** resuelto en la 4.4.0 (abajo).
- **Por debajo de 213 nm:** faltan el final de la banda de Hartley del ozono y la absorción del O₂ (continuo de Herzberg, bandas de Schumann–Runge). Hay poca luz ahí (cuánta, lo dirá `preparar_espectro_s3n.py`), pero calienta la alta estratosfera ⚠️.
- **El espectro del modo Tierra:** el Sol (5772 K) queda fuera de los modelos descargados (5300–5500 K), y `espectro_phoenix` se para en lugar de extrapolar. Para validar en modo Tierra hace falta el espectro del Sol, y es decisión de Carlos:
  - el modelo PHOENIX de 5800 K con metalicidad solar;
  - un espectro solar medido de referencia (por ejemplo, TSIS-1 HSRS, Coddington et al. 2021 ⚠️).
- **La óptica de las gotas en las bandas de la luz:** se hace con `generar_optica_gotas.py` pesando con el espectro de S3N.

**Decisiones de Carlos (13/10/2026, 17:50).** Cierran las decisiones 4 a 7 del §5. La 8 (el presupuesto de coste) se decidirá cuando se mida el modelo conectado.
- **Ozono (decisión 5): prescrito, 180 DU como valor central**, con la forma de la atmósfera estándar (`fase52_ozono.py`).
  - Rango declarado: **180–230 DU**. Rugheimer et al. 2013 dan el 60 % de la columna del Sol para la estrella de 5500 K y el 77 % para la de 5250 K; S3N, con 5420 K, queda entre las dos, y la relación no es monótona.
  - Con eso queda decidido, implícitamente, el ultravioleta de S3N (decisión 4): «una estrella tranquila, normal para su tipo».
  - Cuando la radiación esté conectada habrá una **prueba de sensibilidad** (por ejemplo, 150 y 230 DU).
  - Pendiente de comprobar: el efecto del 18,9 % de O₂ en el ozono ⚠️.
  - La fotoquímica propia queda como **posible** fase futura, y solo posible (como el modelo geológico).
- **Espectro del Sol para el modo Tierra: PHOENIX de 5800 K** con metalicidad solar, el mismo tipo de modelo que S3N. Así la validación prueba la misma cadena que se usará para P3N. Se descarga con `descargar_luz.py`; está por ver si basta el de 5800 K o se interpola con el de 5700 K.
- **Óptica del hielo: una base de datos de propiedades de cristales** (por ejemplo, Yang et al. 2013), promediada por banda como las gotas, y no una parametrización. Si no se puede descargar o su licencia no lo permite, se vuelve a preguntar.
- **Gotas sobre tierra (decisión 6): una cifra preindustrial publicada.** La IA la busca con su fuente y Carlos la aprueba antes de fijarla; hasta entonces, la del IFS actual es provisional.
- **Nubes (decisión 7):**
  1. el agua de nube (líquida y hielo) como **trazador nuevo** del núcleo, con autoconversión;
  2. la fracción de nube **por humedad relativa** (tipo Sundqvist 1989);
  3. las nubes de la convección **diagnosticadas a partir de la lluvia convectiva** de Betts-Miller (tipo Slingo 1987).
  - Las constantes, de las fuentes comprobadas; las calibraciones (c), en modo Tierra antes de mirar P3N.

**Investigación del 21/10/2026 (la IA, sin el PC de Carlos):**
- **Espectro del Sol para el modo Tierra:** `descargar_luz.py` baja también los modelos PHOENIX de 5700 y 5800 K, log g = 4,5 y [Fe/H] = 0,0, que rodean los 5772 K del Sol. `preparar_espectro_s3n.py --sol` los interpola a 5772 K y escribe `espectro_sol.npz`.
  - Los nombres de archivo siguen la convención de la biblioteca (la misma que los de S3N, con «-0.0» y la carpeta `Z-0.0`). No se pudo ver el listado del servidor desde el entorno de la IA ⚠️: si no estuvieran, el programa lo dice.
  - Sus huellas se apuntan en cuanto Carlos los baje.
  - **Queda por diseñar:** las tablas de la luz del modo Tierra (otro espectro y otra composición del aire).
- **Óptica del hielo (decisión de Carlos: una base de datos):**
  - Existe con licencia libre: Bi y Yang 2017 (*J. Quant. Spectrosc. Radiat. Transf.* 189, 228–237), la versión mejorada de Yang et al. 2013 (*J. Atmos. Sci.* 70, 330–347), de 0,2 a 99 µm, con varias formas de cristal y rugosidades.
  - Está en Zenodo (doi:10.5281/zenodo.10807525, publicada el 12/03/2024 por P. Eriksson y V. Barlakas, Chalmers) con licencia **CC BY 4.0** ✅ (leído en la página del registro el 21/10/2026). Es en formato XML de ARTS y ocupa **26,5 GB** en un .zip.
  - Hay otra copia de 30,7 GB (zenodo 5348402) sin licencia indicada en la página: no se usa.
  - Plan propuesto 🔶: Carlos la descarga una vez; una herramienta de M3N extrae solo lo necesario (extinción, absorción y factor de asimetría por forma, tamaño y longitud de onda) y lo promedia por banda, como las gotas. El archivo resultante, pequeño, puede ir en el repositorio citando la fuente (CC BY lo permite).
  - Por decidir con Carlos: qué forma (o mezcla de formas) de cristal y qué relación de tamaño.
- **Gotas sobre tierra en aire preindustrial: búsqueda en curso; todavía no hay cifra para aprobar.**
  - Andreae 2009 (*Atmos. Chem. Phys.* 9, 543) ✅ (resumen leído el 21/10): en zonas marinas remotas, CCN₀,₄ ≈ 110 cm⁻³; en zonas continentales remotas, **casi el doble**; donde hay contaminación, **unas diez veces más**. Antes de la contaminación humana, la diferencia entre tierra y mar **debió de ser menor**.
  - Ahmad et al. 2013 (*Tellus B* 65, 20138) ✅ (resumen leído): nubes continentales de Finlandia hoy, media de 217 gotas/cm³ medida in situ.
  - **No se pueden meter los CCN de Andreae en las fórmulas del IFS:** las del IFS son ajustes con sus propios números de CCN (50 en el mar, 900 en tierra) y dan resultados sin sentido fuera de su rango. Hay que fijar directamente el número de gotas.
  - **Propuesta provisional, sin aprobar:** sobre tierra, como mucho el doble que sobre el mar, es decir, **~100 gotas/cm³** frente a las ~51 del mar (Andreae 2009). Falta una estimación directa publicada del número de gotas en nubes continentales sin contaminación (la Amazonia en la estación húmeda es la referencia habitual ⚠️).
  - No se pudo leer el resumen de Hamilton et al. 2014 (*PNAS*, ambientes de aerosol prístinos): la página de Europe PMC rechazó la petición por exceso de peticiones.

**La prueba de las tablas del infrarrojo y el generador compilado (4.1.0, 27/12/2026; medido en el PC de Carlos, 11 hilos):**
- **La prueba con el código de la 4.0.0** (4 bandas, 3 alturas): 60 casillas de 60, todas finitas. Los 4 mapas reparten los grupos igual que los de la prueba del 13/10 (3.23.0), y las 50 casillas que entonces eran válidas coinciden (diferencia relativa máxima 6·10⁻¹⁵): el fallo de los NaN solo afectó a 5 casillas de ozono. El metano entre 630 y 700 cm⁻¹ da 0 porque todas sus líneas quedan por debajo del umbral de T14 (absorción descartada: menos de 2,3·10⁻⁶ cm⁻¹).
- **`fase52_generador_nb.py`:** los bucles sobre líneas de `k_rapido` compilados con numba, con las mismas fórmulas, las mismas líneas y el mismo perfil de Voigt (el de scipy). La versión de numpy se conserva (`compilado=False`) como referencia.
- **Criterio, fijado antes de medir:** cada k a menos de 10⁻⁶ en relativo. **Resultado** (`herramientas/comparar_tablas_k.py`, la prueba entera rehecha desde cero): mapas idénticos y diferencia máxima de 1,9·10⁻¹⁵ en las 60 casillas.
- **Tiempos:**

| | 4.0.0 | 4.1.0 |
|---|---|---|
| 4 mapas | 37 min | 29 min |
| 60 casillas | 69 min | 18 min |
| La casilla más lenta | 62 min | 13 min |
| Total estimado del infrarrojo (2880 casillas) | ~34–39 h | ~10,5 h, más los 16 mapas |

- La estimación del total interpola ahora en la altura (cada casilla guarda sus segundos): las de presión alta cuestan mucho más y la media de todas engaña. Sigue siendo orientativa: extiende 4 bandas a 16.

**Criterio para dar por bueno el método T9 (MAPA) en el infrarrojo, fijado el 27/12/2026 ANTES de medir:** con HITRAN2020 completo (H₂O, CO₂, O₃, N₂O y CH₄) y MT_CKD, sumando las 16 bandas, en cada una de las tres columnas («ref», «tropical», «polar») y frente al línea a línea:
- **Flujos:** error de los flujos ascendente y descendente de menos de **2 W/m² en todos los niveles**. Es el límite dentro del que quedan casi todos los errores de RRTMG, uno de los esquemas más usados, sin nubes y frente al línea a línea (Hogan y Matricardi 2020, *Geosci. Model Dev.* 13, 6501, §5 ✅).
- **Calentamiento:** error cuadrático medio de menos de **0,15 K/día** entre el suelo y 4 hPa. Es el de ecCKD con 16 términos en todo el infrarrojo (Hogan y Matricardi 2022, §3 ✅); M3N usa 16 en cada banda.
- Si no se cumple, no se lanza el cálculo de las tablas: se estudia el error y se revisa el método. No se ajusta ningún parámetro.
- Las cifras de los artículos son de 50 perfiles terrestres y las de M3N de tres columnas de prueba: es una vara de medir, no una comparación directa.

**Resultado de la medida (4.2.0, 27/12/2026; medido en el PC de Carlos con `herramientas/medir_metodo_k.py`, 2 h 32 min): el criterio SE CUMPLE.** Suma de las 16 bandas, errores en W/m² (calentamiento: K/día, error cuadrático medio hasta 4 hPa):

| Columna | Método | al espacio | al suelo | peor nivel | calentamiento |
|---|---|---|---|---|---|
| «ref» | **MAPA** | −0,53 | +0,82 | 0,82 | 0,041 |
| | PM+fr | +0,68 | −0,62 | 0,93 | 0,031 |
| «tropical» | **MAPA** | −0,59 | +1,34 | 1,34 | 0,048 |
| | PM+fr | +0,84 | −0,48 | 0,94 | 0,041 |
| «polar» | **MAPA** | −0,94 | +1,28 | 1,28 | 0,022 |
| | PM+fr | +0,23 | −0,89 | 0,89 | 0,013 |

- **Dónde está el error de MAPA:** la banda del ozono (980–1080 cm⁻¹) da +0,84 al suelo en «tropical»; la de 500–630 cm⁻¹, +0,51 en «polar».
- **Comparación con PM+fr:** es algo mejor que MAPA en los peores niveles, pero obligaría a rehacer las tablas con cada composición. Se mantiene T9: cumple el criterio y sus razones no cambian.
- **T19, el factor de difusividad 1,66, frente a 4 ángulos** (los dos línea a línea): al suelo, −0,19 («ref»), **+1,87** («tropical») y +0,50 («polar»); peor calentamiento cuadrático medio, 0,056 K/día.
- **Los dos errores juntos** (MAPA con 1,66 frente a línea a línea con 4 ángulos): al suelo, +0,63, **+3,21** y +1,77 W/m²; al espacio, −0,51, −0,68 y −0,93. En la columna tropical se suman en el mismo sentido y pasan de los 2 W/m². El criterio se fijó solo para T9, así que esto no lo incumple, pero **T19 queda por revisar** antes de conectar la radiación. Está en el dos flujos del modelo; por ver si hay que rehacer algo de las tablas, cuyo promedio también usa 1,66.
- **Límites de la medida:** tres columnas sin nubes; no incluye la interpolación en la rejilla de las tablas (T15) ni el descarte de T14, que se medirán con las tablas terminadas.

**Las tablas completas y su validación (4.3.0, 28/12/2026; medido en el PC de Carlos):** 2880 casillas de 2880, todas finitas (27/12, de 17:14 a 2:03). Con `herramientas/validar_tablas_ir.py`, frente al línea a línea con 4 ángulos, el uso previsto hasta entonces **no cumplía** el criterio de arriba: hasta 4,66 W/m² al suelo en «tropical» (2,79 solo por las tablas, sin contar el factor 1,66). Se encontraron dos causas y Carlos aprobó los dos cambios (28/12/2026). El límite no se ha tocado ni se ha ajustado ningún parámetro.

- **T21 revisada: entre dos fracciones de vapor de la tabla, k se interpola en línea recta** (antes, ln k en el logaritmo de la fracción).
  - **Por qué:** a presión y temperatura fijas, el continuo es lineal en la fracción molar x del agua: el propio es proporcional a x y el ajeno, a (1 − x) (código oficial de MT_CKD, `mt_ckd_h2o_module.f90`, líneas 147 y 163, leído el 28/12/2026 ✅). La anchura de Lorentz de las líneas también: γ = (T_ref/T)^n [γ_aire (p − p_propia) + γ_propia p_propia] (HITRAN, «Definitions and Units», leído el 28/12/2026 ✅). Una recta interpolada en logaritmos sale siempre por encima entre los nodos.
  - **Aproximación que queda:** el k de cada grupo es un promedio de la transmisión, que no es exactamente lineal en x.
  - **Otros lo hacen distinto:** ecCKD interpola k linealmente en el logaritmo de la fracción (`radiation_ecckd.F90` de ecRad, leído el 28/12/2026 ✅). Con los 7 nodos de M3N eso da más error: +7,34 W/m² al suelo en «tropical», con el factor 1,66.
  - **Medido:** lo que añade interpolar en la rejilla, al suelo en «tropical», baja de +1,45 a +0,29 W/m². `TablasLuz` hereda el cambio (la física es la misma); se medirá con las tablas de la luz.
- **T19 revisada: dos ángulos por hemisferio, Gauss-Jacobi-5**, en lugar del factor 1,66.
  - **Fuente:** Hogan (2023), *Q. J. R. Meteorol. Soc.*, doi:10.1002/qj.4598, **tabla 1 (pág. 6), columna «Gauss–Jacobi-5», N = 2** ✅ (PDF original leído el 28/12/2026; sha256 d4b4f756…): μ = 0,2509907356 y 0,7908473988; pesos 0,2300253764 y 0,7699746236. Una prueba comprueba que son los de su fórmula (ec. 10, con γ = 3).
  - **Por qué esa y no otra:** es la que recomienda para modelos del clima que pasen de 2 a entre 4 y 8 flujos, también con nubes; su «Optimized» es algo mejor sin nubes, pero está ajustada a perfiles de la Tierra (principio 2).
  - **Medido** (mismas tablas, frente a 32 ángulos): el peor nivel baja de 1,97 a 0,24 W/m² en «tropical». Con tres ángulos sería 0,04, pero el error total apenas mejora (1,50 frente a 1,66).
  - **Coste, medido:** el infrarrojo de una columna de 30 capas pasa de 10,3 a 13,0 ms (**+27 %**); la parte de los dos flujos sola, ×1,93. El resto (interpolar y Planck) no depende de los ángulos. Al acelerar ese resto, el porcentaje subirá.
  - **El promedio de las tablas sigue usando 1,66** (`media_transmision_por_grupo`): su efecto está incluido en los errores de abajo, así que no hay que rehacerlas.

| Columna | al espacio | al suelo | peor nivel | calentamiento |
|---|---|---|---|---|
| «ref» | −0,63 | +1,16 | 1,16 | 0,033 |
| «tropical» | −0,73 | +1,66 | 1,66 | 0,034 |
| «polar» | −1,04 | +1,34 | 1,37 | 0,016 |

El criterio **SE CUMPLE** en estas tres columnas (W/m² y K/día, error completo frente a 4 ángulos). Pero son las mismas con las que se decidió.

**Comprobación con columnas nuevas, fijada el 28/12/2026 ANTES de medir** (condición de Carlos para conectar la radiación): siete columnas elegidas por regla en `herramientas/columnas_comprobacion.py`, con las 20 capas de M3N y ozono de 180 DU.
- Cuatro son celdas del último día de la simulación de P3N (3.21.0): la de más vapor, la de vapor mediano, la del suelo más caliente (335 K) y la del suelo más frío (239 K). Tres son extremas: cálida y muy húmeda (308 K), desierto (310 K, 10 % de humedad) y muy fría con inversión (235 K).
- **El mismo criterio:** flujos a menos de 2 W/m² en todos los niveles y calentamiento cuadrático medio de menos de 0,15 K/día hasta 4 hPa, en las siete.
- **Si alguna lo supera, se le dice a Carlos sin retocar nada**, y la radiación no se conecta hasta que decida.

**Resultado, MEDIDO en el PC de Carlos el 28/12/2026: el criterio NO SE CUMPLE. Cumplen seis columnas; falla la del suelo más caliente** (`outputs/metodo_k_comprobacion/validacion.txt`; error completo, con las tablas y dos ángulos, frente a línea a línea con 4 ángulos):

| Columna | Al espacio (W/m²) | Al suelo (W/m²) | Peor nivel (W/m²) | Calentamiento (K/día) |
|---|---|---|---|---|
| p3n_humeda | −1,25 | +0,92 | 1,41 | 0,122 |
| p3n_mediana | −0,59 | +1,06 | 1,24 | 0,106 |
| **p3n_caliente** | −2,20 | +2,02 | **2,58** | 0,132 |
| p3n_fria | −0,35 | +0,91 | 0,92 | 0,039 |
| calida_humeda | −0,80 | +1,11 | 1,11 | 0,023 |
| desierto | −0,88 | +1,89 | 1,89 | 0,037 |
| fria_inversion | −0,48 | +1,80 | 1,80 | 0,014 |

- **De dónde viene (medido):** el método solo, sin tablas, ya da 2,26 en esa columna: el fallo está sobre todo en el mapa fijo de 16 grupos (T9). La banda con más error es la del ozono, 980–1080 cm⁻¹ (1,13 W/m²). Tres ángulos en vez de dos lo dejan en 2,39: tampoco cumple.
- **Con Jacobi-1 da 2,01**, por compensación con el error del mapa. No es motivo para elegirlo.
- **El signo es el mismo en las siete:** sale de menos al espacio y llega de más al suelo.
- **Qué representa:** el suelo a 335 K, 22 K más que el aire. En ese instante de la simulación 3.21.0, el suelo pasa de 330 K en ~1 % de la superficie, de 320 K en ~4 % y de 310 K en ~9 %. LECTURA: el error crece con el suelo caliente; no se ha medido desde qué temperatura se pasa de 2 W/m².
- **No se ha retocado nada.** Decisión de Carlos (28/12/2026): medir cómo mejorar el reparto en grupos del infrarrojo, sin cambiar todavía ni el modelo ni las tablas; está de acuerdo con mejorarlo. La radiación sigue sin conectar.

**Las colisiones: los tramos solapados (4.4.0, aprobado por Carlos el 28/12/2026).** `fase52_luz.bandas_cia` y `k_cia`:
- **La misma banda a distintas temperaturas, con límites algo distintos** (O₂-O₂ y O₂-N₂ en 1,27 µm; O₂-N₂ en 6,4 µm; la fundamental del N₂): se tratan como una sola banda y se interpola en temperatura entre los bloques que cubren cada número de onda. No se suman.
- **O₂-O₂ desde 20 000 cm⁻¹:** el archivo trae dos medidas. Se usa la de Finkenzeller y Volkamer (2022, *J. Quant. Spectrosc. Radiat. Transf.* 279, 108063) desde 20 000 y la de Thalman y Volkamer (2013, *Phys. Chem. Chem. Phys.* 15, 15371) por debajo.
  - **Fuente:** es el reparto de la tabla 1 de HITRAN (`CIA_Readme_2024.pdf`, hitran.org/cia, sha256 694bd796… ✅): 16 644–19 628 y 20 000–33 670 cm⁻¹. La serie de 2022 mide además bandas débiles que faltaban (resumen del artículo ✅).
  - **Cuánto importa:** difieren un 11 % en la integral de 20 000 a 29 740 cm⁻¹ (a 293 K), pero solo ~10⁻⁵ de la luz de S3N.
- Un solape que no sea claramente de la misma banda sigue dando error, para no sumar dos veces.

**Los espectros (28/12/2026):** S3N (5420 K) y el Sol (5772 K) preparados. Las 14 bandas cubren el 99,95 % de la luz de S3N; por debajo de 213 nm, sin datos del ozono, queda el 0,016 %. Las huellas de los dos modelos del Sol están en `descargar_luz.HUELLAS`.

**Criterio para el método de las tablas de la luz (T25), fijado el 28/12/2026 ANTES de medir** 🔶 (lo propone Claude Code, por analogía con el del infrarrojo): luz directa sin dispersión ni nubes, suma de las 14 bandas, con μ0 = 1, 0,5 y 0,25, frente al línea a línea, en las tres columnas de prueba y en las siete de comprobación (`herramientas/medir_metodo_luz.py`):
- **Flujo:** error de menos de **2 W/m² en todos los niveles**, el mismo límite del infrarrojo.
- **Calentamiento:** error cuadrático medio de menos de **0,10 K/día** hasta 4 hPa: el de ecCKD con 16 términos en toda la luz (Hogan y Matricardi 2022, *J. Adv. Model. Earth Syst.* 14, e2022MS003033, §3 ✅; M3N usa 16 en cada banda).
- Si no se cumple, no se lanza el cálculo de las tablas de la luz: se le dice a Carlos, con las opciones, y no se ajusta ningún parámetro.

**Resultado de la luz, MEDIDO en el PC de Carlos el 29/12/2026: el criterio NO SE CUMPLE** (`outputs/metodo_luz/informe.txt`). No se han lanzado las tablas de la luz ni se ha retocado nada.
- **Luz directa al suelo:** siempre sale de menos. Con el sol en el cenit, entre −2,7 y −8,3 W/m² (la peor, p3n_humeda, de 1043); con μ0 = 0,5, entre −1,7 y −4,6; con μ0 = 0,25, entre −1,2 y −2,7.
- **Calentamiento:** hasta 0,21 K/día (límite, 0,10).
- **Está repartido:** ninguna banda pasa de −1,9 W/m². Las que más pesan son 5150–7700 y 12 850–16 000 cm⁻¹.
- **Causa probable (LECTURA):** la que describe ecCKD (Hogan y Matricardi 2022, §2.9 ✅). El k de cada grupo se promedia capa a capa con la luz de fuera; pero las capas de arriba ya han quitado la parte más absorbible, y abajo el k efectivo es menor. ecCKD lo corrige con un factor por presión y grupo, sacado de una columna mediana con μ0 = 0,5, y después optimiza las tablas con columnas de entrenamiento.

**Cómo mejorar el reparto en grupos: plan y regla, fijados el 29/12/2026 ANTES de medir** 🔶 (Carlos aprobó el 28/12 medirlo en el infrarrojo, sin cambiar el modelo ni las tablas). `herramientas/medir_grupos.py` hace una sola pasada línea a línea con celdas muy finas (cada grupo de hoy en 8 partes por profundidad, y por el gas que más absorbe); con sus sumas se evalúa después cualquier reparto.
- **Repartos por banda:** K16 (el de hoy), K32 y K64 (cada grupo en 2 o 4 por profundidad); G16 y G32 (8 o 16 por profundidad, por 2 según domine o no el gas principal de la banda; la idea de especializar grupos en un gas es de ecCKD, §2.7 ✅).
- **Para decidir se usan las diez columnas ya medidas**, que por eso no valdrán para comprobar: hará falta otro juego nuevo.
- **Objetivo del infrarrojo, con margen para el error de las tablas** (que sumó hasta ~0,3 W/m² y ~0,01 K/día): con dos ángulos y frente a 4, menos de **1,5 W/m²** en todos los niveles y **0,12 K/día**.
- **Regla:** desde K16 en todas las bandas se cambia cada vez la banda y el reparto que más reducen, por grupo añadido, el peor error **sumado sin compensar entre bandas**; se para al cumplir el objetivo. Así no se elige un reparto porque sus errores se cancelen.
- **En la luz, solo como diagnóstico:** los mismos repartos, con y sin la corrección de ecCKD §2.9 calculada en la columna de referencia de P3N. Objetivo: 1,5 W/m² y 0,08 K/día. Qué hacer con la luz lo decide Carlos.

**Resultado del infrarrojo, MEDIDO el 29/12/2026** (`outputs/grupos/informe_ir.txt`; método solo, sin el error de las tablas; dos ángulos frente a 4; las diez columnas). Control: con K16 sale lo mismo que en `medir_metodo_k.py`, con menos de 10⁻⁵ W/m² de diferencia en las bandas comprobadas (0, 1, 2, 6, 10 y 15).

| Reparto | Grupos | Peor flujo (W/m²) | Peor calentamiento (K/día) |
|---|---|---|---|
| K16, el de hoy | 256 | 2,28 | 0,123 |
| K32 en todas | 512 | 1,70 | 0,117 |
| K64 en todas | 1024 | 1,52 | 0,115 |
| G32 en todas | 512 | 1,60 | 0,084 |
| **El de la regla** | **352** | **1,45** | **0,094** |

- **El de la regla:** G32 en 500–630, 980–1080 y 1080–1180 cm⁻¹; K32 en 700–820, 1180–1390 y 1800–2080; G16 en 2390–2600; las otras nueve, como hoy. **Alcanza el objetivo.**
- **Más grupos por profundidad no bastan:** ni con 64 en todas las bandas se llega a 1,5. Lo que más ayuda es separar por el gas que domina, sobre todo en la banda del ozono (980–1080).
- **Aprobado por Carlos el 29/12/2026.** Todavía no se ha cambiado nada: en la versión siguiente se rehacen las tablas de esas siete bandas y se comprueban con columnas nuevas y el criterio de siempre (2 W/m² y 0,15 K/día).

**El reparto de 352 grupos, programado (4.5.0): `fase52_mapa.REPARTO_IR` y `repartir`.** Las tablas nuevas van en `~/Documentos/B3N/datos/tablas_k_4.5.0`; las nueve bandas que no cambian se copian de las anteriores, que se conservan.

**Comprobación, fijada el 29/12/2026 ANTES de calcular las tablas nuevas:** completo (tablas y dos ángulos) frente a línea a línea con 4 ángulos; menos de 2 W/m² en todos los niveles y menos de 0,15 K/día hasta 4 hPa.
- **Lo que decide:** siete columnas que no se han usado para elegir (`columnas_comprobacion.py --segundo-juego`). Cinco celdas de P3N: la de suelo más caliente respecto al aire, la de suelo más frío respecto al aire, la de menos vapor, la más alta y la del percentil 99 de temperatura del suelo. Dos casos extremos: desierto con el suelo a 335 K y el aire a 315 K, y templada a 293 K.
- **Además tienen que cumplir las diez de antes**, incluida p3n_caliente, la que falló.
- **Si alguna no cumple, se le dice a Carlos sin retocar nada.**

**RESULTADO, MEDIDO el 29/12/2026 en el PC de Carlos: SE CUMPLE en las siete columnas nuevas y en las diez de antes** (W/m² y K/día; `validar_tablas_ir.py`):

| Columna nueva | Peor nivel | Calentamiento rms |
|---|---|---|
| p3n_salto | 1,445 | 0,088 |
| p3n_inversion | 1,116 | 0,092 |
| p3n_seca | 0,888 | 0,033 |
| p3n_alta | 0,816 | 0,032 |
| p3n_p99 | 1,411 | 0,088 |
| desierto_caliente | 1,508 | 0,026 |
| templada | 0,939 | 0,024 |

- **Las diez de antes:** la peor es p3n_caliente, con 1,679 W/m² y 0,098 K/día (antes no cumplía: 2,58 W/m²).
- **El error no es al azar:** en las 17 columnas sale algo menos de infrarrojo al espacio que línea a línea (de 0,29 a 1,51 W/m²). Está dentro del criterio; hay que tenerlo en cuenta al recalibrar S3N.
- **13 de los 352 grupos quedan vacíos** (10 en 980–1080 cm⁻¹ y 3 en 1080–1180): a esas profundidades domina siempre el mismo gas, o nunca. Pesan cero y no se calculan; los usados son 339.
- **Coste, medido:** el infrarrojo de una columna de 30 capas pasa de 13,1 a 14,1 ms (**+7 %**; mediana de 400 repeticiones alternas, con el PC ocupado).

**Resultado de los repartos de la luz, MEDIDO el 29/12/2026** (`outputs/grupos/informe_luz.txt`; 14 bandas, diez columnas, μ0 = 1, 0,5 y 0,25; método solo, sin el error de las tablas). Objetivo: 1,5 W/m² y 0,08 K/día.

| Reparto | Grupos | Peor flujo (W/m²) | Peor calentamiento (K/día) |
|---|---|---|---|
| K16, el de hoy | 224 | 8,29 | 0,210 |
| K64 en todas | 896 | 4,42 | 0,139 |
| G32 en todas | 448 | 6,77 | 0,126 |
| El mejor de la regla | 688–800 | 3,47 | 0,119 |
| K16 con la corrección de ecCKD §2.9 | 224 | 34,9 | 0,306 |

- **Ningún reparto de los previstos alcanza el objetivo**, con la corrección o sin ella.
- **La corrección de ecCKD §2.9, tal como está programada aquí** (un factor por capa y grupo sacado de la columna de referencia), **empeora mucho las columnas frías y secas** (polar, 34,9). LECTURA: la columna de referencia es húmeda, y su factor no vale donde casi no hay vapor. No dice nada de ecCKD, que además optimiza sus tablas.

**Diagnóstico añadido DESPUÉS de ver ese resultado** (no estaba en el plan; mismas sumas, `outputs/grupos/diag*.py`):
- **Qué falta:** separar los grupos por el gas que más absorbe. Con 128 tramos por profundidad sin separar gases quedan 4,22 W/m²; separándolos, 1,16 y 0,050 K/día.
- **Cortes a medida:** en cada banda y gas dominante, tramos contiguos de profundidad elegidos por programación dinámica para que sea mínima la suma de los peores errores de cada tramo, sin compensar entre tramos. Los grupos se dan donde más error quitan.

| Grupos | Peor flujo (W/m²) | Peor calentamiento (K/día) |
|---|---|---|
| 250 | 1,93 | 0,078 |
| 300 | 1,72 | 0,066 |
| 350 | 1,60 | 0,061 |
| **409** | **1,499** | **0,059** |
| 900 | 1,29 | 0,054 |

- **¿Solo valen para las columnas con las que se eligen?** Eligiendo los cortes con cinco columnas y midiendo en las otras cinco, en tres repartos distintos, con 409 grupos: 1,48–1,51 W/m² en las no usadas, frente a 1,47–1,50 en las usadas.
- **No es la comprobación definitiva:** esa se hará con las tablas y con el segundo juego de columnas. No se ha cambiado el modelo ni las tablas; decide Carlos.

**Aprobado por Carlos el 29/12/2026: usar el reparto de 409 grupos en la luz**, calcular sus tablas y comprobarlas con las siete columnas nuevas, sin conectar nada al modelo.

**Comprobación de la luz, fijada el 29/12/2026 ANTES de calcular las tablas:** luz directa con las tablas terminadas frente a línea a línea, μ0 = 1, 0,5 y 0,25; menos de **2 W/m²** en todos los niveles y menos de **0,10 K/día** hasta 4 hPa (el criterio de siempre).
- **Lo que decide:** las siete columnas del segundo juego, que no se han usado para elegir los cortes. Además tienen que cumplir las diez de antes.
- **Si alguna no cumple, se le dice a Carlos sin retocar nada.**
- **Los cortes son para el aire de P3N:** si se cambia mucho la composición, hay que volver a comprobarlos.

**RESULTADO, MEDIDO el 30/12/2026 en el PC de Carlos: SE CUMPLE en las siete columnas nuevas y en las diez de antes** (`validar_tablas_luz.py`; el peor de los tres μ0, W/m² y K/día):

| Columna nueva | Peor nivel | Calentamiento rms |
|---|---|---|
| p3n_salto | 1,31 | 0,058 |
| p3n_inversion | 1,36 | 0,060 |
| p3n_seca | 1,14 | 0,058 |
| p3n_alta | 1,13 | 0,060 |
| p3n_p99 | 1,25 | 0,058 |
| desierto_caliente | 1,55 | 0,014 |
| templada | 1,15 | 0,013 |

- **Las diez de antes:** la peor en flujo es la polar, 1,57 W/m²; en calentamiento, p3n_fria y p3n_caliente, 0,058 K/día.
- **El error no es al azar:** en las 17 columnas llega al suelo algo menos de luz que línea a línea (de 0,24 a 1,57 W/m²).
- **Qué no se ha comprobado aquí:** la dispersión (Rayleigh y nubes). El criterio es solo de la luz directa.
- **Cálculo:** 10 h 11 min (mapas, 1 h 50 min; 3528 casillas, 8 h 21 min). Tablas en `~/Documentos/B3N/datos/tablas_k_4.5.0/luz`.
- **Coste, medido:** `TablasLuz.flujos` tarda 203 ms por columna de 30 capas y ángulo, grupo a grupo en Python; el infrarrojo, 14 ms. Hay que acelerarla antes de conectarla.
- **El perfil de Voigt (4.6.0):** lejos del centro, su serie asintótica (NIST DLMF 7.12.1); cerca, la serie racional de Weideman 1994 (*SIAM J. Numer. Anal.* 31, 1497) con 40 términos, cuya fórmula se ha leído ✅ en Al Azah y Chandler-Wilde (arXiv:2010.05659, ec. 79); el original no se ha leído. Comprobado contra scipy.

**La óptica de las gotas en las 14 bandas de la luz: criterios, fijados el 30/12/2026 ANTES de medir** 🔶 (los propone Claude Code). Con los índices de T17 y el promedio de T18, pesado con el espectro de S3N integrado en cada tramo.
- **Convergencia numérica** (números de onda por banda y radios por población), frente a un cálculo con muchos más puntos: β a menos del 0,1 %, 1 − ω a menos del 1 % y g a menos de 0,001, en las 14 bandas y con r_e = 4, 10 y 40 µm.
- **La rejilla de la tabla** (radios efectivos y temperaturas), midiendo a mitad de camino entre nodos: la luz reflejada y la absorbida por una nube sola, sumando las 14 bandas, a menos del 0,1 % de la luz que llega, con 10, 50, 100 y 300 g/m² de agua y μ0 = 1, 0,5 y 0,25.
- **El promedio de banda de T18** con nubes gruesas se mide frente al cálculo espectral, sin límite fijado: es para conocerlo.

**RESULTADO (4.7.0, 30/12/2026, MEDIDO en el PC de Carlos con `validar_optica_gotas_luz.py`): los dos criterios SE CUMPLEN**, a la segunda. La tabla es `datos/optica_gotas_luz.npz` (14 bandas, 15 radios de 2 a 40 µm, 5 temperaturas).
- **Convergencia:** peor β, 0,004 %; peor 1 − ω, 0,84 %; peor g, 3·10⁻⁵.
- **Rejilla:** peor error de la nube, 0,043 % de la luz que llega.
- **La primera tabla no cumplía** ninguno de los dos (1 − ω, 2,0 %; rejilla, 0,31 %). El límite no se ha tocado. Se corrigieron las causas:
  - **1 − ω en el visible** (10⁻⁷–10⁻⁵) lo ponen en buena parte resonancias muy estrechas de la gota. Con los mismos radios en todos los números de onda, el error llegaba al 70 %. Ahora la rejilla de radios se desplaza en cada número de onda, y por encima de 16 000 cm⁻¹ hay 640 × 8400 gotas por casilla.
  - **Un defecto de T17 por encima de 273 K.** Hale y Querry (nodo de 298 K) da un punto cada 0,2 µm entre 1 y 2,6 µm y se salta las bandas del agua de 1,45 y 1,94 µm.

    | k a | Rowe et al., 273 K | Segelstein 1981, 25 °C | Hale y Querry, interpolado |
    |---|---|---|---|
    | 1,45 µm | 3,77·10⁻⁴ | 3,63·10⁻⁴ | 1,22·10⁻⁴ |
    | 1,94 µm | 2,07·10⁻³ | 1,91·10⁻³ | 5,73·10⁻⁴ |

    (Los tres, leídos de los archivos de refractiveindex.info, mismo commit ✅.) **T17, corregida:** entre 0,667 y 2,6 µm, solo Rowe et al., cuyo k es ahí el mismo a sus cuatro temperaturas. Limitación: en esas longitudes de onda no hay efecto de la temperatura. El infrarrojo térmico (> 3 µm) y su tabla no cambian.
  - **Radios:** se añaden 2,5, 3,5 y 5 µm.
- **T18 con nubes gruesas (nube sola, sin gases):** el promedio de banda exagera lo que absorbe la nube, hasta +1,8 % de la luz que llega (25 µm, 300 g/m²), y refleja de menos, hasta −1,2 %. Con los gases encima se mide abajo.
- **Mie compilado (`_mie_nb`):** unas 85 veces más rápido, igual que el de Python al redondeo (2·10⁻¹⁵). Comprobado además con aritmética de 80 bits y ψ por recurrencia hacia abajo, hasta x = 7000: diferencia relativa ≤ 2·10⁻¹⁰ en Q_ext y ≤ 3·10⁻⁸ en la absorción.
- **La luz de una columna (`fase52_onda_corta.columnas`):** las mismas ecuaciones, sumando capas y compiladas. `TablasLuz.flujos` pasa de ~200 ms a ~5 ms (30 capas, 409 grupos, un ángulo); diferencia máxima, 2·10⁻¹⁵. Evita además un caso singular de `columna` (ω = 1/4 con g = 0).

**La luz con dispersión (Rayleigh y nubes): criterio, fijado el 30/12/2026 ANTES de medir** 🔶 (lo propone Claude Code). `herramientas/medir_dispersion_luz.py`: `TablasLuz` con las tablas terminadas frente al mismo dos flujos resuelto número de onda a número de onda. Lo que se mide es el error de los grupos y del promedio de banda de las gotas (T18); el del propio dos flujos es igual en los dos y no se ve aquí.
- **Casos:** cielo despejado; nube baja de 100 g/m² (~850 hPa); nube baja gruesa de 300 g/m²; nube media de 50 g/m² (~500 hPa). Gotas de 10 µm, suelo con albedo 0,2, μ0 = 1, 0,5 y 0,25.
- **Se cumple si** la luz que sube y la que baja difieren en menos de **2 W/m²** en todos los niveles, y el calentamiento cuadrático medio (hasta 4 hPa, sin contar las capas con nube) en menos de **0,10 K/día**. Es el mismo criterio que sin dispersión.
- Lo que absorbe la nube se da aparte. Si algo no cumple, se dice sin retocar nada.

- **Si no se cumple con nubes, regla fijada el 30/12/2026 ANTES de ver el resultado:** se miden, por este orden, (B) el mismo promedio de T18 en cada **grupo** de las tablas en lugar de en cada banda, con la luz de S3N que cae en cada grupo, y (C) lo mismo con el promedio «grueso» (la reflexión de una nube de espesor infinito, Edwards y Slingo 1996 ⚠️). Se propone la primera que cumpla; si ninguna cumple, se dice. No se ajusta ningún parámetro.

**RESULTADO (30/12/2026, MEDIDO en el PC de Carlos, 14 bandas y tres columnas; referencia: 145 millones de números de onda, 1 h 55 min): con cielo despejado SE CUMPLE; con nubes, NO SE CUMPLE con ninguno de los tres promedios.** Peor error de flujo de las tres columnas y los tres ángulos (W/m²; límite, 2):

| Promedio de las gotas | Despejado | Baja, 100 g/m² | Baja, 300 g/m² | Media, 50 g/m² |
|---|---|---|---|---|
| Por banda (T18) | 1,69 | 10,24 | 15,57 | 8,32 |
| (B) por grupo, fino | 1,69 | 3,44 | 6,69 | 3,24 |
| (C) por grupo, grueso | 1,69 | 1,26 | 1,32 | **3,12** |

- El calentamiento fuera de la nube cumple siempre (peor, 0,028 K/día; límite, 0,10).
- El promedio por banda exagera lo que absorbe la nube hasta en 19 W/m². El fino por grupo, hasta en 8,3; el grueso se queda corto hasta en 4,9.
- **LECTURA:** dentro de un mismo grupo hay números de onda en los que el agua líquida absorbe mucho y otros en los que casi no absorbe (sobre todo en 6150–7700 cm⁻¹). Un solo valor no sirve a la vez para nubes finas y gruesas.

**(D) Subgrupos de nube: regla fijada el 30/12/2026 ANTES de medirla** 🔶 (la propone Claude Code; se piensa después de ver B y C, y por eso se valida con casos nuevos). Cada grupo se parte en N partes con la misma luz, ordenando sus números de onda por lo que absorben las gotas (s² = (1 − ω)/(1 − ωg)). El gas es el mismo en todas; las gotas, el promedio fino de cada parte. No tiene parámetros que ajustar: solo N, y al crecer N debe converger.
- **Exploración**, con los casos de arriba: N = 2, 3 y 4. Se elige el menor que cumpla.
- **Validación**, con una referencia nueva que no se ha visto: gotas de 5 µm y 200 g/m² a ~850 hPa; gotas de 20 µm y 100 g/m² a ~700 hPa; dos nubes a la vez (10 µm: 100 g/m² a ~850 hPa y 50 g/m² a ~500 hPa); las tres con suelo de albedo 0,06 y los mismos μ0. Mismo criterio: 2 W/m² y 0,10 K/día.
- Si no cumple en la validación, se dice.

**RESULTADO de (D) (30/12/2026, MEDIDO en el PC de Carlos): SE CUMPLE, también en los casos nuevos.** Peor error de flujo de las tres columnas y los tres ángulos (W/m²; límite, 2):

| Partes por grupo | Despejado | Baja, 100 | Baja, 300 | Media, 50 | *5 µm, 200* | *20 µm, 100* | *Dos nubes* |
|---|---|---|---|---|---|---|---|
| 1 (= B) | 1,69 | 3,44 | 6,69 | 3,24 | *5,99* | *3,43* | *5,27* |
| 2 | 1,69 | 1,52 | 2,70 | 1,60 | *2,69* | *1,62* | *2,23* |
| 3 | 1,69 | 1,14 | 1,91 | 1,37 | *1,97* | *1,34* | *1,63* |
| 4 | 1,69 | 1,04 | 1,37 | 1,24 | *1,48* | *1,19* | *1,31* |
| 8 | 1,69 | 1,04 | 1,01 | 1,11 | *1,13* | *1,05* | *1,04* |
| **4, con la tabla definitiva** | **1,69** | **1,04** | **1,39** | **1,22** | ***1,51*** | ***1,25*** | ***1,30*** |

(En cursiva, los casos de la validación.) El calentamiento fuera de la nube: peor, 0,021 K/día con la tabla definitiva (límite, 0,10). Al crecer N, el error de lo que absorbe la nube tiende a cero.
- **Se usan 4 partes, no 3.** La regla daba 3, que cumple, pero con 0,03 W/m² de margen antes de interpolar en la tabla. Es un cambio hacia más precisión, no para poder cumplir.
- **La referencia nueva** no usa todos los números de onda: uno de cada 101 por debajo de 7700 cm⁻¹, uno de cada 11 entre 7700 y 12 850 y todos por encima. Medido con los casos de antes frente a la referencia completa: ≤ 0,002 W/m² en cada banda. (Uno de cada 101 en todas daba 0,23 W/m² y se descartó.)
- **La tabla** (`datos/optica_gotas_luz_grupos.npz`, `generar_optica_gotas.py --luz --grupos`, ~1 min): cada grupo de `tablas_k_4.5.0/luz` y sus 4 partes. **Solo vale para esas tablas:** guarda su reparto de la luz para comprobarlo. `validar_optica_gotas_grupos.py`, con el límite de la tabla por banda (0,1 % de la luz que llega): interpolación, 0,029 %; convergencia, 0,003 %.
- **Limitación:** por encima de 7700 cm⁻¹, lo que absorben las gotas en esta tabla no está tan convergido como en la tabla por banda: difieren hasta el 1,1 % (8050–12 850 cm⁻¹), el 3,8 % (visible) y el 17 % (29 000–38 000). Ahí 1 − ω es minúsculo y en la luz de la columna no se nota (el 0,003 % de arriba).
- **Coste, medido** (30 capas, un ángulo): 2,7 ms sin nubes y 4,9 ms con ellas.
- **Lo que no se ha medido:** el error del propio dos flujos (frente a muchos ángulos), las nubes de hielo y las de cobertura parcial.

**Las nubes de agua en el infrarrojo: criterio, fijado el 30/12/2026 ANTES de medir** 🔶 (lo propone Claude Code). `herramientas/medir_nubes_ir.py`: las tablas de 352 grupos con los dos ángulos de T19 frente al línea a línea con 4 ángulos. La nube solo absorbe y emite, con espesor β(1 − ω): la dispersión en el infrarrojo no se mide aquí.
- **Casos de exploración**, gotas de 10 µm: 20 y 100 g/m² a ~850 hPa; 10 y 30 g/m² a ~500 hPa. Se incluyen nubes finas porque con más de unos 50 g/m² la nube ya es casi un cuerpo negro y el promedio importa poco.
- **Casos de validación**, que no se miran hasta haber elegido: gotas de 5 µm y 10 g/m² a ~700 hPa; gotas de 20 µm y 40 g/m² a ~600 hPa; dos nubes a la vez (10 µm: 20 g/m² a ~850 hPa y 10 g/m² a ~500 hPa).
- **Se cumple si**, en las tres columnas, los flujos difieren en menos de **2 W/m²** en todos los niveles y el calentamiento cuadrático medio (hasta 4 hPa, sin las capas con nube) en menos de **0,15 K/día**: el criterio de T9.
- **Regla:** se prueban, por este orden, el promedio por banda (T18), por grupo, y por grupo en 2 y en 4 partes. Se propone el primero que cumpla en la exploración y se comprueba en la validación. No se ajusta ningún parámetro.
- La referencia usa una muestra de los números de onda; su error se mide sin nubes, frente a la referencia completa de `medir_metodo_k.py`.

**RESULTADO (4.8.0, 30/12/2026, MEDIDO en el PC de Carlos, 3,5 min): SE CUMPLE con el promedio por banda (T18), en la exploración y en la validación.** Peor de las tres columnas (límites: 2 W/m² y 0,15 K/día):

| Caso | Peor flujo (W/m²) | Calentamiento (K/día) | Error de lo que gana la nube (W/m²) |
|---|---|---|---|
| Despejado | 1,02 | 0,030 | — |
| Baja, 20 g/m² | 0,80 | 0,031 | +0,86 |
| Baja, 100 g/m² | 0,80 | 0,032 | +0,84 |
| Media, 10 g/m² | 0,65 | 0,028 | +0,62 |
| Media, 30 g/m² | 0,57 | 0,029 | +0,37 |
| *Validación: 5 µm, 10 g/m²* | *1,00* | *0,027* | *−0,63* |
| *Validación: 20 µm, 40 g/m²* | *0,58* | *0,030* | *+0,50* |
| *Validación: dos nubes* | *0,53* | *0,028* | *+0,59* |

- **Por grupo o por partes casi no mejora** (media de 10 g/m²: de 0,65 a 0,49; las demás, menos de 0,1 de diferencia): no hace falta. En la luz sí hacía falta.
- **La muestra** (uno de cada 101 números de onda) mete 0,03 W/m², medido sin nubes; sin nubes salen los mismos errores que ya daba `validar_tablas_ir.py`.
- **En las tablas:** `TablasInfrarrojo.flujos(tau_nube=...)`, el espesor β(1 − ω) de cada banda y capa. Sin él, el resultado es idéntico bit a bit.
- **Lo que no se ha medido:** la dispersión del infrarrojo en las gotas (aquí la nube solo absorbe y emite, también en la referencia), el hielo y las nubes de cobertura parcial.

**La dispersión del infrarrojo en las gotas: regla, fijada el 30/12/2026 ANTES de medir** 🔶 (la propone Claude Code). `herramientas/medir_dispersion_ir.py`.
- **Referencia:** con los espesores de las tablas, un cálculo propio con 8 ángulos por hemisferio, la función de fase de Henyey y Greenstein (con el recorte delta-M) y la dispersión iterada hasta converger. El **efecto** es ese cálculo menos el mismo con la nube que solo absorbe.
- **Error total** de cada forma de tratarla = lo que da el modelo (dos ángulos) − (línea a línea con nube que solo absorbe, ya guardado + efecto). Mismos casos que arriba y mismo criterio: 2 W/m² y 0,15 K/día.
- **Se prueban, por este orden:** (0) no tratarla; (1) el espesor corregido de Chou et al. 1999 (*J. Climate* 12, 159 ✅, ecs. 11 y 13): β(1 − ωf), con f = 1 − b y b = 1 − (0,5 + 0,3738 g + 0,0076 g² + 0,1186 g³); (2) un dos flujos con dispersión. Se propone la primera que cumpla en la exploración y se comprueba en la validación. No se ajusta nada.

**RESULTADO (4.9.0, 30/12/2026, MEDIDO en el PC de Carlos): la dispersión importa y hay que tratarla. (0) y (1) NO CUMPLEN; (2), el dos flujos con dispersión, SE CUMPLE**, también en la validación. Peor error de flujo de las tres columnas (W/m²; límite, 2):

| Caso | Efecto de la dispersión: al espacio / al suelo | (0) Sin tratarla | (1) Chou 1999 | (2) Dos flujos con dispersión |
|---|---|---|---|---|
| Baja, 20 g/m² | −1,8 a −2,6 / +2,2 a +2,6 | 3,62 | 2,95 | **1,40** |
| Baja, 100 g/m² | −1,6 a −2,2 / +0,3 a +0,5 | 3,17 | 3,04 | **1,50** |
| Media, 10 g/m² | −4,6 a −4,9 / +1,6 a +2,7 | 6,33 | 3,19 | **0,96** |
| Media, 30 g/m² | −3,9 a −4,3 / +1,4 a +1,9 | 5,51 | 3,75 | **1,31** |
| *Validación: 5 µm, 10 g/m²* | *−4,4 a −5,1 / +3,1 a +3,9* | *6,15* | *4,19* | ***1,61*** |
| *Validación: 20 µm, 40 g/m²* | *−1,7 a −2,1 / +0,9 a +1,3* | *2,79* | *2,05* | ***0,84*** |
| *Validación: dos nubes* | *−4,7 a −5,1 / +1,9 a +2,3* | *6,25* | *3,62* | ***1,31*** |

- El calentamiento cumple con las tres (peor de (2), 0,033 K/día).
- **Qué es (2)** (`fase52_infrarrojo.dos_flujos_dispersion`): los dos ángulos de T19, cada uno resuelto por separado, con absorción β(1 − ω) y retroceso βω(1 − g)/2 (dos flujos hemisférico, Toon et al. 1989 ⚠️). Sin nubes da lo mismo que `dos_flujos`. En las tablas: `TablasInfrarrojo.flujos(tau_nube=..., retro_nube=...)`. Cuesta 0,4 ms más por columna.
- **El sesgo:** deja salir al espacio entre 0,5 y 1,6 W/m² de menos con nubes, del mismo lado que sin ellas (0,5–0,7).
- **La referencia**, comprobada: sin dispersión da lo de `dos_flujos`; a temperatura uniforme, el cuerpo negro; y el albedo de una nube infinita, el de la función H de Chandrasekhar. Con 12 ángulos y más partes cambia ≤ 0,02 W/m². Limitación: usa Henyey-Greenstein, no la función de fase de Mie completa, y los grupos de las tablas.

**La óptica del hielo: decisiones de Carlos (30/12/2026) y criterio.**
- ✅ **APROBADO por Carlos el 30/12/2026 («Lo apruebo todo»): la mezcla de 9 formas de cristal muy rugosas** (Baum et al. 2014, *J. Quant. Spectrosc. Radiat. Transfer* 146, 123 ⚠️), con el archivo de 128 KB de ecRad (`datos/hielo_ecrad`, Apache 2.0). Ya no hace falta la base de 26,5 GB.
- **Comparación hecha antes de elegir** (exploratoria; nube de hielo a ~250 hPa, columna «ref», r_e = 30 µm, media de día y noche, W/m²): con 30 g/m², +43 (mezcla), +43 (columna hexagonal rugosa) y +47 (lisa); con 100 g/m², +33, +26 y +34. Las tres, de los archivos de ecRad; las columnas son de la parametrización de Fu. En CAM5, cambiar de forma movió el efecto neto de las nubes entre −1,93 y +1,03 W/m² (Yi 2022, *Sci. Rep.* 12, 10539 ✅).
- **Limitación:** son cristales de nubes de la Tierra. Con los tamaños de la fórmula aprobada, la mezcla queda entre las dos columnas en la luz, pero atrapa menos infrarrojo que ambas: no es «la de en medio» en todo. La razón de la elección es que sale de medidas.
- ✅ **APROBADO por Carlos el 30/12/2026: el radio efectivo, con la fórmula de Sun 2001** ⚠️ (corrige a Sun y Rikus 1999; depende de la temperatura y del hielo por m³; constantes leídas en ecRad ✅), **sin el mínimo por latitud del IFS** (20 + 40 cos(latitud) µm de diámetro). Aquí el mínimo es de 20 µm de diámetro (13 µm de radio) en todas partes: la latitud no es una causa física y en P3N no vale suponerla. En el código, `radio_efectivo_hielo_um`.
- **Validación, criterio fijado el 30/12/2026 ANTES de medir:** el mismo de las nubes de agua (2 W/m² en todos los niveles; 0,10 K/día en la luz y 0,15 en el infrarrojo, sin las capas con nube), con el mismo método ya elegido (4 partes por grupo en la luz; por banda y dos flujos con dispersión en el infrarrojo) y en las tres columnas. Casos: 10 g/m² con r_e = 20 µm a ~250 hPa; 30 g/m² con 30 µm a ~250 hPa; 150 g/m² con 40 µm a ~300 hPa; y dos nubes, 30 g/m² con 25 µm a ~250 hPa y 80 g/m² con 50 µm a ~450 hPa. Como no se elige nada, no hay casos aparte. Si no cumple, se dice.

**Los cristales de más de 60 µm: método y criterio, fijados el 30/12/2026 ANTES de medir.**
- **El problema:** los datos llegan a 60 µm y la fórmula de Sun 2001 da hasta 100,7. Cortar en 60 da errores de 6–30 W/m² en la luz y de 1–13 en el infrarrojo (medido con la columna rugosa de Fu, r_e = 75 y 99 µm).
- **Candidatos**, de más sencillo a menos: (A) prolongar en línea recta en 1/r_e el β·r_e, ω y g, con la pendiente de los radios entre 0,6 y 1 veces el último, y anclada en él; (B) lo mismo en r_e; (C) sumar al último dato el cambio que da la columna rugosa de Fu entre 60 µm y r_e.
- **Pruebas**, con verdad conocida: las columnas de Fu rugosa y lisa cortadas en 60 µm, a 75 y 100 µm; y la propia mezcla cortada en 36 µm, a 45 y 60 (la misma proporción). (C) no se prueba con la rugosa, porque sería compararla consigo misma. Nubes de 50, 100 y 300 g/m² a ~450 hPa, en las tres columnas.
- **Criterio:** error ≤ 2 W/m² en lo que sube arriba y en lo que llega al suelo, en la luz (media de día y noche) y en el infrarrojo, en todas las pruebas. Se elige el primero que cumpla; si no cumple ninguno, se dice y no se extiende.

- **Resultado, 1.ª ronda: NO CUMPLE NINGUNO.** Peor error (W/m²): (A) 2,90 (columna lisa, 60→100, luz que llega al suelo; cumple a 75 µm); (B) 10,4; (C) 7,0. Cortar en el último radio, 37,5.
- **Causa medida:** β·r_e sale bien (≤ 1,4 % en las longitudes de onda miradas); falla la absorción en el infrarrojo cercano (a 1,6 µm y 100 µm de radio, 1−ω = 0,136 en vez de 0,159). Cuando el cristal absorbe poco, 1−ω crece casi en proporción al tamaño, y después se satura: una recta en 1/r_e se queda corta.
- **2.ª ronda, propuesta después de ver la 1.ª y fijada ANTES de medirla:** (D) como (A), pero 1−ω sigue una ley de potencias en r_e (recta en logaritmos, con la pendiente de los mismos radios). Como se diseña viendo la 1.ª ronda, además de repetirla tiene que cumplir pruebas nuevas: las columnas cortadas en 45 µm, a 75, y la mezcla cortada en 30, a 50, y en 24, a 40; con la nube a ~450 y a ~250 hPa. Mismo criterio de 2 W/m². Si no cumple, no se extiende.
- **Resultado, 2.ª ronda (30/12/2026): (D) NO CUMPLE**, así que **NO SE EXTIENDE: el tope sigue en 60 µm.** Repite bien las columnas 60→100 (peor, 1,05), pero se pasa por poco en las cortadas en 45 µm (2,06) y falla en la mezcla (hasta 9,2 a 45 µm, y sin resultado válido en las demás), porque en el visible 1−ω es casi cero y su pendiente en logaritmos no significa nada. (A), en las pruebas nuevas, tampoco cumple (peor, 3,6). No se prueban más variantes hasta que una pase.
- **Limitación declarada:** solo afecta donde la fórmula pasa de 60 µm (nubes de hielo cálidas y densas; p. ej. a 245 K, desde ~0,1 g/m³). Error de cortar, para nubes de 50–300 g/m² a ~450 hPa: hasta 17,5 W/m² con cristales de 75 µm y 37,5 con 100.
- Los guiones de estas dos rondas eran exploratorios y no están en el repositorio.

**RESULTADO de la óptica del hielo (4.10.0, 30/12/2026, MEDIDO en el PC de Carlos): CUMPLE en la luz y en el infrarrojo.**
- **Luz** (`medir_dispersion_luz.py --juego hielo`; cuatro nubes, tres columnas, tres alturas del sol): peor, **1,59 W/m²** (límite, 2) y 0,021 K/día (límite, 0,10).
- **Infrarrojo** (`medir_nubes_ir.py` y `medir_dispersion_ir.py --juego hielo`): con el dos flujos con dispersión, peor, **0,97 W/m²** y 0,030 K/día (límites, 2 y 0,15). Sin tratar la dispersión, 6,16; con la aproximación de Chou, 3,89: no cumplen. Solo por banda y sin dispersión en ninguno de los dos lados, 0,89. Error de la muestra, 0,03 W/m².
- **Alcance:** nubes de una o dos capas que cubren todo el cielo, con r_e de 20 a 50 µm. No mide si los cristales de P3N son como los de los datos.
- **Sensibilidad a la forma** (`medir_forma_hielo.py`; nubes de 5–128 g/m² a ~250 y ~450 hPa, r_e de la fórmula): el efecto neto de la nube cambia respecto a la mezcla entre −4,9 y +1,1 W/m² con la columna rugosa y entre +1,3 y +7,7 con la lisa. Es local, bajo cielo cubierto; en la media del planeta se medirá con las nubes en el modelo.

**Gotas sobre tierra: la medida directa que faltaba (leída el 30/12/2026).** Cecchini et al. 2016 (*Atmos. Chem. Phys.* 16, 7029, tabla 2 ✅, PDF original): avión G-1 en la Amazonia en la estación húmeda (febrero–marzo de 2014), nubes de agua fuera de la contaminación de Manaos.

| Altura en la nube (0 % = base, 100 % = 0 °C) | Limpias (gotas/cm³) | Dentro de la contaminación |
|---|---|---|
| 0–20 % | **127 ± 131** | 317 ± 190 |
| 20–50 % | **81,6 ± 77,4** | 360 ± 276 |
| 50–100 % | 7,64 ± 14,9 (ya llueven) | 191 ± 203 |

- Núcleos de condensación en ese aire limpio: 107 cm⁻³ con el 0,23 % de sobresaturación y 148 cm⁻³ con el 0,5 % (§3 ✅).
- **LECTURA:** apoya la propuesta 🔶 de **~100 gotas/cm³** sobre tierra (rango razonable, 80–130), frente a ~51 en el mar. Son cúmulos de una sola región y con mucha dispersión.
- ✅ **APROBADO por Carlos el 30/12/2026: 100 gotas/cm³ sobre tierra en P3N** («Si crees que es lo más riguroso y razonable, sí»). Con prueba de sensibilidad a 80 y 130 cuando las nubes estén en el modelo: el radio efectivo cambia +7,7 % y −8,4 %. El modo Tierra sigue con las del IFS (~313). En el código, `fase52_optica_nubes.GOTAS_TIERRA_P3N`; la k de Martin, la de tierra (0,69), que es de aire continental de hoy ⚠️.

**Lo que queda pendiente de la 5.2, en orden:**
- **El infrarrojo por bandas** con las tablas k y el dos flujos que ya tiene M3N (T5).
- **Los datos:**
  - las líneas de HITRAN, que se descargan en el PC de Carlos;
  - el continuo MT_CKD;
  - las propiedades ópticas de las gotas y el hielo de las nubes, que tienen sus propias fuentes, por decidir.
- **Las nubes** (§3.4) y el **acoplamiento** (§3.5).
- **La validación del modo Tierra** (§4), con su criterio fijado antes.

**Lo que necesita a Carlos:**
- La elección de (B) y del §2.
- Más adelante, descargar en su PC las líneas de HITRAN con una cuenta gratuita, porque desde el entorno de la IA no se llega a hitran.org (comprobado: sin respuesta).
