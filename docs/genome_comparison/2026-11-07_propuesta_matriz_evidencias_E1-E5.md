# Matriz de evidencias E1–E5 para presencia/ausencia genómica — evaluación preliminar

> **PROPUESTA EN EVALUACIÓN. No forma parte del protocolo vigente.** La nota evalúa si la matriz es viable a partir del piloto tBLASTn. No modifica el pipeline, los parámetros ni los resultados. Ninguna categoría ni umbral de esta nota está aprobado.

- **Fecha:** 2026-11-07
- **Base:** piloto de presencia/ausencia (`results/genome_comparison/pilot_presence_absence/`; informe en `reports/pilot_report.md`).
- **Convención de evidencia:**
  - **[V]** verificado en las tablas o scripts del piloto.
  - **[R]** reconstruido en una exploración temporal fuera del repositorio (no se guardó; ver §6).
  - **[I]** interpretación no comprobada.

---

## 1. Objetivo de la matriz

Registrar por separado las evidencias que permiten decidir si una proteína sin correspondencia proteómica (`sin_correspondencia_detectable`) tiene una región homóloga en el genoma de la otra cepa, y en qué condiciones. Dos niveles:

1. Registro de evidencias, sin interpretación biológica.
2. Evaluación integrada.

Que no haya alineamiento no se interpreta como ausencia biológica.

## 2. Resumen de E1–E5

| Dim. | Contenido propuesto | Estado en el piloto |
|---|---|---|
| E1 Similitud | Bitscore, E-value, identidad y comparación con controles barajados individualizados | Métricas del mejor HSP global [V]. Los controles son 12 y se comparan contra un máximo global, no individual [V] |
| E2 Cobertura | Cobertura no redundante, continuidad, fragmentación del alineamiento frente a fragmentación génica | Cobertura combinada por locus, marcos, codones de parada y colinealidad [V]. Huecos entre HSP: no registrados [V] |
| E3 Ubicación | Replicón, coordenadas, orientación; ventana de ±2 genes; conservado / parcial / no identificable | Coordenadas y hebra del locus [V]. Flancos = RBH más próximo a cada lado, **no** ventana de ±2 [V]. Proyección BLASTn [V] |
| E4 Anotación | CDS, pseudogén, región no anotada, solape parcial, múltiples anotaciones | Feature de mayor solape y regla del 50 % [V]. «Múltiples anotaciones»: no registrado [V] |
| E5 Alternativas | Familias, duplicaciones, loci alternativos, alineamientos ambiguos | Número de loci, cociente del segundo locus, CDS solapada con socio RBH distinto [V]. Copias en el genoma de origen: no registrado [V] |

## 3. Observaciones metodológicas principales

1. **La unidad de evidencia debe ser el par (proteína, locus), no la proteína.** El piloto evalúa E2–E4 solo sobre el mejor locus global. Para relacionar similitud y contexto hace falta registrar, como mínimo, el mejor locus global y el mejor locus dentro del contexto sinténico. En la exploración, ambos difieren en 3 de 110 proteínas [R]:
   - QCY26563.1: control RBH; locus global BMD_1760 (180 bits) frente a un locus sinténico BMD_1792 (176 bits). En DSM hay dos copias casi idénticas.
   - ADF38613.1.
   - ADF38196.1.
2. **El ruido de los controles depende de la proteína.** Con 10 permutaciones por proteína, el máximo individual va de 23,5 a 37,7 bits y crece con la longitud: mediana de 26,9 en cortas, 28,9 en intermedias y 31,2 en largas [R].
   - El máximo global del piloto (31,2) es inferior al máximo individual de 19 de las 110 proteínas.
   - Cambia la lectura de 2 candidatos: QCY25733.1 y ADF38680.1 [R].
   - Un máximo de 10 valores es en sí mismo inestable: QCY25951.1 tiene una permutación de 37,0 frente a una mediana de 27,3 [R].
3. **La ventana de ±2 genes no es adecuada como unidad fija.** Los candidatos se agrupan en bloques de genes no compartidos, así que los vecinos inmediatos a menudo carecen de socio RBH [R]:
   - Ningún vecino anclado (0/4) en 8 de 20 candidatos cromosómicos NBRC, 5 de 20 DSM y todos los plasmídicos.
   - Anclas a ambos lados: 6 de 20 (NBRC), 9 de 20 (DSM) y 36 de 40 controles.
   - Con 2 anclas, la colinealidad es trivial.
   - Las anclas pueden ser incoherentes: en ADF38613.1, las dos anclas están a 1,13 Mb entre sí en NBRC.
4. **Hay que distinguir presencia en el locus de presencia en el genoma.**
   - QCY25951.1 (transposasa ISL3, con 8 copias idénticas en NBRC [R]) tiene 4/4 vecinos conservados y colineales en DSM. Entre las anclas −1 y +1 de DSM solo hay BMD_2977 (hipotética), y ningún HSP cae en ese intervalo [R].
   - En NBRC, la transposasa está entre dos CDS pseudo (EQG57_15765, EQG57_15775) [R].
   - [I] Es compatible con una inserción de un elemento IS en NBRC, pero no está demostrado: faltarían las repeticiones terminales y la duplicación del sitio diana.
5. **E2 y E4 se solapan en «fragmentación génica».** E2 puede describir la geometría (cambio de marco, huecos en consulta y destino, codones de parada). Que se trate de un gen fragmentado requiere además E4 (dos CDS o un pseudogén). Ejemplo:
   - QCY25294.1: 2 HSP con cambio de marco −1→−2, solape de 4 aa en la consulta y de 11 nt en el destino, sobre BMD_2310 y BMD_2309 [R]. Es compatible con un indel que separa dos ORF.
   - QCY28252.1: hueco de 81 aa en la consulta y cambio de marco sobre el pseudogén BMD_2946 [R]. El piloto no distingue si ese hueco es una deleción o una divergencia [I].
6. **Los estados de E4 no son simétricos entre direcciones.** NBRC tiene 145 CDS pseudo (PGAP 2019) y DSM 24 (anotación depositada en 2015) [V]. El mismo estado biológico puede aparecer como «pseudogén» en un genoma y como «región no anotada» en el otro [I].
7. **E5, tal como está planteada, mezcla mediciones e interpretaciones.**
   - «Familia» o «duplicación» son explicaciones.
   - Lo medible es: número de loci competidores y sus puntuaciones; si el locus está ocupado por el socio RBH de otra proteína; copias en el genoma de origen; pertenencia a un grupo ortólogo o familia.
   - El cociente del segundo locus ≥ 0,8 aparece en 7 de 40 controles RBH [V]. Por tanto, solo no es un indicador específico.

## 4. Viabilidad por dimensión

| Dim. | ¿Pertinente? | ¿Evaluable hoy? | Solapamientos | Qué falta | Modificación propuesta [I] |
|---|---|---|---|---|---|
| E1 | Sí | Parcialmente | E5 (puntuaciones de loci alternativos), E3 (similitud en contexto) | Ruido individual con más permutaciones; similitud del mejor locus sinténico | Calcular por locus. Usar bitscore frente al ruido individual como medida principal y el E-value solo como descriptor: depende de la longitud y del tamaño de la base, que es distinto en cada dirección. Valorar controles invertidos además de permutados, porque la permutación destruye la baja complejidad local |
| E2 | Sí | Sí, para la geometría del alineamiento | E4 (fragmentación génica) | Huecos entre HSP; región no alineada en coordenadas genómicas | E2 = geometría (cobertura por locus, huecos, marcos, codones de parada). La «fragmentación génica» pasa al nivel integrado. No usar `qcov_union_todos_hsp_pct`, que mezcla loci distintos |
| E3 | Sí, es la dimensión que separa locus ortólogo de homólogo | Parcialmente | E5 (locus alternativo) | Ventana basada en anclas; coherencia de distancias y orientación; estado «no evaluable» | Sustituir «±2 genes» por las k anclas RBH más próximas por lado, registrando los genes no anclados intermedios y la relación entre las distancias en origen y destino. Mantener la proyección BLASTn como evidencia independiente de los RBH. Separar «no evaluable» (p. ej., plásmidos frente a DSM, sin anclas) de «no conservado» |
| E4 | Sí, como descriptor del locus, no como evidencia de presencia | Sí | E2 | Lista de todas las features solapadas; solape mínimo para contar una feature | Registrar todas las features con su solape (fracción del locus y de la feature). Hay más de una feature en el locus en 10 de 110 proteínas, incluidos 4 controles RBH por solapes marginales con genes vecinos (p. ej., 17 nt en QCY28252.1) [R]. Es reproducible si se fijan la definición de locus, el conjunto de features y la regla de solape |
| E5 | Sí, pero redefinida | Parcialmente | E1, E3 | Copias en el proteoma de origen (búsqueda dentro de la misma cepa); familias (eggNOG-mapper 2.1.13 ya disponible, sin usar en el piloto) | Renombrar a «multiplicidad / unicidad» con variables medibles. Dejar la explicación alternativa para el nivel integrado. Hay copias exactas en el origen para 5 proteínas del piloto [R] |

## 5. Integración (nivel 2), sin categorías definitivas

Escenarios que las evidencias podrían distinguir [I]:

| Escenario | Combinación de evidencias | Ejemplo del piloto |
|---|---|---|
| Homólogo en locus sinténico, anotado (uno o varios ORF) | E1 muy por encima del ruido, E3 conservado, E4 CDS | QCY25294.1 (dos ORF en DSM) |
| Homólogo en locus sinténico, pseudogén | E1 alto, E3 conservado, E4 pseudogén; E2 con cambio de marco o hueco | QCY28252.1 |
| Homólogo en locus sinténico, región no anotada | E1 alto, E3 conservado, E4 ninguna feature | ADF38047.1, QCY26928.1 |
| Homología solo en otro locus | E1 > ruido; locus fuera del contexto; CDS ocupada por el socio RBH de otra proteína | QCY24790.1 |
| Contexto conservado sin señal en el intervalo | E3 conservado, E1 ≤ ruido dentro del intervalo | QCY25951.1 (con copias en otro lugar) |
| No concluyente | Sin señal y contexto no identificable o variable | QCY25762.1 |
| No evaluable | Falta la secuencia de destino comparable | Candidatos plasmídicos frente al ensamblaje cromosómico de DSM |

**Contradicciones previsibles:**
- Similitud alta con el socio RBH fuera del contexto y otra copia casi idéntica dentro (QCY26563.1).
- Contexto conservado con similitud cercana al ruido: divergencia frente a ausencia, sobre todo en proteínas cortas.
- CDS anotada con similitud débil.
- Resultados que cambian con SEG (ADF40603.1).
- Estados de anotación asimétricos entre las dos cepas.

**Casos que deberían quedar como no concluyentes:**
- Señal cercana al ruido individual.
- Contexto sin anclas a ambos lados.
- Elementos multicopia.
- Resultados dependientes de parámetros.

## 6. Limitaciones

- Las cifras [R] proceden de una exploración temporal que no se guardó en el repositorio: 10 permutaciones por proteína con `-seg no` contra las bases del piloto, ventana de ±2 genes, features múltiples, huecos entre HSP y duplicados exactos. Para usarlas habría que incorporarlas al pipeline después de aprobarlas.
- El piloto tiene 20 o 10 proteínas por grupo, así que las proporciones son orientativas.
- Las anclas RBH derivan de MMseqs2, igual que la clasificación que se quiere evaluar. Solo la proyección BLASTn (≥ 80 % de identidad) es independiente.
- tBLASTn no alinea a través de desplazamientos de marco. Distinguir deleción, divergencia u ORF no anotado requiere la secuencia de la región: extracción con `blastdbcmd`, y predicción de ORF o alineamiento con conciencia de marco (miniprot solo está en el entorno `busco` del disco interno).
- Sin plásmidos de DSM 319, E3 no es evaluable para las 278 candidatas plasmídicas.

## 7. Decisiones pendientes

**Decidibles con el piloto:**
- Usar el par (proteína, locus) como unidad.
- Registrar el mejor locus global y el sinténico.
- Ventana por anclas en lugar de por número de genes.
- Separar «no evaluable» de «no conservado».
- Listar todas las features.
- Retirar la cobertura global entre loci.
- Detectar copias en el origen.

**Requieren más datos o discusión:**
- Número de permutaciones y estadístico del ruido individual (máximo, cuantil o ajuste).
- Si se añaden controles invertidos.
- Número de anclas y criterios de «conservado» / «parcialmente conservado».
- Solape mínimo para contar una feature y la regla del 50 %.
- Criterios específicos para proteínas cortas.
- Tratamiento de elementos multicopia y de los plásmidos.
- Si se añade predicción de ORF o un alineador con conciencia de marco.
- Categorías finales del nivel 2.
