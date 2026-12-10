# Revisión dirigida de bloques funcionales de clase 2 — informe

- **Fecha:** 2026-11-08
- **Decisión que la autoriza:** Obsidian, `Decisiones/2026-11-08 Categorías funcionales descriptivas y revisión de bloques de clase 2.md`.
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`. Sin operaciones Git.
- **Script:** `results/genome_comparison/class2_block_review/scripts/review_class2_blocks.py` (python 3.11.14, pandas 2.3.3; ejecutar con `python -I`).
- **Datos:** solo los existentes. No se ejecutaron eggNOG-mapper, MMseqs2 ni tBLASTn, y no se cambió ninguna clase.

Marcas: **[O]** observado en las tablas · **[I]** interpretación de la revisión · **[P]** propuesta pendiente de aprobación.

Las categorías funcionales son **descriptivas**. Un veredicto «respaldada» indica que, con los datos disponibles, no se detectó en la otra cepa ni correspondencia genómica ni la misma función anotada. **No demuestra una diferencia fisiológica.**

## 1. Alcance

Primera fase aprobada: 11 bloques metabólicos, de transporte y de pared. Quedan para una segunda fase:

- la región de fago de 62 proteínas de NBRC (EQG57_23230–23535);
- los loci de toxinas e inmunidades.

| Bloque | Cepa | Rango | CDS | Candidatas | Clase 2 |
|---|---|---|---|---|---|
| B01 Etanolamina / microcompartimentos BMC | DSM | BMD_3655–3672 | 18 | 15 | 15 |
| B02 Fosfonatos (phnW, phnX) | DSM | BMD_3229–3231 | 3 | 3 | 3 |
| B03 lar y glucuronato | DSM | BMD_3417–3425 | 9 | 7 | 7 |
| B04 Inositol (iol) | DSM | BMD_3457–3469 | 13 | 7 | 7 |
| B05 ABC de aminoácidos ramificados (liv) | DSM | BMD_2938–2942 | 5 | 3 | 3 |
| B06 ycn / ycg | DSM | BMD_1807–1819 | 13 | 13 | 13 |
| B07 Polisacárido y transporte multidroga | DSM | BMD_1109–1121 | 13 | 11 | 8 |
| B08 Azúcares de superficie y ácidos teicoicos | NBRC | EQG57_05640–05825 | 38 | 32 | 30 |
| B09 PTS de galactitol | NBRC | EQG57_16905–16925 | 5 | 5 | 5 |
| B10 pdxA y vecinos | NBRC | EQG57_01355–01370 | 4 | 4 | 4 |
| B11 racD, MFS y reguladores | NBRC | EQG57_18700–18725 | 6 | 5 | 5 |
| **Total** | | | **127** | **105** | **100** |

**Los bloques incluyen las CDS intermedias que no son candidatas** (22), porque tienen correspondencia en la otra cepa y no deben quedar ocultas.

**Corrección durante la revisión:** B05 se amplió de BMD_2940–2942 a BMD_2938–2942. Las ATPasas del operón *liv* (BMD_2938–2939) no son candidatas, pero forman parte de la misma unidad funcional.

## 2. Método

### 2.1 Evidencia por proteína (`tables/block_proteins.tsv`)

Para cada CDS del bloque se registra:

- **Correspondencia global:** categoría v3, pareja RBH y clase de presencia-ausencia.
- **tBLASTn** (tablas de `presence_absence_full`):
  - mejor cadena en el locus correspondiente frente al ruido de cadena;
  - número de cadenas por encima del ruido (+10 bits, P3) **fuera** del locus;
  - mejor cadena fuera del locus, con la CDS de la otra cepa que solapa y su pareja RBH.
- **MMseqs2** (`mmseqs/*_vs_*.tsv`): mejor hit proteico en el proteoma de la otra cepa, con identidad, coberturas y e-value.
- **Función en la otra cepa:** si algún KO o EC de la proteína existe en el proteoma completo de la otra cepa. En ese caso se registra:
  - **homología:** si la proteína que lo aporta es homóloga detectable (hit MMseqs2 con e ≤ 1e-5 o cadena tBLASTn sobre el ruido en su CDS);
  - **pareja RBH:** si esa proteína tiene pareja RBH en la cepa de origen.

  Se excluyen las familias demasiado amplias para indicar la misma función: EC 2.7.13.3 (histidina quinasas) y K03406 (MCP).
- **Fiabilidad de la anotación**, según la clasificación funcional: definida (confianza alta o media), imprecisa (confianza baja) o desconocida.

### 2.2 Veredicto por proteína

| Veredicto | Criterio (en orden de prioridad) |
|---|---|
| conservada (RBH / similitud sin RBH) | No es candidata: tiene correspondencia en la categoría v3 |
| correspondencia en el locus (1x) | Candidata de clase 1 |
| homólogo en otro locus / no concluyente | Candidata de clase 3 / 4 |
| función presente en ambas cepas (copia adicional) | Clase 2; la proteína de la otra cepa con el mismo KO/EC es **homóloga** y tiene RBH en la cepa de origen |
| función presente en la otra cepa con otra proteína | Clase 2; homóloga **sin** RBH (posible sustitución por un homólogo) |
| actividad presente en ambas cepas (otra familia) | Clase 2; mismo KO/EC en una proteína **sin similitud detectable** que tiene RBH en la cepa de origen |
| actividad presente en la otra cepa (otra familia) | Ídem, sin RBH (posible sustitución no ortóloga) |
| homólogo distante en otro locus | Clase 2; cadena tBLASTn sobre el ruido fuera del locus, o hit MMseqs2 con e ≤ 1e-5 y cobertura ≥ 50 % |
| sin señal; contexto limitado | Clase 2 sin lo anterior y sin intervalo de anclas |
| sin correspondencia detectada | Clase 2 sin ninguna de las evidencias anteriores |

### 2.3 Veredicto por bloque

- El **núcleo funcional** son las candidatas con función definida (confianza alta o media).
- El **contexto** se obtiene así:
  - se toman las anclas RBH más cercanas a cada lado del bloque;
  - se localizan sus parejas en la otra cepa;
  - se listan las CDS del intervalo (`block_context.tsv`), junto con las CDS de la cepa de origen entre el bloque y las anclas (`CDS_flanco_origen`).

| Veredicto automático | Criterio |
|---|---|
| respaldada | Anclas colineales, núcleo ≥ 2 y ≥ 75 % del núcleo sin correspondencia |
| parcial | 25–75 % del núcleo sin correspondencia |
| parcial (función mayoritariamente presente) | < 25 % |
| dudosa | Núcleo < 2 |
| no resuelta | Sin anclas colineales |

Parámetros en `tables/parameters.tsv`.

**Revisión manual** (`tables/block_review_notes.tsv`, [I]): para cada bloque se leyó la evidencia proteína por proteína y se redactó:

- un veredicto revisado;
- la diferencia que queda respaldada;
- lo que está conservado o sustituido;
- las advertencias.

**El veredicto automático no se modificó**: el revisado se añade al lado.

### 2.4 Controles

`tables/consistency_checks.tsv`: 31 controles, 31 OK. [O]

- Cada bloque está en un solo replicón.
- Todas las proteínas tienen veredicto.
- Las candidatas conservan su clase.
- Los md5 de las 15 entradas son idénticos antes y después.

## 3. Resultados por proteína [O]

127 CDS en los 11 bloques (`tables/protein_verdicts_by_block.tsv`):

| Veredicto | Todas | Núcleo funcional (67) |
|---|---|---|
| sin correspondencia detectada | 64 | 40 |
| homólogo distante en otro locus | 27 | 17 |
| conservada (similitud sin RBH) | 16 | — |
| conservada (RBH) | 6 | — |
| función presente en ambas cepas (copia adicional) | 6 | 6 |
| correspondencia en el locus (1a) | 4 | — |
| actividad presente en ambas cepas (otra familia) | 3 | 3 |
| no concluyente (clase 4) | 1 | 1 |

- Fiabilidad de la anotación de las 105 candidatas: 67 definida, 21 imprecisa, 17 desconocida.
- No apareció ningún caso de «función presente con otra proteína sin RBH», «actividad en otra familia sin RBH» ni «contexto limitado». Todas las funciones encontradas en la otra cepa corresponden a genes que también están en la cepa de origen.

## 4. Resultados por bloque

| Bloque | Núcleo | Sin corresp. | Copia adicional / otra familia | Homólogo distante | Contexto | Automático | Revisado [I] |
|---|---|---|---|---|---|---|---|
| B01 eut/BMC | 11 | 7 | 2 | 2 | Intervalo vacío | parcial | **parcial**: módulo de microcompartimento respaldado; liasa central en ambas cepas |
| B02 phn | 3 | 1 | 0 | 2 | Intervalo vacío | parcial | **parcial**: solo phnX sin correspondencia |
| B03 lar | 5 | 4 | 1 | 0 | Intervalo vacío | respaldada | **respaldada** |
| B04 iol | 6 | 1 | 2 | 3 | Intervalo vacío | parcial (mayoritariamente presente) | **parcial**: segundo cluster iol en DSM; la vía está en ambas cepas |
| B05 liv | 3 | 3 | 0 | 0 | Intervalo vacío | respaldada | **respaldada** para permeasas y proteína de unión; ATPasas con similitud |
| B06 ycn/ycg | 4 | 3 | 0 | 1 | 26 CDS (8 RBH) | respaldada | **respaldada con reservas**: núcleo reducido, contexto reordenado |
| B07 polisacárido DSM | 7 | 2 | 2 | 2 | 36 CDS = B08 | parcial | **parcial**: locus compartido con contenido distinto (recíproco de B08) |
| B08 polisacárido NBRC | 18 | 11 | 2 | 5 | 14 CDS = B07 | parcial | **parcial**: locus compartido con contenido distinto (recíproco de B07) |
| B09 PTS gat | 5 | 4 | 0 | 1 | 1 CDS (1b) | respaldada | **respaldada** para las subunidades del PTS |
| B10 pdxA | 2 | 2 | 0 | 0 | Intervalo vacío | respaldada | **respaldada con núcleo reducido** |
| B11 racD | 3 | 2 | 0 | 1 | 2 CDS (clase 2) | parcial | **parcial** |

«Intervalo vacío» significa que las parejas de las anclas son contiguas en la otra cepa: el bloque está entre dos genes conservados sin contenido equivalente en medio.

### Lo que la revisión por proteína revela dentro de cada bloque [O]

- **B01:** la etanolamina amonio-liasa está en ambas cepas.
  - NBRC tiene eutC, eutB y eutA (EQG57_13335–13345), con RBH a otro locus de DSM (BMD_2520–2522).
  - eutC del bloque es una copia adicional, y eutB y eutA (BMD_3665–3666) tienen similitud sin RBH con ellas.
  - PduL (BMD_3660) comparte el EC 2.3.1.8 con la Pta de NBRC sin similitud detectable.
  - Lo que no tiene correspondencia: las proteínas de cubierta BMC, eutN, eutL, eutH y BMD_3667. NBRC no tiene ningún KO de cubierta BMC (K04026, K04027, K04028).
- **B02:** phnW tiene un homólogo distante en NBRC (EQG57_04030, 39,8 %), anotado como 2-aminoetilfosfonato–piruvato transaminasa.
  - Esa proteína está en un cluster de **biosíntesis** de fosfonatos conservado en ambas cepas: EQG57_04020–04030 ↔ ADF37647–49 (PEP mutasa, fosfonopiruvato descarboxilasa y transaminasa).
  - Solo phnX (BMD_3231) carece de homólogo; K05306 = 0 en NBRC.
- **B04:** NBRC tiene un cluster *iol* completo y conservado con DSM (EQG57_02535–02565 ↔ BMD_0491–0497).
  - El bloque es un segundo cluster de DSM: iolG e iolB son copias adicionales, y iolA, iolC, iolD, iolR, iolJ, iolT e iolE tienen similitud sin RBH.
  - Sin equivalente en NBRC: iolH (sin correspondencia) e iolI (solo un homólogo distante); K06605 y K06606 = 0 en NBRC.
- **B05:** las permeasas y la proteína de unión (BMD_2940–2942) no tienen hit MMseqs2 ni cadenas tBLASTn sobre el ruido; NBRC no tiene ningún KO K01995–K01999. Las ATPasas (BMD_2938–2939) tienen similitud con 2 y 7 proteínas de NBRC, como es habitual en las subunidades ATPasa ABC.
- **B07 y B08 son el mismo locus** (anclas BMD_1108↔EQG57_05625 y BMD_1122↔EQG57_05810):
  - conservados en ambos: gtaB, cpsE y ywqF (RBH), tuaA y VanZ;
  - el resto difiere en cada cepa;
  - asnB y hetA de DSM son copias adicionales de genes conservados;
  - ManC de NBRC comparte actividad con BMD_4494 sin similitud;
  - hay glicosiltransferasas en ambos lados con homólogos distantes y dos 1a en cada cepa.
- **B09:** las subunidades del PTS (EQG57_16905–16920) no tienen correspondencia. En el flanco, gutB y la galactitol-1-fosfato 5-deshidrogenasa (EQG57_16895–16900) sí tienen similitud en DSM.
- **B06:** solo 4 de 13 proteínas tienen función definida. El intervalo de NBRC tiene 26 CDS, 8 de ellas RBH con parejas en otras partes de DSM.
- **B10:** solo pdxA y el transportador de citrato forman el núcleo. En el flanco hay dos candidatas de clase 2 (EQG57_01335–01340).
- **B11:** el flanco de NBRC hasta el ancla derecha tiene 21 CDS, entre ellas transposasas ISL3/IS21 de clase 2.

## 5. Interpretación [I]

Sin hipótesis evolutivas ni inferencias fisiológicas.

1. **Diferencias de contenido mejor respaldadas a nivel de bloque**, con un núcleo de ≥ 3 proteínas con función definida, un intervalo de destino vacío o casi vacío y KO ausentes del otro proteoma:
   - **B03:** lar y uxaC (DSM);
   - **B05:** permeasas y proteína de unión liv (DSM);
   - **B09:** subunidades del PTS de galactitol (NBRC).
2. **Diferencias respaldadas en un módulo, no en la función completa:**
   - **B01:** microcompartimento BMC de DSM; la liasa de etanolamina está en ambas cepas;
   - **B02:** phnX de DSM; el homólogo de phnW en NBRC pertenece a un cluster biosintético compartido;
   - **B04:** iolH e iolI de DSM; la vía *iol* está en ambas cepas.

   En los tres casos, **la lectura por proteína corrige lo que el nombre del bloque sugería**: los informes previos (`functional_presence_absence`, `functional_differences`) citaban etanolamina, fosfonatos e inositol como posibles diferencias, sin estos matices.
3. **Diferencia de composición en un locus compartido:** B07/B08. No es una función presente en una cepa y ausente en la otra: ambas tienen un locus de polisacárido con flancos conservados y contenido distinto. Las asignaciones de las glicosiltransferasas tienen confianza baja, así que no se puede decir qué polisacárido produce cada una.
4. **Bloques respaldados con reservas:**
   - **B06:** núcleo reducido y contexto reordenado;
   - **B10:** núcleo de 2 proteínas;
   - **B11:** región con transposasas.
5. **Ningún bloque es dudoso ni queda sin resolver**: todos tienen anclas colineales y al menos 2 proteínas con función definida.

## 6. Limitaciones

1. La evidencia depende de la anotación eggNOG (KO/EC), con sus errores. La ausencia de un KO en un proteoma no excluye una proteína no anotada.
2. La «homología detectable» se basa en MMseqs2 (e ≤ 1e-5) y tBLASTn sobre el ruido. Homólogos más divergentes pueden pasar inadvertidos.
3. Los límites de bloque son decisiones de la revisión. La corrección de B05 muestra que un rango estrecho puede ocultar genes de la misma unidad funcional; por eso se listan los flancos (`CDS_flanco_origen`).
4. Los umbrales del veredicto automático (75 % / 25 % del núcleo) son operativos, no biológicos.
5. Los EC compartidos entre familias no homólogas (PduL/Pta, GH31/GH13, ManC) se tratan como la misma actividad, aunque la especificidad puede diferir.
6. No se comprobaron marco, integridad ni expresión de los genes, ni se integraron con iJA1121.

## 7. Preguntas abiertas [P]

1. ¿Se aceptan los veredictos revisados como base para describir las diferencias funcionales en el TDG?
2. ¿Se pasa a la segunda fase (región de fago de 62 proteínas y loci de toxinas e inmunidades) con el mismo método?
3. ¿Se revisan los flancos con candidatas de clase 2 que quedaron fuera de los bloques (EQG57_01335–01340, transposasas de B11)?
4. ¿Se relacionan B01–B05 y B09 con el modelo metabólico (reacciones de etanolamina, fosfonatos, inositol, transporte de aminoácidos ramificados, PTS de galactitol) en una etapa posterior?
5. ¿Se documenta el análisis funcional en la wiki (Resultados e índice)? La nota de decisión del 2026-11-08 ya existe.

## 8. Archivos generados

| Archivo | Contenido |
|---|---|
| `scripts/review_class2_blocks.py` | Script (bloques, evidencia, veredictos, controles) |
| `tables/block_proteins.tsv` | 127 CDS con toda la evidencia y el veredicto por proteína |
| `tables/block_verdicts.tsv` | Veredicto automático por bloque, con recuentos y fundamento |
| `tables/block_review_notes.tsv` | Revisión manual: veredicto revisado, diferencia respaldada, conservado o sustituido, advertencias |
| `tables/block_context.tsv` | Anclas, intervalo y CDS de destino; CDS de flanco en origen |
| `tables/protein_verdicts_by_block.tsv` | Veredictos por proteína × bloque |
| `tables/parameters.tsv` | Umbrales y familias amplias excluidas |
| `tables/consistency_checks.tsv`, `reports/run_log.txt` | Controles, versiones y md5 |
