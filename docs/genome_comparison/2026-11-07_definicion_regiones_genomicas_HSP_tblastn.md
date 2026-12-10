# Definición y agrupación de regiones genómicas a partir de HSP de tBLASTn — informe metodológico

> **PROPUESTA EN EVALUACIÓN.** No forma parte del protocolo vigente ni modifica el pipeline del piloto. Las definiciones y los parámetros son provisionales hasta que se validen y aprueben.

- **Fecha:** 2026-11-07
- **Documentos relacionados:**
  - `results/genome_comparison/pilot_presence_absence/reports/pilot_report.md` (piloto).
  - `docs/genome_comparison/2026-11-07_propuesta_matriz_evidencias_E1-E5.md` (matriz E1–E5).
- **Convención:**
  - **[V]** verificado en las tablas o scripts del piloto, o en la ayuda local de BLAST+.
  - **[B]** afirmado por la fuente bibliográfica citada.
  - **[R]** reconstruido en una exploración temporal fuera del repositorio (§4.1).
  - **[I]** interpretación o propuesta.

---

## 1. Resumen ejecutivo

- **No hay una metodología publicada que pueda aplicarse directamente.** [I]
  - tBLASTn ya enlaza HSP con estadística de suma, pero lo hace solo para calcular el E-value y la salida tabular no expone los conjuntos enlazados [B][V].
  - miniprot resuelve el alineamiento proteína-genoma con desplazamientos de marco mediante encadenamiento y programación dinámica, pero está pensado para genomas eucariotas con intrones y sus filtros de alineamientos secundarios se basan en la puntuación, no en el contexto [B].
  - Los métodos bacterianos de pseudogenes (Ψ-Φ, Pseudofinder) fusionan fragmentos con umbrales calibrados para otros objetivos y otros genomas [B].
- **Se recomienda una estrategia adaptada de dos niveles más relaciones** [I]:
  1. **Región de alineamiento:** agrupación espacial de los HSP de una proteína (mismo replicón y hebra; solape o proximidad).
  2. **Cadena:** dentro de cada región, subconjuntos colineales de HSP que cubren partes complementarias de la consulta. Cada cadena es una **candidata a copia homóloga** y es la unidad que se evaluaría con E1–E5.
  3. **Relaciones:** entre cadenas o regiones (copias, alineamientos alternativos del mismo segmento, fragmentos complementarios separados), registradas sin fusionarlas.
- **En el piloto [R],** la regla vigente (S2) y la cadena principal de la estrategia recomendada (S3) coinciden en todas las proteínas inspeccionadas. La ventaja de S3 no es otra agrupación principal, sino que hace explícitas:
  - la estructura región/cadena (37 regiones del piloto contienen más de una cadena);
  - el diagnóstico de cada unión entre HSP;
  - la relación entre copias, que S2 pierde.
- **La anotación no se usa para agrupar.** Se conserva para interpretar. La «fragmentación génica» es una interpretación de nivel integrado, no una propiedad de la agrupación. ADF41621.1 muestra un cambio de marco y un hueco de 533 nt dentro de **una sola CDS anotada** [R].

---

## 2. Fundamentos bibliográficos

| Fuente | Método | Criterios de agrupación que usa [B] | Aplicable a nuestro caso [I] | Límites de la transferencia [I] |
|---|---|---|---|---|
| Karlin y Altschul 1993 | Estadística de suma de varios segmentos de alta puntuación | Evalúa conjuntamente varios segmentos; considera el requisito de que los pares de segmentos «puedan combinarse en un único alineamiento con huecos», que modifica la distribución del estadístico | Fundamento teórico de exigir **orden coherente** (colinealidad) entre HSP enlazados | Trata la significación, no la definición de loci; no da distancias genómicas |
| Gertz et al. 2006 | TBLASTN moderno (BLAST) | «Algoritmo voraz para enlazar alineamientos distintos cercanos» con un E-value para el conjunto. Pueden enlazarse alineamientos de **cualquiera de los tres marcos de la misma hebra**, por lo que «se pueden encontrar algunos casos de desplazamiento de marco». Una opción permite enlazar a través de tramos largos de ADN no alineado. La única evidencia de un enlace correcto es el **orden coherente** y un E-value del conjunto menor que el de cada pieza. TBLASTN no etiqueta desplazamientos de marco ni exones | Justifica permitir **cambios de marco dentro de la misma hebra** y prohibir combinar hebras; el orden coherente es requisito | El enlace es interno y estadístico. En la salida tabular no se identifica el conjunto enlazado; la igualdad de E-value es un indicio poco fiable (§4.4). El artículo no especifica distancias ni reglas de solape |
| Camacho et al. 2009; ayuda de `tblastn` 2.17.0 | BLAST+ | `-max_intron_length`: «longitud del intrón más largo permitido en una secuencia nucleotídica traducida al enlazar varios alineamientos distintos», por defecto 0 [V]. `-culling_limit` se basa en el **rango de la consulta**. `-subject_besthit`: «solo el mejor HSP para cada región de consulta no solapada» [V] | Documenta que el enlace existe, que es configurable y cuál es su valor en el piloto | `-culling_limit` y `-subject_besthit` operan sobre coordenadas de la **consulta**: eliminarían copias en tándem o dispersas del genoma. No conviene usarlos en la búsqueda |
| Li 2023; manual de miniprot | Alineamiento proteína-genoma, *seed-chain-extend* | Encadenamiento de anclas ordenadas por posición genómica y proteica (colinealidad). Penalización de hueco infinita cuando supera G (intrón máximo, 200 kb por defecto); `-S` desactiva el *splicing* (aplica `-G1k`). Desplazamientos de marco y codones de parada internos penalizados en la programación dinámica (`-F`, 23 en el manual 0.17). Secundarios filtrados por fracción de puntuación (`-p` 0,5; `--outs` 0,99) y número (`-N`). La salida informa del número de desplazamientos (`fs`) y de paradas internas (`st`) | Es la referencia metodológica más próxima para tratar una proteína que se distribuye en varios marcos; las etiquetas `fs` y `st` son exactamente la información que tBLASTn no da | Diseñado para eucariotas; el manual no da recomendaciones para procariotas. Los filtros de secundarios son por puntuación, no por contexto, así que podrían descartar la copia sinténica (QCY26563.1). Hay discrepancias de valores por defecto entre el artículo, el README y el manual. En este equipo solo está miniprot 0.18, en el entorno `busco` del disco interno |
| Lerat y Ochman 2004 (Ψ-Φ) | Pseudogenes bacterianos por TBLASTN de CDS contra genomas completos de cepas emparentadas | Retienen coincidencias con 80–100 % de identidad. Fusionan dos coincidencias cercanas de la misma consulta («como podría resultar de desplazamientos de marco o inserción») si están a **< 300 nt**. Las inserciones grandes se buscan como dos coincidencias «a pocas kilobases». La ortología se establece por la anotación o «por correspondencia de genes vecinos». Los tipos de desplazamiento e indel se asignan alineando nucleótidos con ClustalW | Es el precedente bacteriano más cercano: tBLASTn contra el genoma completo, fusión por proximidad, inserciones como caso aparte y ortología por vecindad | Los umbrales (80 % de identidad, 300 nt, E < 1e-15) se calibraron para *E. coli* / *Shigella*. Con 300 nt se dividiría ADF41621.1, cuyos HSP están dentro de una sola CDS a 533 nt (§4.3). No se describe regla de hebra ni de solape |
| Syberg-Olsen et al. 2022 (Pseudofinder) | Pseudogenes procariotas por homología de referencia | Fragmentos: CDS **adyacentes** que «reclutan los mismos homólogos» (`--shared_hits`) y están a una distancia máxima (`--distance`). Regiones intergénicas: BLASTX en seis marcos. Truncamiento por longitud relativa a los homólogos | Aporta el criterio de **fragmentación génica a nivel de anotación** (ORF adyacentes con el mismo homólogo), útil para interpretar cadenas que abarcan varias CDS | Trabaja sobre ORF anotados con BLASTP/BLASTX, no sobre HSP de tBLASTn. La documentación consultada no da valores por defecto de `--distance` ni de `--shared_hits` ni reglas de hebra o colinealidad |
| Huson et al. 2018 (MEGAN-LR; versión de bioRxiv) | Alineamientos proteicos con desplazamiento de marco (LAST) a lo largo de lecturas largas | Una alineación a_i **domina** a a_j si cubre más del 50 % del tramo de lectura que cubre a_j, tiene mayor bitscore y están en la misma hebra; se exportan las no dominadas. Otro filtro: dominancia «fuerte» con un 90 % de cobertura y 0,9 × bitscore. Considera que BLASTX y DIAMOND «no manejan desplazamientos de marco» | Precedente de una regla de **dominancia en coordenadas del sujeto** (genómicas), útil para tratar alineamientos alternativos del mismo segmento de ADN | Su objetivo es asignar taxones o funciones a lecturas, no identificar ortólogos. Los porcentajes son de ese contexto y aparecen dos definiciones distintas |
| Slater y Birney 2005 | Exonerate (modelos proteína-genoma) | No se revisaron sus criterios en detalle | Alternativa con modelo de desplazamiento de marco | No evaluada aquí |

No se pudieron consultar el manual de BLAST+ en NCBI Bookshelf ni el texto completo de Liu et al. 2004 (Genome Biol 5:R64) porque las páginas devolvieron un CAPTCHA. No se usan como fundamento.

---

## 3. Variables: cuáles definen una región y cuáles solo se conservan

| Grupo | Variable | ¿Define la agrupación? | Motivo |
|---|---|---|---|
| A. Coordenadas | Replicón | Sí (condición necesaria) | Sin ella no hay continuidad física |
| A. Coordenadas | Solape o hueco genómico entre HSP | Sí (región de alineamiento) | Proximidad espacial |
| A. Coordenadas | Separación máxima | Parámetro a calibrar | Ver §6 |
| B. Orientación y marco | Hebra | Sí: no se combinan hebras [B: Gertz] | — |
| B. Orientación y marco | Marco | No: se permiten cambios dentro de la misma hebra [B: Gertz] | Se conserva el marco de cada HSP y el cambio en cada unión |
| C. Consulta | Orden de los HSP en la consulta frente al orden genómico | Sí (cadena): colinealidad [B: Karlin y Altschul; Li] | — |
| C. Consulta | Solape en la consulta | Sí (cadena): un solape grande indica otra copia o un alineamiento alternativo, no un fragmento | — |
| C. Consulta | Cobertura no redundante | No | Se calcula **por cadena** |
| D. Organización | Discrepancia de diagonal *d* = hueco genómico − 3 × hueco de consulta | No (se conserva) | Describe el tipo de unión. En el piloto separa uniones de desplazamiento de marco (\|d\| ≤ 5), inserciones en el destino y segmentos de consulta sin espacio genómico [R] |
| D. Organización | Puntuación relativa entre cadenas | No (se conserva) | Base de E5 (copias) |
| E. Anotación | CDS, pseudogén, región no anotada, varias CDS | **No** | Si se exigiera, se perderían justamente las regiones mal anotadas. Se usa en E4 y en la interpretación |

---

## 4. Comparación de estrategias

### 4.1 Exploración realizada [R]

Se aplicaron tres estrategias a los HSP de `tables/hsp_annotated.tsv` (ejecución `-seg no`) con un script temporal fuera del repositorio. No se modificó ningún archivo del piloto.

| Estrategia | Definición en la exploración | Grupos totales | Grupos o cadenas con > 1 HSP |
|---|---|---|---|
| **S1. Proximidad** | Mismo replicón y hebra; hueco ≤ 3 × qlen nt (primera versión del piloto) | 1132 | 68 |
| **S2. Proximidad + complementariedad de consulta** | S1 + solape de consulta ≤ 20 % del HSP (regla vigente; agrupación voraz de izquierda a derecha) | 1169 | 37 |
| **S3. Región + cadenas colineales** | Nivel 1 = regiones de S1. Nivel 2 = cadenas de máxima suma de bitscore con orden de consulta coherente con la hebra y solape de consulta ≤ 20 % del HSP más corto; se extraen de forma iterativa | 1132 regiones / 1173 cadenas | 33 cadenas; 37 regiones con > 1 cadena |

### 4.2 Evaluación [I]

| | S1 | S2 | S3 |
|---|---|---|---|
| **Fundamento** | Continuidad espacial | Espacial + «cada HSP aporta otra parte de la proteína» | Espacial + colinealidad (como el orden coherente del enlace de BLAST y el encadenamiento de miniprot) + jerarquía |
| **Ventajas** | Simple; no pierde HSP de una región | Separa copias en tándem y ruido redundante | Conserva la relación espacial y separa las copias; el encadenamiento óptimo no depende del orden de lectura; diagnostica cada unión |
| **Falsos agrupamientos** | Copias en tándem (GerKB: 5 HSP en un locus); ruido cercano (QCY27974.1, ADF39721.1) | Dos copias parciales que cubran mitades complementarias de la consulta | Igual que S2, pero el valor de *d* lo delata (unión con hueco genómico grande) |
| **Divisiones incorrectas** | Gen interrumpido por una inserción mayor que la separación máxima | Igual que S1; además, la agrupación voraz puede cortar una cadena si entre sus fragmentos aparece un HSP redundante | Inserción mayor que la separación máxima (se mitiga con relaciones, §5.7) |
| **Complejidad** | Baja | Baja | Moderada (programación dinámica cuadrática por región; trivial con este volumen) |
| **Adecuación** | Insuficiente | Aceptable para el piloto, sin estructura de copias | Recomendada |

### 4.3 Casos del piloto [R]

| Caso | S1 | S2 | S3 | Lectura |
|---|---|---|---|---|
| **QCY25294.1** (→ DSM) | 1 grupo, 2 HSP | 1 grupo, 2 HSP | 1 cadena; marcos −1→−2; solape de 4 aa en la consulta y de 11 nt en el genoma; *d* = 1; sobre BMD_2310 + BMD_2309 | Firma de unión con desplazamiento de marco. La anotación (2 CDS) permite **interpretar** fragmentación génica, pero no la define |
| **QCY26563.1** (→ DSM) | 2 regiones independientes (BMD_1760, 180 bits, hebra −; BMD_1792, 176 bits, hebra +; a unos 37 kb) | igual | igual; además se registra la relación «copia» (cociente de bitscore 0,978) | Ninguna agrupación decide cuál es la copia correspondiente: eso lo resuelve E3. La región debe ser la unidad para no perder BMD_1792 |
| **GerKB, QCY28593.1** (→ DSM CP001982.1, unos 1,74 Mb) | 1 grupo de 5 HSP | 1 locus de 1 HSP; los demás, aparte, sin relación | 1 región con 4 cadenas: 3 copias casi completas y 1 copia en dos HSP (marcos 3→2, *d* = −1) | S3 distingue copias en tándem y detecta que una copia tiene una unión de desplazamiento de marco, coherente con el producto anotado «…, frameshift» |
| **QCY27974.1 / ADF41872.1** | Une un HSP de E = 1,7 al ortólogo | Lo separa | Lo separa (cadena aparte en la misma región) | El ruido no contamina la cobertura |
| **ADF41621.1** (→ NBRC) | 1 grupo | 1 grupo | 1 cadena; marcos −3→−2; solape de 4 aa en la consulta; hueco genómico de 533 nt; *d* = +545; los dos HSP dentro de EQG57_25130 (una sola CDS) | Fragmentación del **alineamiento** sin anotación fragmentada. Con la regla de < 300 nt de Ψ-Φ, esta cadena se dividiría |
| **QCY28252.1** (→ DSM) | 1 grupo | 1 grupo | 1 cadena; marcos −2→−1; hueco de 81 aa en la consulta con 43 nt de solape genómico; *d* = −286; sobre el pseudogén BMD_2946 | Segmento de la consulta sin espacio genómico correspondiente: compatible con deleción o divergencia. Sin alineamiento nucleotídico no se puede distinguir |
| **ADF38196.1** (familia repetida, 139 HSP) | Numerosos grupos | Numerosos | Muchas cadenas de 2 HSP con \|d\| pequeño en loci dispersos | Una firma de unión puede repetirse en copias de una familia: la cadena no implica ortología |

### 4.4 Enlace interno de BLAST

En el piloto hay 40 grupos de HSP con E-value idéntico (misma proteína, replicón y hebra) [R].
- Los grupos compactos (≤ 1,4 kb, intervalos de consulta complementarios) coinciden siempre con los loci del piloto.
- Otros son coincidencias: E = 0,0 compartido por tres copias GerKB distintas, y valores de E ≥ 1 compartidos por HSP separados por megabases.

[I] La igualdad de E-value no es un identificador fiable del conjunto enlazado. Sirve como indicio complementario, pero no para agrupar.

### 4.5 Conclusión de la comparación [I]

No hay una metodología publicada que pueda aplicarse directamente. S3 combina elementos documentados en las fuentes:
- la hebra única y los marcos libres de TBLASTN;
- la colinealidad del enlace estadístico y del encadenamiento;
- la fusión por proximidad y la ortología por vecindad de Ψ-Φ;
- la dominancia en coordenadas del sujeto de MEGAN-LR.

Los valores numéricos deben calibrarse para este par de genomas.

---

## 5. Definición operativa recomendada [I]

### Conceptos

| Término | Definición |
|---|---|
| **Región de alineamiento** | Conjunto de HSP de **una** proteína sobre el mismo replicón y la misma hebra, conectados por solape o por una separación ≤ `G_reg`. Es un objeto espacial, sin interpretación |
| **Cadena** | Subconjunto de HSP de una región, colineal (el orden en la consulta coincide con el orden genómico según la hebra), con solape de consulta ≤ `ε_q`, obtenido por máxima suma de bitscore y extraído de forma iterativa. **Es la unidad de evaluación E1–E5** |
| **Región homóloga** | Interpretación de una cadena cuya similitud supera el ruido individual (E1) con cobertura suficiente (E2). No implica ortología |
| **Locus génico** | Posición de un gen posible, definida por la anotación (CDS o pseudogén) o por predicción de ORF. Una cadena puede abarcar varios loci o ninguno |
| **Fragmentación del alineamiento** | Una cadena con más de un HSP. Es un hecho geométrico |
| **Fragmentación génica** | Interpretación: la cadena abarca varios ORF o CDS contiguos, un pseudogén o un ORF interrumpido, con una unión compatible (cambio de marco y \|d\| pequeño, o parada interna). Requiere E2 + E4 y, para confirmarla, evidencia nucleotídica |

### 5.1 Condiciones para agrupar dos HSP en una cadena

Se tienen que cumplir todas:
1. Mismo replicón.
2. Misma hebra.
3. Pertenecen a la misma región.
4. Orden colineal.
5. Solape de consulta ≤ `ε_q`.

Se permiten marcos distintos.

### 5.2 Condiciones que lo impiden

- Distinto replicón o distinta hebra.
- Orden invertido.
- Solape de consulta > `ε_q` (otra copia o alineamiento alternativo).
- Separación > `G_reg` (en ese caso se registra como relación, §5.7).

### 5.3 HSP solapados en el genoma

- **Con poco solape en la consulta:** es una **unión** de la misma cadena (típica de un desplazamiento de marco). Se registra el solape en nucleótidos.
- **Con mucho solape en la consulta:** son **alineamientos alternativos del mismo segmento** (otro marco). No es otra copia. Se adjuntan a la cadena dominante con una regla de dominancia en coordenadas genómicas (precedente: MEGAN-LR), y nunca se suman a la cobertura.

### 5.4 HSP discontinuos

Para cada unión se registran hueco de consulta, hueco genómico, *d* y marcos. Etiquetas descriptivas:
- unión con cambio de marco (\|d\| pequeño);
- hueco en el mismo marco;
- inserción en el destino (*d* ≫ 0);
- segmento de consulta sin espacio genómico (*d* ≪ 0).

Los cortes entre etiquetas deben calibrarse (§6).

### 5.5 Cambios de marco

Se permiten dentro de la cadena. **No** se interpretan automáticamente como pseudogén ni como error de secuenciación. Para confirmarlos haría falta:
- extraer la región con `blastdbcmd` y alinear a nivel de nucleótido; o
- usar un alineador con modelo de desplazamiento de marco (miniprot: etiquetas `fs` y `st`) como verificación independiente.

### 5.6 Regiones independientes

Son independientes:
- regiones distintas;
- cadenas distintas dentro de una misma región (copias en tándem).

Ninguna se descarta por puntuación: el orden por puntuación no sustituye a E3.

### 5.7 Relaciones sin fusión

Se registran como pares (cadena *i*, cadena *j*):
- **copia:** solape de consulta alto; se guardan el cociente de bitscore, la distancia y la hebra;
- **alternativa del mismo segmento:** solape genómico alto;
- **complementaria lejana:** misma hebra, colineal, consulta complementaria, separación > `G_reg`. Es la candidata a gen interrumpido por una inserción grande; se guarda la distancia y la anotación intermedia.

Se registran sin fusionarlas.

### 5.8 Información por cadena

- Identificadores: proteína, región, cadena.
- Replicón, hebra, inicio y fin.
- Por cada HSP: todas las métricas originales y su marco.
- Uniones: hueco de consulta, hueco genómico, *d*, cambio de marco, solape.
- Cobertura no redundante de la cadena.
- Bitscore máximo y suma; identidad ponderada por longitud.
- Paradas internas.
- Todas las features solapadas, con su fracción (para E4).
- Relaciones con otras cadenas.
- Indicio de enlace de BLAST (E-value compartido; solo informativo).
- Parámetros usados.

---

## 6. Parámetros y decisiones pendientes

| Parámetro | Fenómeno que representa | Evidencia | ¿Fijo o calibrado? | Cómo evaluarlo con el piloto |
|---|---|---|---|---|
| Hebra única | Una región codificante está en una hebra | Gertz et al. 2006 [B] | Fijo | — |
| Marcos libres en la misma hebra | Desplazamientos de marco | Gertz et al. 2006 [B] | Fijo | QCY25294.1, QCY25341.1, QCY23662.1, GerKB |
| Colinealidad | Orden coherente de los segmentos | Karlin y Altschul 1993; Li 2023 [B] | Fijo | Comprobar que ningún control RBH se divide |
| `G_reg` (separación máxima de la región) | Tramos no alineados: divergencia, unión de marcos, inserciones pequeñas | Ψ-Φ: < 300 nt para fusionar, «pocas kb» para inserciones grandes [B]; miniprot sin *splicing*: 1 kb [B]; piloto: 3 × qlen [V]. Ninguna se calibró para este par | **Calibrar** | Unión más larga observada: 533 nt (ADF41621.1) [R]. No hay casos de inserción grande en el piloto. Ampliar la muestra o insertar secuencias simuladas en copias del genoma para medir la sensibilidad. Mientras tanto, conservar las relaciones lejanas |
| `ε_q` (solape de consulta tolerado) | Solape de los extremos de HSP en una unión, por la extensión heurística | Las fuentes no dan valor [B]. Piloto: 20 % [V] | **Calibrar** | En las 6 uniones con cambio de marco de cadenas de alta puntuación (QCY25294.1, QCY25341.1, QCY23662.1, QCY28593.1, ADF38603.1, ADF40545.1), el hueco de consulta va de −7 aa (solape) a +2 aa [R]. Distribución en los controles RBH y en las cadenas de 2 HSP |
| Cortes de *d* para etiquetar uniones | Indel pequeño frente a inserción o deleción | Ψ-Φ distingue desplazamientos de 1–2 nt de inserciones > 10 pb **en alineamientos nucleotídicos** [B], no en tBLASTn | **Calibrar** (solo afecta a etiquetas) | \|d\| ≤ 5 con cambio de marco en 14 uniones: 6 en cadenas de alta puntuación y 8 en familias repetidas de baja puntuación (ADF38196.1, QCY23850.1, QCY24789.1). *d* = +545, −286, −377, −465 en otros casos [R]. Hace falta verificación nucleotídica |
| Regla de dominancia del mismo segmento | Alineamientos alternativos del mismo ADN | MEGAN-LR: 50 % del tramo y mayor bitscore, o 90 % y 0,9 × bitscore, en otro contexto [B] | **Calibrar** | Pares solapados en el genoma: 48 en el piloto [R] |
| Distancia para relaciones lejanas | Inserciones grandes (p. ej., elementos IS) | Ψ-Φ: «pocas kilobases» [B] | **Decidir**; se puede registrar sin límite y filtrar después | Sin casos en el piloto |
| Uso de `-max_intron_length` > 0 | Enlace estadístico a través de ADN no alineado | BLAST+ [V]; Gertz et al. 2006 [B] | Decidir | Solo cambia el E-value de conjuntos enlazados, no la salida de HSP; comparar en el piloto |
| Uso de miniprot como verificación | Desplazamientos de marco y paradas explícitos | Li 2023 [B] | Decidir | Requiere usar el entorno `busco` (disco interno) o instalarlo en el SSD |

---

## 7. Limitaciones

- El piloto contiene pocos casos de fragmentación (6 uniones con cambio de marco en cadenas de alta puntuación) y ninguna inserción grande, así que **no permite calibrar** `G_reg` ni los cortes de *d*.
- Los extremos de los HSP de tBLASTn dependen de la extensión heurística y del filtrado (SEG cambia la cobertura), por lo que los solapes y huecos de las uniones son aproximados.
- La colinealidad no distingue un gen fragmentado de dos copias parciales adyacentes y complementarias. *d* y la anotación ayudan, pero no lo resuelven.
- Las cadenas no implican ortología: una firma de unión puede repetirse en una familia (ADF38196.1). La correspondencia la decide E3.
- No se tratan alineamientos que crucen el origen de replicones circulares.
- Las fuentes describen criterios cualitativos o con valores calibrados para otros objetivos; ningún valor numérico se transfiere sin calibrar.
- No se revisaron en detalle Exonerate, GeneWise ni Spaln.

---

## 8. Referencias

1. Karlin S, Altschul SF. Applications and statistics for multiple high-scoring segments in molecular sequences. *Proc Natl Acad Sci USA*. 1993;90(12):5873–5877. doi:10.1073/pnas.90.12.5873
2. Gertz EM, Yu YK, Agarwala R, Schäffer AA, Altschul SF. Composition-based statistics and translated nucleotide searches: improving the TBLASTN module of BLAST. *BMC Biol*. 2006;4:41. doi:10.1186/1741-7007-4-41
3. Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421. doi:10.1186/1471-2105-10-421. Descripciones de opciones tomadas de `tblastn -help`, BLAST+ 2.17.0 (`/Volumes/TDG_SSD/conda_envs/sintenia/bin/tblastn`).
4. Li H. Protein-to-genome alignment with miniprot. *Bioinformatics*. 2023;39(1):btad014. doi:10.1093/bioinformatics/btad014. Manual: https://lh3.github.io/miniprot/miniprot.html (versión 0.17); README: https://github.com/lh3/miniprot
5. Lerat E, Ochman H. Ψ-Φ: exploring the outer limits of bacterial pseudogenes. *Genome Res*. 2004;14(11):2273–2278. doi:10.1101/gr.2925604
6. Syberg-Olsen MJ, Garber AI, Keeling PJ, McCutcheon JP, Husnik F. Pseudofinder: detection of pseudogenes in prokaryotic genomes. *Mol Biol Evol*. 2022;39(7):msac153. doi:10.1093/molbev/msac153. Documentación: https://github.com/filip-husnik/pseudofinder/wiki
7. Huson DH, et al. MEGAN-LR: new algorithms allow accurate binning and easy interactive exploration of metagenomic long reads and contigs. *Biol Direct*. 2018;13:6. doi:10.1186/s13062-018-0208-7. Leído en la versión preprint: bioRxiv doi:10.1101/224535 (v1).
8. Slater GSC, Birney E. Automated generation of heuristics for biological sequence comparison. *BMC Bioinformatics*. 2005;6:31. doi:10.1186/1471-2105-6-31 (solo citado; criterios no revisados).
