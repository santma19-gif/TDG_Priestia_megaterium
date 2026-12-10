# Integración de anotación funcional y presencia-ausencia (1095 candidatas) — informe

- **Fecha:** 2026-11-07
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`. Sin operaciones Git.
- **Script:** `results/genome_comparison/functional_presence_absence/scripts/integrate_function_presence_absence.py` (python 3.11.14, pandas 2.3.3; ejecutar con `python -I`).
- **Estado:** análisis **descriptivo**. Sin pruebas de enriquecimiento, sin categorías funcionales nuevas, sin revisión manual.

Marcas: **[O]** observado en las tablas · **[I]** interpretación · **[P]** propuesta pendiente de aprobación.

## 1. Objetivo y alcance

Cruzar la anotación eggNOG-mapper (2026-10-20) de las 1095 candidatas con su clase de presencia-ausencia (análisis completo, 2026-11-07), para describir qué anotaciones tienen las proteínas de cada clase.

Las clases no se agrupan entre sí ni se tratan como «genes exclusivos»:

| Clase | Significado (según `presence_absence_full`) |
|---|---|
| 1a, 1b, 1c, 1_indeterminado | Hay correspondencia en el locus esperado; difiere la anotación (1b), la integridad (1c) o no se pudo asignar subtipo |
| 2 | Sin señal detectable en el locus esperado. No equivale a ausencia biológica demostrada |
| 3 | Homólogo solo en otro locus |
| 4 | No concluyente |
| 0 | No evaluable: proteínas de plásmidos NBRC; no hay replicón plasmídico de DSM comparable |

## 2. Entradas (solo lectura)

| Archivo | Uso | md5 |
|---|---|---|
| `presence_absence_full/tables/proteins.tsv` | Clase, subtipo, marcas, contexto | `30020d56ddb315d4542fae43292abd3d` |
| `presence_absence_full/tables/review_queue.tsv` | Cola de revisión (control) | `2413ac378c8862ffc54eb434339a0b47` |
| `unique_genes/unique_genes_funcion.tsv` | Anotación del 2026-10-20 (`rutas_KEGG` filtradas, `metabolico`, `funcion_en_otra_cepa`) | `1ea1f7192375fbb318b5cc94b256c262` |
| `unique_genes/unique_genes.tsv` | Control de `categoria_v2` | `307fb784dfce227e85802a286761f6d4` |
| `eggnog/NBRC_15308.emapper.annotations` | Campos eggNOG completos (PFAMs, KEGG_Pathway original, BRITE) y proteoma NBRC | `f55e6670ca322f2eb53ae795771471cb` |
| `eggnog/DSM_319.emapper.annotations` | Ídem, DSM | `f427e1981ae818709a1728fd2ca83c83` |
| `eggnog/kegg_br08901.json` | Nombres y niveles A/B de las rutas | `4ed3c0c3b6ec110c399b26adf92cdaba` |

Rutas relativas a `results/genome_comparison/`. Los md5 son idénticos antes y después de la ejecución.

**Por qué se leen los `*.emapper.annotations`:** `unique_genes_funcion.tsv` no contiene `PFAMs`, `KEGG_Pathway` original ni `BRITE`, y no permite distinguir «sin fila eggNOG» de «fila sin campos funcionales». No se volvió a ejecutar eggNOG-mapper; solo se leyeron sus salidas.

## 3. Controles de consistencia

Tabla completa: `tables/consistency_checks.tsv`. **38 controles, 38 OK, 0 discrepancias.** [O]

- 1095 filas y ningún `protein_id` duplicado en `proteins.tsv`, `unique_genes_funcion.tsv` y `unique_genes.tsv`; 0 duplicados en las 10 150 filas eggNOG.
- Los tres archivos contienen exactamente el mismo conjunto de `protein_id`.
- `categoria_v2 = unico` en las 1095 (`unique_genes.tsv`) y `categoria_v3 = sin_correspondencia_detectable` en las 1095 (`proteins.tsv`): es el mismo conjunto con dos nombres.
- Prefijo del identificador coherente con la cepa (QCY = NBRC, ADF = DSM).
- 0 diferencias en cepa, replicón, tipo de replicón, `locus_tag` y `product` entre `proteins.tsv` y `unique_genes_funcion.tsv`.
- La clase 1 siempre tiene subtipo y las demás clases nunca lo tienen.
- Recuentos grupo × clase: las 15 celdas coinciden con `presence_absence_full/reports/full_analysis_report.md` §2.
- `review_queue.tsv` = las 290 proteínas con `motivo_revision` en `proteins.tsv`; la clase coincide.
- COG, Description, Preferred_name, EC, KO, Module y BiGG leídos de los `*.emapper.annotations` coinciden al 100 % con `unique_genes_funcion.tsv`; `anotado_eggnog` = «Description o COG presentes».
- Todas las rutas de `rutas_KEGG` (filtro del 2026-10-20) existen en el `KEGG_Pathway` original.

## 4. Procedimiento

1. **Clase detallada (`clase_pa`).** Se toma `subtipo` cuando `clase = 1`, y `clase` en los demás casos. No se modifica ninguna clase.
2. **Estado eggNOG** de cada proteína:
   - `sin_fila_eggnog`: eggNOG-mapper no devolvió fila (sin ortólogo semilla);
   - `fila_solo_ortologo`: hay ortólogo semilla y OG, pero ningún campo funcional;
   - `fila_solo_PFAM`: el único campo funcional es PFAMs;
   - `fila_con_anotacion`: al menos uno de COG, Description, Preferred_name, GOs, EC, KO, Pathway, Module, Reaction, rclass, BRITE, TC, CAZy o BiGG.
3. **Tabla integrada a nivel de proteína** con identificador, cepa, grupo, replicón, `locus_tag`, `product`, longitud, clase, subtipo, motivo de clase, estado de contexto, señales 1c, marcas, motivos y pertenencia a la cola de revisión, duplicados, todos los campos eggNOG y las columnas del 2026-10-20.
4. **KO/EC en el proteoma de la otra cepa.** Para cada proteína se registra si alguno de sus KO (o EC) aparece en cualquier proteína anotada del proteoma completo de la otra cepa (`KO_en_otra_cepa`, `EC_en_otra_cepa`). Reproduce, separando KO y EC, el criterio de `funcion_en_otra_cepa` del 2026-10-20.
5. **Rutas KEGG:** se usa la columna `rutas_KEGG` del 2026-10-20 **sin cambiar el filtro**. El filtro excluye 011xx/012xx, rutas retiradas y los niveles A Human Diseases, Organismal Systems y Drug Development.

**Regla de conteo.** Los totales de proteínas cuentan cada proteína una vez. Las tablas de COG, KO, EC y rutas **admiten varias anotaciones por proteína**, de modo que sus filas no suman el número de proteínas. Cada una lo indica en su columna `n_proteinas`, que cuenta proteínas distintas por celda.

## 5. Resultados observados

### 5.1 Proteínas por cepa y clase [O]

`tables/summary_group_class.tsv` y `summary_group_class_wide.tsv`:

| Grupo | 0 | 1a | 1b | 1c | 1_ind | 2 | 3 | 4 | Total |
|---|---|---|---|---|---|---|---|---|---|
| NBRC cromosoma | — | 8 | 66 | 24 | 0 | 257 | 9 | 91 | 455 |
| NBRC plásmidos | 278 | — | — | — | — | — | — | — | 278 |
| DSM 319 | — | 10 | 131 | 58 | 5 | 121 | 6 | 31 | 362 |
| **Total** | 278 | 18 | 197 | 82 | 5 | 378 | 15 | 122 | 1095 |

Recuentos brutos. La columna `n_secuencias_unicas` cuenta secuencias distintas dentro de cada celda: plásmidos, 260; NBRC clase 2, 254. Un grupo de duplicados discordante cuenta en las dos celdas.

### 5.2 Cobertura de anotación por clase [O]

`tables/annotation_coverage_by_class.tsv`:

| Grupo | Clase | n | Sin fila | Solo ortólogo | Solo PFAM | Con anotación | Con KO | Con EC | Con ruta (filtrada) | `product` hipotética |
|---|---|---|---|---|---|---|---|---|---|---|
| NBRC crom. | 1a | 8 | 1 | 1 | 0 | 6 | 3 | 0 | 2 | 3 |
| NBRC crom. | 1b | 66 | 28 | 14 | 0 | 24 | 7 | 0 | 2 | 45 |
| NBRC crom. | 1c | 24 | 3 | 3 | 0 | 18 | 8 | 4 | 3 | 8 |
| NBRC crom. | 2 | 257 | 32 | 55 | 7 | 163 | 53 | 20 | 24 | 107 |
| NBRC crom. | 3 | 9 | 0 | 0 | 0 | 9 | 3 | 3 | 2 | 1 |
| NBRC crom. | 4 | 91 | 23 | 25 | 3 | 40 | 7 | 3 | 3 | 53 |
| NBRC plásm. | 0 | 278 | 43 | 53 | 8 | 174 | 63 | 20 | 24 | 108 |
| DSM | 1a | 10 | 1 | 1 | 0 | 8 | 3 | 0 | 1 | 6 |
| DSM | 1b | 131 | 81 | 46 | 0 | 4 | 1 | 0 | 0 | 130 |
| DSM | 1c | 58 | 11 | 7 | 1 | 39 | 17 | 3 | 2 | 33 |
| DSM | 1_ind | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| DSM | 2 | 121 | 11 | 19 | 0 | 91 | 51 | 22 | 22 | 53 |
| DSM | 3 | 6 | 0 | 0 | 0 | 6 | 4 | 2 | 3 | 2 |
| DSM | 4 | 31 | 8 | 7 | 0 | 16 | 3 | 0 | 0 | 21 |

- Hay 497 proteínas sin anotación funcional: 247 sin fila eggNOG y 250 con fila sin campos funcionales (231 solo con ortólogo y 19 solo con PFAM). Hay 598 con anotación. En los recuentos del 2026-10-20 aparecían 499 «no anotadas» (Description y COG vacíos); la diferencia son 2 proteínas con otros campos funcionales pero sin Description ni COG.
- DSM 1b es la celda con menos anotación: 4 de 131 proteínas anotadas y 130 con `product` «hypothetical protein».
- La tabla también incluye Module, BiGG, PFAM y BRITE por clase.

### 5.3 COG por clase [O]

`tables/cog_by_class.tsv` (formato largo, con % de la clase) y `cog_by_class_wide.tsv`. Una proteína con varias letras cuenta en cada letra.

| Grupo / clase (n) | Letras más frecuentes (n de proteínas) |
|---|---|
| NBRC crom. 2 (257) | sin COG 94, S 62, M 24, G 19, L 19, K 13, E 11 |
| NBRC crom. 4 (91) | sin COG 51, S 19, L 5, D 3 |
| NBRC crom. 1b (66) | sin COG 42, S 15 |
| NBRC crom. 1c (24) | S 8, sin COG 6, E 4 |
| NBRC plásm. 0 (278) | sin COG 104, S 48, L 40, K 24, E 15, M 8, V 8, C 7 |
| DSM 2 (121) | sin COG 30, S 26, E 16, G 15, K 7, T 7, M 6, P 6, Q 6, C 5 |
| DSM 1c (58) | sin COG 20, S 10, E 7, K 6, T 6 |
| DSM 1b (131) | sin COG 128 |
| DSM 4 (31) | sin COG 15, S 8 |

### 5.4 KO y EC por clase

**KO en el proteoma de la otra cepa, por proteína** [O] (`tables/ko_ec_other_strain_by_class.tsv`). Se muestran solo las proteínas con KO; el resto es `sin_KEGG_ko`.

| Grupo | Clase | Con KO | KO presente en el proteoma de la otra cepa | Ningún KO en el proteoma de la otra cepa |
|---|---|---|---|---|
| NBRC crom. | 1a | 3 | 1 | 2 |
| NBRC crom. | 1b | 7 | 2 | 5 |
| NBRC crom. | 1c | 8 | 5 | 3 |
| NBRC crom. | 2 | 53 | 15 | **38** |
| NBRC crom. | 3 | 3 | 1 | 2 |
| NBRC crom. | 4 | 7 | 3 | 4 |
| NBRC plásm. | 0 | 63 | 39 | 24 |
| DSM | 1a | 3 | 3 | 0 |
| DSM | 1b | 1 | 1 | 0 |
| DSM | 1c | 17 | 14 | 3 |
| DSM | 2 | 51 | 14 | **37** |
| DSM | 3 | 4 | 3 | 1 |
| DSM | 4 | 3 | 0 | 3 |

**KO distintos** [O] (`tables/KO_by_class.tsv`, una fila por KO con sus clases en cada cepa):

- 183 KO distintos entre las candidatas.
- 4 aparecen en candidatas de ambas cepas:
  - K02406 (flagelina): 1a en NBRC y 1a en DSM;
  - K06296 (gerKB): 0 y 1c en NBRC, 1c (5) en DSM;
  - K04763 (integrasa): 2 en NBRC, 1b en DSM;
  - K01990 (sin nombre): 0 en NBRC, 2 en DSM.
- 114 KO aparecen solo en candidatas NBRC. De ellos, **45 sí están en el proteoma completo de DSM** (con otra proteína) y 69 no.
- 65 KO aparecen solo en candidatas DSM. De ellos, **25 sí están en el proteoma completo de NBRC** y 40 no.

**EC** [O] (`tables/EC_by_class.tsv`):

- 68 EC distintos; 1 aparece en candidatas de ambas cepas (1.6.5.2).
- 44 solo en candidatas NBRC; 21 de ellos ausentes del proteoma DSM.
- 23 solo en candidatas DSM; 6 de ellos ausentes del proteoma NBRC.

Las tablas largas `KO_protein_long.tsv` y `EC_protein_long.tsv` tienen una fila por proteína × KO/EC.

### 5.5 Rutas KEGG por clase [O]

`tables/kegg_pathways_by_class.tsv` (ruta × clase, con proteínas y nombres) y `kegg_levelB_by_class.tsv` (nivel B). Una proteína puede estar en varias rutas.

- Clases con más proteínas con ruta: NBRC cromosoma clase 2 (24), plásmidos clase 0 (24) y DSM clase 2 (22). En las demás celdas hay 0–3 proteínas con ruta.
- Nivel B más frecuente en clase 2: Carbohydrate metabolism (NBRC 12, DSM 10) y Membrane transport (NBRC 8, DSM 4).
- Varios mapas eucariotas pasaron el filtro del 2026-10-20 porque su nivel A es Cellular Processes o Environmental Information Processing:
  - Peroxisome, MAPK yeast/plant y FoxO proceden de una sola proteína, katE (QCY26824.1, clase 1c);
  - Protein processing in endoplasmic reticulum procede de dos Hsp20 plasmídicas (clase 0).

### 5.6 Funciones observadas en cada clase

Se citan las anotaciones eggNOG tal como aparecen (`Preferred_name` / `Description`). Detalle completo en `tables/integrated_proteins.tsv`.

**Clases 1 (1a/1b/1c/1_indeterminado; 99 proteínas con anotación de 302)** [O]

- **1a:**
  - flagelina en las dos cepas (fliC EQG57_05540; flaA BMD_1098);
  - glicosiltransferasas (EQG57_05785, EQG57_05800, BMD_1117, BMD_1118);
  - thiT (BMD_2524);
  - proteína de choque frío (BMD_2794).
- **1b:**
  - NBRC: rpmJ/bL36 (EQG57_00790), reguladores Spo0E-like, proteínas de esporulación (cotD, SpoV), bglP (PTS), diguanilato ciclasa y reguladores transcripcionales;
  - DSM: solo 4 anotadas (Spo0-like, integrasa de fago, gvpT, DUF5359).
- **1c:**
  - NBRC: katE, nrdA (2 copias), putP, gerK (germinación), permeasa de aminoácidos, peptidasa S51, transportador AbgT;
  - DSM: gerKA y gerK, varios reguladores (LysR, sigma-54, MerR-like, GNAT), tet3 (EF-G dominio IV), transportador de zinc, fragmentos de flagelina y elementos Rhs/LXG.
- **1_indeterminado (DSM, 5):** sin fila eggNOG en ninguna.
- 13 proteínas de clase 1 tienen KO ausente del proteoma de la otra cepa. Ejemplo: rpmJ (1b), con una región homóloga no anotada en DSM.

**Clase 2 (378; 254 con anotación)** [O]. Las 75 proteínas con KO ausente del proteoma de la otra cepa incluyen grupos de `locus_tag` contiguos:

- **DSM:**
  - utilización de etanolamina / microcompartimentos BMC (BMD_3657–3671: eutN, eutL, eutH, proteínas BMC, ANTAR, histidina quinasa);
  - fosfonatos (phnW/phnX, BMD_3230–3231);
  - inositol (iolH/iolI);
  - lar (BMD_3419–3422);
  - ABC de aminoácidos ramificados (livM y compañeras, BMD_2940–2942);
  - ycnJ/CopC y permeasas (BMD_1807–1813);
  - uxaC;
  - TauD.
- **NBRC:**
  - biosíntesis de azúcares de pared / ácidos teicoicos (tuaG, tagGH, fcl, gmd, manA, manosa-1-P guanililtransferasa; EQG57_05665–05825);
  - PTS de galactitol (gatC y IIB; EQG57_16905–16920);
  - bcrB/mrsE;
  - pdxA;
  - racD;
  - genes de fago (terminasa pequeña, Rha, recombinasa, DnaA-like; EQG57_23390–23560).

**Clase 3 (15; todas con anotación)** [O]

- NBRC: dgoD, nitrilasa (carbon-nitrogen hydrolase), aminotransferasa, holina y amidasa de fago, reguladores transcripcionales, yvaM.
- DSM: pbpF, yugO (transporte de K⁺), proteína de unión a solutos (familia 5), yeaB, flavodoxina.

**Clase 4 (122; 56 con anotación)** [O]

- NBRC: proteínas de fago contiguas (EQG57_11130–11385: integrasa, terminasa, portal, cápside, cola, tape measure, holina; clpP de fago), reguladores Spo0E-like, NucA/NucB y otros.
- DSM: yoqW (2), permeasas MFS, puuD, permeasa de hierro FTR1, reductasa de FMN.

**Clase 0, plásmidos NBRC (278; 174 con anotación)** [O]

- Elementos móviles y replicación: transposasas IS, resolvasas (binR, tnpR2), integrasas, Tra/Mob, polC, polYB.
- Endonucleasas de restricción.
- Reguladores: sinR (varias copias), sinI, hpr, GNAT, TetR, ArsR, AraC.
- Hsp20.
- Enzimas de aminoácidos: prolina racemasa, ornitina ciclodeaminasa, homoserina deshidrogenasa, eutB.
- Proteínas de esporulación y germinación: gerKB, SpoIIP, YhcN.
- Varias anotaciones aparecen repetidas (binR, sinR, pirina, Hsp20) [O]. Concuerda con los 37 duplicados en origen registrados en el análisis de presencia-ausencia.

## 6. Interpretaciones [I]

- **La «ausencia de KO en el otro proteoma» no indica por sí sola una diferencia genómica.** Hay KO ausentes del otro proteoma también en las clases 1 (13 proteínas), donde sí existe región homóloga en el locus esperado. En esos casos la diferencia es al menos en parte de anotación (1b) o de integridad del gen (1c).
- **A la inversa, que un KO esté en el otro proteoma no implica que la proteína candidata sea redundante.** Solo indica que la función anotada existe en otra proteína, quizá en otro contexto o con otra especificidad.
- **Las clases 2 contienen los grupos más coherentes de funciones metabólicas y de transporte** (eut/BMC, phn, iol, liv, lar en DSM; azúcares de pared y PTS de galactitol en NBRC). Son los candidatos más claros a diferencias de contenido génico, pero siguen siendo clase 2: sin revisión manual, con posibles efectos del ensamblaje y de la anotación, y sin confirmación experimental.
- **Una parte de las clases 2 y 4 de NBRC y casi toda la clase 0 es mobiloma** (profagos, IS, plásmidos). Es compatible con diferencias recientes de elementos móviles, pero no lo demuestra.
- **Gran parte de las clases 1b, 1_indeterminado y 4 apenas tiene información funcional**: proteínas cortas, hipotéticas y sin fila eggNOG. La anotación funcional no puede resolver esas clases.

## 7. Limitaciones

1. La anotación se hizo con eggNOG-mapper 2.1.13 (cabecera del archivo). La versión de la base eggNOG no está registrada en los archivos.
2. KO/EC/rutas proceden solo de eggNOG (anotación por ortología). No hay anotación KEGG independiente (KofamKOALA, BlastKOALA).
3. El filtro de rutas del 2026-10-20 deja pasar mapas eucariotas. No se cambió para no introducir criterios nuevos.
4. La comparación «KO en el otro proteoma» depende de que eggNOG haya anotado la proteína equivalente. Las proteínas no anotadas de la otra cepa se tratan como ausencia de KO.
5. Los recuentos son brutos (por proteína). Las copias idénticas cuentan varias veces, sobre todo en los plásmidos.
6. No se aplicó revisión manual a las 290 proteínas de la cola de revisión (157 del cromosoma NBRC y 133 de DSM; incluye todas las de clase 4 y 1c).
7. La clase 0 no informa sobre presencia en DSM. Los plásmidos de DSM 319 no forman parte del ensamblaje usado (GCA_000025805.1, solo cromosoma).

## 8. Preguntas abiertas [P]

1. ¿Qué lista de genes es relevante para el modelo metabólico (p. ej., reglas GPR de iJA1121 o KO/EC presentes en las candidatas)? Serviría para priorizar la revisión de las clases 2 y 4.
2. ¿Se revisan manualmente primero los grupos de clase 2 con función metabólica coherente (eut/BMC, phn, iol, liv, lar; tag/gmd/fcl, gat)?
3. ¿Se corrige el filtro de rutas (excluir mapas no bacterianos) en un análisis posterior, documentándolo como criterio nuevo?
4. ¿Se obtienen los plásmidos de DSM 319 para evaluar la clase 0?
5. ¿Se añade una anotación KEGG independiente para confirmar los KO de las proteínas de interés?
6. ¿Se pasa después a una clasificación funcional propia (metabolismo primario/secundario, transporte, regulación, etc.)? Quedó fuera de este análisis por indicación expresa.

## 9. Archivos generados

| Archivo | Contenido |
|---|---|
| `scripts/integrate_function_presence_absence.py` | Script único; solo lee entradas y escribe en este directorio |
| `tables/integrated_proteins.tsv` | 1095 filas: presencia-ausencia + eggNOG completo + columnas del 2026-10-20 + `estado_eggnog`, `KO_en_otra_cepa`, `EC_en_otra_cepa` |
| `tables/summary_group_class.tsv`, `summary_group_class_wide.tsv` | Proteínas por grupo y clase; secuencias únicas; cola de revisión; esperado según el informe |
| `tables/annotation_coverage_by_class.tsv` | Cobertura de anotación por grupo × clase y por clase (grupo = `todas`) |
| `tables/cog_by_class.tsv`, `cog_by_class_wide.tsv` | COG por grupo × clase (multiasignación) |
| `tables/KO_by_class.tsv`, `KO_protein_long.tsv` | KO: clases por cepa, presencia en candidatas de ambas cepas y en cada proteoma |
| `tables/EC_by_class.tsv`, `EC_protein_long.tsv` | Ídem para EC |
| `tables/ko_ec_other_strain_by_class.tsv` | Proteínas por estado de KO/EC en el proteoma de la otra cepa |
| `tables/kegg_pathways_by_class.tsv`, `kegg_levelB_by_class.tsv` | Rutas (filtro del 2026-10-20) por clase (multiasignación) |
| `tables/consistency_checks.tsv` | 38 controles |
| `reports/run_log.txt` | Versiones, md5 de entradas y controles |
