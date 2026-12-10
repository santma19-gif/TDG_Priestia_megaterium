# Inventario de resultados existentes para la sección de Resultados del TDG

- **Fecha:** 2026-12-09.
- **Modo:** solo lectura. No se ejecutaron análisis nuevos, no se modificó ningún archivo existente y no se hicieron commits.
- **Alcance:** resultados ya documentados en el repositorio y en el vault. Bactabolize y antiSMASH quedan fuera.
- **Rutas:**
  - sin prefijo: relativas a la raíz del repositorio (`/Volumes/TDG_SSD/TDG_Priestia_megaterium`);
  - `vault:`: relativas a `/Users/mattew/Library/Mobile Documents/com~apple~CloudDocs/Obsidian/TDG-2026/TDG_Priestia`.
- **Estados:**
  - `ENCONTRADO`: el resultado está en un archivo;
  - `PARCIAL`: está incompleto o solo en una fuente indirecta (por ejemplo, el historial de la terminal);
  - `NO ENCONTRADO`: no existe en ningún archivo revisado.
- **Lecturas sin cálculo:** algunas cifras se leyeron directamente de tablas o de los datos internos de los informes MEMOTE (`window.data`). No se recalculó nada. Las sumas que aparecen están marcadas como «suma aritmética de valores documentados».

---

## 2.2 Cepas y datos genómicos

### 2.2.1 Los 8 ensamblajes de NBRC 15308 evaluados con BUSCO — `ENCONTRADO`

**Fuentes:**
- `results/strain_selection/atcc14581_assemblies/comparacion_busco.csv`
- `results/strain_selection/atcc14581_assemblies/GCA_*/short_summary*.txt`
- `vault:Decisiones/2026-11-04 Selección de la cepa NBRC 15308.md`, §5. Esta nota toma el nivel, la tecnología y el N50 exacto de los `assembly_data_report.jsonl` de NCBI.

BUSCO 6.0.0, linaje `bacillaceae_odb12` (n = 617):

| Ensamblaje | Nivel | Tecnología | Contigs | N50 (pb) | C (n) | S | D | F | M | C % | S % | D % | F % | M % |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **GCA_006094495.1** (elegido) | Completo | Nanopore | 7 | 5.343.009 | 612 | 600 | 12 | 0 | 5 | 99,2 | 97,2 | 1,9 | 0,0 | 0,8 |
| GCA_000832985.1 | Completo | Illumina, PacBio, 454 | 7 | 5.343.114 | 612 | 600 | 12 | 0 | 5 | 99,2 | 97,2 | 1,9 | 0,0 | 0,8 |
| GCA_017086525.1 | Completo | Illumina, Nanopore | 8 | 5.344.063 | 612 | 600 | 12 | 0 | 5 | 99,2 | 97,2 | 1,9 | 0,0 | 0,8 |
| GCA_001591525.1 | Contig | 454, Illumina | 50 | 372.666 | 612 | 600 | 12 | 0 | 5 | 99,2 | 97,2 | 1,9 | 0,0 | 0,8 |
| GCA_031316695.1 | Scaffold | Illumina | 556 | 268.033 | 613 | 601 | 12 | 0 | 4 | 99,4 | 97,4 | 1,9 | 0,0 | 0,6 |
| GCA_000764085.1 | Contig | Illumina | 78 | 324.443 | 611 | 599 | 12 | 1 | 5 | 99,0 | 97,1 | 1,9 | 0,2 | 0,8 |
| GCA_900113355.1 | Scaffold | Illumina | 87 | 373.432 | 611 | 597 | 14 | 0 | 6 | 99,0 | 96,8 | 2,3 | 0,0 | 1,0 |
| GCA_010671665.1 | Contig | Nanopore | 44 | 5.324.218 | 543 | 532 | 11 | 58 | 16 | 88,0 | 86,2 | 1,8 | 9,4 | 2,6 |

- El CSV redondea el N50 («5 Mbp», «372 kbp»). Los valores exactos de la tabla vienen de la nota de decisión, §5.
- **Cautela documentada** (`results/strain_selection/README.md`, «Valor C de los gráficos»): el gráfico `comparacion_grafico.png` calcula C como S + D ya redondeados. Por eso muestra 99,1 % para GCA_006094495.1, mientras BUSCO da 99,2 %. Para citar deben usarse los valores de BUSCO.
- Comando registrado en `busco.log`: `busco -i <genoma.fna> -m genome -o BUSCO_<accesión> -c 4 -f -l …/bacillaceae_odb12 --offline`. Prodigal 2.6.3 y hmmsearch 3.4.

### 2.2.2 LVN01 — `ENCONTRADO`

**Fuentes:** `results/strain_selection/LVN01/*/short_summary*.txt`; `vault:Recursos/Análisis de  GCA_003312255.1 con BUSCO cepa LVN01.md`.

Ensamblaje GCA_003312255.1, Illumina HiSeq, nivel contig:
- 3818 contigs y longitud total de 5.165.713 pb (resumen de BUSCO);
- N50: **2 kbp** en el resumen de BUSCO, **2,2 kb** en la nota del vault y «~2.000» en la nota de decisión (ver contradicción C2);
- L50: 736, según la nota del vault.

| Linaje | n | C % | S % | D % | F % | M % |
|---|---:|---:|---:|---:|---:|---:|
| bacillaceae_odb12 | 617 | 70,7 | 69,9 | 0,8 | 20,9 | 8,4 |
| bacillales_odb12 | 429 | 71,6 | 70,4 | 1,2 | 21,7 | 6,8 |
| bacillus_odb12 | 778 | 71,7 | 71,0 | 0,8 | 21,6 | 6,7 |

### 2.2.3 Por qué se eligió GCA_006094495.1 — `NO ENCONTRADO`

**Fuente:** `vault:Decisiones/2026-11-04 Selección de la cepa NBRC 15308.md`, §8 y §10. La nota dice: «**Por qué este ensamblaje y no otro con resultados similares: No documentado**».

Lo que sí está documentado:
- **Observado:** ningún script selecciona un ensamblaje. `ELEGIDO = "GCA_006094495.1"` es un valor escrito a mano en `scripts/strain_selection/grafico_desde_csv.py` (`results/strain_selection/README.md`).
- **Observado:** BUSCO no distingue entre los tres ensamblajes completos. Tienen los mismos 5 marcadores ausentes y los mismos 12 duplicados (`full_table.tsv`; README, «Verificaciones»).
- **Reconstruido, sin evidencia de que se usara como criterio** (nota de decisión, §8): GCA_006094495.1 es el único de los ocho con `refseqCategory: reference genome`, tiene nivel Complete Genome y procede de material tipo.
- La etiqueta `ASM609449v1_referencia_ANI` del script no está respaldada por los informes ANI conservados (README y nota de decisión, §8).

---

## 2.3 Comparación genómica entre cepas

### 2.3.1 Categorías de proteínas por cepa — `ENCONTRADO`

**Fuentes:**
- `results/genome_comparison/mmseqs/gene_categories_v3.tsv`, columna `categoria`. Los recuentos se leyeron de la tabla el 2026-12-09.
- `vault:Wiki_TDG/Resultados/Comparación genómica NBRC 15308 – DSM 319.md`, §2.

| Grupo | RBH_compartido | correspondencia_parcial | similitud_alineada_no_RBH | sin_correspondencia_detectable | Total |
|---|---:|---:|---:|---:|---:|
| DSM 319, cromosoma | 4500 | 120 | 118 | 362 | 5100 |
| NBRC 15308, cromosoma | 4489 | 72 | 188 | 455 | 5204 |
| NBRC 15308, plásmidos | 11 | 9 | 94 | 278 | 392 |
| NBRC 15308, total | 4500 | 81 | 282 | 733 | 5596 |

- **RBH** (misma nota, §1): 4595 sin filtrar, con identidad media del 93,14 %; 4500 en A-forward; 4498 en A-ambas.
- **Herramienta:** MMseqs2 18.8cc5c, `-s 7.5 -e 1e-5` (`vault:Wiki_TDG/Metodologias/Comparación de proteomas.md`).

### 2.3.2 Sintenia — `ENCONTRADO` (con versiones sin documentar)

**Fuentes:**
- `vault:Identificación de Cepa/Sintenia y clasificación de genes, _P. megaterium_ DSM 319 vs NBRC 15308.md`, §4, §9 y §10;
- `results/genome_comparison/mmseqs/gene_blocks.tsv`;
- `vault:Wiki_TDG/Resultados/Inventario de análisis realizados.md`, §1.3.

- **Colinealidad:** alta, sin reordenamientos grandes a escala superior a 10 kb (lectura cualitativa de la figura v2, §9.3).
- **Enlaces megablast:** 471 de ≥ 1 kb en la primera versión (§4).
- **Bloques de genes no compartidos** (`find_blocks.py`, `MIN_GENES = 5`, `MAX_GAP = 2`, §10):

| Replicón | Bloques | Genes | Tamaño |
|---|---:|---:|---|
| DSM 319, cromosoma | 22 | 298 | 294,8 kb (~5,8 % del cromosoma) |
| NBRC 15308, cromosoma | 33 | 533 | 508,1 kb (~9,5 % del cromosoma) |
| NBRC CP035095 (plásmido) | 1 | 298 | 292,8 kb |
| NBRC CP035096 (plásmido) | 1 | 65 | 74,8 kb |
| NBRC CP035097 (plásmido) | 1 | 9 | 10,1 kb |
| NBRC CP035098 (plásmido) | 1 | 10 | 10,0 kb |

- **Bloques más informativos** (§10.1): un profago en NBRC (2,248–2,283 Mb, 35 kb); un clúster de etanolamina en DSM (3,536–3,551 Mb, 15 kb); un clúster de polisacárido en NBRC (1,119–1,142 Mb, 23 kb); y una región hipervariable en ambas cepas (DSM 1,755–1,837 Mb; NBRC 1,787–1,865 Mb).
- **Figuras:** ver la lista de figuras. Las versiones v3 y v4, el dotplot y los mapas circulares no están documentados (Inventario, §1.3, «Pendiente»).

### 2.3.3 Presencia-ausencia (tBLASTn) — `ENCONTRADO`

**Fuentes:** `results/genome_comparison/presence_absence_full/tables/summary.tsv`, filas `clase_bruto` y `procesadas_por_replicon`; `vault:Wiki_TDG/Resultados/Resultados de presencia-ausencia.md`, §1.

Se procesaron 1095 proteínas (1062 secuencias únicas):
- NBRC: 455 del cromosoma y 278 de plásmidos (CP035095.1: 218; CP035096.1: 40; CP035097.1: 8; CP035098.1: 8; CP035099.1: 3; CP035100.1: 1);
- DSM: 362.

| Clase (recuento bruto) | NBRC → DSM, cromosoma | NBRC → DSM, plásmidos | DSM → NBRC | Total |
|---|---:|---:|---:|---:|
| 0 No evaluable (plasmídica) | — | **278** | — | 278 |
| 1a Gen anotado | 8 | — | 10 | 18 |
| 1b Región no anotada | 66 | — | 131 | 197 |
| 1c Posible fragmentado o pseudogenizado | 24 | — | 58 | 82 |
| 1_indeterminado | 0 | — | 5 | 5 |
| 2 Sin señal en el locus correspondiente | 257 | — | 121 | 378 |
| 3 Homólogo solo en otro locus | 9 | — | 6 | 15 |
| 4 No concluyente | 91 | — | 31 | 122 |

- **Por secuencia única** (misma nota, §1): 0 = 249; 1a = 18; 1b = 197; 1c = 82; 1_indeterminado = 5; 2 = 366; 3 = 14; 4 = 119; discordantes = 12.
- **Estado declarado en la nota:** «La revisión dirigida no se ha realizado».
- **Herramienta:** BLAST+ 2.17.0 en el entorno `sintenia` (`presence_absence_full/reports/commands_and_versions.log`).

### 2.3.4 Anotación funcional (eggNOG) de las proteínas sin correspondencia — `ENCONTRADO`

**Fuentes:**
- `results/genome_comparison/functional_classification/tables/category_summary.tsv`;
- `results/genome_comparison/kegg_association/tables/metabolic_pathway_summary.tsv`;
- `vault:Wiki_TDG/Resultados/Clasificación funcional y rutas KEGG de las proteínas sin correspondencia detectable.md`, §4.

eggNOG-mapper 2.1.13, modo diamond (`annotation_recovery/reports/commands_and_versions.log`).

**Nivel de información** (nota, §4.1):

| Grupo | Con categoría funcional | Actividad general | No concluyente | No determinada |
|---|---:|---:|---:|---:|
| NBRC cromosoma (455) | 188 (41 %) | 39 (9 %) | 2 (0,4 %) | 226 (50 %) |
| NBRC plásmidos (278) | 141 (51 %) | 24 (9 %) | 2 (0,7 %) | 111 (40 %) |
| DSM 319 (362) | 116 (32 %) | 16 (4 %) | 4 (1 %) | 226 (62 %) |

**Categorías funcionales más representadas** (n, categoría principal; `category_summary.tsv`):

| Categoría | NBRC crom. | NBRC plásm. | DSM |
|---|---:|---:|---:|
| Elementos genéticos móviles | 39 | 41 | 3 |
| Regulación de la expresión génica | 23 | 31 | 12 |
| Respuesta al estrés, defensa y antagonismo | 13 | 14 | 8 |
| Esporulación y germinación | 15 | 7 | 7 |
| Biosíntesis y modificación de la envoltura | 17 | 2 | 8 |
| Metabolismo de aminoácidos y compuestos nitrogenados | 6 | 7 | 12 |
| Metabolismo de carbohidratos | 10 | 0 | 12 |
| Compuestos inorgánicos, fósforo y azufre | 1 | 0 | 6 |

**Asociación con rutas metabólicas KEGG** (nota, §4.4): 24 proteínas (5 %) del cromosoma de NBRC, 12 (4 %) de sus plásmidos y 21 (6 %) de DSM.

**Rutas KEGG con más proteínas** (`metabolic_pathway_summary.tsv`, columna `total_proteinas`; NBRC crom. / NBRC plásm. / DSM):

| Ruta | Total | NBRC crom. | NBRC plásm. | DSM |
|---|---:|---:|---:|---:|
| map00052 Galactose metabolism | 7 | 6 | 0 | 1 |
| map00240 Pyrimidine metabolism | 5 | 3 | 2 | 0 |
| map00260 Glycine, serine and threonine metabolism | 5 | 1 | 4 | 0 |
| map00520 Amino sugar and nucleotide sugar metabolism | 5 | 5 | 0 | 0 |
| map00051 Fructose and mannose metabolism | 4 | 4 | 0 | 0 |
| map00230 Purine metabolism | 4 | 2 | 1 | 1 |
| map00620 Pyruvate metabolism | 4 | 0 | 0 | 4 |

- **Subsistemas KEGG** (nota, §4.4): el de carbohidratos es el más frecuente (NBRC crom. 14 proteínas en 9 loci; DSM 10 en 9 loci).
- **Módulos funcionales por cepa** (nota, §4.5):
  - NBRC: regiones de fago, polisacáridos de superficie, PTS de galactitol (EQG57_16905–16920) y lantibiótico en plásmido;
  - DSM: etanolamina (BMD_3657–3671), mio-inositol, fosfonatos, taurina y transportador ABC de aminoácidos ramificados.
- **Versión anterior:** existe un análisis más antiguo (2026-10-20) con otra definición, en `results/genome_comparison/unique_genes/` (`resumen_COG.tsv`, `resumen_rutas_KEGG.tsv`). Ver contradicción C6.

---

## 2.4 Reconstrucción con gapseq

### 2.4.1 Tamaño de los modelos — `ENCONTRADO`

**Fuentes:**
- `vault:Wiki_TDG/Resultados/Inventario de análisis realizados.md`, §2.1;
- `results/model_comparison_DSM319/README.md`, P0.1, y `tables/p01_summary.tsv`;
- informes MEMOTE en `results/memote/`.

| Modelo | Reacciones | Metabolitos | Genes | Compartimentos |
|---|---:|---:|---:|---|
| gapseq NBRC 15308 (`models/gapseq/NBRC_15308_gapseq.xml`) | 2804 | 2267 | 1089 | c0, e0, p0 |
| gapseq DSM 319 (`models/gapseq/DSM_319_gapseq.xml`) | 2771 | 2249 (2047 sin compartimento) | 1057 | c0, e0, p0 |
| iJA1121 (referencia) | 1709 | 1349 (1171 sin compartimento) | 1121 declarados; 1108 locus tags válidos | c, e |

**Desglose de DSM 319** (P0.1): 2249 internas, 326 de transporte, 194 de intercambio, 1 de demanda y 1 de biomasa.

### 2.4.2 Reacciones agregadas por gap-filling — `PARCIAL`

| Modelo | Valor | Método | Fuente |
|---|---|---|---|
| NBRC 15308 | Pasos 1: 48 · 2: 0 · 2b: 2 · 3: 37 · 4: 13. **Suma aritmética de valores documentados: 100** | Salida en pantalla de `gapseq doall` | `vault:Gapseq_01/gapseq Run 01 — _Priestia megaterium_ NBRC 15308.md`, «Gap filling» |
| DSM 319 | **108** (87 internas, 11 de transporte, 10 de intercambio) | Reacciones del modelo final que no están en el borrador | `results/model_comparison_DSM319/README.md`, P0.1 |

- **NBRC 15308 por el método del borrador:** `NO ENCONTRADO`.
- **DSM 319 según los pasos del registro de gapseq:** `NO ENCONTRADO`. No se conservó la salida en pantalla.
- Los dos valores se obtuvieron con métodos distintos y no son directamente comparables.

### 2.4.3 Medio propuesto — `ENCONTRADO`

**Fuentes:** `results/gapseq/NBRC_15308/genomic-medium.csv` y `results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic-medium.csv`. Los dos archivos son idénticos (comprobado con `diff`).

Composición (`maxFlux`, mmol gDW⁻¹ h⁻¹):
- H₂O 100; Na⁺ 10; K⁺ 10; Cl⁻ 10; Fe²⁺ 10; Fe³⁺ 0,1; fosfato 10; Co 10; Mg 10; Ni 1; sulfato 10; H₂S 1; Zn²⁺ 10; Cu²⁺ 10; Mn²⁺ 10; Ca²⁺ 10; amonio 10;
- **O₂ 12,5; D-glucosa 5; acetato 20**; H⁺ 20.

La nota de NBRC verifica que estos valores se traducen en los límites inferiores de los intercambios.

### 2.4.4 Crecimiento reportado — `ENCONTRADO`

| Modelo | Crecimiento en su medio | Fuente |
|---|---:|---|
| gapseq NBRC 15308 | 0,607724 (log de gapseq); 0,6077240410772907 (MEMOTE) | Nota gapseq Run 01; `results/memote/reporte_NBRC_15308_gapseq.html`, `test_biomass_default_production` |
| gapseq DSM 319 | 0,6077240410772877 (MEMOTE); 0,607724 (escenario C) | `results/memote/reporte_DSM_319_gapseq.html`; `results/model_comparison_DSM319/README.md`, P1 |

- **Objetivo (NBRC):** `EX_cpd11416_c0`, el intercambio de biomasa, maximizado (nota gapseq Run 01, §5).
- **Crecimiento con todos los intercambios abiertos** (MEMOTE, `test_biomass_open_production`): NBRC 179,56; DSM 179,54.

### 2.4.5 Comando y parámetros de DSM 319 — `PARCIAL`

- **Fuente:** historial de la terminal del usuario (`~/.zsh_history`). No hay un log ni un script en el repositorio.
  ```
  time caffeinate -i gapseq doall -f results/gapseq/DSM_319 data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/GCA_000025805.1_ASM2580v1_genomic.fna
  ```
- **Versión registrada en el SBML de DSM 319:** «gapseq version: 2.1.0 6dd10631» (`models/gapseq/DSM_319_gapseq.xml`). La base de secuencias es la 1.5 (Bacteria, 2026-05-29), según la cabecera de `genomic-all-Reactions.tbl` de NBRC 15308.
- **Alineador:** blastp 2.17.0+. La base de datos se construyó el 2026-10-18 a las 01:07 UTC con 5192 secuencias (`results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic-all-find_aligner.log`).
- **No se encontraron:** la salida completa de la ejecución, el tiempo, los pasos de gap-filling ni una nota en el vault. El Inventario (§2.1) lo registra como pendiente.

---

## 2.5 Evaluación de calidad (MEMOTE y consistencia)

### 2.5.1 Puntuaciones de MEMOTE — `ENCONTRADO`

**Fuente:** campo `score` de `window.data` en cada informe de `results/memote/`.

| Sección (peso) | iJA1121 | gapseq NBRC 15308 | gapseq DSM 319 |
|---|---:|---:|---:|
| **Global** | **25,00 %** | **87,72 %** | **87,82 %** |
| Consistency (×3) | 50,69 % | 94,55 % | 94,80 % |
| Annotation – Metabolites (×1) | 22,75 % | 85,62 % | 85,61 % |
| Annotation – Reactions (×1) | 48,59 % | 76,47 % | 76,47 % |
| Annotation – Genes (×1) | 0,00 % | 37,41 % | 37,41 % |
| Annotation – SBO Terms (×2) | 0,00 % | 90,49 % | 90,49 % |
| Fecha del informe (UTC) | 2026-10-18 00:35 | 2026-10-12 00:32 | 2026-10-18 02:00 |

**Puntos perdidos por iJA1121** (`vault:Wiki_TDG/Resultados/Evaluación MEMOTE de iJA1121.md`, §3):
- en total, 75;
- 40,74 por términos SBO, 19,18 por consistencia (16,67 de ellos por `test_stoichiometric_consistency`), 5,72 por anotación de metabolitos, 5,56 por anotación de genes y 3,81 por anotación de reacciones.

### 2.5.2 Versión de MEMOTE — `PARCIAL`

- **No está registrada en ningún informe** (`vault:Wiki_TDG/Herramientas/MEMOTE.md`, «Versión»).
- **Indicios:**
  - el entorno `/Volumes/TDG_SSD/conda_envs/memote` contiene `memote-0.17.0.dist-info`, instalado el 2026-10-11, antes del primer informe;
  - `results/gapseq_stoichiometric_consistency/reports/run_log.txt` registra `memote 0.17.0` en ese entorno el 2026-12-02;
  - el historial contiene además un `pip install memote==0.13.0` sin vincular.
- Los informes registran Python 3.10.22 y cobra 0.32.1.

### 2.5.3 Consistencia estequiométrica y desbalances — `ENCONTRADO`

**Fuentes:**
- informes MEMOTE;
- `results/gapseq_stoichiometric_consistency/README.md`;
- `vault:Wiki_TDG/Resultados/Consistencia estequiométrica de iJA1121.md`, §2.

| Modelo | Consistencia estequiométrica | Reacciones internas | Desbalance de masa | Desbalance de carga |
|---|---|---:|---:|---:|
| iJA1121 | **No** | 1525 | 245 (16,07 %) | 266 (17,44 %) |
| gapseq NBRC 15308 | Sí | 2605 | 4 (0,15 %) | 2 (0,08 %) |
| gapseq DSM 319 | Sí | 2575 | 4 (0,16 %) | 2 (0,08 %) |

- **iJA1121:** 241 reacciones con desbalance elemental y 4 no evaluables por falta de fórmula (241 + 4 = 245). 154 reacciones fallan solo en carga.
- **gapseq:** las mismas 4 reacciones en ambos modelos (`rxn06302_c0`, `rxn06596_c0`, `rxn11975_c0`, `rxn12029_c0`). A `rxn11975_c0` y `rxn12029_c0` les falta un H⁺.

### 2.5.4 iJA1121: reacciones que causan la inconsistencia — `ENCONTRADO` (comandos no archivados)

**Fuente:** `vault:Wiki_TDG/Resultados/Consistencia estequiométrica de iJA1121.md`, §5. La nota advierte: «Los comandos no se archivaron en el repositorio».

| Reacciones retiradas | Resultado |
|---|---|
| Ninguna | Inviable |
| Las 4 sin fórmula | Inviable |
| Las 241 con desbalance elemental | **Viable** |
| Las 245 o las 266 | Viable |
| Las 200 con desbalance solo de H | Inviable |
| Las 41 con otros elementos | Inviable |

- **Siete reacciones críticas:** cada una vuelve inviable, por sí sola, la matriz sin las 241 (`bm00814`, `bm01146`, `bm01183`, `bm01216`, `bm01218`, `bm01219`, `bm01709`).
- **Conjuntos mínimos:** 19, 21, 30 y 20 reacciones, en cuatro ejecuciones.
- **Resultado de las siete** (`vault:Wiki_TDG/Resultados/Investigación de las siete reacciones críticas de iJA1121.md`, §4): 5 con explicación estequiométrica respaldada, 1 que requiere más evidencia (`bm01183`) y 1 sin interpretación funcional suficiente (`bm01709`).

### 2.5.5 iJA1121: grupos de desbalance y clasificación — `PARCIAL`

**Universo:** 234 reacciones, es decir, las 241 menos las 7 críticas (`results/iJA1121_imbalance_classification_234/README.md`, «Validación»).

| Grupo | n | Respaldada | Probable | No resuelta | Criterio | Fuente (vault, `Wiki_TDG/Resultados/`) |
|---|---:|---:|---:|---:|---|---|
| Bloque UDP | 48 | — | — | — | Escala propia, sin niveles R/P/NR. Las 48 cierran aritméticamente; hay equivalentes en Rhea o BiGG para 30 de ellas; 18 de LTA quedan sin confirmar | `Investigación del bloque UDP de iJA1121.md`, §1 |
| Bloque CDP | 19 | 4 | 15 | 0 | Anterior al 2026-11-13; no reevaluado | `Investigación del bloque CDP de iJA1121.md` |
| Bloque ATP | 19 | 0 | 17 | 2 | Anterior al 2026-11-13; no reevaluado | `Investigación del bloque ATP de iJA1121.md` |
| Bloque Acil-CoA y ACP | 24 | 0 | **24** | 0 | Criterio común (antes: 19 R y 5 P) | `Investigación del bloque Acil-CoA y ACP de iJA1121.md` |
| G1 (ACP y ácidos grasos) | 20 | 15 | 4 | 1 | No reevaluado con el criterio común | `Investigación del grupo G1 de iJA1121.md` |
| G2 (2-oxoácido deshidrogenasas) | 13 | 0 | 13 | 0 | Criterio común | `Investigación del grupo G2 de iJA1121.md` |
| G3–G11 | 91 | — | — | — | **Sin niveles asignados.** Solo hay informes preliminares en `results/iJA1121_imbalance_classification_234/{acid_activation_acyl_coa,…,individual_cases}/` | `Inventario de análisis realizados.md`, §2.2 |

- 48 + 19 + 19 + 24 + 20 + 13 + 91 = 234 (suma aritmética de valores documentados).
- **Criterio vigente:** `docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0, provisional.
- **TX01** (correspondencias KEGG–ChEBI, 35 especies): 26 Documentada, 4 Inferida, 3 Provisional y 2 No establecida. No asigna niveles a reacciones (`Inventario de análisis realizados.md`, §2.2).

### 2.5.6 Comparación de reacciones desbalanceadas gapseq – iJA1121 — `ENCONTRADO`

**Fuentes:** `results/gapseq_stoichiometric_consistency/README.md`, §4; `tables/ija1121_comparison.tsv`; `vault:Wiki_TDG/Resultados/Consistencia estequiométrica de los modelos gapseq.md`, §5.

- Una sola reacción equivale entre los dos modelos: **`rxn06596_c0` (gapseq DSM 319) ≡ `bm01180` (iJA1121)**, con EC 1.14.14.1 (ácido graso → α-hidroxiácido graso). Las dos fallan en masa:
  - gapseq: Δ C +2, H +4;
  - iJA1121: Δ C +1, H +2, P +1.
- `rxn11975_c0`, `rxn12029_c0` y `rxn06302_c0` no tienen equivalente en iJA1121.
- **Origen de las cuatro reacciones en gapseq** (P450 BM3 y 86 reacciones bloqueadas por `RXN-13064`): `NO ENCONTRADO` en archivos. Solo se analizó en la conversación del 2026-12-03 y no se archivó.

---

## 2.6 Simulaciones FBA

### 2.6.1 iJA1121: objetivo, intercambios y crecimiento — `ENCONTRADO`

**Fuentes:**
- `vault:Recursos/iJA1121 - Corriendo el modelo Primera vez.md`;
- `results/model_comparison_DSM319/README.md`, P0.2 y P1;
- `results/memote/reporte_iJA1121.html`.

- **Función objetivo:** `1.0*biomass - 1.0*biomass_reverse_01e59`, es decir, la reacción `biomass` (nota de la primera ejecución, «Función Objetivo»).
- **Intercambios del modelo distribuido** (`model.medium`): 15 entradas abiertas, con glucosa (`Re_bm01273`) limitada a 5 y las otras 14 a 1000:
  - SLF, Na, Ca, H₂O, O₂, NH₃, K, Mg, Fe²⁺, H, PI, metanol, formamida y shikimato-3-fosfato.
- **Crecimiento:**
  - 0,238116 en el medio propio (P1, escenario C);
  - 0,2381162766831524 (MEMOTE, `test_biomass_default_production`);
  - 142,24 con todos los intercambios abiertos (MEMOTE, `test_biomass_open_production`).
- **La sección «5. Primera simulación: FBA» de la nota está vacía.** No contiene resultados.
- **Entradas especiales** (P0.2): cerrar el metanol o la formamida no cambia el crecimiento (0,238116). Cerrar el shikimato-3-fosfato lo baja a 0,232006 (−2,6 %).

### 2.6.2 Quimiostato de Fürch et al. (2007) — `NO ENCONTRADO`

### 2.6.3 Evaluación de la ATP sintasa — `NO ENCONTRADO`

### 2.6.4 Tabla S1 (Biolog) de iJA1121 — `NO ENCONTRADO`

No hay ninguna reproducción en el proyecto. Lo único disponible es el dato **reportado por el artículo**, no reproducido: «casi 96 % de acierto» sobre 69 fuentes de carbono. Aparece en `vault:Literatura TDG/Modelos de Priestia/iJA1121 — Genome-scale metabolic model of Bacillus megaterium DSM319.md` (líneas 82, 106–108, 149 y 201–203) y en `vault:Wiki_TDG/Resultados/Evaluación MEMOTE de iJA1121.md`, §6.

### 2.6.5 gapseq en condiciones comparables a iJA1121 — `ENCONTRADO` (solo DSM 319)

**Fuente:** `results/model_comparison_DSM319/README.md`, P1, y `tables/p1_growth.tsv`. Ejecutado el 2026-12-09.

| Escenario | Medio | iJA1121 | gapseq DSM 319 |
|---|---|---:|---:|
| C | medio propio de cada modelo | 0,238116 | 0,607724 |
| A | medio publicado de iJA1121 (gapseq: 13 de 15 entradas) | 0,238116 | 0 |
| A1 | 13 entradas comunes | 0,232006 | 0 |
| A2 | A1 sin metanol | 0,232006 | 0 |
| B1 | A1 + Mn²⁺, Zn²⁺, Cu²⁺, Cl⁻, Co²⁺, Fe³⁺ | — | 19,291477 (no interpretable: consume 1000 de metanol) |
| B2 | A2 + los mismos seis iones | — | 0,498308 |

- En A, A1 y A2, gapseq no puede producir 12 de los 87 componentes de su biomasa. Los seis iones son requeridos individualmente.
- **Pendiente de decisión del usuario** (mismo README): qué escenario será la referencia común. La propuesta es A2 para iJA1121 frente a B2 para gapseq.
- **gapseq NBRC 15308 en condiciones comparables:** `NO ENCONTRADO`.

---

## 2.7 Software

### 2.7.1 Entornos conda — `ENCONTRADO`

**Fuente:** `conda env list`, consultado el 2026-12-09 (solo lectura).

| Entorno | Ruta | Uso documentado |
|---|---|---|
| gapseq | `~/miniconda3/envs/gapseq` | Reconstrucción con gapseq (historial de la terminal) |
| busco | `~/miniconda3/envs/busco` | BUSCO (`results/strain_selection/README.md`) |
| ncbi-datasets | `~/miniconda3/envs/ncbi-datasets` | Descarga de ensamblajes (mismo README) |
| metabolic-models | `~/miniconda3/envs/metabolic-models` | Primera carga de iJA1121 con COBRApy y Python 3.11.16 (nota de la primera ejecución) |
| memote | `/Volumes/TDG_SSD/conda_envs/memote` | MEMOTE, cobra, consistencia y comparación P0–P1 |
| genome_compare | `/Volumes/TDG_SSD/conda_envs/genome_compare` | MMseqs2 (nota de comparación de proteomas) |
| sintenia | `/Volumes/TDG_SSD/conda_envs/sintenia` | BLAST+, pygenomeviz, presencia-ausencia, clasificación funcional y figuras. Exportado en `results/genome_comparison/synteny/environment_sintenia.yml` |

También existen `barrnap`, `bioprocesos`, `eda_beta`, `tcrcd3` y `bactabolize`, sin uso documentado en esta metodología (Bactabolize queda excluido).

### 2.7.2 Versiones registradas — `ENCONTRADO`

| Herramienta | Versión | Fuente |
|---|---|---|
| gapseq | 2.1.0 (commit `6dd10631`); base de secuencias 1.5 (Bacteria, 2026-05-29) | Cabecera de `results/gapseq/*/…-all-Reactions.tbl`; SBML de DSM 319; nota gapseq Run 01 |
| BLAST+ (gapseq) | 2.17.0+ | `results/gapseq/*/…-all-find_aligner.log` |
| pyrodigal (gapseq) | 3.7.1 | Columna «source» de `results/gapseq/NBRC_15308/genomic.gff` |
| Solver de gapseq | GLPK | Nota gapseq Run 01 |
| MEMOTE | 0.17.0, **inferida** (ver 2.5.2) | `vault:Wiki_TDG/Herramientas/MEMOTE.md` |
| Python / cobra (MEMOTE) | 3.10.22 / 0.32.1 | Campo `meta` de los informes MEMOTE |
| optlang | 1.9.1 | `results/model_comparison_DSM319/README.md` |
| BUSCO / Prodigal / hmmsearch | 6.0.0 / 2.6.3 / 3.4 | `results/strain_selection/README.md` |
| NCBI datasets | 18.37.0, instalada al 2026-11-04 (no se confirmó que fuera la de la descarga) | Mismo README |
| MMseqs2 | 18.8cc5c | `vault:Wiki_TDG/Metodologias/Comparación de proteomas.md` |
| BLAST+ (sintenia y presencia-ausencia) | 2.17.0+ | `results/genome_comparison/presence_absence_full/reports/commands_and_versions.log`; `environment_sintenia.yml` |
| Python / Biopython (entorno sintenia) | 3.11.17 / 1.88 | Mismo log |
| matplotlib | 3.11.2 | `results/genome_comparison/comparison_figures/reports/commands_and_versions.log` |
| pandas | 2.3.3 (con Python 3.11.14) | `results/genome_comparison/functional_presence_absence/reports/run_log.txt` |
| pygenomeviz | 1.7.0 | Nota de sintenia del vault (tabla de versiones) |
| eggNOG-mapper | 2.1.13 (diamond, `--dmnd_iterate no`) | `results/genome_comparison/annotation_recovery/reports/commands_and_versions.log` |
| Python (COBRApy, primera carga de iJA1121) | 3.11.16; versión de cobra no registrada | Nota de la primera ejecución |

---

## Figuras existentes

| Ruta | Qué muestra | Observación |
|---|---|---|
| `results/strain_selection/atcc14581_assemblies/comparacion_grafico.png` | BUSCO de los 8 ensamblajes, con GCA_006094495.1 marcado como «elegido» | C calculado como S + D redondeados (99,1 en vez de 99,2). Copia en `vault:Identificación de Cepa/comparacion_ensamblajes_ATCC14581.png` |
| `results/strain_selection/LVN01/busco_linajes.png` | BUSCO de LVN01 en tres linajes | Valores escritos dentro del script. Copia en `vault:Identificación de Cepa/busco_linajes.png` |
| `results/genome_comparison/synteny/sintenia.png` (.svg) | Sintenia v1: megablast ≥ 80 % de identidad, ≥ 1 kb | Documentada (nota de sintenia, §4) |
| `results/genome_comparison/synteny/sintenia_v2.png` (.svg) | Sintenia v2: ≥ 80 % de identidad, ≥ 10 kb | Documentada como «figura final» (§9.3) |
| `results/genome_comparison/synteny/sintenia_v3.png`, `sintenia_v4.png` (.svg) | Variantes de sintenia | Sin documentar (Inventario, §1.3) |
| `results/genome_comparison/synteny/sintenia_genes_dotplot.png` (.svg) | Dotplot de pares ortólogos por posición | Sin documentar |
| `results/genome_comparison/synteny/circular_NBRC.png` y `circular_NBRC_con_plasmidos.png` (.svg) | Mapas circulares de NBRC | Sin documentar |
| `results/genome_comparison/comparison_figures/figures/A1_estado_asociacion_KEGG.png` (.svg) | Proporción de proteínas sin correspondencia según su asociación con KEGG | Documentada (nota de clasificación funcional, §4.4) |
| `…/A2_subsistemas_metabolicos_KEGG.png` | Proteínas por subsistema KEGG | Documentada |
| `…/A3_rutas_metabolicas_KEGG_mapa_calor.png` | Mapa de calor de rutas KEGG por grupo | La nota la considera más adecuada para un anexo |
| `…/B1_categorias_por_clase_presencia_ausencia.png` | Categorías funcionales por clase de presencia-ausencia | Documentada (§4.3) |
| `…/B2_nivel_informacion.png` | Nivel de información de la anotación por grupo | Documentada (§4.1) |
| `…/B3_funcion_asignada_por_clase.png` | Porcentaje con función asignada en cada clase | Documentada (§4.2) |
| `results/genome_comparison/functional_classification/figures/fig1_categorias_por_grupo_pct.png`, `fig2_tipo_asignacion_por_grupo.png` (.svg) | Categorías funcionales y tipo de asignación por grupo | No están citadas en la nota de síntesis |
| `results/genome_comparison/unique_genes/unicos_metabolismo_KEGG.png` (.svg) | Genes únicos en rutas metabólicas KEGG (análisis anterior, 2026-10-20) | Versión anterior; ver contradicción C6 |

Las copias de A1–A3 y B1–B3 están en `vault:Wiki_TDG/Resultados/Figuras/`, con md5 idéntico al original según la nota. No hay figuras de MEMOTE, de consistencia ni de FBA; los informes MEMOTE son HTML interactivos (`results/memote/*.html`).

---

## Tabla resumen

| Ítem | Estado |
|---|---|
| 2.2 Tabla de los 8 ensamblajes con BUSCO | ENCONTRADO |
| 2.2 Datos de LVN01 | ENCONTRADO |
| 2.2 Por qué se eligió GCA_006094495.1 | NO ENCONTRADO |
| 2.3 Proteínas por categoría y cepa | ENCONTRADO |
| 2.3 Sintenia: resumen, bloques y figuras | ENCONTRADO (v3, v4, dotplot y circulares sin documentar) |
| 2.3 Presencia-ausencia por clase (incluida la clase 0) | ENCONTRADO |
| 2.3 eggNOG: categorías y rutas KEGG | ENCONTRADO |
| 2.4 Reacciones, metabolitos y genes por modelo | ENCONTRADO |
| 2.4 Reacciones de gap-filling | PARCIAL (NBRC por pasos del log; DSM por diferencia con el borrador) |
| 2.4 Medio propuesto | ENCONTRADO |
| 2.4 Crecimiento reportado | ENCONTRADO |
| 2.4 Comando y parámetros de DSM 319 | PARCIAL (solo en el historial de la terminal) |
| 2.5 Puntuación global y por sección de MEMOTE | ENCONTRADO |
| 2.5 Versión de MEMOTE | PARCIAL (inferida, 0.17.0) |
| 2.5 Consistencia y % de desbalance por modelo | ENCONTRADO |
| 2.5 iJA1121: experimentos de eliminación | ENCONTRADO (comandos no archivados) |
| 2.5 iJA1121: grupos y clasificación R/P/NR | PARCIAL (G3–G11 sin niveles; UDP con escala propia; criterio no unificado) |
| 2.5 Comparación de desbalances gapseq – iJA1121 | ENCONTRADO |
| 2.6 iJA1121: objetivo, intercambios y crecimiento | ENCONTRADO |
| 2.6 Quimiostato de Fürch et al. (2007) | NO ENCONTRADO |
| 2.6 ATP sintasa | NO ENCONTRADO |
| 2.6 Tabla S1 (Biolog) | NO ENCONTRADO (solo el dato reportado por el artículo) |
| 2.6 gapseq en condiciones comparables | ENCONTRADO para DSM 319; NO ENCONTRADO para NBRC 15308 |
| 2.7 Entornos conda | ENCONTRADO |
| 2.7 Versiones de herramientas | ENCONTRADO (MEMOTE inferida) |

## Contradicciones encontradas

Se reportan todas las fuentes, sin elegir entre ellas.

| # | Dato | Valores y fuentes |
|---|---|---|
| C1 | Metabolitos de iJA1121 | **1359** en `vault:Recursos/iJA1121 - Corriendo el modelo Primera vez.md` («1709 reacciones, 1359 metabolitos») · **1349** en `results/memote/reporte_iJA1121.html`, `results/model_comparison_DSM319/README.md` (P0.1) y `vault:Wiki_TDG/Resultados/Evaluación MEMOTE de iJA1121.md` |
| C2 | N50 de LVN01 | **2,2 kb** en `vault:Recursos/Análisis de  GCA_003312255.1 con BUSCO cepa LVN01.md` · **2 kbp** en `results/strain_selection/LVN01/*/short_summary*.txt` · **~2.000** en `vault:Decisiones/2026-11-04 Selección de la cepa NBRC 15308.md` |
| C3 | Valor C de BUSCO de GCA_006094495.1 | **99,2 %** en `short_summary` y `comparacion_busco.csv` · **99,1 %** en `comparacion_grafico.png`. Explicado en `results/strain_selection/README.md`: afecta a 6 de 8 ensamblajes y a `bacillus_odb12` de LVN01 (71,8 frente a 71,7) |
| C4 | Puntuación global de gapseq NBRC 15308 | **87,7 %** en el informe MEMOTE · **83,0 %** recalculado en `vault:Gapseq_01/MEMOTE test gapseq Run 01.md`, que no logró reproducirlo. `vault:Wiki_TDG/Herramientas/MEMOTE.md` describe la fórmula con pesos por sección; la nota de gapseq no se ha actualizado |
| C5 | Reacciones desbalanceadas de gapseq NBRC 15308 | El texto original de `vault:Gapseq_01/MEMOTE test gapseq Run 01.md` presenta `rxn12029_c0` como fallo de carga y omite `rxn06596_c0` · el informe MEMOTE y `results/gapseq_stoichiometric_consistency/` dan 4 en masa y 2 en carga, y `rxn12029_c0` falla en ambas. La nota ya tiene una corrección fechada del 2026-12-01 |
| C6 | Proporción de hipotéticas o sin función entre las proteínas sin correspondencia | `results/genome_comparison/unique_genes/resumen_unicos.tsv` (2026-10-20), `pct_hipoteticas`: DSM 69,1 %, NBRC crom. 47,7 %, plásmidos 38,8 % · `functional_classification/tables/category_summary.tsv`, «Función no determinada»: DSM 62,4 %, NBRC crom. 49,7 %, plásmidos 39,9 % · `vault:Wiki_TDG/log.md` (2026-11-25): «entre el 44 % (NBRC) y el 69 % (DSM) son hipotéticas». Las definiciones parecen distintas, pero no se verificó |
| C7 | Genes no compartidos dentro de bloques | Nota de sintenia, §10: DSM 298 genes en 22 bloques; NBRC crom. 533 en 33 · `unique_genes/resumen_unicos.tsv`, `en_bloque`: DSM 136 (37,6 %); NBRC crom. 324 (71,2 %); plásmidos 274. Los universos parecen distintos, pero no se verificó |
| C8 | Número de proteínas de partida | NCBI (`gene_categories_v3.tsv`): NBRC 5596 y DSM 5100 · gapseq/pyrodigal (`…-all-find_aligner.log`): NBRC 5855 y DSM 5192 · eggNOG (`annotation_recovery/reports/commands_and_versions.log`): NBRC 5315 y DSM 4835 consultas. Las fuentes son distintas; no está documentado por qué eggNOG procesó menos proteínas |
| C9 | Genes de iJA1121 | 1121 declarados (SBML, MEMOTE) · 1108 locus tags válidos (`results/model_comparison_DSM319/README.md`, P0.1: 13 identificadores son restos de reglas GPR) |
| C10 | Institución de la anotación de DSM 319 | «TU Braunschweig, 2015» en `results/genome_comparison/pilot_presence_absence/reports/pilot_report.md` (§11) y `docs/genome_comparison/2026-11-07_propuesta_matriz_evidencias_E1-E5.md` · IGS, Universidad de Maryland, envío de 2010, según el GBFF (`vault:Wiki_TDG/Organismos/Ensamblajes y anotaciones de NBRC 15308 y DSM 319.md`, §2) |
| C11 | Plásmidos de ATCC 14581 | 6 en el GBFF · 7 en la literatura (misma nota de ensamblajes, §1; pregunta abierta en `vault:Wiki_TDG/Preguntas_Abiertas/Índice de preguntas.md`) |
| C12 | Notas del vault con estado desactualizado | `vault:Wiki_TDG/Resultados/Inventario de análisis realizados.md` (§2.2) marca «Nota en el vault: No» para iJA1121 y gapseq DSM 319, aunque las actualizaciones fechadas posteriores las documentan. No muestra el resultado de G3–G11, que en el repositorio solo tiene informes preliminares. `results/model_comparison_DSM319/` (2026-12-09) todavía no aparece en el vault |
