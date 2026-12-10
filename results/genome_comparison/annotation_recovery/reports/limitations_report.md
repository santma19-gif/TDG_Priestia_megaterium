# Recuperación de anotaciones: fuentes, controles y limitaciones

- **Fecha:** 2026-11-24
- **Fase:** 1. Recuperación y consolidación de las anotaciones originales.
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable`:
  - NBRC 15308: 733 (455 cromosómicas y 278 plasmídicas);
  - DSM 319: 362.
- **Script:** `scripts/recover_annotations.py`. Las instrucciones de uso están en `../README.md`.
- **Estado:** solo recuperación.
  - Sin categorías funcionales ni etiquetas de completitud.
  - Sin consultas externas.
  - Sin repetir análisis de homología.
  - Ningún archivo de entrada modificado: los md5 son idénticos antes y después (`input_md5.tsv`).

Marcas: **[O]** observado en los archivos · **[L]** limitación · **[I]** interpretación prudente.

---

## 1. Fuentes utilizadas

| Fuente | Archivo | Uso |
|---|---|---|
| Clasificación genómica | `presence_absence_full/tables/proteins.tsv` | Conjunto de 1095, clase, subtipo, marcas, replicón y duplicados. Se copia sin cambios en las columnas `pa_*` |
| Categorías de proteomas | `mmseqs/gene_categories_v3.tsv` | Control: el conjunto es exactamente `sin_correspondencia_detectable` |
| GBFF de NCBI | `data/genomes/NBRC_15308/genomic.gbff`; `data/genomes/DSM_319/…/GCA_000025805.1/genomic.gbff` | Feature CDS (todos sus calificadores) y feature `gene` con el mismo `locus_tag` |
| GFF de NCBI | `genomic.gff` de cada cepa | Filas CDS (todos sus atributos) y fila `gene` padre (`Parent`) |
| FAA de NCBI | `protein.faa` de cada cepa | Cabecera literal, longitud y md5 de la secuencia |
| eggNOG-mapper 2.1.13 | `eggnog/NBRC_15308.emapper.annotations`, `eggnog/DSM_319.emapper.annotations` | Las 20 columnas originales, copiadas literalmente, con los `-` incluidos |
| Tabla integrada anterior | `functional_presence_absence/tables/integrated_proteins.tsv` | Solo como control de equivalencia de los campos eggNOG. Sus columnas interpretativas no se incorporan |

Los identificadores se relacionan así:
- `protein_id` enlaza la clasificación, el GBFF (`/protein_id`), el GFF (atributo `protein_id`), el FAA (primer token de la cabecera) y eggNOG (columna `query`);
- `locus_tag` enlaza la CDS con su feature `gene` en el GBFF;
- `Parent` enlaza la CDS con su fila `gene` en el GFF.

## 2. Correspondencia entre identificadores [O]

**No hubo ningún caso ambiguo.** Detalle en `tables/consistency_checks.tsv`: 45 de 48 controles OK; las 3 discrepancias se explican en el §4.

- Cada uno de los 1095 `protein_id` aparece en una sola CDS del GBFF, en el GFF y en el FAA.
- Los conjuntos completos coinciden en v3, FAA, GBFF y GFF: 5596 en NBRC y 5100 en DSM.
- Cada CDS tiene exactamente una feature `gene` en el GBFF y una fila `gene` padre en el GFF.
- Todas las `query` de eggNOG son `protein_id` de v3 y ninguna está duplicada.
- `locus_tag`, `product`, longitud y secuencia coinciden entre `proteins.tsv`, GBFF y FAA en las 1095.
- **Lector del GBFF.** Se usó un lector propio que conserva el texto literal, y se contrastó con Biopython 1.88: 0 diferencias en las 1095 CDS.

## 3. Campos disponibles y ausentes por fuente [O]

Recuentos completos en `tables/summary_by_strain.tsv`.

| Campo | NBRC 15308 (733) | DSM 319 (362) |
|---|---:|---:|
| GBFF `/product` | 733 | 362 |
| GBFF `/gene` | 21 | 27 |
| GBFF `/EC_number` | 9 | 34 |
| GBFF `/inference` | 733 (4 CDS con dos valores) | **0: el calificador no existe** |
| GBFF `/note` | 733 | **0** |
| GBFF otros calificadores | `/ribosomal_slippage`: 5 | ninguno |
| Algún `RefSeq:<id>` en `/inference` | 512 | 0 |
| Algún `HMM:<id>` (PF, TIGR o NF) en `/inference` | 100 | 0 |
| Fila en eggNOG | 603 | 245 |
| Sin fila en eggNOG | 130 | 117 |
| Fila eggNOG con `Description` distinta de `-` | 434 | 162 |
| Fila eggNOG con `PFAMs` distinta de `-` | 427 | 159 |
| Fila eggNOG con los 15 campos funcionales = `-` | 151 | 80 |
| Valores distintos de `/product` | 250 | 92 |

**Campos que no existen en ninguna de las dos cepas:** `/old_locus_tag`, `/db_xref` en la CDS, `/function`, `/experiment` y `/gene_synonym`.
- El único identificador externo en el GFF es `Dbxref=NCBI_GP:<protein_id>`, el mismo identificador de la proteína.
- Las CDS con proteína no llevan `/pseudo`: los pseudogenes sin proteína no forman parte del conjunto.

## 4. Diferencias entre GBFF, GFF y FAA [O]

1. **El GFF no contiene EC.** El GFF de ninguna de las dos cepas tiene `EC_number`: hay 0 apariciones en todo el archivo. Los 9 EC de NBRC y los 34 de DSM solo están en el GBFF.
   - Es una **limitación de la fuente**, no una contradicción.
   - Se registra en `chk_EC_GBFF_en_GFF = EC_ausente_en_GFF`.
2. **El GFF conserva solo parte de `inference` en 4 CDS de NBRC:** QCY24071.1, QCY25158.1, QCY25722.1 y QCY26355.1.
   - El GBFF tiene dos valores: `protein motif:HMM:PF…` y `similar to AA sequence:RefSeq:WP_…`.
   - El GFF solo tiene el de RefSeq, así que el identificador PF solo consta en el GBFF.
3. **`note` del GBFF frente a `Note` del GFF.**
   - Las 733 CDS de NBRC tienen `/note` en el GBFF («Derived by automated computational analysis using gene prediction method: …»).
   - En el GFF solo aparece `Note` en 6 filas: «programmed frameshift» en las 5 CDS con desfase y el texto sobre GatAB en una.
   - El método de predicción del GFF está en la columna 2 (`source`: GeneMarkS-2+ o Protein Homology).
4. **Formato del `product` en el GFF de ADF40343.1.**
   - GFF: `spore germination protein %2C putative`. Decodificado, queda «spore germination protein , putative», con un espacio antes de la coma.
   - GBFF y FAA: «spore germination protein, putative».
   - Es una diferencia de formato entre archivos. Se conservan los dos textos literales.
5. **Convenciones de la cabecera del FAA.** NCBI añade el `locus_tag` a la descripción en una parte de las proteínas, y el sufijo `(plasmid)` en las plasmídicas de NBRC.
   - Se reconocen de forma explícita (`chk_product_GBFF_FAA`) y no son discrepancias de anotación.
   - Una primera ejecución del script no reconocía el sufijo `(plasmid)` y marcó 278 diferencias. Se corrigió la regla y se volvió a ejecutar; la salida descartada no forma parte de los resultados.
6. **Ubicaciones compuestas.** 5 CDS de NBRC (2 cromosómicas y 3 plasmídicas) ocupan dos filas del GFF, una por segmento. Llevan `ribosomal_slippage` en el GBFF y `exception`/`Note` en el GFF. Todas sus filas tienen los mismos atributos.

## 5. eggNOG: incertidumbres [L]

- **Entrada no verificada.** La cabecera registra `emapper.py -i input.fasta … --itype proteins -m diamond --dmnd_iterate no`, ejecutado en un contenedor (`/opt/venv`, `/data`). `input.fasta` no está en el repositorio.
  - `mmseqs/*_recuperado.faa` tienen los mismos identificadores que los `protein.faa`, pero nada documenta que fueran la entrada.
- **Proteínas sin fila (130 en NBRC y 117 en DSM).** Se registran como «No disponible: sin fila en el archivo eggNOG», **sin atribuir causa**. Son posibles, entre otras:
  - que no tuvieran ortólogo semilla;
  - que no formaran parte de la entrada.

  La línea `## N queries scanned` coincide con el número de filas (5315 y 4835) y no permite distinguir esos casos.
- **Base de datos.** La versión de la base eggNOG no consta en la cabecera. Que sea la 5.0 sigue sin confirmar.
- **Literalidad.** El `-` de eggNOG se conserva. `integrated_proteins.tsv`, del 2026-11-07, lo había convertido en celda vacía: son 9919 celdas, y fuera de eso los valores son idénticos (control en `consistency_checks.tsv`).
- **Naturaleza de la anotación.** eggNOG transfiere anotaciones por ortología. `COG_category`, `Description`, KO, EC, GO y PFAM son **predicciones automáticas**, no validaciones funcionales. `COG_category` se copia sin agrupar ni resumir.

## 6. Diferencias entre NCBI y eggNOG [O]

Se registran por comparación mecánica, sin juzgar qué fuente es correcta. Ambos valores se conservan en la tabla maestra.

- **`gene` (NCBI) distinto de `Preferred_name` (eggNOG), con los dos presentes:** 7 casos.
  - QCY28313.1, QCY28451.1, QCY28501.1, QCY28620.1 y QCY28621.1: `sinI` frente a `sinR`;
  - QCY28401.1: `lanM` frente a `salB`;
  - ADF37959.1: `hag` frente a `flaA`.
- **EC de NCBI frente a EC de eggNOG, con los dos presentes:** 1 caso diferente en NBRC; 6 diferentes y 1 parcialmente coincidente en DSM.
  - En DSM, varios casos son EC incompletos en NCBI (`3.2.1.-`, `2.7.3.-`, `5.3.1.-`) frente a un EC completo en eggNOG.
  - La comparación es por igualdad literal: `diferente` no implica que los EC sean incompatibles.

## 7. Limitaciones que afectan la interpretación posterior [L]

- **Anotaciones asimétricas.**
  - NBRC (PGAP 4.7) documenta en `/inference` el método de cada CDS: homología con RefSeq, motivo HMM o predicción *ab initio*.
  - DSM 319 no documenta método, evidencia ni canalización.
  - Diferencias en el nivel de información de `product` entre cepas pueden reflejar la canalización y no la proteína (ver la nota del vault sobre ensamblajes y anotaciones).
- **Ninguna anotación es una validación experimental.** Los métodos de `/inference` y eggNOG son automáticos.
- **Dominios y familias.** En NCBI solo constan los identificadores HMM de `/inference` (100 de NBRC, ninguno de DSM). En eggNOG, `PFAMs` es una predicción. No se ejecutó InterProScan ni ninguna otra búsqueda.
- **Fuera del conjunto.** Quedan fuera los pseudogenes sin proteína (145 CDS pseudo en NBRC y 24 en DSM), las 601 proteínas con similitud alineada o correspondencia parcial y los RNA.
- **Clases de presencia-ausencia.** Se copian sin cambios. Las clases 1 y 3 tienen señal genómica en la otra cepa. Ninguna clase implica ausencia ni ortología (ver `Categorías de presencia-ausencia` en el vault).
- **Duplicados.** Se conservan como filas separadas (`pa_id_grupo_duplicado`, `pa_duplicados`). Los recuentos de `summary_by_strain.tsv` son por proteína, no por secuencia única.
- **Identificadores derivados** (`deriv_*`): `deriv_ids_RefSeq` y `deriv_ids_HMM` se extraen de `/inference` con expresiones regulares (`RefSeq:<id>`, `HMM:<id>`). Son una transformación; el texto original está en `gbff_inference`. No se consultaron.
- **Decodificación del GFF.** Los valores del GFF se guardan literalmente. La decodificación por porcentaje (GFF3) solo se usa para comparar, y en `annotation_records.tsv` va en una columna aparte (`valor_decodificado`).
- **Sin etiquetas de completitud.** Las reglas se proponen en `completeness_rules_proposal.md` y no se han aplicado.
- **Fuera de Git.** Estos resultados, como los de presencia-ausencia y eggNOG, no están versionados.
