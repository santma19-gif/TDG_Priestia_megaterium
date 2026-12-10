# Protocolo piloto de presencia/ausencia genómica (copia)

> Copia del protocolo entregado por el usuario el 2026-11-07 para el piloto. Las decisiones operativas que se tomaron al implementarlo están en `pilot_report.md` (sección 2), no aquí.

## 1. Directorio de trabajo

Repositorio: `/Volumes/TDG_SSD/TDG_Priestia_megaterium`

Antes de comenzar:
- Comprobar que el SSD está montado.
- Verificar la rama actual y el estado de Git.
- Inspeccionar los archivos y scripts existentes relacionados con la clasificación de genes, RBH, BLASTn y sintenia.
- Comprobar las rutas y versiones de BLAST+ y Biopython en el entorno `sintenia`.

Hay cambios y archivos sin seguimiento preexistentes. No se modifican, eliminan, mueven, restauran ni incluyen en Git.

## 2. Objetivo

Evaluar mediante tBLASTn si las proteínas clasificadas como `sin_correspondencia_detectable` tienen regiones homólogas en el genoma de la otra cepa, aunque esas regiones no estén representadas en el proteoma anotado. El piloto valida el procedimiento antes de la comparación completa de las 1095 proteínas.

## 3. Entradas

**NBRC 15308**
- `data/genomes/NBRC_15308/genomic.fna`
- `data/genomes/NBRC_15308/protein.faa`
- `data/genomes/NBRC_15308/genomic.gbff`
- `data/genomes/NBRC_15308/genomic.gff`

**DSM 319**
- `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/GCA_000025805.1_ASM2580v1_genomic.fna`
- `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa`
- `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gbff`
- `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff`

**Resultados de comparación existentes**
- `results/genome_comparison/mmseqs/RBH_A_forward.tsv`
- `results/genome_comparison/mmseqs/gene_categories_v3.tsv`
- `results/genome_comparison/unique_genes/unique_NBRC_15308.faa`
- `results/genome_comparison/unique_genes/unique_DSM_319.faa`
- `results/genome_comparison/synteny/NBRC_vs_DSM_blastn.tsv`
- `results/genome_comparison/synteny/DSM_vs_NBRC_blastn.tsv`

No suponer nombres de columnas ni formatos: inspeccionar cabeceras, separadores e identificadores reales.

## 4. Selección del conjunto piloto

1. 20 pares RBH de `RBH_A_forward.tsv` (40 proteínas); cada proteína se busca contra el genoma de la otra cepa.
2. 20 candidatos cromosómicos NBRC (de las 455 candidatas cromosómicas).
3. 20 candidatos DSM (de las 362 candidatas).
4. 10 candidatos plasmídicos NBRC (de las 278 candidatas plasmídicas).
5. 10 candidatos `correspondencia_parcial` NBRC y 10 DSM, si pueden recuperarse de `gene_categories_v3.tsv`.

Considerar la longitud y el replicón de origen; incluir proteínas cortas, intermedias y largas cuando sea posible. Documentar identificador, cepa, replicón, longitud, categoría original, criterio de selección y semilla o procedimiento determinista. No inventar identificadores ni sustituir candidatos sin documentarlo.

Preparar un pequeño conjunto de secuencias barajadas que conserve la composición de aminoácidos, como controles exploratorios de coincidencias inespecíficas, sin mezclarlos con los resultados biológicos.

## 5. Bases de datos

BLAST+ 2.17.0 del entorno `/Volumes/TDG_SSD/conda_envs/sintenia`. Bases nucleotídicas independientes para el genoma completo de NBRC 15308 (cromosoma y seis plásmidos) y para el genoma de DSM 319 (cromosoma), con `makeblastdb -parse_seqids`. No sobrescribir bases ni resultados preexistentes.

## 6. Búsquedas tBLASTn

Dos direcciones: proteínas NBRC → genoma DSM 319, y proteínas DSM 319 → genoma completo NBRC. Búsqueda inicial exploratoria y permisiva, con E-value y demás parámetros registrados. Sin umbrales definitivos de identidad ni cobertura.

Campos mínimos: `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp sframe qseq sseq`.

No descartar HSP parciales. Para proteínas cortas, comparar con y sin filtrado de baja complejidad, documentar las diferencias y no interpretarlas con los mismos criterios que las largas.

## 7. Integración con anotaciones

Con los GBFF/GFF originales, comprobar si las regiones coinciden con CDS anotadas, pseudogenes o regiones sin CDS anotada. Los pseudogenes no aparecen en los `.faa` pero sí como features. No confundir una coincidencia sobre un pseudogén con una CDS funcional. Usar Biopython 1.88 del entorno `sintenia`. No descargar ni cambiar anotaciones.

## 8. BLASTn y sintenia existentes

No repetir el BLASTn genoma-genoma. Usar los archivos existentes como evidencia complementaria. No transferir automáticamente el umbral de identidad del 80 % del BLASTn a tBLASTn.

## 9. Análisis de resultados

- **Tabla de HSP:** una fila por alineamiento, con todas las métricas originales.
- **Tabla consolidada por proteína:** identificador, cepa, replicón, longitud, genoma de destino, número de HSP, mejor identidad, mejor E-value, bit score, cobertura individual y combinada no redundante de la consulta, coordenadas y orientación, marco, correspondencia con CDS/pseudogén/región no anotada, observaciones.

No sumar coberturas de HSP solapados. Documentar el criterio de agrupación de HSP. No asignar categorías biológicas a partir de un solo alineamiento.

## 10. Herramientas complementarias

Principalmente tBLASTn y Biopython. No instalar herramientas. No depender de miniprot. Prodigal/pyrodigal pueden considerarse en una fase posterior.

## 11. Organización

`results/genome_comparison/pilot_presence_absence/` con `inputs/`, `databases/`, `alignments/`, `tables/`, `reports/` y `scripts/`. Copia del protocolo en `reports/pilot_protocol.md`. No modificar ni sobrescribir archivos anteriores.

## 12. Restricciones

No instalar, actualizar ni eliminar paquetes; no modificar entornos Conda, FASTA, GBFF, GFF, resultados previos ni `.gitignore`; no ejecutar `git add`, `commit`, `checkout`, `reset`, `clean` ni `push`; no descargar archivos. Escribir todo en el directorio del piloto. Registrar comandos y versiones. Ante inconsistencias o rutas incorrectas, detenerse y reportar.

## 13. Informe final

1. Conjunto seleccionado y distribución por grupo.
2. Comandos y parámetros exactos de tBLASTn.
3. Número de HSP por dirección.
4. Resultados de los controles RBH.
5. Resultados de los candidatos sin correspondencia proteómica detectable.
6. Diferencias entre proteínas cortas y largas.
7. Coincidencias con CDS, pseudogenes y regiones no anotadas.
8. Casos que requieren revisión de sintenia.
9. Limitaciones y problemas.
10. Recomendación fundamentada de parámetros y criterios para el análisis completo.

No ejecutar todavía la comparación completa de las 1095 proteínas.
