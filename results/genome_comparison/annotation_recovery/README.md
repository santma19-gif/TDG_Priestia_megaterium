# annotation_recovery — recuperación y consolidación de anotaciones (fase 1)

- **Fecha:** 2026-11-24
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable` (NBRC 15308: 733; DSM 319: 362), con la clasificación de `presence_absence_full/tables/proteins.tsv` sin cambios.
- **Alcance:** recuperar y consolidar las anotaciones originales de GBFF, GFF, FAA y eggNOG.
  - **No** hay categorías funcionales ni etiquetas de completitud.
  - **No** hay consultas externas ni análisis de homología.

## Ejecución

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
    results/genome_comparison/annotation_recovery/scripts/recover_annotations.py
```

- **Dependencias:** Python 3.11.17 (biblioteca estándar) y Biopython 1.88, que solo se usa como control del lector GBFF. Las dos están en el entorno `sintenia`.
- **No sobrescribe:** el script se detiene si `tables/` o `reports/` ya tienen contenido. Para reproducirlo, mover antes esas carpetas a otro sitio.
- **Entradas:** de solo lectura; sus md5 están en `reports/input_md5.tsv`.

## Archivos

| Archivo | Contenido |
|---|---|
| `tables/master_annotation_table.tsv` | Una fila por proteína (1095). Ver los prefijos de columna más abajo |
| `tables/annotation_records.tsv` | Formato largo: una fila por proteína, fuente, campo y valor (53 449 filas). Columnas `protein_id`, `cepa`, `fuente` (`GBFF_CDS`, `GBFF_gene`, `GFF_CDS`, `GFF_gene`, `FAA`, `eggNOG`), `archivo`, `registro` (ubicación, línea del GFF o query), `campo`, `indice_valor`, `valor_original` y `valor_decodificado` (solo GFF, y solo si cambia) |
| `tables/summary_by_strain.tsv` | Disponibilidad de campos por grupo (NBRC total, cromosoma y plásmidos; DSM), con la definición de cada métrica |
| `tables/product_inventory.tsv` | Valores literales distintos de `/product` y de `Description` de eggNOG, con sus `protein_id` y marcadores léxicos (no son etiquetas) |
| `tables/consistency_checks.tsv` | 48 controles: 45 OK y 3 discrepancias explicadas en el informe |
| `reports/limitations_report.md` | Fuentes, campos, correspondencias, diferencias entre archivos, eggNOG y limitaciones |
| `reports/completeness_rules_proposal.md` | Reglas de completitud **propuestas, no aplicadas** |
| `reports/input_md5.tsv`, `reports/commands_and_versions.log` | md5 de las entradas antes y después, versiones y comando |
| `reports/git_status_before.txt`, `reports/git_status_after.txt` | Estado de Git antes y después. No se hizo ninguna operación Git |

## Columnas de la tabla maestra

| Prefijo | Origen | Tratamiento |
|---|---|---|
| `cepa`, `protein_id` | `proteins.tsv` | — |
| `pa_*` | `presence_absence_full/tables/proteins.tsv` | Copia sin cambios de clase, subtipo, marcas, replicón y duplicados |
| `gbff_*` | Feature CDS y feature `gene` del GBFF | Literal. Varios valores separados por ` \| `. `gbff_translation_longitud` en lugar de la secuencia |
| `deriv_*` | `/inference` del GBFF | **Transformación:** método e identificadores `RefSeq:` y `HMM:` extraídos con expresiones regulares |
| `gff_*` | Filas CDS y `gene` del GFF | Literal (sin decodificar) |
| `faa_*` | `protein.faa` | Cabecera literal, descripción (sin el ID ni el `[organismo]`), longitud y md5 de la secuencia |
| `eggnog_*` | `*.emapper.annotations` | Literal, con `-` incluido |
| `chk_*` | Controles mecánicos entre GBFF, GFF, FAA y `proteins.tsv` | `igual`, `diferente` y variantes de formato explícitas |
| `dif_*` | Comparación mecánica NCBI–eggNOG (gen, EC) | No decide cuál es correcta |
| `disp_*`, `n_campos_eggNOG_funcionales_con_valor` | Indicadores de disponibilidad (sí/no) | Descriptivos, no funcionales |
| `observaciones_registro` | Observaciones mecánicas | Por ejemplo, CDS compuesta, `inference` perdida en el GFF o sin fila eggNOG |

**Valores explícitos de ausencia:**
- `No disponible: campo ausente en el registro`: el registro existe, pero no tiene ese campo.
- `No disponible: sin fila en el archivo eggNOG`: la proteína no aparece en el archivo eggNOG. La causa no está verificada.
- `No disponible: sin registro en la fuente`.

El `-` de eggNOG significa que la fila existe y el campo no tiene valor, y se conserva tal cual.
