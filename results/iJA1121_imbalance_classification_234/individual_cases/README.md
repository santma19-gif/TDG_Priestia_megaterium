# G11. Casos individuales y vías pequeñas

Caracterización interna (fase 1) de las 20 reacciones de G11. Sin consultas externas y sin niveles de evidencia. El informe está en `preliminary_report.md`.

## Contenido

| Ruta | Contenido |
|---|---|
| `preliminary_report.md` | Informe de la caracterización interna |
| `tables/antecedent_mentions.tsv` | Tablas de bloques anteriores que mencionan especies o reacciones del grupo |
| `tables/characterization_log.txt` | Resumen, hashes de entrada y entorno |
| `tables/gene_annotation_context.tsv` | Genes del GPR en el GFF de DSM 319 |
| `tables/internal_relations.tsv` | Parejas con metabolitos compartidos; balance neto y sentido permitido |
| `tables/metabolites.tsv` | Especies, fórmula, carga, paridad, KEGG, uso en el modelo y especies con la misma fórmula |
| `tables/model_comparators.tsv` | Reacciones del modelo con los mismos metabolitos no frecuentes |
| `tables/pathway_sums.tsv` | Recorridos de 3 o más reacciones (suma automática; ver el informe) |
| `tables/reaction_table_20.tsv` | Inventario, vector, evaluabilidad, especies impares o con R, ejercicios aritméticos y anotaciones |
| `tables/vector_patterns.tsv` | Vectores y relación entre H y carga |
| `selection/antecedent_comparison.tsv` | Comparación con antecedentes |
| `selection/cases_without_hypothesis.tsv` | Reacciones caracterizadas sin hipótesis |
| `selection/hypotheses.tsv` | Hipótesis internas |
| `selection/open_questions.tsv` | Preguntas para la fase externa |
| `selection/representative_reactions.tsv` | Reacciones representativas |
| `selection/subgroups.tsv` | Subgrupos |
| `run_log.txt`, `verification_log.txt`, `manifest_sha256.tsv` | Comandos, comprobaciones y hashes |

Las sumas automáticas de `tables/pathway_sums.tsv` y las parejas por metabolitos compartidos no son rutas; ver el informe.

## Reproducción

Desde la raíz del repositorio, con los scripts comunes de `../internal_G3_G11/code/` (descritos en `../internal_G3_G11/README.md`):

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/characterize_group.py --group G11 --outdir <vacía>/tables
python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/selection_tables.py --group G11 --outdir <vacía>/selection
python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/verify_group.py --group G11 --rerun1 <vacía1> --rerun2 <vacía2>
```
