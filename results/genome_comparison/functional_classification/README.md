# functional_classification: clasificación funcional descriptiva (fase 2)

- **Fecha:** 2026-11-24
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable` (NBRC 15308: 733; DSM 319: 362).
- **Entrada:** la fase 1 (`../annotation_recovery/`), que no se vuelve a ejecutar.
- **Alcance:** organizar y comparar descriptivamente las anotaciones funcionales disponibles.
  - Sin enriquecimiento estadístico.
  - Sin conclusiones sobre capacidades metabólicas.
  - Sin relación con los modelos FBA.

## Ejecución

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
    results/genome_comparison/functional_classification/scripts/classify.py
```

- **Dependencias:** Python 3.11.17 (biblioteca estándar) y matplotlib 3.11.2, del entorno `sintenia`.
- **No sobrescribe:** el script se detiene si `tables/`, `reports/` o `figures/` tienen contenido. Para reproducirlo, mover antes esas carpetas.
- **Pruebas:** la variable `FC_OUT` desvía la salida a otra carpeta y solo se usó para pruebas fuera del repositorio.
- **Entradas:** de solo lectura; md5 en `reports/input_md5.tsv`.

## Archivos

| Archivo | Contenido |
|---|---|
| `scripts/rules.py` | Categorías, 63 reglas y pares complementarios, como datos |
| `scripts/classify.py` | Procedimiento, tablas y figuras |
| `tables/protein_functional_categories.tsv` | Una fila por proteína (1095). Incluye identificadores, clase de presencia-ausencia, textos originales, categoría principal y secundaria, tipo de asignación, justificación, fuente, reglas, categoría por fuente, especificidad, incertidumbre, discrepancias, observaciones y la categoría del 2026-11-07 |
| `tables/category_definitions.tsv` | Definición, criterio, reglas, cambio respecto a la propuesta y equivalente del 2026-11-07 |
| `tables/classification_rules.tsv` | Reglas con patrón, nivel y uso |
| `tables/category_summary.tsv` | Recuento y % por categoría y grupo (NBRC cromosoma, NBRC plásmidos, NBRC total, DSM) |
| `tables/assignment_summary.tsv` | Tipo de asignación, especificidad, incertidumbre, discrepancias y disponibilidad, por grupo |
| `tables/unclassified_proteins.tsv` | NO_DET y NO_CONCL (571), con las mismas columnas |
| `tables/category_by_pa_class.tsv` | Categoría × clase de presencia-ausencia |
| `tables/crosswalk_2026-11-07.tsv` | Correspondencia con `functional_differences/` (no modificada) |
| `tables/consistency_checks.tsv` | 17 controles |
| `reports/classification_methodology.md` | Auditoría, categorías, reglas, jerarquía y ejemplos |
| `reports/functional_comparison.md` | Resultados descriptivos, casos ambiguos y limitaciones |
| `figures/` | `fig1_categorias_por_grupo_pct` y `fig2_tipo_asignacion_por_grupo` (PNG y SVG) |
| `reports/commands_and_versions.log`, `reports/git_status_*.txt` | Versiones, comando y estado de Git |
