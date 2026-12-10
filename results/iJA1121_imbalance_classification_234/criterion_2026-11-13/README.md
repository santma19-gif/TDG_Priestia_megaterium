# Simulación retrospectiva del criterio común: G2 y Acil-CoA/ACP

- **Fecha:** 2026-11-13.
- **Criterio aplicado:** `docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0.
- **Universo:** las 13 reacciones de G2 (`oxoacid_dehydrogenase/`) y las 24 del bloque Acil-CoA/ACP (`acyl_coa_acp/`).
- **Alcance:** reclasificación de la explicación del desbalance. **No es una investigación nueva**: no hubo consultas externas ni cálculos bioquímicos nuevos, y no se modificaron tablas de evidencia, el SBML ni los informes de MEMOTE.

## Resultado

| Bloque | Conservan el nivel | Respaldada → Probable | A No resuelta |
|---|---:|---:|---:|
| G2 | 13 | 0 | 0 |
| Acil-CoA/ACP | 5 | 19 | 0 |
| Total | 18 | 19 | 0 |

Los niveles de respaldo bioquímico y funcional no cambian. La tabla los copia de las tablas originales para que se pueda comprobar.

## Archivos

| Ruta | Contenido |
|---|---|
| `tables/retrospective_simulation.tsv` | Una fila por reacción: nivel original, componentes de masa y carga, nivel resultante, elemento decisivo, justificación y evidencia |
| `code/build_retrospective_simulation.py` | Combina los niveles originales de las tablas archivadas con los niveles asignados en la simulación |

Abreviaturas de la columna `evidence`:
- **Acil:** RE = `acyl_coa_acp/external/tables/reaction_evidence.tsv`; ME = `acyl_coa_acp/external/tables/metabolite_evidence.tsv`; SA = `acyl_coa_acp/tables/species_accounting.tsv` (excesos por especie, usados en la prueba de cancelación).
- **G2:** G2-RE, G2-ME y G2-RC = `reaction_evidence.tsv`, `metabolite_evidence.tsv` y `reference_closure.tsv` en `oxoacid_dehydrogenase/external/tables/`.

## Reproducción

Desde la raíz del repositorio:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/criterion_2026-11-13/code/build_retrospective_simulation.py --outdir <carpeta_vacia>
```

El script se detiene si la carpeta de salida no está vacía, si falta una reacción o si el universo no tiene 37 filas. Los niveles de masa y carga se registran en el script tal como se decidieron en la simulación revisada por el usuario: el script no los deduce automáticamente.

## Registro de cambios por bloque

- `acyl_coa_acp/CHANGELOG_2026-11-13_criterio.md`: las 19 reclasificaciones.
- `oxoacid_dehydrogenase/CHANGELOG_2026-11-13.md`, sección «Aplicación del criterio común»: cambios solo en la justificación.
