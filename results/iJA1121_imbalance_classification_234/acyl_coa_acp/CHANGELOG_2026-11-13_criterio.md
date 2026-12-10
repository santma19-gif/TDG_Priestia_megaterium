# Registro de cambios del bloque Acil-CoA/ACP: aplicación del criterio común (2026-11-13)

- **Motivo:** aplicar el criterio común de clasificación (`docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0), aprobado por el usuario tras la revisión transversal de `COA[c]` entre G2 y este bloque.
- **Origen del cambio:** la reclasificación procede de aplicar ese criterio a la evidencia ya archivada. **No es una investigación bioquímica nueva**: no hubo consultas externas ni análisis nuevos.
- **Simulación archivada:** `../criterion_2026-11-13/tables/retrospective_simulation.tsv`.
- **Qué no cambia:**
  - Las tablas de evidencia (`external/tables/`, `tables/`), los scripts, `external/verification_log.txt`, el SBML y los informes de MEMOTE.
  - Los niveles de respaldo bioquímico (2 Respaldado, 12 Parcial, 10 Sin respaldo) y funcional (14 Indirecto por homología, 10 Sin respaldo).
  - La columna `explanation_level` de `external/tables/reaction_evidence.tsv`, que conserva la clasificación original como registro histórico.
- **Qué cambia:** la clasificación vigente de la explicación del desbalance, que se registra en la tabla de la simulación y en bloques fechados de `external_research_report.md`.
- **Versión anterior del informe:** `superseded_2026-11-13_criterio/external_research_report.md`, con su hash en `hashes_before.txt`.

## Resumen

| Explicación del desbalance | Antes | Después |
|---|---|---|
| Respaldada | 19 | 0 |
| Probable | 5 | 24 |
| No resuelta | 0 | 0 |

## Las 19 reclasificaciones

| Reacción | Subgrupo | Antes | Masa | Carga | Después | Elemento decisivo |
|---|---|---|---|---|---|---|
| `bm01500` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01501` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01502` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01503` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01504` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01505` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm01506` | S1 | Respaldada | Probable | Probable | Probable | `COA[c]`; identidad de TDCOA |
| `bm01630` | S1 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00510` | S2 | Respaldada | Respaldado | Probable | Probable | `GL3P[c]` |
| `bm00511` | S2 | Respaldada | Probable | Probable | Probable | `GL3P[c]`, `COA[c]`; TDCOA y `cpd15331` |
| `bm00520` | S3 | Respaldada | Probable | Probable | Probable | `COA[c]`; identidad de TDCOA |
| `bm00522` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00523` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00524` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00525` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00526` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00527` | S3 | Respaldada | Respaldado | Probable | Probable | `COA[c]` |
| `bm00289` | S4 | Respaldada | Probable | Probable | Probable | `C16254` en forma ácida |
| `bm01555` | S5 | Respaldada | Respaldado | Probable | Probable | `GA1P[c]`, `C04256[c]` |

**Razón común:** `COA[c]`, `GL3P[c]`, `GA1P[c]` y `C04256[c]` tienen pares fórmula-carga con paridad de electrones impar, es decir, evidencia contradictoria (criterio, §4.3). En 15 de las 19 reacciones el elemento decisivo es solo `COA[c]`. La justificación anterior de S1 («convenciones de protonación distintas, verificadas por especie») era válida para las fórmulas, pero no para la carga de `COA[c]`, que el propio informe reconocía como no registrada (§2) y que la pregunta Q01 dejaba «Parcialmente resuelta».

## Las 5 reacciones que conservan su nivel

| Reacción | Nivel | Cambio en la justificación |
|---|---|---|
| `bm01508`, `bm00512`, `bm00521` | Probable | La carga de `C00412` pasa a clasificarse como contradictoria (paridad impar) junto con la de `COA[c]`, en lugar de «origen no determinado» |
| `bm01215` | Probable | El motivo pasa a ser la carga de `COA[c]`. El motivo anterior (sin Rhea ni ChEBI específicos) corresponde al respaldo bioquímico, que sigue Parcial |
| `bm01621` | Probable | Sin cambio de fondo; se añade el desglose por componentes |

## Archivos

| Archivo | Acción | SHA-256 |
|---|---|---|
| `external_research_report.md` | Bloques de actualización fechados; el texto original se conserva | Anterior: `4c2527df…5fa0` |
| `superseded_2026-11-13_criterio/` | Copia del informe antes del cambio y `hashes_before.txt` | — |
| `CHANGELOG_2026-11-13_criterio.md` | Este archivo | — |
