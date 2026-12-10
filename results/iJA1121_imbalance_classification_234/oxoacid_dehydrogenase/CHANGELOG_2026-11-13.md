# Registro de cambios de G2: corrección del 2026-11-13

- **Motivo:** revisión de consistencia de la investigación externa, aprobada por el usuario.
- **Alcance:** informe externo, textos y clasificaciones de `analyze_external.py`, cuatro archivos regenerados de `external/tables/` y el verificador. No se repitieron consultas externas ni análisis. No se modificaron la caracterización interna de G2, G1, otros bloques, el SBML, los informes MEMOTE ni la clasificación original.
- **Versión anterior:** se conserva sin cambios en `superseded_2026-11-13/`. Contiene el informe, las diez tablas de `external/tables/`, `verification_log.txt`, `run_log.txt`, `manifest_sha256.tsv` y los dos scripts modificados, con los hashes previos en `hashes_before.txt`.
- **Criterio de coherencia:** se aplica el criterio usado en el bloque Acil-CoA y ACP con las reacciones de `C00412` cuya carga no está documentada. El bloque Acil no se reclasifica; cualquier revisión transversal queda pendiente de una autorización independiente.

## Cambios aprobados

| Cambio | Antes | Después |
|---|---|---|
| Q01 | Resuelta | **Parcialmente resuelta**: fórmulas demostradas; cargas no documentadas; formas aniónicas derivadas por analogía salvo CHEBI:58939 |
| Q02 | Resuelta; BiGG `PDHam1hi` y `AKGDam` como pasos de descarboxilación | **Parcialmente resuelta**; `AKGDam` y `OXOADLR` son E1 globales; `PDHam1hi` es el único precedente de H⁺ en la descarboxilación |
| Componente H | Respaldado en las 6 descarboxilaciones | Respaldado solo en `bm01186`; Probable en las otras cinco |
| Explicación de `bm01188` | Respaldada | **Probable**: la carga depende de la de `COA[c]`, no documentada |
| Funcional de `bm01188` | Indirecto por homología | **Sin respaldo** para la actividad sobre 2-oxoadipato |
| UniProt, cadena ramificada | «UniProt (*B. subtilis*)» | Entrada no revisada de *P. megaterium* QM B1551 (D5DS51); sin entradas *bkd* de *B. subtilis* ni de DSM 319 |
| Arquitectura BiGG (Q07) | `AKGDam` contado como reacción por pasos | `AKGDam` como E1 global separado de E2 y E3 |
| Conclusiones | Redacción original | Redacción revisada: coincidencia con KEGG frente a procedencia; conservación de componentes E1 frente a especificidad de sustrato |

## Clasificación

| Dimensión | Antes | Después |
|---|---|---|
| Explicación del desbalance | 1 Respaldada, 12 Probable, 0 No resuelta | **0 Respaldada, 13 Probable, 0 No resuelta** |
| Respaldo bioquímico | 10 Respaldado, 3 Parcial | 10 Respaldado, 3 Parcial (sin cambio) |
| Respaldo funcional | 13 Indirecto, 0 validadas | **12 Indirecto, 1 Sin respaldo, 0 validadas** |

## Archivos modificados

| Archivo | SHA-256 anterior | SHA-256 nuevo |
|---|---|---|
| `external_research_report.md` | `861e3f50…bbde3` | `27a3d0a3…b0269` |
| `external/code/analyze_external.py` | `057aa75f…ad599` | `1e09de9a…7b04c` |
| `external/code/verify_external.py` | `5d233be5…622b5` | `35172831…caaa02` |
| `external/tables/reaction_evidence.tsv` | `3c580d29…b68a` | `3cfa0e66…c3d` |
| `external/tables/question_results.tsv` | `4e9c0caa…c150` | `5ba4bd2b…6e79` |
| `external/tables/hypothesis_evaluation.tsv` | `1f0e0f8e…7e2e` | `9a3fe87b…3b9f98` |
| `external/tables/analysis_log.txt` | `669d4c3d…940d` | `63139ff0…83855` |

Las otras seis tablas de `external/tables/` se regeneraron y son idénticas byte a byte a la versión anterior. `verification_log.txt`, `run_log.txt` y `manifest_sha256.tsv` de `external/` se regeneran tras la corrección. Los hashes completos están en `superseded_2026-11-13/hashes_before.txt` (anteriores) y en `external/manifest_sha256.tsv` (nuevos de `external/`).

## Aplicación del criterio común (2026-11-13, posterior a la corrección anterior)

- **Motivo:** aplicar el criterio común de clasificación (`docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0), aprobado por el usuario tras la revisión transversal de `COA[c]` con el bloque Acil-CoA/ACP.
- **Origen:** aplicación del criterio a la evidencia archivada. Sin consultas externas ni análisis nuevos.
- **Simulación archivada:** `../criterion_2026-11-13/tables/retrospective_simulation.tsv`.
- **Clasificación:** las 13 reacciones **conservan** la explicación Probable. Los respaldos bioquímico (10 Respaldado, 3 Parcial) y funcional (12 Indirecto, 1 Sin respaldo) no cambian.
- **Tablas, scripts y verificación:** sin cambios. `external/tables/reaction_evidence.tsv` conserva sus columnas `component_hydrogen` y `component_species_representation` como registro de la clasificación anterior.
- **Versión anterior de este registro y del informe:** `superseded_2026-11-13_criterio/`, con `hashes_before.txt`.

| Cambio solo en la justificación | Antes | Después |
|---|---|---|
| Base de la clasificación de `bm01188` | «Mismo criterio que en las reacciones con `C00412`» | Criterio común. Masa Probable: H⁺ producto de más frente a RHEA:30795, identificado pero no justificado. Carga Probable: `COA[c]` con paridad impar (contradictoria) |
| Componente H de `bm01186` y `bm01188` | Respaldado | **Probable**: desviación identificada, no justificada. En `bm01186`, el precedente de modelado `PDHam1hi` no basta para justificarla (umbral pendiente en el criterio, §12) |
| Carga de los seis aductos y de `COA[c]` | «No documentada» | **Contradictoria** (paridad impar) |
| Componente de masa de SG2 | No aplica | Respaldado en `bm01187`, `bm01191`, `bm01193`, `bm01195` y `bm01197`; Probable en `bm00287` (carboxilos cerrados con formas derivadas) |

La cita del antecedente de `C00412` era inexacta: en el bloque Acil-CoA/ACP, el Probable de esas reacciones no se basaba en que una componente de carga distinta de cero dependiera de `COA[c]`. Queda sustituida por el criterio común.
