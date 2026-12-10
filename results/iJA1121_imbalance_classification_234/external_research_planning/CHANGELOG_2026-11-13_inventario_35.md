# Registro: corrección del inventario de TX01 (41 → 35), 2026-11-13

- **Motivo:** la revisión final de la matriz citó 41 especies en TX01. El inventario correcto, la columna `species_to_query` de `cross_group_questions.tsv`, tiene 35.
- **Procedimiento:** se buscó el número 41 como palabra completa en todos los archivos de `external_research_planning/` (salvo `raw/`), y se revisó cada aparición.

## Resultado

**No hubo que corregir ningún archivo.** Ningún documento ni tabla de planificación usa la cifra 41 como tamaño del inventario de TX01. La cifra errónea solo apareció en el informe de revisión entregado en la conversación, que no se archivó en el repositorio.

| Archivo | Aparición | ¿Se refiere al inventario? | Acción |
|---|---|---|---|
| `tx01_chebi/README.md`, línea 42 | «El encargo citaba 41 especies; el inventario tiene 35» | Registra la discrepancia, con la cifra correcta | Ninguna; es correcta |
| `tx01_chebi/verification_log.txt`, línea 1 | «35 especies (el encargo citaba 41)» | Registra la discrepancia | Ninguna |
| `tx01_chebi/tx01_chebi_report.md`, línea 116 | «Si se corrige en la matriz la cifra de 41 especies, que no se ha modificado» | Sí, pero es **inexacta**: la matriz nunca contuvo esa cifra | **Propuesta pendiente:** sustituir por «la cifra de 41 solo apareció en la revisión de la conversación; la matriz no la contiene». No se modifica, porque es un resultado de TX01 |
| `tx01_chebi/source_registry.tsv`, `species_chebi_mapping.tsv` | Dígitos «41» dentro de hashes, fechas o fórmulas | No | Ninguna |
| `tx01_chebi/code/verify_tx01.py`, línea 46 | Texto del mensaje de la comprobación 01 | Registra la discrepancia | Ninguna |

## Confirmaciones

- El inventario de TX01 sigue siendo de 35 especies.
- Las 42 preguntas, sus identificadores (`Q001`–`Q042`) y prioridades, y las relaciones pregunta–reacción–especie no cambiaron: los hashes de `master_question_matrix.tsv`, `cross_group_questions.tsv` y `question_reaction_metabolite_map.tsv` son iguales antes y después (`tx01_chebi/structural_review/verification_log.txt`).
- No se regeneró ninguna matriz.
