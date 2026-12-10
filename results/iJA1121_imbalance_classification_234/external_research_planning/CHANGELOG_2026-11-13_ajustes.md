# Registro de cambios de la planificación: ajustes de la revisión final (2026-11-13)

- **Motivo:** la revisión final de la matriz maestra encontró seis ajustes de trazabilidad y cuatro decisiones metodológicas, aprobados por el usuario.
- **Alcance:** solo esta carpeta. No hubo consultas externas. No se modificó ningún archivo fuera de `external_research_planning/` (comprobado con los hashes de los 2178 archivos de `results/iJA1121_imbalance_classification_234/`, `models/`, `results/memote/` y `docs/`). Obsidian y Git no se tocaron.
- **Regeneración:** las tablas se regeneraron con `code/build_planning.py`. El verificador comprueba que coinciden byte a byte con una regeneración nueva.

## Ajustes

| Ajuste | Cambio |
|---|---|
| 1. TX02 | Partes pendientes de G7-Q01 (identidad del anómero) y de G8-Q01 (DapA y DapB en Rhea); G3-Q01 y G7-Q02 sin parte pendiente; identidad provisional de C20258, sin anotación KEGG explícita |
| 2. TX01 | Las preguntas que requieren ecuación curada pasan de 4 a 5 (se añade G3-Q02). Las limitaciones restantes se registran por separado, el solapamiento queda en G3-Q02, G6-Q03 y G7-Q03, y G9-Q02 es la única sin parte pendiente. Las dependencias de TX01 en `research_priorities.tsv` incluyen G3-Q02 y G7-Q03 |
| 3. Protones | `H[c]` solo se vincula con una mención literal «H[c]» cercana al identificador de la reacción. Se eliminan los cinco vínculos espurios (G7-Q01/`bm00296`, G7-Q06/`bm00286`, G8-Q01/`bm00014` y `bm00015`, G9-Q01/`bm00804`). En G9-Q03/`bm00857`, el vínculo procedente de «2 H» desaparece y queda el que sostiene la mención literal de la hipótesis H3 («el H[c] producto de `bm00857`») |
| 4. Relaciones implícitas | `bm01223` con G5-Q01 (UDCPP) y `bm01145` con G11-Q01 (C05172), con `relation_type = implícita`; sin preguntas nuevas |
| 5. Dependencias | Tres categorías: antecedente documental (8), dependencia documental (6) y dependencia científica (4: G3-Q05, G4-Q02, G5-Q03 y G10-Q01), con el procedimiento D3 en `pending_proposal` |
| 6. TX01 | La descripción ya no dice que todas las especies tengan carga 0; registra C16737 (C6H10O6, −1) |

Además se añadieron los temas secundarios (D4), la vista de sesiones por fuente (`execution_sessions.tsv`) y las decisiones D1 a D4 (`planning_methodological_decisions.md`).

**Interpretación registrada:** el encargo menciona «G3-Q10» como afectada por G3-Q05. Se interpreta como la Q10 del bloque Acil-CoA y ACP, porque G3 no tiene ninguna pregunta Q10.

## Archivos

| Archivo | Estado | SHA-256 antes | SHA-256 después |
|---|---|---|---|
| `README.md` | modificado | `dded0484d746…` | `3fe165216af2…` |
| `code/build_planning.py` | modificado | `bf54d017960b…` | `659dbbaab031…` |
| `code/verify_planning.py` | modificado | `9847f28a8df1…` | `8052a6ef97c1…` |
| `consolidated_research_plan.md` | modificado | `0c0820926945…` | `9d7ec7cbdef7…` |
| `cross_group_questions.tsv` | modificado | `aeb346598cbf…` | `c2e9c503c536…` |
| `master_question_matrix.tsv` | modificado | `f563beed835a…` | `85ea9ef6f5cc…` |
| `question_reaction_metabolite_map.tsv` | modificado | `fce25b334948…` | `c24511009f1f…` |
| `research_dependencies.tsv` | modificado | `13ba168ad9cd…` | `95806718dfb1…` |
| `research_priorities.tsv` | modificado | `84c8e6cbfb7d…` | `d65ad920b17f…` |
| `research_themes.tsv` | modificado | `e8a5cc1e069c…` | `1030e24091b0…` |
| `verification_log.txt` | modificado | `4e1a38d64c16…` | `4b3cf8763353…` |
| `manual_review_cases.tsv` | sin cambios | `da3503088b87…` | `da3503088b87…` |
| `execution_sessions.tsv` | nuevo | — | `148ef4c976df…` |
| `planning_methodological_decisions.md` | nuevo | — | `ed718ef75901…` |
| `CHANGELOG_2026-11-13_ajustes.md` | nuevo (este archivo) | — | — |

Los hashes completos del estado final se pueden recalcular con `shasum -a 256` sobre la carpeta.
