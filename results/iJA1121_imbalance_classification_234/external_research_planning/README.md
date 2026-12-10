# Planificación de la investigación externa de G3 a G11

- **Fecha:** 2026-11-13. Versión ajustada tras la revisión final (`CHANGELOG_2026-11-13_ajustes.md`).
- **Estado:** planificación ajustada y metodológicamente documentada, **pendiente de revisión y aprobación**. La investigación externa no ha comenzado.
- **Informe narrativo:** `consolidated_research_plan.md`.
- **Reglas operativas:** `planning_methodological_decisions.md` (D1 a D4).

## Objetivo y alcance

Organizar las 42 preguntas de investigación externa de la caracterización interna de G3 a G11:
- Relacionarlas con sus reacciones y especies.
- Identificar redundancias y dependencias con los bloques anteriores.
- Separar los casos de revisión manual.
- Proponer un orden de ejecución.

Esta fase:
- No consulta fuentes externas.
- No asigna niveles de evidencia.
- No modifica ningún archivo fuera de esta carpeta.
- No reformula las preguntas: cada pregunta conserva su texto y su identificador original, con un identificador global estable (`Q001`–`Q042`).

## Fuentes consultadas

Todas se leyeron sin modificarlas, y sus hashes están en `verification_log.txt`.

- **Caracterización interna de G3 a G11:** `../internal_G3_G11/` (`group_assignment.tsv`, `consolidated_report.md`, `tables/consolidated_reactions.tsv`) y, de cada grupo, `selection/*.tsv` y `tables/metabolites.tsv`.
- **G1 y G2:** `../acp_fatty_acid/` y `../oxoacid_dehydrogenase/`. Ninguna pregunta depende de ellos.
- **Bloques anteriores:** `../udp_sugars/`, `../cdp/`, `../atp_amp_ppi/` y `../acyl_coa_acp/`. Las rutas de cada antecedente están en `research_dependencies.tsv`.
- **Criterio metodológico:** `docs/metodologia/criterio_clasificacion_desbalances.md` (versión 1.0) y la decisión del 2026-11-13 registrada en Obsidian.

## Procedencia de la asignación de grupos

`../internal_G3_G11/group_assignment.tsv` **no es una asignación original preexistente**. Se recuperó del plan de los 11 grupos que el usuario aprobó en la conversación del 2026-11-13. Antes de la caracterización de G3 a G11 no había ninguna copia en el repositorio ni en el vault, que solo registraba los conteos. Antes de usarla se comprobó que coincide con las reacciones pendientes según las reglas del repositorio.

## Archivos

| Archivo | Contenido |
|---|---|
| `master_question_matrix.tsv` | Una fila por pregunta (42): identificadores, grupo, prioridad, texto, hipótesis, reacciones, especies, tema principal, temas secundarios, reacciones implícitas, relaciones, antecedentes y origen |
| `cross_group_questions.tsv` | TX01 (12 preguntas, `counted_in_12_transversal = True`) y TX02 (4). Incluye especies, fórmulas y cargas internas, estado de identidad (D2), qué aborda la consulta, si requiere ecuación curada, otras limitaciones y parte pendiente |
| `question_reaction_metabolite_map.tsv` | Una relación pregunta–reacción–especie por fila. `relation_type` es `explícita` o `implícita` |
| `research_themes.tsv` | 12 temas: preguntas principales y secundarias, reacciones, especies, motivo y partes pendientes |
| `research_dependencies.tsv` | Relaciones pregunta–pregunta, pregunta–tema (principal y secundario), tema–tema, reacción–pregunta implícita, pregunta–antecedente y caso manual–pregunta |
| `manual_review_cases.tsv` | 9 casos de revisión manual, separados de las preguntas |
| `research_priorities.tsv` | Orden de los 12 temas y su justificación |
| `execution_sessions.tsv` | Vista complementaria por fuente (ChEBI, Rhea y otras); no cambia el orden |
| `planning_methodological_decisions.md` | Reglas operativas D1 a D4 |
| `consolidated_research_plan.md` | Informe narrativo |
| `CHANGELOG_2026-11-13_ajustes.md` | Ajustes aplicados, con los hashes antes y después |
| `verification_log.txt` | Comprobaciones y hashes de las fuentes |
| `code/build_planning.py`, `code/verify_planning.py` | Construcción y verificación |

## Criterios de organización

- **Temas:** cada pregunta tiene un tema principal y puede tener temas secundarios (D4). Ninguna se fusiona, se duplica ni se elimina.
- **Relaciones entre preguntas:** equivalencia temática, solapamiento parcial, dependencia directa, evidencia potencialmente compartida o sin relación demostrable.
- **Relaciones con reacciones:**
  - **Explícitas:** la reacción figura en la pregunta.
  - **Implícitas por especie:** la reacción contiene una especie que la pregunta investiga, sin figurar en ella. Son `bm01223` con G5-Q01 (UDCPP) y `bm01145` con G11-Q01 (C05172).
- **Vínculo pregunta–especie:** especies mencionadas explícitamente en la pregunta o en la hipótesis asociada que participan en la reacción. Los protones (`H[c]`) solo se vinculan cuando hay una mención literal «H[c]» a menos de 100 caracteres del identificador de la reacción. Expresiones como «2 H» o «H+» no cuentan.
- **Antecedentes de bloques anteriores**, en tres categorías:
  - **Antecedente documental:** conviene consultarlo, pero no condiciona la pregunta.
  - **Dependencia documental:** la pregunta usa explícitamente una información o conclusión anterior.
  - **Dependencia científica:** el resultado puede modificar la interpretación de algo anterior, o depende de resolver otra cuestión científica.

  Ninguna se trata como trabajo pendiente.

## Discrepancias registradas

- **Grupos de la tabla de casos manuales del primer encargo.** No coincidían con `group_assignment.tsv`:
  - `bm01406`, `bm00458` y `bm00656` son de G11.
  - `bm01557` y `bm01558`, de G5.
  - `bm00391` y `bm00392`, de G3.
  - Los polímeros son de G5 y `bm01148` de G7.

  `manual_review_cases.tsv` usa el grupo de la asignación y conserva el del encargo en `group_in_request`.
- **Las 12 preguntas transversales no son adicionales.** Son 12 de las 42 (TX01). TX02 se propuso en esta planificación.
- **Reacciones sin pregunta:** `bm01223` (G5) y `bm01145` (G11) no tienen pregunta propia. Ahora figuran como relaciones implícitas por especie, sin crear preguntas.
- **Preguntas sin especie explícita:** G6-Q04, G11-Q03 y G11-Q07 nombran especies por su nombre o se refieren a la ecuación completa.
- **«G3-Q10»:** el encargo de ajustes menciona «G3-Q10» como afectada por G3-Q05. Se interpreta como la pregunta Q10 del bloque Acil-CoA y ACP (`AONA` en `bm01621`), porque G3 no tiene ninguna pregunta Q10.

## Limitaciones

- Las agrupaciones, relaciones y prioridades son propuestas de organización, y no anticipan conclusiones.
- Los vínculos con especies dependen de los identificadores escritos en las tablas de origen.
- La disponibilidad de evidencia de cada tema es una estimación.

## Reproducción

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/code/build_planning.py --outdir <vacía>
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/code/verify_planning.py --rebuild <vacía> [--baseline <sha256 de archivos externos>]
```

El verificador regenera las tablas en la carpeta indicada y las compara byte a byte con las de esta carpeta.
