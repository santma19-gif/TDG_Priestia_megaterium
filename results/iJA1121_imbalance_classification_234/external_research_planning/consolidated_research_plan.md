# Plan consolidado de la investigación externa de G3 a G11

- **Fecha:** 2026-11-13. Versión ajustada tras la revisión final (`CHANGELOG_2026-11-13_ajustes.md`).
- **Estado:** propuesta para revisión. No se ha hecho ninguna consulta externa ni se ha asignado ningún nivel de evidencia.
- **Reglas operativas:** `planning_methodological_decisions.md` (D1 a D4). No modifican el criterio formal 1.0.

## 1. Qué se integró

| Elemento | Cantidad | Dónde |
|---|---:|---|
| Preguntas originales | 42 (20 P1, 22 P2), con identificador original y global `Q001`–`Q042` | `master_question_matrix.tsv` |
| Preguntas transversales (TX01) | 12 de las 42; no son adicionales | `cross_group_questions.tsv` |
| Tema transversal adicional (TX02) | 4 de las 42 | `cross_group_questions.tsv` |
| Reacciones | 91: 89 en alguna pregunta y 2 por relación implícita (`bm01223`, `bm01145`) | `question_reaction_metabolite_map.tsv` |
| Relaciones pregunta–reacción–especie | 142 (140 explícitas y 2 implícitas), con 84 especies | `question_reaction_metabolite_map.tsv` |
| Temas de investigación | 12 (2 transversales, 8 específicos y 2 dependientes), con 8 asignaciones de tema secundario | `research_themes.tsv` |
| Dependencias y relaciones | 94 (13 entre preguntas, 18 con antecedentes, 10 de casos manuales, 42 de tema principal, 8 de tema secundario, 2 implícitas y 1 entre temas) | `research_dependencies.tsv` |
| Casos de revisión manual | 9 | `manual_review_cases.tsv` |

## 2. Temas de investigación

| Tema | Categoría | Preguntas | Reacciones | Grupos | Motivo de la agrupación |
|---|---|---:|---:|---|---|
| TX01 | transversal | 12 | 35 | G3, G6, G7, G8, G9, G10, G11 | Química: especies KEGG que no siguen la convención iónica del resto de la ecuación. Casi todas tienen carga 0; C16737 (G7-Q05) es C6H10O6 con carga −1 |
| TX02 | transversal | 4 | 12 | G3, G7, G8 | Química: 2 H más a la misma carga, que no es una protonación |
| TS01 | específica | 1 | 8 | G4 | Una reacción curada explica el subgrupo de cardiolipina sintasas |
| TS02 | específica | 1 | 5 | G5 | Dos representaciones del undecaprenil fosfato |
| TD01 | dependiente | 1 | 4 | G5 | Depende de TS02 |
| TS03 | específica | 4 | 6 | G3, G5, G11 | Metodológica: identidad de identificadores concretos |
| TS04 | específica | 1 | 1 | G10 | Identidad de la reacción `bm01629` |
| TS05 | específica | 4 | 5 | G6, G8, G11 | Metodológica: H⁺ en ecuaciones curadas |
| TS06 | específica | 3 | 4 | G3, G5, G11 | Metodológica: forma de especies concretas |
| TS07 | específica | 4 | 6 | G3, G7, G11 | Metodológica: ecuación curada completa |
| TB01 | dependiente | 3 | 3 | G4, G5 | Usa especies documentadas en CDP, UDP y Acil-CoA y ACP |
| TR01 | específica | 4 | 5 | G4, G7, G11 | Metodológica: procedencia en el modelo plantilla |

**Temas secundarios (D4):** TS05 recibe G6-Q03, G7-Q07 y G9-Q01; TS07 recibe G3-Q02, G7-Q03 y G8-Q01; TS03 recibe G7-Q01; TS06 recibe G4-Q02. Ninguna pregunta se duplica.

## 3. Alcance de TX01 y TX02

**TX01 aborda la parte de forma química de sus 12 preguntas**: los pares fórmula-carga y el estado de protonación que registra ChEBI. Solo G9-Q02 queda sin parte pendiente.

| Pregunta | Requiere ecuación curada (Rhea) | Otra limitación |
|---|---|---|
| G3-Q02 | Sí: ligasas EC 6.2.1.3 y EC 6.3.1.20 | Carga −1 de la gemela `bm01626` |
| G6-Q01 | No | Paridad de las especies con Mo |
| G6-Q03 | Sí: si QueE y QueC liberan amoníaco o amonio | Convención NH3/NH4⁺ |
| G7-Q03 | Sí: representación del PTS | Especies con R (proteína genérica) |
| G7-Q05 | No | Discrepancia de fórmula en la isomerización |
| G7-Q07 | Sí: EC 1.1.1.83 | — |
| G8-Q02 | No | Convención de NH3[c] |
| G9-Q01 | Sí: PurK y PurE, incluido el protón que deja la pareja | — |
| G9-Q02 | No | — (sin parte pendiente) |
| G9-Q03 | No | Carga −1 de las gemelas `bm00918` y `bm00915` |
| G10-Q01 | No | Carga de PPI (dependencia científica) |
| G11-Q01 | No | Paridad de C05172 (Se); PEP en `bm01248` |

Las cinco preguntas que requieren una ecuación curada son **G3-Q02, G6-Q03, G7-Q03, G7-Q07 y G9-Q01**. Las dos categorías se solapan en G3-Q02, G6-Q03 y G7-Q03.

**TX02 aborda la fórmula y la carga de sus 4 preguntas:**
- **G3-Q01 y G7-Q02:** no queda ninguna parte pendiente.
- **G7-Q01:** queda por verificar si C01172 es la misma especie que G6P (identidad del anómero y decisión de modelado).
- **G8-Q01:** queda por revisar cómo representan DapA y DapB las fuentes curadas (Rhea).
- **C20258 (HTPA):** su identidad es provisional, porque el SBML no tiene una anotación KEGG explícita.

**Identidad (D2):** todas las especies de TX01 y TX02 son *provisionales* hasta verificar su equivalencia con ChEBI. Una coincidencia de nombre o de fórmula no demuestra la identidad. Por ejemplo, C04349 y GLUAC, C03589 y C00489, o C20247 y C20246 tienen la misma fórmula sin ser la misma especie.

## 4. Relaciones entre preguntas

| Tipo | n | Ejemplos |
|---|---:|---|
| Evidencia potencialmente compartida | 4 | G3-Q01, G7-Q01 y G8-Q01; G8-Q02 y G11-Q01; G4-Q03 y G11-Q02 |
| Solapamiento parcial | 4 | G6-Q04 y G11-Q03; G6-Q03 y G8-Q02; G6-Q01 y G6-Q02; G7-Q01 y G7-Q02 |
| Dependencia directa | 1 | G5-Q01 → G5-Q02 |
| Equivalencia temática | 1 | G3-Q04 y G3-Q05 |
| Sin relación demostrable | 3 | G4-Q01 y G11-Q04; G9-Q01 y G9-Q03; G3-Q02 y G7-Q07 |

## 5. Dependencias con los bloques anteriores

| Categoría | n | Casos |
|---|---:|---|
| Dependencia científica | 4 | G3-Q05 (Acil-CoA y ACP: su Q10 y `bm01621`); G4-Q02 (CDP: las 9 reacciones de LTA); G5-Q03 (UDP: su conclusión no se ha reevaluado con el criterio 1.0, así que no es una validación independiente); G10-Q01 (carga de PPI de ATP y CDP) |
| Dependencia documental | 6 | G3-Q06, G4-Q02 y G5-Q04 (Acil-CoA y ACP); G11-Q02, G11-Q05 y G11-Q07 (Patrones) |
| Antecedente documental | 8 | G3-Q01, G3-Q02, G5-Q01, G5-Q02, G6-Q01, G6-Q04, G9-Q01 y G11-Q06 |

En las dependencias científicas rige D3: si un resultado exige revisar una conclusión anterior, se registra como adenda y propuesta pendiente de autorización, sin reabrir el bloque. Ninguna pregunta depende de G1 o G2, y ninguna queda excluida por compartir metabolitos con bloques anteriores.

## 6. Casos de revisión manual

Están en `manual_review_cases.tsv`, separados de las preguntas:
- MR01: `bm01406`.
- MR02: `bm00458`.
- MR03: `bm00656`.
- MR04: versiones de las cardiolipina sintasas.
- MR05: `bm01557` y `bm01558`.
- MR06: `bm00391` y `bm00392`.
- MR07: polímeros de G5.
- MR08: `bm01148`.
- MR09: anotaciones incoherentes.

Cada caso indica su grupo según la asignación, la acción apropiada y su relación con las preguntas.

## 7. Orden propuesto y sesiones por fuente

El orden de fondo se mantiene:

| Orden | Tema | Preguntas (P1) | Reacciones |
|---:|---|---|---:|
| 1 | TX01 | 12 (8) | 35 |
| 2 | TX02 | 4 (3) | 12 |
| 3 | TS01 cardiolipina sintasa | 1 (1) | 8 |
| 4 | TS03 identidad de especies | 4 (4) | 6 |
| 5–6 | TS02 undecaprenil fosfato y TD01 polímeros | 2 (1) | 9 |
| 7 | TB01 preguntas ligadas a bloques anteriores | 3 (2) | 3 |
| 8 | TS05 H⁺ en ecuaciones curadas | 4 (0) | 5 |
| 9–10 | TS06 formas sueltas y TS07 ecuaciones completas | 7 (1) | 10 |
| 11 | TS04 anotación de `bm01629` | 1 (0) | 1 |
| 12 | TR01 procedencia en el modelo plantilla | 4 (0) | 5 |

**Vista complementaria por fuente** (`execution_sessions.tsv`), que no cambia la prioridad:
- **Sesión ChEBI:** TX01, TX02, TS06 y la parte de forma química de G4-Q02.
- **Sesión Rhea:** las partes de ecuación curada de TX01 (G3-Q02, G6-Q03, G7-Q03, G7-Q07 y G9-Q01) y de TX02 (G8-Q01), más TS01, TS05 y TS07.
- **Otras fuentes:** TS02, TD01, TS03, TS04, TB01 y TR01, además de la identidad del anómero de G7-Q01.

## 8. Limitaciones

- Las agrupaciones y el orden son propuestas, y no anticipan resultados.
- G6-Q04, G11-Q03 y G11-Q07 no tienen especies vinculadas por identificador.
- ChEBI puede no tener todas las especies. Las especies con R, Mo o Se se tratan según D4.
- TR01 depende de modelos plantilla que no se han obtenido.

## 9. Verificaciones

`code/verify_planning.py` superó 38 comprobaciones sin fallos (`verification_log.txt`). La versión ajustada comprueba:
- Las 42 preguntas, con sus textos, identificadores y prioridades.
- TX01 (12) y TX02 (4), incluidas las cinco preguntas que requieren ecuación curada, el solapamiento y que G9-Q02 es la única sin parte pendiente.
- La ausencia de los vínculos espurios con `H[c]` y la conservación de la mención literal real (G9-Q03, `bm00857`).
- Las dos relaciones implícitas.
- La cobertura de las 91 reacciones.
- Los temas principales y secundarios.
- Las tres categorías de antecedentes y las cuatro dependencias científicas.
- La igualdad byte a byte con una regeneración.
- La coherencia de identificadores y documentos.
- La integridad de los archivos fuera de esta carpeta.
