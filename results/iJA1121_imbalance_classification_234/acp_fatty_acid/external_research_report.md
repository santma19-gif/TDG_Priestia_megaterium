# G1. Síntesis de ácidos grasos y cofactores con ACP: investigación externa

- **Fecha:** 2026-11-13.
- **Fase:** 2, investigación externa (pasos 5 a 8), sobre la caracterización de `preliminary_report.md`.
- **Escala:** explicación del desbalance (Respaldado, Probable, No resuelto), respaldo bioquímico (Respaldado, Parcial, Sin respaldo) y respaldo funcional (Validado, Indirecto por homología, Sin respaldo).
- **Etiquetas:** **[E]** evidencia experimental publicada; **[A]** anotación en una base de datos; **[D]** deducción química; **[O]** observación en el modelo o en una consulta.

> **Corrección del 2026-11-13.** Tras una revisión de consistencia se precisaron las conclusiones (§7), dos frases sobre procedencia (§2 y §3) y una limitación. La versión anterior se conserva sin cambios en `superseded_2026-11-13/external_research_report.md`, y el detalle está en `CHANGELOG_2026-11-13.md`. Las cifras no cambian.

> **Resultado.** La explicación del desbalance queda **respaldada en 15 reacciones, probable en 4 y no resuelta en 1**. **Ninguna de las 20 está validada funcionalmente en DSM 319 ni en NBRC 15308.**

## 1. Las dos representaciones de ACP

- **[A]** KEGG escribe holo-ACP (C00229) como **HSR** y todas sus especies acil-[acp] como acilo-SR. Las 15 especies abreviadas de G1 coinciden exactamente con KEGG, incluida `LPACP` (C16239).
- **[A]** BiGG asigna al mismo ACP las fórmulas HSR y C11H21N2O7PRS. Las 8 especies expandidas consultadas coinciden con las fórmulas de BiGG (convención de los modelos de *E. coli*).
- **[A]** Rhea y ChEBI representan el ACP como residuo con la fosfopanteteína explícita (CHEBI:64479, 78449, 78463).
- **[D]** Como en HSR solo el tiol es explícito, R abarca el resto del holo-ACP, incluida la fosfopanteteína salvo el SH. Es una deducción coherente con BiGG, no una afirmación textual de KEGG.
- **[O]** Las 11 especies expandidas del modelo llevan anotaciones KEGG cuya fórmula es abreviada. **La fórmula del SBML no es la de la entrada que anota.**
- **[O]** Para 19 de las 20 reacciones hay una reacción KEGG con los mismos compuestos anotados, y **las 19 cierran con las fórmulas de KEGG** (`kegg_reaction_mapping.tsv`).

**[I]** El fragmento C11H20N2O7P aparece cuando el modelo usa fórmulas expandidas para unas especies y fórmulas KEGG para otras dentro de la misma reacción.

## 2. Resultados de las nueve preguntas

| Pregunta | Estado | Resultado |
|---|---|---|
| Q01 R en KEGG | Resuelta (deducción con dos fuentes) | R abarca el holo-ACP salvo el tiol, fosfopanteteína incluida |
| Q02 Origen de las expandidas | Resuelta en fórmula; procedencia inferida | Coinciden con BiGG; sus anotaciones KEGG son abreviadas |
| Q03 Cargas de las abreviadas | Parcialmente resuelta | KEGG no da cargas. `C05xxx` −1; `C2037x` y `LPACP` 0; fuente de la asignación no hallada |
| Q04 H⁺ en la condensación | Resuelta | KEGG no lo incluye. Rhea (RHEA:22836, RHEA:41852) y BiGG (3OAS, KAS14) sí. Las rectas del modelo coinciden con la convención de BiGG; las de biotina, con KEGG R10115 y R10119 |
| Q05 Lipoil sintasa | Parcialmente resuelta | Las referencias actúan sobre octanoílo **unido a proteína**, con ferredoxina, SAM y [4Fe-4S] |
| Q06 NADH frente a NADPH | Resuelta en anotación y homología | FabI prefiere NADH y FabL usa NADPH en *B. subtilis*. Ambas cepas tienen ortólogo de FabL, pero el modelo asigna *fabI* a las variantes con NADPH |
| Q07 Nombres desplazados | **Abierta** | Sin evidencia nueva |
| Q08 Origen mixto | Parcialmente resuelta | Abreviadas tipo KEGG y expandidas tipo BiGG; la ruta de entrada requiere las plantillas |
| Q09 Relación con S1 | Resuelta (interna) | `C140ACP` y `C160ACP` alimentan S1; dependencia, no causa |

Fuentes bibliográficas, según PubMed:
- La preferencia por NADH de FabI y la existencia de FabL en *B. subtilis* ([DOI](https://doi.org/10.1074/jbc.M005611200)).
- La vía BioC-BioH, que usa la síntesis de ácidos grasos ([DOI](https://doi.org/10.1038/nchembio.420)).
- LipM y LipL en *B. subtilis* ([DOI](https://doi.org/10.1111/j.1365-2958.2011.07597.x), [DOI](https://doi.org/10.1111/j.1365-2958.2011.07598.x)).
- La lipoil sintasa sobre octanoílo unido a proteína ([DOI](https://doi.org/10.1073/pnas.1602486113)).

## 3. Evidencia de las reacciones representativas

| Reacción | KEGG | BiGG | Hallazgo |
|---|---|---|---|
| `bm01535` | R04960, sin H⁺ | 3OAS100, con H⁺ | Fragmento; la condensación coincide con la convención de BiGG |
| `bm01539` | R04355 | KAS14 | Entrada desde acetoacetil-ACP; ciclo largo cerrado |
| `bm01516` | R04966 (NADH) | EAR140x | Ortólogo de FabI, coherente con NADH |
| `bm01542` | R04967 (NADPH) | EAR140y | Ortólogo de FabL presente; GPR asignado a *fabI* |
| `bm01517` | R04958 | No consultado (C8) | Sin GPR; EC 2.3.1.86, de la sintasa de tipo I |
| `bm00682` | R10115, sin H⁺ | — | Igual que KEGG; le falta el H⁺ que sí tienen las rectas |
| `bm00688` | R10118 | — | Fragmento; carga −1 por la especie abreviada con carga 0 |
| `bm00696` | Sin equivalente | LIPOS (sobre proteína) | Sustrato distinto de las referencias; residuo no atribuible |

## 4. Evaluación de las hipótesis

| Hipótesis | Evaluación |
|---|---|
| H1 Uniones entre formas de ACP | **Respaldada** |
| H2 Fuente tipo KEGG para las abreviadas y otra para las expandidas | **Probable**: las fórmulas coinciden con cada fuente; la ruta de entrada no se pudo comprobar |
| H3 Convenciones de carga | Observación confirmada; **origen no resuelto** |
| H4 A la condensación de biotina le falta el H⁺ | **Probable**: coincide con KEGG sin H⁺; Rhea solo a nivel de clase |
| H5 Lipoil sintasa simplificada | **No resuelta** |
| H6 Duplicación NADH/NADPH | **Resuelta en parte**: hay dos enzimas posibles, pero el GPR asigna *fabI* a ambas |

## 5. Clasificación por reacción

| Subgrupo | Explicación | Respaldo bioquímico | Respaldo funcional |
|---|---|---|---|
| SG1 (5) | Respaldada | Respaldado | Indirecto: *fabF* y *fabH* |
| SG2 (10) | Respaldada | Respaldado | Indirecto: *fabI* (NADH) y *fabL* (NADPH); GPR de las NADPH inconsistente |
| SG3 (4) | Probable | Respaldado | Indirecto: *fabF*/*fabI*; *bioC*/*bioH* con homología débil |
| SG4 (1) | No resuelto | Parcial | Indirecto: *lipA*, *lipM* y *lipL*; respalda la enzima, no el sustrato |

Totales:
- Explicación: **15 Respaldada, 4 Probable, 1 No resuelto**.
- Bioquímico: **19 Respaldado, 1 Parcial**.
- Funcional: **20 Indirecto por homología, 0 validadas**.

En SG3, el fragmento está respaldado. Lo que queda probable es el H⁺ que falta (`bm00682`, `bm00683`) o la carga 0 de las especies abreviadas (las cuatro).

## 6. Fuentes y consultas fallidas

- **Consultas registradas:** 743 en `external/tables/query_register.tsv`:
  - KEGG: compuestos, EC y reacciones.
  - Rhea, con sus ChEBI.
  - BiGG: universales y búsquedas.
  - UniProt.
  - NCBI E-utilities: 25 resúmenes.
- **Reutilizadas:** 54 respuestas de ChEBI de bloques anteriores.
- **Fallidas:**
  - MetaCyc: tiempo agotado; no se le atribuye información.
  - BiGG, metabolito `lipoyl`: HTTP 404.
- **No consultado:** BiGG para la reducción de C8 (EAR80x/y).

## 7. Limitaciones y conclusiones

**Limitaciones**
- **KEGG:** su lectura de R es una deducción, no una definición explícita.
- **Procedencia de las fórmulas:** no se obtuvieron los modelos plantilla.
- **Bibliografía:** revisada solo en resúmenes.
- **Homología:** la reciprocidad con *E. coli* solo se comprobó frente al conjunto de referencias. Las búsquedas sin acierto (*lipB*, *bioW*) no demuestran ausencia.
- **BioC y BioH:** su similitud débil no excluye la función, porque la diversidad de BioH está descrita (según PubMed, [DOI](https://doi.org/10.1371/journal.pone.0049440)).
- **MetaCyc** no estuvo accesible.
- **BiGG:** las especies expandidas de la vía de biotina (`MMEACP`, `GMEACP`, `PMEACP`) no se contrastaron. *(Añadido el 2026-11-13.)*

**Se sostiene** *(redacción corregida el 2026-11-13)*

1. **Las 20 reacciones contienen el fragmento C11H20N2O7P**, que separa la forma expandida del ACP (con fosfopanteteína) de la forma abreviada (acilo-SR).
2. **En 17 reacciones el fragmento explica todo el desbalance de masa.** En 15 explica también la carga; en `bm00688` y `bm00689` queda una diferencia de carga de −1.
3. **En las 15 reacciones de cadena recta**, las especies abreviadas coinciden con las fórmulas de KEGG y las expandidas con las de BiGG. Esa coincidencia muestra que cada reacción combina dos convenciones; no demuestra de qué fuente procede cada fórmula, porque no se obtuvieron los modelos plantilla.
4. **En la vía de biotina**, las especies abreviadas coinciden con KEGG. Las expandidas comparten la estructura con fosfopanteteína, pero no se contrastaron con BiGG.
5. Para 19 de las 20 reacciones existe una reacción KEGG con los mismos compuestos anotados, y las 19 cierran con las fórmulas de KEGG.
6. Las condensaciones de biotina (`bm00682`, `bm00683`) coinciden con KEGG R10115 y R10119, que no incluyen H⁺. Ese H⁺ ausente y la carga 0 de las especies abreviadas explican su residuo solo de forma **probable**.
7. En *B. subtilis*, las variantes con NADH y con NADPH corresponden a dos enzimas, FabI y FabL, y ambas cepas tienen ortólogos de las dos. El GPR del modelo asigna *fabI* también a las variantes con NADPH.
8. La lipoil sintasa del modelo (`bm00696`) actúa sobre octanoil-ACP, mientras que las referencias describen su actuación sobre octanoílo unido a proteína. En `bm00696` el fragmento explica C, N, O y P, pero no el residuo H+4 y carga +7, que sigue **no resuelto**.

**Clasificación**

- **Explicación del desbalance:** 15 Respaldada, 4 Probable, 1 No resuelto.
- **Respaldo bioquímico:** 19 Respaldado, 1 Parcial (`bm00696`).
- **Respaldo funcional:** 20 Indirecto por homología, 0 validadas en DSM 319 o NBRC 15308.

Las tres dimensiones son independientes: una reacción puede tener respaldo bioquímico completo y una explicación del desbalance solo probable.

**Queda abierto**
- El origen de las cargas de las especies abreviadas.
- El residuo de `bm00696`.
- Los nombres desplazados (Q07).
- La ruta de entrada de las fórmulas.

## 8. Archivos

| Ruta (en `external/`) | Contenido |
|---|---|
| `tables/reaction_evidence.tsv` | Evidencia de las 20 reacciones |
| `tables/metabolite_evidence.tsv` | Fórmulas frente a KEGG y BiGG |
| `tables/kegg_reaction_mapping.tsv`, `tables/bigg_reaction_mapping.tsv` | Reacciones equivalentes |
| `tables/question_results.tsv`, `tables/hypothesis_evaluation.tsv` | Preguntas e hipótesis |
| `tables/homology_interpretation.tsv` | Homología e interpretación |
| `tables/query_register.tsv`, `tables/analysis_log.txt` | Registro y resumen |
| `raw/`, `homology/`, `code/` | Respuestas originales, BLAST y scripts |
| `verification_log.txt`, `run_log.txt`, `manifest_sha256.tsv` | Verificación, reproducción y hashes |
