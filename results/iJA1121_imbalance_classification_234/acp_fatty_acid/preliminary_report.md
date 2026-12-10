# G1. Síntesis de ácidos grasos y cofactores con ACP: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna (pasos 1 a 4). Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, GFF de DSM 319 y, como reutilización trazada, las respuestas KEGG ya archivadas en `acyl_coa_acp/external/raw_round2/`.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** interpretación aritmética; **[H]** hipótesis bioquímica sin contrastar.

## 1. Universo

**[O]** Las 20 reacciones coinciden exactamente con `primary_group = ACP_fragmento` y con §4 de Patrones. Todas son citosólicas, y todas irreversibles salvo `bm00696`.

| Subgrupo | n | Reacciones |
|---|---:|---|
| SG1 Condensación de cadena recta (KAS) | 5 | `bm01535`, `bm01536`, `bm01537`, `bm01539`, `bm01540` |
| SG2 Enoil-ACP reductasa de cadena recta | 10 | NADH: `bm01516`, `bm01517`, `bm01519`, `bm01520`, `bm01559`. NADPH: `bm01542`, `bm01543`, `bm01545`, `bm01546`, `bm01547` |
| SG3 Biotina, ésteres metílicos | 4 | Condensación: `bm00682`, `bm00683`. Reductasa: `bm00688`, `bm00689` |
| SG4 Lipoato | 1 | `bm00696` |

## 2. Dos representaciones de ACP

**[O]** El modelo usa dos formas de ACP:

- **Expandida:** 92 especies que incluyen la fosfopanteteína. `ACP[c]` es C11H21N2O7PRS.
- **Abreviada:** 30 especies con el acilo unido a «SR», sin N ni P. Por ejemplo, `C05760[c]` es C14H25OSR.

**[A]** La forma expandida añade a la abreviada el fragmento **C11H20N2O7P**.

| Vector (ΔH, Δcarga) | n | Residuo tras restar el fragmento |
|---|---:|---|
| C−11 H−20 N−2 O−7 P−1, q0 | 5 (SG1) | 0 |
| C+11 H+20 N+2 O+7 P+1, q0 | 10 (SG2) | 0 |
| C+11 H+20 N+2 O+7 P+1, q−1 | 2 (`bm00688`, `bm00689`) | 0 en masa; carga −1 |
| C−11 H−19 N−2 O−7 P−1, q+2 | 2 (`bm00682`, `bm00683`) | H+1, carga +2 |
| C−11 H−16 N−2 O−7 P−1, q+7 | 1 (`bm00696`) | H+4, carga +7 |

- **[A]** En 17 de las 20 reacciones, el fragmento explica todo el desbalance de masa.
- **[O]** En todo el modelo, las reacciones que mezclan ambas formas con coeficiente neto distinto de 0 son exactamente estas 20. Las reacciones solo con forma abreviada (22) o solo con forma expandida (106) están balanceadas. Las 9 reacciones solo con forma expandida que no cierran son las transacilaciones S1 del bloque Acil-CoA y ACP (`acp_form_survey.tsv`).

## 3. Patrones compartidos

**Ciclos de elongación.** **[A]** Las condensaciones (SG1) pasan de forma expandida a abreviada, y las reductasas (SG2), de abreviada a expandida. Los pasos intermedios, la reducción de 3-oxoacilo y la deshidratación, son abreviados y están balanceados.

- **[O]** De 18 recorridos trazados (`elongation_cycles.tsv`), los 16 de cadena recta **cierran exactamente en masa y carga**.
- **[O]** Los 2 de biotina dejan H+1 y carga +1.
- **[O]** 19 de las 20 reacciones forman parte de algún ciclo; `bm00696` no.
- **[A]** El fragmento se pierde en una reacción del ciclo y se recupera en otra. El desbalance individual es compatible con un problema de representación en las uniones, no con creación neta de materia en el ciclo.

**Cargas de las especies abreviadas.** **[O]** Las `C05xxx` tienen carga −1, la misma que las expandidas, mientras que `C2037x` y `LPACP` tienen 0. Por eso SG1 y SG2 cierran en carga y SG3 no.

**Condensación de biotina.** **[O]** `bm00682` y `bm00683` no consumen el H[c] que sí consumen las condensaciones de SG1. **[A]** Eso explica su H+1 y aporta +1 a su carga; la carga 0 de la especie abreviada aporta el otro +1.

**Reductasas duplicadas.** **[O]** Hay cinco pares NADH/NADPH sobre el mismo sustrato, con EC 1.3.1.9 y 1.3.1.10.
- Nueve tienen GPR `BMD_3353`, que el GFF anota como *fabI*.
- `bm01517` no tiene GPR y lleva el EC 2.3.1.86.
- Las reductasas de biotina usan también `BMD_3353`.

**Nombres.** **[O]** Solo 2 de 20 nombres corresponden a la cadena de su ecuación. En 12 de los 14 que indican una cadena, esta coincide con la de la reacción siguiente (`name_check.tsv`). La pregunta Q08 del bloque Acil-CoA y ACP sigue abierta.

**Sustituciones aritméticas.** **[O]** Las 14 sustituciones que cierran según la clasificación proponen especies `cpd115xx` **ramificadas** (por ejemplo, 12-metil-trans-tridec-2-enoil-ACP) en lugar de especies lineales. **[A]** Es una coincidencia de fórmula entre isómeros: no indica identidad química ni explica el desbalance.

**Fórmulas KEGG.** **[O]** Las 14 especies abreviadas con archivo KEGG ya descargado coinciden con su fórmula. Es la observación de la pregunta Q14 del bloque Acil-CoA y ACP, **no una conclusión**: falta comprobar qué representa R en KEGG.

## 4. Hipótesis preliminares

| Hipótesis | Reacciones | Fundamento interno |
|---|---|---|
| **[H1]** Las uniones entre una forma de ACP con fosfopanteteína y otra donde R la incluye generan el fragmento | 20 | Residuo 0 en 17; ciclos rectos cerrados |
| **[H2]** La parte de cadena recta procede de una fuente con especies tipo KEGG y se conectó con especies expandidas de otra fuente | SG1, SG2 | Identificadores `C05xxx` frente a `C140ACP` y similares; la cadena ramificada está toda expandida |
| **[H3]** Las cargas de las especies abreviadas siguen convenciones distintas | SG3, SG4 | −1 en `C05xxx`, 0 en `C2037x` y `LPACP` |
| **[H4]** A la condensación de biotina le falta el H⁺ de la condensación | `bm00682`, `bm00683` | Comparación con SG1 |
| **[H5]** La lipoil sintasa representa de forma simplificada el donador de azufre, los electrones o los H⁺ | `bm00696` | Residuo H+4, carga +7 |
| **[H6]** Los pares NADH/NADPH podrían ser una duplicación de modelado o dos actividades reales | SG2 | Mismo GPR y EC distintos |

Ninguna hipótesis está contrastada. Las de las secciones 3 y 4 son la base de la fase externa.

## 5. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---:|---|---|
| 1 | `bm01535` | Condensación tipo; GPR más amplio; nombre desplazado |
| 1 | `bm01516` | Reductasa con NADH; nombre sin relación |
| 1 | `bm01542` | Par con NADPH del mismo sustrato |
| 1 | `bm00682` | Biotina: H⁺ ausente y carga 0 |
| 1 | `bm00696` | Único caso de SG4; residuo propio |
| 2 | `bm01539` | Entrada desde acetoacetil-ACP; ciclo largo |
| 2 | `bm01517` | Reductasa sin GPR y con EC 2.3.1.86 |
| 2 | `bm00688` | Biotina: contraste de cargas |

## 6. Limitaciones

- Las formas expandida y abreviada se asignaron con una regla de composición (N, P, S y R), no con anotaciones externas.
- La longitud de cadena de los nombres se extrajo por texto, y puede fallar en nombres inusuales.
- Los recorridos se limitan a 14 pasos y usan reacciones reversibles en sentido inverso.
- Las fórmulas KEGG reutilizadas son las archivadas el 2026-11-09; no se consultaron de nuevo.
- La paridad de electrones no es evaluable en especies con R.

## 7. Preguntas para la fase externa

Q01–Q09 en `tables/open_questions.tsv`. Prioridad alta: qué representa R en KEGG (Q01), de dónde proceden las especies expandidas (Q02), el H⁺ de las condensaciones (Q04) y la estequiometría de la lipoil sintasa (Q05).

## 8. Archivos

| Archivo | Contenido |
|---|---|
| `tables/reaction_table_20.tsv` | Caracterización individual |
| `tables/metabolites.tsv` | Especies, formas de ACP y fórmula KEGG archivada |
| `tables/acp_form_survey.tsv` | Formas de ACP en todas las reacciones internas |
| `tables/elongation_cycles.tsv` | Recorridos de elongación y su balance |
| `tables/name_check.tsv` | Nombres frente a ecuaciones |
| `tables/substitution_check.tsv` | Sustituciones aritméticas e isomería |
| `tables/reductase_pairs.tsv` | Pares NADH/NADPH |
| `tables/gene_annotation_context.tsv` | Genes del GPR en el GFF |
| `tables/subgroups.tsv`, `tables/representative_reactions.tsv`, `tables/open_questions.tsv` | Selección para la fase externa |
| `tables/characterization_log.txt` | Comando, versiones, hashes de entrada y resumen |
| `run_log.txt`, `manifest_sha256.tsv`, `verification_log.txt` | Reproducción, hashes y comprobaciones |
| `code/` | Scripts de caracterización, selección y verificación |
