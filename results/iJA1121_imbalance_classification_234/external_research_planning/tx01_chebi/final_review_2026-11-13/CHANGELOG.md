# Registro de cambios: revisión final de TX01, 2026-11-13

- **Archivo modificado:** solo `tx01_chebi/tx01_chebi_report.md`, en las líneas 38, 59, 88, 89 y 116.
- **Hash antes (SHA-256):** `0ce2b4b3f1b704ecb294727d5dab1c1272682065ff59a96b4ba8c05b0091dfe9`. La copia íntegra anterior está en `previous_versions/tx01_chebi_report.md`.
- **Hash después (SHA-256):** `a4dd2ec637e1fbd4e48bd97d3af9906bb545b71fd738db5de520368da0506f7e`.
- **Forma de las correcciones:** se conserva la historia. Los textos incorrectos se tachan, no se borran, y cada corrección lleva fecha. El texto de la línea 116 se sustituye, porque el encargo lo pide expresamente, y el original queda abajo.
- **Archivos sin modificar:** las tablas de TX01, los registros de `raw/`, la revisión estructural, la planificación, el criterio 1.0 y las decisiones D1–D4.

## 1. Línea 116: cifra de 41 especies (P3)

- **Texto anterior:** «Si se corrige en la matriz la cifra de 41 especies, que no se ha modificado.»
- **Texto corregido:** «La cifra de 41 especies solo apareció en la revisión de la matriz entregada en la conversación. La matriz nunca la contuvo, así que no hay nada que corregir en ella. El inventario de TX01 es de 35 especies. *(Corregido el 2026-11-13; véase `final_review_2026-11-13/CHANGELOG.md`.)*»
- **Justificación:** el texto anterior daba a entender que la matriz contenía la cifra de 41. La búsqueda registrada en `../../CHANGELOG_2026-11-13_inventario_35.md` muestra que ningún documento ni tabla de planificación la contiene. El inventario, `cross_group_questions.tsv` con la columna `species_to_query`, tiene 35 especies.

## 2. Línea 38: fila de C20248 (P1)

- **Texto anterior:** candidato «CHEBI:179152» y la observación «Dos entradas neutras para la misma constitución: CHEBI:61125, curada y conjugada del anión 61036, y CHEBI:179152, de 2 estrellas y sin relación».
- **Cambio:** se tachan el candidato y la observación, que quedan visibles, y se añade una corrección fechada:
  - CHEBI:179152 tiene otra estructura: pone un H en C5, un carbono sp3, mientras que KEGG lo pone en N7.
  - Su InChIKey es distinto (`WUOUUTDOPPNBHW`), frente al de KEGG (`XIUIRSLBMMTDSK`).
  - El candidato preferido pasa a ser CHEBI:61125.
  - D2 sigue en Inferida.
- **Justificación:** el registro archivado `raw/chebi__179152.json` y el InChIKey calculado desde `raw/kegg_mol__C20248.mol` (`../structural_review/structural_comparison.tsv`). La afirmación «misma constitución» era incorrecta: procedía del grafo de átomos pesados, que no ve la posición de los H.

## 3. Línea 59: fila de C05172 (P2)

- **Texto anterior:** se conserva íntegro.
- **Cambio:** se añade una precisión fechada en tres puntos:
  1. El mol de KEGG coincide con el tautómero 64331, y 29269 solo en el nivel del InChI estándar.
  2. El SBML no permite saber qué tautómero se pretende.
  3. La correspondencia de la especie del modelo queda no discriminada.

  La precisión aclara también que Documentada se refiere a la correspondencia KEGG→ChEBI.
- **Justificación:** el texto anterior era correcto, pero ambiguo: no separaba la representación de KEGG de la del SBML, y podía leerse como si las dos entradas tuvieran el mismo respaldo (`../structural_review/tautomer_review.tsv`).

## 4. Líneas 88 y 89: casos ambiguos de C20248 (P1)

- **Línea 88, texto anterior:** «hay dos entradas neutras para la misma constitución, la curada y una de 2 estrellas.» Se tacha y se añade una corrección: las dos entradas no son la misma estructura, y solo 61125 coincide con KEGG.
- **Línea 89, texto anterior:** se conserva. Se añade: «en C20248, la coincidencia vale para 61036 y 61125, no para 179152».
- **Justificación:** la misma que en el punto 2.

## Elementos que no se modificaron

| Elemento | Motivo |
|---|---|
| C01028 | `../structural_review/d2_changes.tsv` y `tautomer_review.tsv` ya separan la correspondencia KEGG→16570 de la ambigüedad tautomérica del SBML |
| C16737 | Su estado ya es Inferida. La redacción de `d2_changes.tsv` («la representación pertinente no es compatible») es imprecisa, y su lectura correcta queda en `decision_log.tsv`. La tabla no se modificó: es una salida generada, y verificar su reproducibilidad exige que no cambie |
| `.gitignore` | Ya excluye `.venv/` |
