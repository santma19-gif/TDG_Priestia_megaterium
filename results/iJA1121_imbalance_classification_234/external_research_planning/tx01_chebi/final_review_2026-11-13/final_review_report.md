# TX01: informe de la revisión final de pendientes

- **Fecha:** 2026-11-13.
- **Etiquetas:** **[O]** observado en un registro archivado; **[A]** comparación estructural ya archivada; **[I]** interpretación; **[P]** propuesta o decisión pendiente del usuario.
- No se asignan niveles a las reacciones. Según D1, que una forma esté documentada no demuestra que su combinación represente la reacción.

## Resumen de decisiones

| Pendiente | Especie | Decisión | D2 final |
|---|---|---|---|
| P1 | C20248 | Se sustituye CHEBI:179152 por CHEBI:61125 como candidato preferido | Inferida, sin cambio |
| P2 | C05172 | Se separan la representación de KEGG (64331) y la del SBML, que queda no discriminada | Documentada (KEGG→ChEBI), sin cambio |
| Coherencia | C01028 | Documentada referida a KEGG→16570; el tautómero del SBML queda no discriminado | Documentada (KEGG→ChEBI), sin cambio |
| P3 | — | Se corrige la línea 116 del informe de TX01 | — |
| P4 | C16737 | Se mantiene Inferida de forma provisional y se precisa el motivo | Inferida → **Documentada (KEGG→ChEBI)** (actualización autorizada el 2026-11-13; `addendum_C16737/`) |
| P5 | — | `.venv/` ya está excluido por `.gitignore`; no hace falta ningún cambio | — |

Los estados D2 de las 35 especies no cambian respecto de la revisión estructural: 25 Documentada, 5 Inferida, 3 Provisional y 2 No establecida.

> **Actualización del 2026-11-13 (`addendum_C16737/`):** el usuario autorizó la aclaración interpretativa de D2 y la reclasificación de C16737. Los estados actuales son 26 Documentada, 4 Inferida, 3 Provisional y 2 No establecida. Las otras 34 especies no cambian.

## P1. C20248 (7-carboxi-7-desazaguanina)

### Evidencia archivada

| Aspecto | CHEBI:179152 (candidato de TX01) | CHEBI:61125 (forma relacionada) |
|---|---|---|
| Origen | Resultado de la búsqueda por nombre (`raw/chebi_search__C20248.json`) | Ácido conjugado de CHEBI:61036, el otro resultado de la búsqueda |
| Estrellas y procedencia | 2; MetaboLights; sin definición | 3; curada; con definición y cita (PMID 19354300) |
| SMILES de ChEBI | `Nc1nc2c(c(=O)n1)C(C(=O)O)C=N2` | `Nc1nc(=O)c2c(C(=O)O)cnc2n1` |
| InChIKey | `WUOUUTDOPPNBHW-UHFFFAOYSA-N` | `XIUIRSLBMMTDSK-UHFFFAOYSA-N` |
| InChIKey calculado desde el mol de KEGG | `XIUIRSLBMMTDSK-UHFFFAOYSA-N` | (el mismo) |
| Resultado estructural | Constitución distinta (bloque 1) | Coincidencia completa |
| Par fórmula-carga | C7H6N4O3, 0 (igual al SBML) | C7H6N4O3, 0 (igual al SBML) |
| Referencia KEGG→ChEBI | No: los DBLINKS de C20248 solo tienen PubChem y PDB-CCD | No |
| Referencia ChEBI→KEGG | No | No: `database_accessions` solo tiene la cita |
| Nombre | «7-Carboxy-7-carbaguanine», igual al primer nombre de KEGG | «7-carboxy-7-deazaguanine», igual al sinónimo de KEGG |

### Análisis

- **[A] Compatibilidad estructural.**
  - **[O]** En el mol de KEGG, el C5 forma un doble enlace C5=C6 y el N7 lleva el H, de modo que el pirrol es aromático. CHEBI:179152 tiene el C5 sp3 con un H, y un doble enlace C6=N7.
  - El esqueleto de átomos pesados es el mismo; por eso el grafo de TX01 no detectó la diferencia. El InChI estándar solo normaliza los H móviles sobre heteroátomos; un H sobre carbono no es móvil para el InChI. Su capa de H (`/h1-2H`) difiere de la de KEGG (`/h1H`), y en consecuencia cambia el bloque 1.
  - **[I]** CHEBI:179152 es un isómero tautomérico C–H (forma 5H), no la forma que representa KEGG.
- **Por qué no se conserva 179152 como preferido.** El candidato preferido debe ser la entrada cuya estructura coincide con la de la anotación del modelo. Una constitución incompatible, en el sentido del InChI estándar, descarta la equivalencia estructural. Además, 179152 no tiene ningún otro respaldo que compense esa incompatibilidad: ni referencias cruzadas, ni relaciones, ni curación.
- **Por qué 61125 está mejor respaldado:**
  - Su estructura coincide por completo con la de KEGG.
  - Es una entrada curada.
  - Tiene el mismo par que el SBML.
  - Su nombre coincide con un sinónimo de KEGG.
  - Forma un par conjugado registrado con 61036, cuyo nombre de UniProt coincide con el primer nombre de KEGG.
- **Referencias cruzadas e identidad química.** No hay ninguna referencia cruzada en ninguna dirección. El nombre y la estructura son apoyos independientes, pero D2 define Documentada como «la referencia cruzada está corroborada por una estructura química y una estereoquímica compatibles», y aquí no hay referencia que corroborar.
- **Decisión.**
  - El candidato preferido pasa a ser CHEBI:61125.
  - D2 se mantiene en **Inferida**, por la regla de TX01 para los candidatos sin referencia cruzada; la coincidencia estructural no basta para elevarla.
  - La representación del SBML (C7H6N4O3, 0) coincide con la de 61125.
- **No hizo falta consultar ninguna fuente externa.** Una consulta podría aportar una referencia cruzada (por ejemplo, desde el registro de PubChem 163311991 que enlaza KEGG), pero eso solo afectaría a la posibilidad de una referencia indirecta y no a la comparación. Queda como limitación.

## P2. C05172 (selenofosfato)

- **[O] Referencias cruzadas.** KEGG enlaza tres entradas de ChEBI: 26641, que es de clase y no tiene estructura, 29269 y 64331. Las tres enlazan de vuelta a C05172 (`MANUAL_X_REF`).
- **[A] Estructura.**
  - 29269 (`OP(O)(O)=[Se]`) y 64331 (`O=P(O)(O)[SeH]`) tienen el mismo InChIKey que el mol de KEGG.
  - El SMILES canónico del mol de KEGG es igual al de **64331**.
  - **[O]** ChEBI no registra ninguna relación entre las dos; 29269 es el ácido conjugado de 58618 (−2).
- **Tres cuestiones separadas:**
  1. **[A]** La estructura que representa KEGG coincide con CHEBI:64331. Las dos entradas no tienen el mismo respaldo: 29269 solo coincide en el nivel del InChI estándar, que unifica los tautómeros.
  2. **[O/I]** El SBML solo tiene el identificador KEGG y el par H3PO3Se/0, que es el mismo en los dos tautómeros. No permite saber qué tautómero se pretende.
  3. **[I]** Respecto de esa distinción, la correspondencia de la especie del modelo queda **no discriminada**.
- **D2.** Se mantiene **Documentada**, sin cambio. Según D2, Documentada exige una referencia cruzada corroborada por una estructura compatible, y KEGG→64331 lo cumple incluso en el nivel del tautómero. El estado se refiere a la correspondencia KEGG→ChEBI y no resuelve la forma tautomérica del SBML.
- **Cambio documental:** se añadió una precisión fechada a la fila de C05172 en `../tx01_chebi_report.md`.

## C01028 (N6-hidroxi-L-lisina): coherencia con C05172

- **[O]** KEGG enlaza solo CHEBI:16570, y 16570 enlaza de vuelta. ChEBI registra 16570 y 57820, el zwitterión, como tautómeros; 57820 no tiene referencia a KEGG.
- **[A]** El InChIKey de KEGG es igual al de 16570, incluido el bloque de estereoquímica. El SMILES canónico de KEGG coincide con el de 16570, no con el de 57820. Las dos entradas tienen el par C6H14N2O3/0.
- **Conclusión.** Existe una correspondencia estructural documentada entre KEGG y CHEBI:16570. Esa correspondencia no demuestra que el SBML represente específicamente 16570: la forma tautomérica que pretende el modelo queda no discriminada.
- **D2.** Se mantiene **Documentada**, referida a la correspondencia KEGG–ChEBI, igual que en C05172. No se modificó ningún archivo porque `../structural_review/d2_changes.tsv` y `tautomer_review.tsv` ya lo expresan.
- La fila de C01028 en `../tx01_chebi_report.md` conserva el estado de TX01 (Inferida). Es un registro histórico y no es incorrecto para su fecha; la actualización está en la revisión estructural.

## P3. Línea 116 del informe de TX01

Se corrigió solo esa afirmación. El texto anterior, el corregido y la justificación están en `CHANGELOG.md`. El inventario, las tablas, las preguntas y las relaciones no cambiaron.

## P4. C16737 (5-desoxi-D-glucuronato)

- **[A] Identidad estructural.** El InChIKey de KEGG coincide por completo con el de CHEBI:50923 (`HPITTXOWHLWIEK-IWGUZYHVSA-N`), incluida la estereoquímica. La identidad está respaldada por la comparación.
- **[O] Correspondencia KEGG–ChEBI.** La referencia es recíproca. Tiene evidencia estructural y documental.
- **[O] Representación del SBML.** El par C6H10O6/−1 no está documentado en ChEBI para ninguna forma. ChEBI registra el ácido (C6H10O6, 0) y el anión (C6H9O6, −1). El SBML combina la fórmula del ácido con la carga del anión.
- **[I]** La ausencia de esa forma en ChEBI no indica que la identidad sea incorrecta. Indica que la representación del modelo no está documentada.
- **Decisión.** Se mantiene **Inferida** de forma provisional, porque no se cumple el requisito de que la entrada tenga el mismo par que el SBML. El criterio D2 no se modificó.
- **[P] Discrepancia de definición, abierta.**
  - Ese requisito se introdujo como regla operativa en la revisión estructural (`../structural_review/README.md`, método, punto 6).
  - El texto de D2 en `planning_methodological_decisions.md` no lo enumera como condición de Documentada. Lo registra como un aspecto aparte, «correspondencia con la especie del SBML».
  - Las 12 especies Documentadas de TX01 y las 13 elevadas cumplen ese requisito, así que hasta ahora no ha afectado a ninguna otra especie.
  - Hace falta que el usuario confirme si el requisito forma parte de D2. Si no forma parte, C16737 cumpliría Documentada para la correspondencia KEGG–ChEBI, y el par del SBML quedaría como una limitación aparte. Hasta esa confirmación no se cambia nada.
- **Actualización del 2026-11-13.** El usuario autorizó actualizar la clasificación de C16737 y registrar la aclaración. El requisito del par del SBML no forma parte de la condición de Documentada de D2; se registra como aspecto separado. C16737 pasa a **Documentada**, referida a la correspondencia de identidad KEGG→ChEBI. El par del SBML (C6H10O6, −1) sigue sin estar registrado en ChEBI y queda como limitación de la representación del modelo. Detalle en `addendum_C16737/`.
- **Redacción de `d2_changes.tsv`.** La frase «la representación pertinente no es compatible» es imprecisa. Su lectura correcta es «el par del SBML no está documentado en ChEBI», como queda en `decision_log.tsv`. La tabla no se modificó: es una salida generada, y su reproducibilidad se verifica byte a byte.

## P5. Entorno virtual

- **[O]** `git check-ignore -v` muestra que la regla `.venv/` de la línea 12 de `.gitignore`, presente en HEAD, ignora `structural_review/.venv/`. `git ls-files` no lista ningún archivo del entorno.
- El entorno se conserva y `requirements_lock.txt` sigue disponible para reconstruirlo.
- No se modificó `.gitignore`. Tiene un cambio local previo, la línea de `busco.log`, que no pertenece a esta fase.

## Limitaciones abiertas

1. **C20248:** no hay ninguna referencia cruzada entre KEGG y ChEBI, así que no puede pasar de Inferida con las fuentes actuales.
2. **C16737:** ~~queda pendiente confirmar si el requisito del par del SBML forma parte de D2 (P4).~~ *(Resuelto el 2026-11-13: el requisito no forma parte de D2; `addendum_C16737/`.)* Sigue abierta una limitación de representación: el par C6H10O6/−1 del SBML no está registrado en ChEBI.
3. **Tautomería:** la de C01028, C03557 y C05172 no se puede resolver con el SBML. Haría falta la forma que usa la ecuación curada, que corresponde a Rhea.
4. **Propagación:** `species_chebi_mapping.tsv` de TX01 conserva sus valores originales. Para C20248 y 179152 dice «misma identidad química y misma representación», y la corrección está en el informe y en esta revisión. Si se quiere que la tabla lo refleje, habría que regenerar TX01, con autorización.
5. **Especies no evaluables:** las que tienen Mo, Se o R conservan las limitaciones de D4.

## Estado

Con estas decisiones, TX01 queda listo para revisión, sin pasos pendientes de ejecución. Solo quedan las confirmaciones del usuario indicadas con [P] y la limitación 4. No se inició Rhea ni TX02.
