# G2. Complejos de 2-oxoácido deshidrogenasa: investigación externa

- **Fecha:** 2026-11-13.
- **Fase:** 2, investigación externa (pasos 5 a 8), sobre la caracterización de `preliminary_report.md`.
- **Escalas:** explicación del desbalance (Respaldado, Probable, No resuelto), respaldo bioquímico (Respaldado, Parcial, Sin respaldo) y respaldo funcional (Validado, Indirecto por homología, Sin respaldo). Son tres dimensiones independientes.
- **Etiquetas:** **[A]** anotación en una base de datos; **[E]** evidencia experimental publicada (resúmenes); **[D]** deducción química; **[O]** observación en el modelo o en una consulta.

> **Corrección del 2026-11-13.** Tras una revisión de consistencia aprobada por el usuario se corrigieron un error sobre BiGG `AKGDam`, el estado de Q01 y Q02, el componente H, la clasificación de `bm01188`, la atribución de UniProt y las conclusiones. La versión anterior se conserva sin cambios en `superseded_2026-11-13/external_research_report.md`, y el detalle está en `CHANGELOG_2026-11-13.md`.

> **Resultado.** La explicación del desbalance es **Probable en las 13 reacciones** (0 Respaldadas, 0 No resueltas). El respaldo bioquímico es **Respaldado en 10 y Parcial en 3**. El funcional es **Indirecto por homología en 12 y Sin respaldo en 1** (`bm01188`). **Ninguna está validada funcionalmente en DSM 319 ni en NBRC 15308.**

> **Actualización del 2026-11-13: criterio común.** Con el criterio aprobado por el usuario (`docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0), **las 13 reacciones conservan la explicación Probable**. Cambia solo la justificación:
> - La carga de los aductos y de `COA[c]` pasa a clasificarse como contradictoria (paridad impar).
> - El componente H de `bm01186` y `bm01188` pasa de Respaldado a Probable, porque la desviación de H⁺ está identificada pero no justificada.
> - `bm01188` deja de apoyarse en el antecedente de `C00412`.
>
> Las menciones de ese antecedente en §3 y §5 se conservan como registro. Detalle: `CHANGELOG_2026-11-13.md` («Aplicación del criterio común») y `../criterion_2026-11-13/tables/retrospective_simulation.tsv`.

## 1. Formas químicas (Q01, Q04, Q05)

**Q01: parcialmente resuelta** *(corregido el 2026-11-13)*.
- **Demostrado directamente:** las fórmulas de los seis aductos coinciden con KEGG, y ChEBI registra cada una con carga +1 (CHEBI:978, 1463, 190398, 80223, 48522, 80220).
- **No documentado:** la carga del SBML (0, y −2 en `C05381`) no aparece en ninguna fuente.
- **Derivado por analogía:** solo el aducto de piruvato tiene forma aniónica registrada (CHEBI:58939); las de los otros cinco se derivaron por analogía.

| Especie del modelo | SBML | Referencia | Lectura |
|---|---|---|---|
| `THDP[c]` | C12H16N4O7P2S, −2 | CHEBI:58937 (−2); BiGG `thmpp` | **Coincide en fórmula y carga** |
| Seis hidroxialquil-ThDP | Fórmula de KEGG; carga 0 (−2 en `C05381`) | ChEBI registra esa fórmula con carga +1 (por ejemplo, CHEBI:978) | **Fórmula registrada; la carga del SBML no aparece en ninguna fuente** |
| Hidroxietil-ThDP (`C05125`), forma aniónica | — | CHEBI:58939 (C14H20, −2); BiGG `2ahethmpp` | Forma aniónica exacta; solo existe para este aducto |
| Lipoilo y acil-dihidrolipoilos | Fórmulas de KEGG con R | ChEBI usa residuos con lisina (CHEBI:83099, 83111) | Convenciones distintas pero coherentes en cada fuente |
| `C16254` (succinil-dihidrolipoilo) | Carboxilo ácido | CHEBI:83120 y BiGG `sdhlam` con carboxilato (−1) | Igual que en el bloque Acil-CoA y ACP (S4) |
| `C00322` (2-oxoadipato), `C00527` (glutaril-CoA) | Formas neutras | CHEBI:15753 y CHEBI:15524 (neutras); RHEA:30795 usa CHEBI:57499 y 57378 (aniones) | Coinciden con las formas neutras de ChEBI |

**[O]** Los 2-oxoácidos, NAD y NADH del modelo coinciden con las formas aniónicas de ChEBI.

## 2. El H⁺ de E1 (Q02, Q03, Q07)

**Q02: parcialmente resuelta** *(corregido el 2026-11-13)*.

- **[A] Rhea:** describe E1 como una sola reacción global sobre lipoilo que **consume H⁺**: RHEA:19189 (piruvato), 12188 (2-oxoglutarato), 13457, 84639 y 84643 (cadena ramificada), y 69576 (2-oxoadipato).
- **[A] BiGG:** `AKGDam` y `OXOADLR` también son reacciones E1 **globales** sobre lipoamida que consumen H⁺. Solo `PDHam1hi` (2 modelos, piruvato) separa E1 en pasos y sitúa el H⁺ en la descarboxilación, no en la transferencia (`PDHam2hi`). *(Corregido el 2026-11-13: la versión anterior presentaba `AKGDam` como paso de descarboxilación.)*
- **[A] KEGG:** no lo incluye en ningún paso, porque usa formas neutras. Las 12 reacciones de E1 del modelo coinciden **exactamente** con pares de reacciones KEGG (R00014/R03270, R00621/R03316, R10996/R10997, R07603/R07604, R07599/R07600, R07601/R07602), que cierran con fórmulas KEGG (`kegg_reaction_mapping.tsv`).
- **[O]** Las ecuaciones del modelo **coinciden** con las de KEGG, sin H⁺, pero el modelo usa ThDP y oxoácidos en forma aniónica y aductos con la fórmula de KEGG. La coincidencia no demuestra procedencia.
- **[D]** La omisión del H⁺ en el conjunto de E1 está respaldada. Su ubicación en la descarboxilación está documentada solo para piruvato (CHEBI:58939 y `PDHam1hi`). En los otros cinco sustratos depende de las formas aniónicas derivadas por analogía.
- **[D]** Al combinar esas convenciones aparecen los vectores observados:
  - H+4 y carga +3 en la descarboxilación: la representación del aducto más el H⁺ ausente.
  - H−3 y carga −2 en la transferencia: solo la representación del aducto.
- **[A] Arquitectura:** BiGG usa el complejo agregado en muchos modelos (`PDH` en 83, `AKGDH` en 77), E1 global separado de E2 y E3 en pocos (`AKGDam` en 8) y E1 en dos pasos solo en `PDHam1hi`/`PDHam2hi` (2 modelos). Las agregadas de Rhea (RHEA:28042, 27786) no tienen H⁺, como `bm01693` y `bm01688`. **La coexistencia de ambas en iJA1121 no es, por sí misma, un error.**

**Prueba de cierre** (`reference_closure.tsv`). **[D]** Con formas aniónicas coherentes y el ajuste de H⁺ (situado en la descarboxilación por analogía con `PDHam1hi`, y retirado del producto en `bm01188`), **cierran las 13 reacciones**. En `bm01186`, `bm01187` y `bm01188` se usan solo referencias exactas de ChEBI. En las otras 10, las formas aniónicas de los aductos se derivaron por analogía con el par CHEBI:978/58939, y así se marcan.

## 3. `bm01188` por separado (Q05)

- **[A]** RHEA:30795 (2-oxoadipato + NAD + CoA = glutaril-CoA + CO2 + NADH) y BiGG `2OXOADOXm` no tienen H⁺. No se halló un equivalente entre las reacciones KEGG consultadas.
- **[D] Explicación estequiométrica:** con las formas de RHEA:30795, la ecuación del modelo difiere solo en su H⁺ producto de más. Sin ese H⁺, cierra. El vector H+4 y carga +3 se descompone en tres partes:
  - Las formas neutras del 2-oxoadipato y del glutaril-CoA.
  - La carga −3 de `COA[c]`, que ninguna fuente registra (pregunta abierta del bloque Acil-CoA y ACP).
  - El H⁺ producto.
- **Clasificación (corregida el 2026-11-13):** la masa se explica con formas documentadas, pero la carga depende de la de `COA[c]`, que no está documentada. Por eso la explicación es **Probable**, el mismo criterio que en las reacciones con `C00412` del bloque Acil-CoA y ACP. Ese bloque no se reclasifica en esta tarea.
- **El antecedente del bloque Acil-CoA y ACP** (el cierre de su escenario aritmético E1) fue una coincidencia de cálculo, no evidencia.
- **[E]** Según PubMed, el complejo de 2-oxoadipato deshidrogenasa está caracterizado en mamíferos ([DOI](https://doi.org/10.3390/ijms23158213), [DOI](https://doi.org/10.1074/jbc.RA120.012761)), y en ellos se ha descrito interacción con el de 2-oxoglutarato ([DOI](https://doi.org/10.1016/j.bbabio.2018.05.001)). No se halló evidencia en *Bacillus*.
- **Respaldo bioquímico:** Parcial, porque la reacción química está registrada (RHEA:30795, BiGG `2OXOADOXm`) pero descrita para la 2-oxoadipato deshidrogenasa.
- **Respaldo funcional:** **Sin respaldo** *(corregido el 2026-11-13)*. Ninguna fuente asigna la actividad sobre 2-oxoadipato a la OdhA bacteriana, y la homología de *odhA* muestra conservación del componente, no esta actividad. No hay validación de esta actividad en *Priestia*.

## 4. GPR (Q06) y 2-oxobutanoato (Q08)

- **[A]** UniProt describe el E1 de piruvato de *B. subtilis* como **heterodímero α/β**, coherente con AND. El modelo usa AND en `bm01186` y `bm01190`, pero OR en sus parejas y en las demás reacciones de cadena ramificada. **Es un problema de anotación, separado del balance.**
- **[E]** Según PubMed, los genes del complejo de cadena ramificada de *B. subtilis* codifican E1α, E1β y E2 ([DOI](https://doi.org/10.1111/j.1432-1033.1993.tb17858.x)).
- **[A]** Solo KEGG (R10996, R10997) registra los pasos de E1 con 2-oxobutanoato. Rhea no lo incluye en EC 1.2.4.4, y BiGG solo tiene una reacción agregada humana (`OBDHm`). No se halló evidencia en *Bacillus*. El respaldo funcional de `bm01190` y `bm01191` se limita a la conservación de *bkdAA* y *bkdAB*, no a la actividad sobre 2-oxobutanoato.
- **[A] UniProt** *(corregido el 2026-11-13)*: la actividad del complejo de cadena ramificada solo consta en una entrada no revisada de *P. megaterium* QM B1551 (D5DS51). La consulta no recuperó entradas *bkd* de *B. subtilis* ni ninguna entrada de DSM 319 para los genes de E1.

## 5. Evaluación de las reacciones

| Reacción | KEGG | Cierre de referencia | Explicación | Bioquímico | Funcional |
|---|---|---|---|---|---|
| `bm01186` | R00014 | Exacto (CHEBI:58939 + H⁺) | Probable | Respaldado | Indirecto: *pdhA*, *pdhB* |
| `bm01187` | R03270 | Exacto (CHEBI:58939) | Probable | Respaldado | Indirecto: *pdhA*, *pdhB* |
| `bm00288` | R00621 | Por analogía + H⁺ | Probable | Respaldado | Indirecto: *odhA* |
| `bm00287` | R03316 | Por analogía | Probable | Respaldado | Indirecto: *odhA* |
| `bm01188` | Ninguna | Exacto (RHEA:30795) | **Probable** | Parcial | **Sin respaldo** |
| `bm01190`, `bm01191` | R10996, R10997 | Por analogía (+ H⁺ en `bm01190`) | Probable | Parcial | Indirecto: *bkdAA*, *bkdAB* (conservación del E1, no actividad sobre 2-oxobutanoato) |
| `bm01192`–`bm01197` | R07599–R07604 | Por analogía (+ H⁺ en las descarboxilaciones) | Probable | Respaldado | Indirecto: *bkdAA*, *bkdAB* |

**Por qué las 13 son Probables.**
- **Las 12 de E1:** la ecuación de KEGG sin H⁺ se combina con aductos de fórmula KEGG y una carga que ninguna fuente registra. El origen de esa carga no se pudo determinar.
- **`bm01188`:** la carga depende de la de `COA[c]`, tampoco documentada.
- El criterio es el mismo que en las reacciones con `C00412` del bloque Acil-CoA y ACP.

En `bm01186`, `bm01187` y `bm01188` el cierre se apoya en referencias exactas; en las demás, en formas derivadas por analogía. **Respaldar la hipótesis del H⁺ no equivale a demostrar las fórmulas y cargas de todas las especies.**

**Componente H** *(corregido el 2026-11-13)*: Respaldado solo en `bm01186` y `bm01188`. Probable en las otras cinco descarboxilaciones, porque su ubicación depende de formas derivadas.

**Homología.** **[O]** *pdhA*, *pdhB*, *odhA*, *bkdAA* y *bkdAB* tienen ortólogos recíprocos en DSM 319 y en NBRC 15308. Es evidencia indirecta de **conservación de los componentes E1**. No demuestra actividad enzimática experimental, especificidad de sustrato, actividad de 2-oxoadipato deshidrogenasa en *Priestia* ni actividad sobre 2-oxobutanoato en *Bacillus*.

**Totales** *(corregidos el 2026-11-13)*:
- Explicación: **0 Respaldada, 13 Probable, 0 No resuelta**.
- Bioquímico: **10 Respaldado, 3 Parcial**.
- Funcional: **12 Indirecto por homología, 1 Sin respaldo, 0 validadas**.

## 6. Hipótesis preliminares frente a resultados

| Hipótesis | Evaluación externa |
|---|---|
| H1 La representación en dos pasos omite el H⁺ del oxoácido | **Respaldada** en el conjunto de E1 (Rhea; BiGG `AKGDam`, `OXOADLR`). Su ubicación en la descarboxilación solo está documentada para piruvato (`PDHam1hi`) |
| H2 Los aductos mezclan convenciones | **Respaldada en la fórmula**; la carga no tiene origen identificado |
| H3 Los pasos duplican a la agregada | **No implica error**: BiGG usa ambas arquitecturas |
| H4 `bm01188` depende del glutaril-CoA | **Precisada**: intervienen las formas neutras, la carga de `COA[c]` y un H⁺ producto de más |
| H5 GPR inconsistente | **Confirmada como anotación** |

## 7. Conclusiones, limitaciones y preguntas abiertas

**Se sostiene** *(redacción corregida el 2026-11-13)*

1. Las 12 reacciones de E1 **coinciden** con pares de reacciones KEGG sin H⁺, que cierran con fórmulas KEGG. La coincidencia no demuestra procedencia.
2. En el modelo, ThDP y los oxoácidos están en forma aniónica. Los aductos tienen la fórmula de KEGG y una carga no registrada en ninguna fuente.
3. Las referencias globales de E1 (Rhea y BiGG) consumen un H⁺ que el modelo omite. Su ubicación en la descarboxilación está documentada solo para piruvato.
4. `bm01188` contiene un H⁺ producto que no aparece en RHEA:30795. Su masa se explica con formas documentadas; su carga depende además de la de `COA[c]`, que no se registra en ninguna fuente.
5. La homología muestra que los componentes E1 se conservan en DSM 319 y NBRC 15308. No demuestra actividad enzimática, especificidad de sustrato, actividad de 2-oxoadipato deshidrogenasa en *Priestia* ni actividad sobre 2-oxobutanoato en *Bacillus*.
6. La lógica GPR de E1 es inconsistente entre pasos. Es una cuestión de anotación, separada del balance.

**Limitaciones**
- Solo el aducto de piruvato tiene forma aniónica en ChEBI. Las demás se derivaron por analogía.
- La carga del SBML de los aductos no aparece en ninguna fuente; su origen no se determinó.
- **MetaCyc** no respondió, y BiGG devolvió HTTP 404 para `3c1htpthmpp`.
- **UniProt** no devolvió entradas de DSM 319 para los genes de E1 ni entradas *bkd* de *B. subtilis*; la actividad de cadena ramificada solo consta en una entrada no revisada de QM B1551. *(Añadido el 2026-11-13.)*
- **Carga de `COA[c]`:** sigue sin documentar, y condiciona la clasificación de `bm01188`.
- **Revisión transversal:** la coherencia de criterio con el bloque Acil-CoA y ACP queda pendiente de una autorización independiente. *(Actualización del 2026-11-13: realizada y resuelta con el criterio común; ver el bloque al inicio de este informe.)*
- Bibliografía revisada solo en resúmenes.
- Coincidir con KEGG no demuestra la procedencia de las ecuaciones.
- La homología no valida función, y no se comprobó la actividad sobre 2-oxoadipato ni sobre 2-oxobutanoato.

**Preguntas abiertas**
- ¿De dónde procede la carga de los aductos?
- ¿Actúan los complejos de *B. megaterium* sobre 2-oxoadipato y sobre 2-oxobutanoato?
- ¿Qué lógica GPR debe usarse en E1?

## 8. Archivos

| Ruta (en `external/`) | Contenido |
|---|---|
| `tables/reaction_evidence.tsv` | Evidencia de las 13 reacciones en las tres dimensiones |
| `tables/metabolite_evidence.tsv` | Formas frente a KEGG, ChEBI y BiGG |
| `tables/kegg_reaction_mapping.tsv`, `tables/reference_reactions.tsv` | Reacciones equivalentes y de referencia |
| `tables/reference_closure.tsv` | Pruebas de cierre, marcando las formas derivadas |
| `tables/question_results.tsv`, `tables/hypothesis_evaluation.tsv` | Preguntas e hipótesis |
| `tables/homology_interpretation.tsv` | Homología e interpretación |
| `tables/query_register.tsv`, `tables/analysis_log.txt` | Registro de consultas y resumen |
| `raw/`, `homology/`, `code/` | Respuestas originales, BLAST y scripts |
| `verification_log.txt`, `run_log.txt`, `manifest_sha256.tsv` | Verificación, reproducción y hashes |
