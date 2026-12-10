# Investigación externa del bloque Acil-CoA y ACP de iJA1121

- **Fechas de consulta:** 2026-11-09 y 2026-11-10 (UTC en `external/tables/query_register.tsv`).
- **Universo:** las 24 reacciones de la caracterización preliminar. No se añadió ninguna.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observado en el SBML o en una fuente consultada; **[A]** interpretación aritmética; **[I]** interpretación respaldada; **[H]** hipótesis.

Este informe no corrige el modelo. Los cálculos con formas de referencia son ejercicios aritméticos.

> **Resultado.** 23 de las 24 reacciones cierran masa y carga al usar formas de referencia de sus metabolitos, y la restante (`bm01621`) apunta a un metabolito incoherente con la ecuación. La explicación del desbalance queda **respaldada en 19 reacciones y probable en 5**. **Ninguna de las 24 está validada funcionalmente en DSM 319 ni en NBRC 15308.**

> **Actualización del 2026-11-13: reclasificación por el criterio común.** Al aplicar el criterio aprobado por el usuario (`docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0), la explicación del desbalance es **Probable en las 24 reacciones** (0 Respaldadas, 0 No resueltas). Las 19 que eran Respaldadas pasan a Probable porque su carga observada solo se reproduce aceptando pares fórmula-carga con paridad impar (`COA[c]` en 15 de ellas; `GL3P[c]`, `GA1P[c]` y `C04256[c]` en las demás) o, en `bm00289`, por una desviación frente a RHEA:15213 sin justificar. El cambio procede del criterio, no de una investigación nueva. Los respaldos bioquímico y funcional no cambian. El texto de este informe se conserva como registro de la clasificación original. Detalle por reacción: `CHANGELOG_2026-11-13_criterio.md` y `../criterion_2026-11-13/tables/retrospective_simulation.tsv`.

## 1. Precisiones sobre el encargo

- `AONA` aparece en `bm01621` y `bm01635`, no en `bm01630`. El caso se investigó en `bm01621`.
- `bm00510` y `bm00522` pertenecen a S2 y S3, no a S1. El caso representativo de S1 es `bm01500`.
- `bm00515` está balanceada y queda fuera de las 24. Se usó solo como comparador (`comparator_evidence.tsv`).

## 2. Formas químicas de CoA y sus derivados

Detalle por metabolito, identificadores y fuentes en `external/tables/metabolite_evidence.tsv`.

| Metabolito del modelo | SBML | Forma de referencia (ChEBI o BiGG) | Lectura |
|---|---|---|---|
| `COA[c]`, `ACCOA[c]`, `PMTCOA[c]` | H32 en el resto CoA, carga −3 | Tetraanión: misma fórmula, carga −4 | Fórmula del anión con otra carga |
| `TDCOA[c]`, `C01033[c]` | H36, carga 0 | Forma neutra exacta (KEGG y ChEBI) | Misma entidad, otro estado de protonación |
| `C00527[c]` | H36 con carboxilo ácido, carga 0 | Forma neutra exacta (KEGG y ChEBI) | Misma entidad, otro estado de protonación |
| `C00412[c]` | H36, carga −3 | Fórmula neutra exacta; carga no registrada | Fórmula y carga de convenciones distintas |
| Seis acil-CoA `cpd114xx` | H33, carga −3 | ModelSEED exacto; BiGG usa H32, carga −4 | Convención de ModelSEED |
| `SUCCOA[c]` | Carboxilato, carga −4 | Pentaanión: misma fórmula, carga −5 | Fórmula del anión con otra carga |

**Origen de H36.** **[O]** Las fórmulas de `TDCOA`, `C00412`, `C01033` y `C00527` son idénticas a las de KEGG y a las formas neutras de ChEBI (CHEBI:15532, 15541, 15477 y 15524). `TDCOA` no tiene anotación en el SBML, y su correspondencia con KEGG C02593 se estableció por nombre.

**Origen de H33.** **[O]** Los seis acil-CoA ramificados coinciden en fórmula y carga con `cpd11432`, `cpd11434`, `cpd11435`, `cpd11437`, `cpd11439` y `cpd11441` de ModelSEED. iYO844 usa los mismos nombres (`fa3coa`, etc.) pero con H32 y carga −4. **[A]** Cada forma H33/−3 equivale al tetraanión más un protón. Para los dos anteiso no se encontró entrada en ChEBI, y su comprobación depende de BiGG y ModelSEED.

**Carga −3 de `C00412`.** **[O]** Ninguna fuente consultada registra C39H70N7O17P3S con carga −3, y la paridad de electrones es impar. **[H]** La carga podría haberse asignado por analogía con `COA[c]`, `ACCOA[c]` y `PMTCOA[c]`, pero el origen no se pudo determinar.

**Carga −3 de `COA[c]`.** **[O]** ChEBI da −4, BiGG da 0 o −4, y la versión actual de ModelSEED registra C21H31 con carga −5. Ninguna fuente consultada da la combinación del modelo.

**¿Son la misma especie?** **[I]** En los casos con correspondencia, sí: misma constitución y distinto estado de protonación. Las diferencias de H y de carga no indican un compuesto distinto. Excepción sin resolver: los dos anteiso, comparados solo por nombre y abreviatura.

**Consistencia.** **[O]** La serie no es homogénea: C14 aparece en forma neutra, C16 con fórmula aniónica y C18 en forma mixta. Las especies ramificadas sí son consistentes entre sí.

## 3. GL3P y LPA

**[O]** `GL3P[c]` tiene la fórmula del dianión (CHEBI:57597, C3H7O6P, −2) con carga −1 y paridad impar. **[O]** Los LPA del modelo son monoaniones coherentes: el dianión de referencia más un protón.

- `cpd15327` y los seis LPA ramificados coinciden exactamente con ModelSEED.
- `cpd15329` y `cpd15331` difieren de la versión actual de ModelSEED, que los da como dianiones, pero son coherentes por paridad.
- Para los LPA ramificados no se encontró ChEBI específico.

**[A]** Esto explica el +1 H de S2. Con las formas de ChEBI cierran masa y carga RHEA:35723 (C16:0), RHEA:35731 (C14:0) y RHEA:37195 (C18:0). **[O]** En S3 no hay contribución del lípido: LPA y PA usan la misma convención.

## 4. Transacilación ACP ↔ CoA (S1)

1. **¿Evidencia en *Bacillus*?** No se encontró. **[O]** Rhea solo registra este tipo de transferencia para acetilo (RHEA:41788, EC 2.3.1.38) y malonilo (RHEA:41792, EC 2.3.1.39). Las búsquedas bibliográficas no devolvieron ninguna enzima para cadenas largas. Esto no demuestra que no exista.
2. **¿Enzimas?** Ninguna identificada. `BMD_4208` es ortólogo recíproco de FabG (76 % de identidad), una reductasa.
3. **¿Alternativas?** Según PubMed, en *B. subtilis* el acil-ACP entra en la síntesis de fosfolípidos por PlsX y PlsC ([DOI](https://doi.org/10.1128/JB.00602-07)). Los iniciadores acil-CoA ramificados los usa directamente FabH, sin pasar a ACP ([DOI](https://doi.org/10.1128/JB.182.2.365-370.2000)).
4. **¿Transformación conocida o simplificación?** **[O]** El modelo no tiene acil-fosfato, ni PlsX/PlsY como reacciones, ni donantes acil-ACP hacia G3P o LPA. Sí tiene reacciones de acil-ACP y consumo de acil-CoA. **[A]** S1 más S2 o S3 da la transformación neta conocida con CoA cancelada (`net_pathway_balance.tsv`, 10 de 10 pares). **[H]** Las reacciones S1 funcionarían como puentes de modelado entre la síntesis de ácidos grasos y una aciltransferasa representada con acil-CoA.
5. **¿Respaldo para iJA1121?** Solo un precedente de modelado: `TDACPT`, `2MACPT` y `3MBCOT` existen en iYS854 (*S. aureus*). iYO844 no tiene transacilaciones de cadena larga. Un precedente en otro modelo no es evidencia bioquímica.

## 5. Sistemas PlsX, PlsY y PlsC (S2 y S3)

| Enzima | Reacción conocida | Donante | En iJA1121 |
|---|---|---|---|
| PlsX | Acil-ACP + fosfato = acil-fosfato + holo-ACP (RHEA:42292, EC 2.3.1.274) | Acil-ACP | En el GPR de reacciones con acil-CoA |
| PlsY | Acil-fosfato + G3P = LPA + fosfato (RHEA:34075, EC 2.3.1.275) | Acil-fosfato | En el GPR de reacciones con acil-CoA |
| PlsC | Acil-ACP + LPA = PA + holo-ACP (RHEA:42296) | Acil-ACP | En el GPR de reacciones con acil-CoA |

- **Según PubMed**, en *B. subtilis* PlsY es específica de acil-fosfato y PlsC usa solo acil-ACP ([DOI](https://doi.org/10.1128/JB.00602-07)). La dependencia de PlsY está confirmada en *B. subtilis* ([DOI](https://doi.org/10.1266/ggs.83.433)), y en PlsC el acil-CoA se describe solo en γ-proteobacterias ([DOI](https://doi.org/10.1016/j.bbalip.2012.08.018)).
- **[I]** Las transformaciones netas de S2 y S3 son conocidas, pero el donante acil-CoA **no corresponde** al mecanismo descrito en *B. subtilis*. El GPR une PlsX y PlsY con OR, aunque actúan en pasos sucesivos.
- **Protones.** RHEA:42292 y RHEA:34075 no incluyen H⁺ neto. BiGG (`ACPPAT160`, `APG3PAT160`) sí lo incluye, por su convención de carga del acil-fosfato.
- **Especificidad.** No se encontraron datos de especificidad de cadena en *Bacillus*. Según PubMed, PlsC de *T. thermophilus* acepta cadenas ramificadas ([DOI](https://doi.org/10.1080/09168451.2020.1771169)), pero es otra especie.
- **Composición en la especie.** Según PubMed, iso y anteiso predominan en *B. megaterium* ([DOI](https://doi.org/10.1021/bi00186a010)), y la especie produce las seis cadenas ramificadas del modelo ([DOI](https://doi.org/10.1128/jb.93.3.894-903.1967)). En ATCC 14581, equivalente a NBRC 15308, se ha medido la composición de fosfolípidos ([DOI](https://doi.org/10.1128/jb.141.2.618-625.1980)). Ninguno de estos datos prueba el donante de acilo.
- **Homología.** Según `homology_interpretation.tsv`, `BMD_4210` y `BMD_2536` son ortólogos recíprocos de PlsX y PlsY. **`BMD_2504`, y no `BMD_4331`, es el ortólogo recíproco de PlsC.** `BMD_2823` no es recíproco. Todos tienen par recíproco en NBRC 15308.

## 6. Anotaciones y casos particulares

- **`BMD_4208`.** Inconsistente con S1. Está contiguo a `BMD_4209` (*fabD*), que sí transfiere malonilo entre CoA y ACP. **[H]** La asociación podría ser un error de posición, parecido al observado con `BMD_5108` en el bloque ATP.
- **EC.** **[O]** 2.3.1.0 no existe en ExPASy ni en KEGG. 2.3.1.1, 2.3.1.2 y 2.3.1.3 son N-acetiltransferasas sin relación con estas reacciones. **[H]** Parecen numeraciones provisionales.
- **Nombres.** El desplazamiento de dos posiciones se confirma en 8 de 9 reacciones. La causa no se pudo determinar.
- **Duplicados.** `bm01555` y `bm00361` representan la misma transformación, y `C04256` y `NAGA1P` difieren por anómero anotado y protonación. `bm01630` y `bm01408` difieren en la estereoquímica anotada y en la protonación.
- **`AONA` en `bm01621`.** **[O]** Es 8-amino-7-oxononanoato (KEGG C01092), no un acil-CoA. **[I]** Es probable que represente de forma incorrecta a `C80COA`: la sustitución cierra masa y carga, y `bm00489` es la equivalente balanceada.
- **Carboxilos en S4.** `SUCCOA` tiene carboxilato y su producto `C16254` tiene la forma ácida de KEGG. `C00527` y su producto `C06157` están ambos en forma neutra, por lo que en `bm01215` el desbalance procede del resto CoA.
- **Fragmentos tipo ACP.** **[O]** Las 14 especies con identificador KEGG y grupo R que aparecen en esos casos coinciden con las fórmulas de KEGG, donde el ACP va abreviado como R. **[H]** Comparten con las formas H36 el origen en KEGG, pero el defecto es distinto. No se incorporaron al bloque.

## 7. Evidencia por subgrupo

Por reacción, en `external/tables/reaction_evidence.tsv`.

| Subgrupo | Explicación del desbalance | Respaldo bioquímico | Respaldo funcional |
|---|---|---|---|
| S1 (9) | Respaldada 8; Probable 1 (`bm01508`) | Sin respaldo 9 | Sin respaldo 9 |
| S2 (3) | Respaldada 2; Probable 1 (`bm00512`) | Parcial 3 | Indirecto por homología 3 |
| S3 (8) | Respaldada 7; Probable 1 (`bm00521`) | Parcial 8 | Indirecto por homología 8 |
| S4 (2) | Respaldada 1 (`bm00289`); Probable 1 (`bm01215`) | Respaldado 1; Parcial 1 | Indirecto por homología 2 |
| S5 (1) | Respaldada | Respaldado | Indirecto por homología |
| S6 (1) | Probable | Sin respaldo | Sin respaldo |

Total: explicación **19 Respaldada, 5 Probable, 0 No resuelta**; bioquímico **2 Respaldado, 12 Parcial, 10 Sin respaldo**; funcional **14 Indirecto, 10 Sin respaldo, 0 validadas**.

Las tres reacciones con `C00412` quedan en Probable porque el origen de su carga −3 no se pudo determinar. La homología indica presencia de genes, no actividad.

> **Actualización del 2026-11-13.** Con el criterio común, los totales de explicación pasan a **0 Respaldada, 24 Probable, 0 No resuelta**. Por subgrupo: S1 9 Probable, S2 3, S3 8, S4 2, S5 1 y S6 1. Las tres reacciones con `C00412` siguen en Probable, ahora porque las cargas de `C00412` y de `COA[c]` tienen paridad impar (evidencia contradictoria), y no se cancelan entre sí. Los totales bioquímico y funcional de este apartado no cambian. Ver `CHANGELOG_2026-11-13_criterio.md`.

## 8. Consecuencias de homogeneizar

**[A]** Llevar todas las especies del bloque a sus formas de referencia cierra 23 reacciones del bloque, pero **35 reacciones hoy balanceadas perderían el balance de masa** y 68 el de carga, sin ganar balance de masa en ninguna (`reference_form_impact.tsv`). Cambiar solo la carga de `COA[c]` a −4 rompería el balance de carga de 58 reacciones y lo arreglaría en 13.

El modelo contiene muchas otras especies de CoA, y algunas reacciones balanceadas cierran porque dos discrepancias se cancelan. **No se propone ninguna corrección global.**

## 9. Análisis integrado

1. **¿Qué proporción se explica por CoA y derivados?** 21 de 24 (87,5 %): S1 (9), S3 (8), `bm00511`, `bm00512`, `bm01215` y `bm00289`. Si se añaden GL3P/LPA (`bm00510`) y el fosfoazúcar de `bm01555`, la representación de metabolitos llega a 23 de 24.
2. **¿Son consistentes las diferencias?** Por clases sí, y por serie no. Los ramificados y los lípidos son homogéneos entre sí; las cadenas lineales mezclan convenciones.
3. **¿Metabolitos o ecuaciones?** 23 proceden de los metabolitos. `bm01621` procede probablemente de la ecuación o de un identificador. El donante acil-CoA de S2 y S3 es un problema de la ecuación que no causa desbalance.
4. **¿Respaldo de S1?** No como reacción enzimática. **[H]** Encajan como puentes de modelado.
5. **¿Explican PlsX, PlsY y PlsC el modelo?** Explican las transformaciones netas, no el donante ni la reacción escrita.
6. **¿Anotaciones inconsistentes?** GPR de S1, OR de PlsX y PlsY, `BMD_4331` como PlsC, EC de S1, nombres de S1 y `AONA` en `bm01621`.
7. **¿Qué se generaliza?** La representación del acil-CoA a S1 y S3; el efecto de GL3P a S2. S4, S5 y S6 son específicas de cada reacción.
8. **¿Qué se sostiene y qué queda abierto?**
   - **Se sostiene:** H36 coincide con KEGG y ChEBI neutras; H33 coincide con ModelSEED; GL3P mezcla fórmula y carga; S1 no tiene enzima identificada; en *B. subtilis* PlsY y PlsC no usan acil-CoA.
   - **Queda abierto:** el origen de la carga −3 de `COA[c]` y `C00412`, la ruta de entrada de esas formas por las plantillas, la existencia de S1 en estas cepas, el donante real en DSM 319 y NBRC 15308, y la función de `BMD_2823` y `BMD_4331`.

## 10. Limitaciones

- **MetaCyc:** cuatro intentos agotaron el tiempo de espera, de modo que no se le atribuye información.
- **Plantillas:** no se obtuvieron iMZ1055 ni iBsu1103, y la ruta de procedencia es una inferencia. BioModels devolvió error en una búsqueda y agotó el tiempo en la otra.
- **PubMed:** el conector falló durante la sesión y las consultas siguientes se hicieron por NCBI E-utilities. La bibliografía se revisó solo en resúmenes.
- **ChEBI:** no hay entradas específicas encontradas para los anteiso ni para LPA y PA ramificados. Sus formas de referencia son derivadas o proceden de BiGG y ModelSEED.
- **ModelSEED:** se consultó la versión actual, que no tiene por qué coincidir con la que usaron los autores.
- **Búsquedas negativas:** dependen de los términos usados. No demuestran ausencia.
- **Homología:** no equivale a actividad enzimática.

## 11. Archivos

| Ruta (en `external/`) | Contenido |
|---|---|
| `tables/metabolite_evidence.tsv` | Fórmulas, cargas, identificadores y clase de forma |
| `tables/reaction_evidence.tsv` | Evidencia de las 24 reacciones |
| `tables/query_register.tsv` | Registro de consultas, fuentes y fallos |
| `tables/open_questions.tsv` | Preguntas y su estado |
| `tables/comparator_evidence.tsv` | Comparadores fuera de las 24 |
| `tables/net_pathway_balance.tsv` | Balance de rutas netas |
| `tables/reference_form_impact.tsv` | Consecuencias por especie y global |
| `tables/homology_interpretation.tsv` | Homología e interpretación |
| `tables/analysis_log.txt` | Resumen del cálculo |
| `raw/`, `raw_round2/`, `raw_round3/` | Respuestas originales y manifiestos |
| `homology/` | Resultados de BLASTp |
| `code/` | Scripts de consulta, análisis y verificación |
| `verification_log.txt` | Comprobaciones finales |
