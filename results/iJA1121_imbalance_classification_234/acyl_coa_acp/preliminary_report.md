# Caracterización preliminar del bloque Acil-CoA y ACP de iJA1121

- **Fecha:** 2026-11-09.
- **Fase:** caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/currency_signature_families.tsv` y GFF de DSM 319.
- **Convención:** desbalance = productos − reactivos, en la orientación del SBML.
- **Etiquetas:** **[O]** observación directa del SBML o del GFF; **[A]** interpretación aritmética; **[H]** hipótesis bioquímica, sin contrastar.

Nada de este informe corrige el modelo. Los escenarios son ejercicios de cálculo.

## 1. Universo

La clasificación no tiene un `primary_group` llamado «Acil-CoA y ACP». El bloque se define por dos firmas de `currency_signature_families.tsv`:

- `+COA[c]`: 15 reacciones.
- `+ACP[c]|-COA[c]`: 9 reacciones.

**[O]** Son 24 reacciones únicas, todas citosólicas: 12 irreversibles, 11 reversibles y 1 con límites 0 y 0 (`bm00289`). Por `primary_group` se reparten en 17 `solo_H_carga_0`, 4 `solo_H_otra_relacion`, 2 `solo_H_igual_carga` y 1 `otros_elementos_multiple`.

**[O]** Ninguna de las 24 es de `ACP_fragmento`. Otras 8 reacciones de las 234 contienen CoA o ACP pero tienen otra firma y **no se incorporan** (`relation_to_other_patterns.tsv`).

## 2. Subgrupos

| Subgrupo | n | Reacciones | Vectores (ΔH, Δcarga) |
|---|---:|---|---|
| S1 Transacilación ACP ↔ CoA | 9 | `bm01500`–`bm01506`, `bm01508`, `bm01630` | H+1 q0 ×6; H+4 q+3; H+4 q0; H−4 q−3 |
| S2 GL3P aciltransferasa | 3 | `bm00510`–`bm00512` | H+1 q0; H−3 q−3; H−3 q0 |
| S3 LPA aciltransferasa | 8 | `bm00520`–`bm00527` | H−1 q0 ×6; H−4 q−3; H−4 q0 |
| S4 Lipoil aciltransferasa | 2 | `bm00289`, `bm01215` | H+1 q+1; H−4 q−3 |
| S5 N-acetilación de GlcN-1-P | 1 | `bm01555` | H+2 q0 |
| S6 Tiolasa con AONA | 1 | `bm01621` | C+20 H+29 N+6 O+14 P+3 S+1, q−4 |

**[O]** Hay 11 vectores distintos. Ninguna reacción contiene ATP, ADP, AMP, PPI, fosfato ni agua. H[c] solo aparece en `bm01555`.

**[A]** Compartir vector no implica compartir causa. H+1 q0 reúne seis reacciones de S1 y `bm00510`, pero su origen es distinto. H−4 q−3 reúne `bm00520`, `bm01215` y `bm01630`.

## 3. Formas químicas de CoA y ACP

Cada acil-CoA y cada acil-ACP se comparó con su portador libre (`COA[c]` o `ACP[c]`) más el incremento neto del grupo acilo, asignado por el nombre del metabolito. Los detalles están en `species_accounting.tsv`.

| Representación | Especies | Exceso respecto a `COA[c]` | Paridad de electrones |
|---|---|---|---|
| H32, carga −3 | `COA`, `ACCOA`, `PMTCOA` | 0 | Impar |
| H33, carga −3 | `cpd11432`, `cpd11434`, `cpd11435`, `cpd11437`, `cpd11439`, `cpd11441` | H+1, q0 | Par |
| H36, carga 0 | `TDCOA`, `C00527`, `C01033` | H+4, q+3 | Par |
| H36, carga −3 | `C00412` | H+4, q0 | Impar |
| H31 con carboxilato, carga −4 | `SUCCOA` | H−1, q−1 | Impar |
| H32, carga −4 | `C10OCOA` | H+0, q−1 | Par |

- **[O]** Las 9 acil-ACP de S1 tienen exceso 0 respecto a `ACP[c]` más acilo. **El lado ACP no aporta desbalance en estas reacciones.**
- **[A]** Sumando coeficientes y excesos locales se reproducen ΔH y Δcarga de las 22 reacciones de S1–S4, y de 14 de 14 comparadores evaluables.
- **[O]** En todo el modelo, los 62 metabolitos identificados como CoA con núcleo N7P3S se reparten en 6 combinaciones de carga y paridad (ver `characterization_log.txt`).
- **[O]** Las especies H33 usan identificadores `cpd`, y tres de las cuatro especies H36 usan identificadores KEGG `C`. **[H]** Las fórmulas podrían proceder de fuentes con convenciones de protonación distintas.
- **[A]** Tomando `COA[c]` con carga −4, H33/−3 y H36/0 diferirían de ella solo en protones (H+1 q+1 y H+4 q+4). Esto apunta a la carga de `COA[c]`, pero no lo demuestra.

### Origen numérico del desbalance

| Origen aritmético | Reacciones | n |
|---|---|---:|
| Solo el exceso del resto CoA | S1 (9), S3 (8), `bm01215` | 18 |
| Exceso del resto CoA más +1 H en LPA | `bm00511`, `bm00512` | 2 |
| Solo +1 H en LPA | `bm00510` | 1 |
| Carboxilo distinto entre sustrato y producto | `bm00289` | 1 |
| Producto distinto de su gemela balanceada | `bm01555` | 1 |
| Metabolito incoherente con la reacción | `bm01621` | 1 |

### Complementariedad entre S2 y S3

**[O]** Las familias de aciltransferasas tienen 9 miembros cada una. **[A]** Para un acil-CoA con exceso δ:

- En la GL3P aciltransferasa, ΔH = +1 − δ.
- En la LPA aciltransferasa, ΔH = −δ.

**[O]** Por eso los seis acil-CoA ramificados (δ = +1) cierran con GL3P (`bm00513`–`bm00518`) y no con LPA. El palmitoil-CoA (δ = 0) hace lo contrario: cierra en `bm00519` y no en `bm00510`. **[A]** Las reacciones balanceadas de S2 cierran porque dos discrepancias se cancelan, de modo que su balance no valida las fórmulas.

### Escenarios aritméticos (`arithmetic_scenarios.tsv`)

| Escenario | Del bloque cierran masa y carga | Otras reacciones que pierden balance de masa | Otras que lo ganan |
|---|---:|---:|---:|
| E1: resto CoA homogéneo como `COA[c]` | 18 | 15 | 1 (`bm01188`) |
| E2: `GL3P[c]` con +1 H | 1 | 21 | 1 (`bm01551`) |
| E3: E1 más E2 | 21 | 24 | 2 |

**[A]** Ningún cambio simple arregla el bloque sin alterar reacciones balanceadas. Los escenarios solo cambian especies presentes en el bloque, no corrigen el modelo y no eligen una forma correcta. E3 deja abiertas `bm00289`, `bm01555` y `bm01621`.

## 4. Señales por subgrupo

**S1.** **[O]** Las nueve tienen GPR `BMD_4208`, anotado en el GFF como *fabG* (3-oxoacil-ACP reductasa). Sus EC son 2.3.1.0, 2.3.1.1 y 2.3.1.3.

**[O]** Los nombres no describen la ecuación. En ocho de las nueve, el sustrato acil-ACP aparece en el nombre de la reacción situada dos posiciones antes en la numeración. Por ejemplo, el nombre de `bm01500` menciona el sustrato de `bm01502`. En `bm01508` la coincidencia con el nombre propio es solo textual: se llama 3-hidroxioctadecanoil-ACP oxidorreductasa. `bm01630` no sigue ese desplazamiento. **[A]** La cadena de ACP y de CoA coincide en las nueve ecuaciones, así que el problema afecta a los nombres y no a la correspondencia de acilos. **[H]** Los EC y el GPR podrían tener el mismo origen.

**S2 y S3.** **[O]** El GPR de S2 incluye `BMD_2536` (*plsY*), `BMD_4210` (*plsX*) y `BMD_2823` (proteína de membrana putativa). El de S3 incluye `BMD_4331` (*plsC*) y `BMD_2504`.

**S4.** **[O]** Ambas usan `BMD_2925` (*odhB*) y EC 2.3.1.61. `SUCCOA` tiene el carboxilo como carboxilato y el producto lo tiene en forma ácida. `C00527` está en la forma H36/carga 0. `bm00289` tiene límites 0 y 0.

**S5.** **[O]** `bm01555` y `bm00361` comparten EC y GPR y difieren en el producto: `C04256` (H16) frente a `NAGA1P` (H14). Tienen identificadores KEGG distintos.

**S6.** **[O]** `bm01621` tiene nombre de 3-oxoacil-CoA tiolasa. Sustituir `AONA` por `C80COA` cierra masa y carga. `bm00489` es la equivalente balanceada. `AONA` también aparece en `bm01635`.

**[O]** `bm00477` (fuera del bloque) tiene 4 H[c] como reactivo y `TDCOA` como producto, cierra en masa y tiene Δcarga −1. **[H]** Podría ser una compensación de la fórmula de `TDCOA`.

## 5. Respuestas a las preguntas

1. **¿Causa común?** No. Las 24 forman seis subgrupos. La explicación aritmética más extendida es la representación del resto CoA, que interviene en 20 reacciones, pero `bm00289`, `bm00510`, `bm01555` y `bm01621` tienen otros orígenes.
2. **¿Subgrupos?** Los seis de la sección 2.
3. **¿Papel de las formas de CoA y ACP?** La CoA aparece con varias combinaciones de fórmula y carga; ACP no aporta exceso en S1.
4. **¿Ecuaciones o representación?** Señales de representación en S1–S4, y de identificador o ecuación en `bm01555` y `bm01621`. Las anotaciones de S1 (nombres, GPR y EC) también son sospechosas. Decidir entre estas lecturas requiere fuentes externas.
5. **¿Representativas?** Ver la sección 6.
6. **¿Casos que requieren investigación externa?** Las preguntas Q01–Q14 de `open_questions.tsv`. Las de mayor prioridad son Q01–Q05.
7. **¿Relación con otros patrones?** Ver la sección 7.

## 6. Reacciones representativas

Se seleccionan 11 de las 24, en `representative_reactions.tsv`:

- **Prioridad 1:** `bm01500`, `bm00510`, `bm00522`, `bm01555`, `bm01621`.
- **Prioridad 2:** `bm01506`, `bm01508`, `bm00511`, `bm00289`, `bm01215`.
- **Prioridad 3:** `bm01630`.

**[A]** Parte de la investigación se puede hacer por especie y no por reacción: `COA`, `TDCOA`, `C00412`, `C01033`, `C00527`, un acil-CoA ramificado, `GL3P` y un LPA resuelven varias preguntas a la vez.

## 7. Relación con otros patrones

- **Fragmentos tipo ACP:** **[O]** sin reacciones en común. Solo 9 de las 20 comparten con este bloque metabolitos distintos de H[c], y son únicamente `ACP[c]` o `C140ACP[c]`. No se tratan como equivalentes.
- **Bloque CDP:** **[O]** `GL3P[c]` también participa en `bm01551` (H+1 q0, fuera de las 19 del bloque CDP), que E2 cierra.
- **Bloque UDP:** **[O]** `C04256` solo figura en la tabla de controles de `udp_sugars`.
- **Otras reacciones de CoA en las 234:** `bm00223`, `bm00391`, `bm00393`, `bm01188`, `bm01618`, `bm01635`, `bm01647` y `bm01648`. **[O]** `bm01188` comparte `C00527` y el vector H+4 q+3, y E1 la cierra.

## 8. Limitaciones

- Los incrementos de acilo se asignaron por el nombre del metabolito.
- La lectura «forma protonada» es una hipótesis: no se consultaron ChEBI, Rhea, KEGG, BiGG ni bibliografía.
- El GFF describe la anotación genómica, no la función de la reacción.
- La paridad de electrones señala incoherencias formales, no qué pieza es errónea.

## 9. Archivos

| Archivo | Contenido |
|---|---|
| `tables/reaction_table_24.tsv` | Caracterización individual |
| `tables/subgroups.tsv` | Subgrupos y justificación |
| `tables/representative_reactions.tsv` | Casos seleccionados |
| `tables/open_questions.tsv` | Preguntas externas |
| `tables/species_accounting.tsv` | Descomposición por especie |
| `tables/internal_comparators.tsv` | Reacciones equivalentes del modelo |
| `tables/relation_to_other_patterns.tsv` | Fragmentos ACP y otras reacciones con CoA o ACP |
| `tables/arithmetic_scenarios.tsv` | Escenarios aritméticos |
| `tables/gene_annotation_context.tsv` | Productos génicos del GFF |
| `tables/characterization_log.txt` | Resumen del cálculo |
| `verification_log.txt` | Comprobaciones finales |
| `code/` | Scripts de caracterización, selección y verificación |
