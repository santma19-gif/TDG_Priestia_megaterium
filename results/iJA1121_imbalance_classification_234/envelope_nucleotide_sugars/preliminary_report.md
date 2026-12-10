# G5. Envoltura: undecaprenilo y azúcares-nucleótido: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 11 reacciones de G5 para preparar una posible investigación externa. Las hipótesis pendientes sobre LTA, WTA y D-alanina de los bloques UDP, CDP y ATP no se presuponen.

## 2. Inventario

**[O]** Las 11 reacciones son citosólicas y coinciden con la asignación aprobada. Por `primary_group`: 4 `solo_H_polimero`, 4 `solo_H_carga_0`, 1 `solo_H_igual_carga`, 1 `solo_H_otra_relacion` y 1 `otros_elementos_multiple`.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Unión de teicoicos al peptidoglicano | `bm01565`, `bm01566`, `bm01567` | Teicoico unido a undecaprenilo + peptidoglicano (n−1) ⇌ undecaprenil fosfato + teicoico unido al peptidoglicano |
| SG2 Ciclo del transportador undecaprenilo | `bm01570`, `bm01557`, `bm01558`, `bm01223` | Lípido II al peptidoglicano; desfosforilación del undecaprenil difosfato; MraY; undecaprenol quinasa |
| SG3 Azúcares-nucleótido | `bm01556`, `bm01550` | TagA; uridililtransferasa de N-acetilglucosamina 1-fosfato |
| SG4 Ruta de dTDP-glucosa | `bm01552`, `bm01553` | Timidililtransferasa; dTDP-glucosa 4,6-deshidratasa |

- **[O] Límites:** `bm01557`, `bm01223` y `bm01553` son irreversibles; las demás, reversibles.
- **[O] GPR:** 4 reacciones no tienen GPR (`bm01565`, `bm01566`, `bm01567`, `bm01552`).
- **[O] Anotaciones:**
  - Los nombres de `bm01557` y `bm01558` parecen intercambiados: cada uno describe la ecuación de la otra. En cambio, sus GPR (*uppP* y fosfatasas PAP2 en `bm01557`; *mraY* en `bm01558`) sí corresponden a la ecuación de cada una.
  - Las tres reacciones de SG1 se llaman «export» y llevan EC de transportadores ABC, pero no consumen ATP.
  - El GPR de `bm01553` es *rocG* (glutamato deshidrogenasa).

  Son cuestiones de anotación, separadas del balance.
- **[O] Especies:** 33 metabolitos. 10 tienen paridad impar (`C00348`, `UDCPDP`, `C04256`, `G1P`, `DTTP`, `UDP`, `UMP`, `ATP`, `ADP`, `PPI`), y 5 contienen R. Hay 8 especies poliméricas.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+1, carga 0 | `bm01565`, `bm01566`, `bm01567` |
| H−1, carga 0 | `bm01570`, `bm01556` |
| H+2, carga 0 | `bm01557`, `bm01558` |
| H−1, carga −1 | `bm01223` |
| H−1, carga +1 | `bm01550` |
| H+3, carga 0 | `bm01552` |
| C−13 H−17 N−1 O−13 P−2, carga +2 | `bm01553` |

- **[O]** 7 reacciones son completamente evaluables. `bm01565`, `bm01566`, `bm01567` y `bm01570` lo son solo en parte, porque contienen especies con R.
- **[O]** No faltan fórmulas ni cargas.

## 4. Patrones y relaciones

- **[O] Dos representaciones del undecaprenil fosfato:**
  - `C00348` (todo-trans, C55H91O4P, −1, paridad impar).
  - `UDCPP` (di-trans,poli-cis, C55H89O4P, −2, paridad par).

  **[A]** `C00348` tiene 2 H más y una carga menos negativa que `UDCPP`, lo que no corresponde a un cambio de protonación. `C00348` aparece en 6 reacciones internas, 5 de ellas en G5, y solo 1 está balanceada.
- **[A] Recorrido del ciclo del transportador:** `bm01570` → `bm01557` → `bm01558` se conectan por `UDCPDP` y `C00348`, en sentidos que el modelo permite. Como los vectores se suman, el recorrido deja H+3 y carga 0. La reconstrucción automática de `pathway_sums.tsv` también incluye las tres reacciones de SG1, que son alternativas paralelas, y por eso suma H+6. No es un recorrido único.
- **[A] Ejercicios de H:**
  - Restar 1 H a `C00348` cerraría las tres reacciones de SG1, pero abriría una reacción balanceada.
  - Sumar 1 H a `cpd15666` (peptidoglicano con R) cerraría esas mismas tres sin abrir ninguna.
  - Sumar 1 H a `UDP[c]` cerraría `bm01556`.
- **[A] Protonación en `bm01223`:** desprotonar `C17558` o protonar `UDCPP` la cerraría sin abrir reacciones balanceadas.
- **[O] Gemela de `bm01550`:** `bm00362` está balanceada, usa `NAGA1P` en lugar de `C04256` y tiene además un H[c] reactivo.
- **[A] `bm01552`:** `C00842` (dTDP-glucosa) tiene 3 H más y una carga menos negativa que la combinación DTDP + glucosa − agua con las fórmulas del modelo.
- **[O] `bm01553`:** el producto es `ALA[c]` más agua. El modelo no tiene otra especie dTDP aparte de `C00842` y `DTDP`, así que no hay candidata interna para el producto esperado.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloque UDP:**
  - `UDP[c]` tiene la fórmula de UDP(3−) con carga −2, y sumarle 1 H cierra 47 reacciones. `bm01556` y `bm01550` figuraban allí como controles, pero no se investigaron.
  - `C05897` tiene 4 H más que la forma de ChEBI, y `UAAGMDA` coincide con ChEBI.

  Estas observaciones no se transfieren.
- **Bloque CDP:** `C04881` tiene 2 H más que la forma (2−) de ChEBI. Por sí solo no explica el H−1 de `bm01556`.
- **Bloque Acil-CoA y ACP:** la relación `C04256`/`NAGA1P` ya aparecía en `bm01555` y su gemela `bm00361`. Aquí afecta a otra reacción.
- **LTA, WTA y D-alanina:** son hipótesis pendientes en los bloques UDP, CDP y ATP, y no se presuponen.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm01565`, `bm01566`, `bm01567`, `bm01557`, `bm01558` | **[H]** `C00348` combina fórmula y carga de convenciones distintas, y el modelo usa dos representaciones del undecaprenil fosfato |
| H2 | `bm01565`, `bm01566`, `bm01567`, `bm01570` | **[H]** La unidad de peptidoglicano con R difiere en 1 H de las especies con las que se combina. Compite con H1 en SG1 |
| H3 | `bm01556` | **[H]** El residuo procede de la representación de `UDP[c]` ya observada en el bloque UDP |
| H4 | `bm01550` | **[H]** El residuo procede de usar `C04256` en lugar de `NAGA1P` |
| H5 | `bm01552` | **[H]** La dTDP-glucosa tiene una representación distinta de la del resto de especies dTDP |
| H6 | `bm01553` | **[H]** `ALA[c]` ocupa el lugar de la dTDP-4-ceto-6-desoxiglucosa, y el GPR no corresponde a la reacción |

**Sin hipótesis interna:** `bm01223`. Tiene ΔH = Δcarga = −1, y tres cambios distintos la cerrarían (desprotonar `C17558`, protonar `UDCPP` o añadir un H⁺), sin datos internos para elegir entre ellos.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm01557` | Conecta las dos representaciones del undecaprenil fosfato |
| 1 | `bm01565` | Representa a SG1, donde compiten H1 y H2 |
| 1 | `bm01550` | Gemela balanceada; relación `C04256`/`NAGA1P` |
| 1 | `bm01553` | Producto aparentemente erróneo y GPR incoherente |
| 2 | `bm01556` | Puede confirmar si la representación de UDP alcanza a esta reacción |
| 2 | `bm01552` | Forma de dTDP-glucosa |

No se seleccionan `bm01566`, `bm01567`, `bm01558`, `bm01570` ni `bm01223`. Las preguntas Q01 y Q02 cubren a las cuatro primeras, y `bm01223` no tiene hipótesis que discriminar.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Fórmula y carga del undecaprenil fosfato; relación entre `C00348` y `UDCPP` |
| Q04 | 1 | Forma de N-acetilglucosamina 1-fosfato en GlmU y duplicación de la reacción |
| Q06 | 1 | Producto y gen de la dTDP-glucosa 4,6-deshidratasa |
| Q02 | 2 | Representación de las unidades de peptidoglicano y teicoico |
| Q03 | 2 | Alcance de la representación de UDP a `bm01556` |
| Q05 | 2 | Forma de dTDP-glucosa |

## 9. Limitaciones

- Las especies con R y los polímeros no son evaluables por paridad, y su representación es convencional.
- Los ejercicios de H son aritméticos. En SG1 hay dos explicaciones (H1 y H2) que los datos internos no distinguen.
- La reconstrucción automática del recorrido suma reacciones paralelas; aquí solo se interpreta la cadena `bm01570` → `bm01557` → `bm01558`.
- El intercambio de nombres entre `bm01557` y `bm01558` se registra como observación, sin investigar su origen.

## 10. Conclusiones de la caracterización interna

1. El modelo usa dos representaciones del undecaprenil fosfato (`C00348` y `UDCPP`), y la de `C00348` no es coherente por paridad.
2. En SG1 compiten dos explicaciones aritméticas: `C00348` o la unidad de peptidoglicano con R.
3. `bm01556` y `bm01550` repiten especies ya caracterizadas en los bloques UDP y Acil-CoA y ACP, pero no se les transfiere ninguna explicación.
4. En la ruta de dTDP-glucosa, `C00842` tiene una representación distinta de la de DTDP, y `bm01553` tiene `ALA[c]` como producto y un GPR que no corresponde.
5. `bm01223` queda caracterizada, pero sin hipótesis interna.
