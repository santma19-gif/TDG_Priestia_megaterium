# G4. Fosfolípidos y glicerol: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 11 reacciones de G4 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 11 reacciones son citosólicas y coinciden con la asignación aprobada. Por `primary_group`: 8 `H2SO3_cardiolipina` y 3 `solo_H_carga_0`. Las 9 primeras son reversibles; `bm01228` y `bm01229`, irreversibles. Todas tienen GPR.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Cardiolipina sintasas con sulfito | `bm00597`, `bm00598`, `bm00599`, `bm00600`, `bm00601`, `bm00602`, `bm00603`, `bm00604` | 2 fosfatidilglicerol ⇌ cardiolipina + H2SO3 (ocho cadenas) |
| SG2 Citidililtransferasa de glicerol 3-fosfato | `bm01551` | GL3P + CTP ⇌ CDP-glicerol + PPI |
| SG3 Lisofosfolipasas | `bm01228` (1-acil), `bm01229` (2-acil) | Acil-glicerofosfocolina + H2O → glicerofosfocolina + ácido graso |

- **[O] Especies:** 26 metabolitos. Tienen paridad impar `GL3P`, `CTP` y `PPI`, y contienen R `C04230`, `C04233` y `C00162`.
- **[O] Anotación de `bm00604`:** se llama «diacylglycerol kinase (n-C14:0)», con EC 2.7.1.107 y GPR `BMD_0295`, pero su ecuación es la de una cardiolipina sintasa (diisohexadecanoil). Su gemela `bm01646` se llama «isohexadecanoyl-cardiolipin synthase» y tiene el EC y el GPR de las demás. Es una cuestión de anotación, separada del balance.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| C−3 H−7 S+1, carga −1 | `bm00597`–`bm00604` |
| H−1, carga 0 | `bm01228`, `bm01229` |
| H+1, carga 0 | `bm01551` |

- **[O]** 9 reacciones son completamente evaluables. `bm01228` y `bm01229` lo son solo en parte, porque contienen especies con R.
- **[O]** No faltan fórmulas ni cargas.
- **[A]** El vector de SG1 es exactamente H2SO3 (HO3S, −1) menos glicerol (C3H8O3, 0).

## 4. Patrones y relaciones

- **[O] Gemelas de SG1:** cada reacción tiene una gemela balanceada (`bm01639`–`bm01646`) con `GL[c]` en lugar de `H2SO3[c]`, y con el mismo nombre, EC y GPR, salvo `bm00604` (`model_comparators.tsv`). Las 16 reacciones coexisten en el modelo.
- **[A] Sustitución:** cambiar `H2SO3` por `GL` cierra las 8. `H2SO3` participa en otras 9 reacciones internas, todas del metabolismo del azufre o de sulfonatos.
- **[O] Relaciones internas:** las reacciones de SG1 solo comparten el subproducto `H2SO3`, y las de SG3 sus dos productos. Ninguna pareja es consecutiva, y no hay recorridos.
- **[A] `bm01551`, ejercicio de H:**
  - Sumar 1 H a `GL3P` cerraría la reacción, pero abriría 21 reacciones balanceadas.
  - Restar 1 H a `CDPGL` la cerraría junto con 9 reacciones de LTA del bloque CDP (vector H−24 con 24 CDPGL), sin abrir ninguna.
- **[A] SG3:** el 1-acil-GPC del modelo (C9H20NO7PR) tiene 1 H más que la suma de glicerofosfocolina y un acilo, si el ácido graso se escribe CHO2R. `C04230` y `C04233` tienen la misma fórmula y solo aparecen en estas dos reacciones.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Clasificación de las 234:** ya registraba la sustitución H2SO3 → GL. Es aritmética.
- **Bloque Acil-CoA y ACP:** `GL3P[c]` tiene la fórmula del dianión con carga −1. Allí explicaba +1 H frente a un LPA. Aquí el producto es CDP-glicerol, con su propia representación.
- **Bloque CDP:** examinó `bm01551` fuera de sus 19 reacciones. Con las cargas de ChEBI quedaban H+1 y carga +1, compatible con un H⁺ reactivo (RHEA:13361). No se repite ni se transfiere.
- **Bloque CDP, LTA:** la coincidencia de `CDPGL` entre `bm01551` y las reacciones de LTA es aritmética. El bloque CDP no se reabre.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm00597`–`bm00604` | **[H]** `H2SO3` ocupa el lugar del glicerol, y cada cardiolipina sintasa está duplicada en el modelo |
| H2 | `bm01551` | **[H]** El residuo procede de `CDPGL` (1 H de más) o de la combinación de `GL3P` y un H⁺ ausente. Los efectos sobre otras reacciones favorecen a `CDPGL`, sin demostrarlo |
| H3 | `bm01228`, `bm01229` | **[H]** Las fórmulas genéricas con R siguen convenciones distintas para el acilo y para el ácido graso |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm00597` | Representa a SG1 y tiene gemela balanceada |
| 1 | `bm01551` | Permite discriminar entre las explicaciones de H2 |
| 2 | `bm01228` | Representa a SG3 |

Las otras 7 de SG1 comparten vector y gemela. `bm01229` es el isómero 2-acil de `bm01228`.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Producto de la cardiolipina sintasa y duplicación de las reacciones |
| Q02 | 1 | Forma de CDP-glicerol y ecuación de RHEA:13361 |
| Q03 | 2 | Convención de R en las especies genéricas de SG3 |

## 9. Limitaciones

- Las sustituciones y los ejercicios de H son aritméticos.
- Que restar 1 H a `CDPGL` no abra reacciones balanceadas no demuestra que esa especie sea la mal representada.
- Las especies con R no son evaluables por paridad, y su identidad es de clase.
- No se sabe cuál de las dos versiones de cada cardiolipina sintasa usan las simulaciones.

## 10. Conclusiones de la caracterización interna

1. Las 8 cardiolipina sintasas tienen el mismo vector, igual a sulfito menos glicerol, y cada una tiene una gemela balanceada con glicerol.
2. `bm01551` tiene dos explicaciones aritméticas que compiten: `CDPGL` con 1 H de más, o `GL3P` con un H⁺ ausente.
3. Las lisofosfolipasas difieren en 1 H entre especies genéricas con R.
4. `bm00604` tiene un nombre, un EC y un GPR que no corresponden a su ecuación.
