# G8. Aminoácidos y amidas: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 10 reacciones de G8 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 10 reacciones son citosólicas y coinciden con la asignación aprobada. Por `primary_group`: 7 `solo_H_igual_carga`, 2 `solo_H_carga_0` y 1 `solo_H_otra_relacion`. `bm01221` y `bm01680` son reversibles; las demás, irreversibles. Todas tienen GPR salvo `bm01152`.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Diaminopimelato | `bm01158`, `bm00014`, `bm00015`, `bm01221` | HTPA sintasa; HTPA reductasa (NADH y NADPH); succinildiaminopimelato transaminasa |
| SG2 Derivados de lisina y diaminobutirato | `bm01177`, `bm01237` | Lisina N6-monooxigenasa; diaminobutirato descarboxilasa |
| SG3 Glutamina transaminasa y ω-amidasa | `bm01152`, `bm01151`, `bm01150` | Glutamina + piruvato → 2-oxoglutaramato; ω-amidasa |
| SG4 5-oxoprolinasa | `bm01680` | 5-oxoprolina + ATP + 2 H2O ⇌ glutamato + ADP + Pi |

- **[O] Genes:** el GPR de `bm01221` es *argD* (acetilornitina aminotransferasa en el GFF). Se registra como observación de anotación.
- **[O] Especies:** 30 metabolitos. Solo `ATP` y `ADP` tienen paridad impar, y ninguno contiene R.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H−1, carga −1 | `bm01177`, `bm01237`, `bm01151`, `bm01150` |
| H+1, carga +1 | `bm01152` |
| H+3, carga +3 | `bm01221` |
| H−2, carga −2 | `bm01680` |
| H−2, carga 0 | `bm00014`, `bm00015` |
| H+1, carga −1 | `bm01158` |

- **[O]** Las 10 reacciones son evaluables, y no faltan fórmulas ni cargas.
- **[A]** 7 de 10 tienen ΔH = Δcarga.

## 4. Patrones y relaciones

- **[A] Ejercicio de protonación:** en las 6 reacciones de SG1 (`bm01221`), SG2 y SG3, la especie con identificador KEGG tiene carga 0 (`C04462`, `C01028`, `C00986`, `C00940`, `C02362`). Cambiarla en el número de protones del residuo cierra cada reacción sin abrir ninguna balanceada. Esas especies solo aparecen en estas reacciones.
- **[A] Glutamina transaminasa y ω-amidasa:** `bm01152` → `bm01151` se conectan por `C00940` y suman 0. El intermediario concentra todo el residuo.
- **[O] Comparadores:** las transaminasas del modelo con `PYR` y `ALA` (`bm00090`, `bm00210`, `bm00211`) están balanceadas (`model_comparators.tsv`).
- **[A] Ruta del diaminopimelato:**
  - Restar 2 H a `C20258` (HTPA) cierra `bm00014` y `bm00015` sin abrir reacciones balanceadas.
  - El modelo tiene una ruta paralela balanceada por DHDP: `bm00113`, que incluye un H⁺ producto, y `bm00114`.
  - La ruta por HTPA (`bm01158` + `bm00014`) da la misma transformación neta que `bm00113` + `bm00114`, más un H⁺ consumido (H−1, carga −1).
  - La suma automática de `pathway_sums.tsv` incluye a la vez las variantes con NADH y con NADPH, y no se interpreta como recorrido.
- **[O] Especies con la misma fórmula:** `C20258[c]` tiene la de `NAGLU[c]`.
- **[A] `bm01680`:** desprotonar dos veces `C01879` (5-oxoprolina, carga 0) la cerraría, pero abriría una reacción balanceada.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloque ATP → AMP + PPI:** `ATP` y `ADP` tienen paridad impar. En `bm01680` el residuo se reproduce con la 5-oxoprolina y con el H⁺ de la hidrólisis, así que la hipótesis del bloque ATP no se transfiere.
- **G2:** `PYR[c]` coincide con la forma aniónica de ChEBI, y las transaminasas del modelo con `PYR` están balanceadas.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm01158`, `bm00014`, `bm00015` | **[H]** `C20258` tiene 2 H más que la convención, y `bm01158` no incluye el H⁺ que sí tiene `bm00113` |
| H2 | `bm01221`, `bm01177`, `bm01237`, `bm01152`, `bm01151`, `bm01150` | **[H]** Las especies KEGG están en forma neutra y se combinan con las formas iónicas del modelo |
| H3 | `bm01680` | **[H]** El residuo tiene dos componentes: la 5-oxoprolina en forma neutra y el H⁺ ausente de la hidrólisis del ATP |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm00014` | Aísla `C20258` |
| 1 | `bm01151` | Su pareja suma 0 y aísla `C00940` |
| 1 | `bm01221` | Caso de 3 protones |
| 2 | `bm01680` | Dos componentes |
| 2 | `bm01177` | Producto de lisina |

No se seleccionan `bm00015`, `bm01158`, `bm01237`, `bm01152` ni `bm01150`. Las preguntas Q01 y Q02 las cubren.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Forma de HTPA y escritura de DapA y DapB |
| Q02 | 1 | Carga de 5 especies KEGG; una consulta por especie podría resolver 6 reacciones |
| Q03 | 2 | Reacción curada de la 5-oxoprolinasa |

## 9. Limitaciones

- Los ejercicios de protonación y las sumas de recorridos son aritméticos.
- Que el número de protones coincida con los grupos ionizables se deduce de los nombres, no de estructuras consultadas.
- Que la ruta por DHDP esté balanceada no indica cuál de las dos rutas representa la química descrita.
- La anotación *argD* de `bm01221` no se contrastó.

## 10. Conclusiones de la caracterización interna

1. G8 tiene un patrón dominante: especies KEGG con carga 0 junto a las formas iónicas del modelo, y cada residuo se reproduce cambiando solo esa especie.
2. La pareja de la glutamina transaminasa y la ω-amidasa suma un balance exacto, lo que sitúa el residuo en `C00940`.
3. La ruta del diaminopimelato está representada dos veces, por HTPA y por DHDP; solo la segunda está balanceada.
4. `bm01680` combina dos componentes que los datos internos no separan.
