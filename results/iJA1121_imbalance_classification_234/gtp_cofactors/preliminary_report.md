# G6. Cofactores derivados de GTP: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 8 reacciones de G6 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 8 reacciones son citosólicas e irreversibles, tienen GPR y coinciden con la asignación aprobada. Por `primary_group`: 7 `solo_H_igual_carga` y 1 `solo_H_otra_relacion`.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Cofactor de molibdeno | `bm01240`, `bm01224`, `bm01206`, `bm01142`, `bm01225` | Precursor Z; adenilación de molibdopterina; inserción de molibdato; formación de MCD y MGD |
| SG2 Queuosina | `bm01239`, `bm01252` | 6-carboxitetrahidropterina → 7-carboxi-7-deazaguanina → preQ0 |
| SG3 Pterina | `bm01175` | Oxigenación de 7,8-dihidroneopterina |

- **[O] Genes:** los GPR corresponden a *moaC*, *moaB*, MoeA, *mobA*, *queE*, *queC* y *folB* en el GFF. El de `bm01142` es *pucB*, anotado como proteína accesoria de la xantina deshidrogenasa. El de `bm01175` es *folB*, anotado como dihidroneopterina aldolasa, mientras que la reacción es una oxigenasa. Se registra como observación de anotación.
- **[O] Especies:** 25 metabolitos. 5 tienen paridad impar (`ATP`, `ADP`, `PPI`, `CTP`, `GTP`), y 4 contienen Mo y no son evaluables por paridad (`C06232`, `C18237`, `C19871`, `C21485`).

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+1, carga +1 | `bm01224`, `bm01142`, `bm01225`, `bm01239` |
| H−2, carga −2 | `bm01206`, `bm01252` |
| H−1, carga −1 | `bm01175` |
| H−5, carga −4 | `bm01240` |

- **[O]** Las 8 reacciones son evaluables en masa, y no faltan fórmulas ni cargas.
- **[A]** 7 de 8 tienen ΔH = Δcarga, lo que equivale a una diferencia de protones.

## 4. Patrones y relaciones

- **[O]** Todos los intermediarios con identificador KEGG tienen carga 0, incluidos los fosforilados (`C19848`, `C21485`, `C19871`, `C21310`). Los nucleótidos del modelo son aniones.
- **[A] Recorrido del cofactor de molibdeno:** `bm01224` → `bm01206` → `bm01142` se conectan por `C19848` y `C18237`, en sentidos que el modelo permite, y su suma está balanceada (0, carga 0). Lo mismo ocurre con `bm01224` → `bm01206` → `bm01225`. La suma automática de `pathway_sums.tsv` incluye las dos ramas a la vez y por eso deja H+1, carga +1.
- **[A] Ejercicio de H:** sumar 1 H a `C18237` (MoCo) cerraría `bm01142` y `bm01225` sin abrir reacciones balanceadas. Protonar los nucleótidos abriría entre 5 y 162 reacciones balanceadas, según la especie.
- **[A] Queuosina:** `bm01239` (H+1, carga +1) y `bm01252` (H−2, carga −2) se conectan por `C20248` y por `NH3[c]`, y su suma deja H−1, carga −1. `NH3[c]` es H4N con carga +1 y participa en 67 reacciones internas, 60 de ellas balanceadas.
- **[A] `bm01175`:** el formiato es aniónico, y las pterinas, neutras. Sumar 1 H al formiato cerraría la reacción, pero abriría 10 reacciones balanceadas.
- **[O] Especies con la misma fórmula:** `PRECZ[c]` tiene la de `GMP[c]` y `3GMP[c]`, y `DHP[c]` la de `C21008[c]` (7,8-dihidromonapterina).

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloques ATP y CDP:** `ATP`, `ADP`, `PPI` y `CTP` tienen paridad impar. Aquí el residuo se compensa a lo largo del recorrido del cofactor, lo que lo sitúa en los intermediarios y no en los nucleótidos. La hipótesis del bloque ATP no se transfiere.
- **Siete reacciones críticas:** `bm01146` produce `DHP[c]`, el sustrato de `bm01175`, y también tiene ΔH = Δcarga (−2). Están conectadas en el SBML, lo que no implica la misma causa.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm01224`, `bm01206`, `bm01142`, `bm01225`, `bm01240` | **[H]** Los intermediarios del cofactor de molibdeno están en una forma sin carga, combinada con nucleótidos aniónicos, y el residuo se compensa a lo largo del recorrido. `bm01240` deja además 1 H sin explicar |
| H2 | `bm01239`, `bm01252` | **[H]** Las especies de la ruta de la queuosina están en forma neutra, y el amonio del modelo aporta un protón que no se compensa |
| H3 | `bm01175` | **[H]** Falta un H⁺ producto, o las pterinas están en una forma distinta de la del formiato |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm01206` | Paso central del recorrido, donde se compensan los residuos |
| 1 | `bm01239` | Pareja de la queuosina y convención del amonio |
| 2 | `bm01240` | Variante de H1 con 1 H sin explicar |
| 2 | `bm01175` | Caso aislado |

No se seleccionan `bm01224`, `bm01142`, `bm01225` ni `bm01252`: la pregunta Q01 cubre a las tres primeras y la Q03 a la última.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Carga de los intermediarios del cofactor de molibdeno |
| Q03 | 1 | Amoníaco o amonio en QueE y QueC; forma de los carboxilos |
| Q02 | 2 | Formación del precursor Z |
| Q04 | 2 | Productos y H⁺ de la dihidroneopterina oxigenasa |

## 9. Limitaciones

- Las especies con Mo no son evaluables por paridad.
- La compensación del recorrido es aritmética: indica dónde se concentra el residuo, no cuál es la forma correcta de cada especie.
- La suma automática de `pathway_sums.tsv` combina ramas paralelas; solo se interpretan las cadenas lineales descritas.
- Las anotaciones de los genes del GFF no se contrastaron.

## 10. Conclusiones de la caracterización interna

1. G6 tiene un patrón dominante: 7 de 8 reacciones difieren en protones, con intermediarios de carga 0 y nucleótidos aniónicos.
2. En el cofactor de molibdeno, los residuos se compensan a lo largo de cada rama lineal del recorrido.
3. En la queuosina, la pareja no se compensa del todo, y la convención del amonio interviene en ambas reacciones.
4. `bm01240` y `bm01175` tienen residuos propios: un H adicional en la primera, y el formiato aniónico frente a pterinas neutras en la segunda.
