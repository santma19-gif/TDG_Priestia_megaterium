# G7. Carbohidratos centrales y ciclo de Krebs: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 12 reacciones de G7 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 12 reacciones son citosólicas, tienen GPR y coinciden con la asignación aprobada. Por `primary_group`: 5 `solo_H_carga_0`, 3 `solo_H_otra_relacion`, 3 `solo_H_igual_carga` y 1 `otros_elementos_multiple`. `bm00258` solo funciona en sentido inverso (límites −1000 y 0).

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 β-D-glucosa 6-fosfato | `bm00258`, `bm00260`, `bm00296`, `bm01243` | Anomerización, isomerización, deshidrogenación y fosforilación con `C01172` |
| SG2 Fosfoazúcares y oligosacáridos | `bm00268`, `bm01141`, `bm01148` | Celobiosa 6-fosfato; PTS de sacarosa; oligo-1,6-glucosidasa |
| SG3 Ácidos desoxiazúcar | `bm00411`, `bm01166` | 5-desoxiglucuronato isomerasa; KDG deshidrogenasa |
| SG4 Isocitrato vía oxalosuccinato | `bm00286`, `bm00285` | Isocitrato → oxalosuccinato → 2-oxoglutarato |
| SG5 D-malato | `bm01169` | Descarboxilación oxidativa de D-malato |

- **[O] Especies:** 30 metabolitos. 4 tienen paridad impar (`F6P`, `C16737`, `ATP`, `ADP`), y 2 contienen R (`C04261`, `C00615`).

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+2, carga 0 | `bm00258` |
| H−2, carga 0 | `bm00268`, `bm00296`, `bm00285` |
| H−2, carga +1 | `bm00260` |
| H+1, carga −1 | `bm01243` |
| H−2, carga −2 | `bm01141` |
| H−1, carga 0 | `bm00411` |
| H+1, carga +1 | `bm01166` |
| H+3, carga +1 | `bm00286` |
| H−1, carga −1 | `bm01169` |
| C−12 H−20 O−10, carga 0 | `bm01148` |

- **[O]** 11 reacciones son completamente evaluables. `bm01141` lo es solo en parte, porque contiene especies con R.
- **[O]** No faltan fórmulas ni cargas.

## 4. Patrones y relaciones

- **[A] `C01172`:** tiene 2 H más que `G6P` con la misma carga (−2), y la misma fórmula y carga que `MNT1P` (manitol 1-fosfato). Restarle 2 H cierra `bm00258`, `bm00260` y `bm00296` sin abrir reacciones balanceadas. Solo aparece en estas 4 reacciones.
- **[A] Descomposición frente a gemelas** (vectores tomados del SBML):
  - **`bm01243` frente a `bm00270`** (ATP + GLC → H + ADP + G6P, balanceada): difiere en `C01172` por `G6P` (+2 H) y en el H⁺ producto ausente (−1 H, −1 de carga). Suma H+1, carga −1, el vector observado.
  - **`bm00260` frente a `bm00259`** (G6P ⇌ F6P, desbalanceada solo en carga, +1): difiere solo en `C01172` (H−2). La carga +1 procede de `F6P` (−1, paridad impar).
  - **`bm00268` frente a `bm00352`** (con TRE6P, balanceada): `C04534` tiene 2 H más que `TRE6P` con la misma carga.
  - **`bm01169` frente a `bm00370`** (L-malato, MAL, sin H⁺, balanceada): difiere en `C00497` (D-malato en forma ácida, C4H6O5, 0) y en un H⁺ producto. Ambas diferencias suman H−1, carga −1.
- **[A] Ejercicio de protonación:**
  - Desprotonar `C04261` (fosfohistidina proteica, con R) dos veces cerraría `bm01141`.
  - Desprotonar `C04349` cerraría `bm01166`.

  En ninguno de los dos casos se abren reacciones balanceadas.
- **[O] `bm00411`:** es una isomerización, pero su sustrato `C16737` (C6H10O6, −1, paridad impar) tiene 1 H más que su producto `DEKEGLU` (C6H9O6, −1).
- **[A] `bm01148`:** `DEX[c]` tiene la fórmula de 4 glucosas (C24H40O20), pero la ecuación libera 2 GLC con 2 H2O. El vector es −0,5 veces esa fórmula.
- **[A] SG4:** `C05379` (oxalosuccinato, C6H6O7, −2) tiene 3 H más y una carga menos negativa que isocitrato (C6H5O7, −3) menos 2 H. La pareja `bm00286` → `bm00285`, permitida por el modelo, suma H+1, carga +1, y no tiene equivalente agregado en el modelo. Las gemelas de fórmula de `bm00286` (`bm00435`, `bm00439`) son isómeros sin relación y no se usan.
- **[A] Recorridos:** la suma automática de `pathway_sums.tsv` reúne 5 reacciones de SG1 y SG2 que comparten `C01172` y `G6P`, pero usa un sentido no permitido. No se interpreta como recorrido funcional.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloque Acil-CoA y ACP:** la relación entre `C04256` y `NAGA1P` (anómero y protonación) se usa aquí solo como hipótesis de trabajo para `C01172` frente a `G6P` y para `C00497` frente a `MAL`.
- **G2:** `PYR[c]` coincide con la forma aniónica de ChEBI. Aparece también en la gemela balanceada `bm00370`, así que no interviene en el residuo de `bm01169`.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm00258`, `bm00260`, `bm00296`, `bm01243` | **[H]** `C01172` tiene 2 H más que el resto de hexosas fosfato, con la carga del dianión |
| H2 | `bm00268` | **[H]** La celobiosa 6-fosfato está en la misma situación |
| H3 | `bm01141` | **[H]** El fosforilo de la proteína está en forma neutra y el azúcar fosfato es dianión |
| H4 | `bm01148` | **[H]** La estequiometría supone una dextrina de otra longitud que su fórmula |
| H5 | `bm00411`, `bm01166` | **[H]** `C16737` y `C04349` están en forma ácida frente a los aniones de la ruta |
| H6 | `bm00286`, `bm00285` | **[H]** El oxalosuccinato está en una forma distinta de la del isocitrato y el 2-oxoglutarato |
| H7 | `bm01169` | **[H]** El D-malato está en forma ácida, y la ecuación añade un H⁺ |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm00258` | Aísla la diferencia entre `C01172` y `G6P` |
| 1 | `bm00286` | Paso con oxalosuccinato |
| 2 | `bm00268` | Disacárido fosfato |
| 2 | `bm01141` | Fosfohistidina proteica |
| 2 | `bm01148` | Polímero |
| 2 | `bm00411` | Isomerización que no conserva la fórmula |
| 2 | `bm01169` | Descomposición exacta frente a una gemela |

No se seleccionan `bm00260`, `bm00296`, `bm01243`, `bm00285` ni `bm01166`. La pregunta Q01 cubre las tres primeras, la Q06 cubre `bm00285` y la Q05 cubre `bm01166`.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Fórmula y carga de β-D-glucosa 6-fosfato |
| Q06 | 1 | Forma del oxalosuccinato e isocitrato deshidrogenasa en dos pasos |
| Q02 | 2 | Celobiosa 6-fosfato |
| Q03 | 2 | Fosfohistidina del PTS |
| Q04 | 2 | Longitud de la dextrina |
| Q05 | 2 | 5-desoxiglucuronato y `C04349` |
| Q07 | 2 | D-malato y la reacción de EC 1.1.1.83 |

## 9. Limitaciones

- Las gemelas de fórmula pueden emparejar isómeros: solo se usan las que corresponden a la misma transformación.
- Las descomposiciones frente a gemelas son aritméticas. Dicen qué especies difieren, no cuál es la representación correcta.
- La suma automática del recorrido usa un sentido no permitido, y no se interpreta.
- Las especies con R y la dextrina tienen representaciones convencionales.

## 10. Conclusiones de la caracterización interna

1. El patrón principal de G7 es `C01172`, que tiene 2 H más que `G6P` y explica aritméticamente el residuo de masa de las 4 reacciones de SG1.
2. Varias reacciones tienen una gemela balanceada que aísla las especies que difieren (`bm01243`, `bm00268`, `bm01169`).
3. En G7 se repiten especies en forma ácida o neutra junto a aniones (`C00497`, `C04349`, `C16737`, `C04261`), cada una en su reacción.
4. `bm01148` refleja una convención de longitud del polímero, y la pareja del oxalosuccinato deja un protón sin compensar.
