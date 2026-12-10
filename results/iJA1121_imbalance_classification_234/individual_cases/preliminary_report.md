# G11. Casos individuales y vías pequeñas: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores y las hipótesis registradas en Patrones (§5 y §6).
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 20 reacciones de G11, que no comparten una relación bioquímica común. Se agrupan en subgrupos de trabajo solo para ordenar el análisis; cada reacción se trata por separado.

## 2. Inventario

**[O]** Las 20 reacciones son citosólicas y coinciden con la asignación aprobada. Por `primary_group`: 9 `solo_H_igual_carga`, 3 `solo_H_carga_0`, 1 `solo_H_otra_relacion`, 3 `otros_elementos_uno`, 2 `otros_elementos_multiple` y 2 `otros_elementos_composicion`. 17 tienen GPR; `bm01145`, `bm01406` y `bm01662` no.

| Subgrupo | Reacciones |
|---|---|
| SG1 Fosfonatos | `bm01248`, `bm01140`, `bm01147` |
| SG2 Monooxigenasas con flavoproteína genérica | `bm01178`, `bm01179`, `bm01180` |
| SG3 Selenio | `bm01144`, `bm01145` |
| SG4 Ecuaciones incoherentes o de composición | `bm00458`, `bm00656`, `bm01205`, `bm01406` |
| SG5 Especies KEGG neutras en reacciones aisladas | `bm00639`, `bm01156`, `bm01662`, `bm01200`, `bm01163`, `bm01226` |
| SG6 Formiato | `bm01154`, `bm01174` |

- **[O] Genes:** el GPR de `bm01200` (coproporfirinógeno III oxidasa) es *hemG*, anotado como protoporfirinógeno oxidasa, y el de `bm01226`, una 3-mercaptopiruvato sulfurtransferasa. Se registran como observaciones de anotación.
- **[O] Especies:** 90 metabolitos. 5 tienen paridad impar (`PEP`, `C00177`, `ATP`, `ADP`, `PPI`), y 10 no son evaluables, por contener R, X o Se.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H−1, carga −1 | `bm01156`, `bm01662`, `bm01154`, `bm01174` |
| H+1, carga +1 | `bm01140`, `bm01163` |
| H−2, carga −2 | `bm01147`, `bm01144` |
| H+4, carga +4 | `bm01200` |
| H+3, carga +2 | `bm01248` |
| H+1, carga 0 | `bm01145`, `bm01226` |
| H−1, carga 0 | `bm00639` |
| P+1, carga 0 | `bm01178`, `bm01179` |
| C+1 H+2 P+1, carga 0 | `bm01180` |
| O+3, carga 0 | `bm00458` |
| H−2 N+2 P+1, carga −3 | `bm00656` |
| C+20 H+27 N+5 O+15 P+2 R+2 X−1, carga −1 | `bm01205` |
| Composición (C−19,95 H−27,90 O−0,99) | `bm01406` |

- **[O]** 15 reacciones son completamente evaluables. `bm01178`, `bm01179`, `bm01180`, `bm01144` y `bm01205` lo son solo en parte.
- **[O]** No faltan fórmulas ni cargas.

## 4. Patrones y relaciones

- **[A] Especies KEGG neutras:** en 9 reacciones (`bm01248`, `bm01140`, `bm01147`, `bm01144`, `bm00639`, `bm01156`, `bm01662`, `bm01200`, `bm01163`), la especie con identificador KEGG tiene carga 0 junto a especies iónicas.
  - En las de ΔH = Δcarga, cambiar solo esa especie en el número de protones del residuo cierra la reacción. Solo abriría una reacción balanceada en tres casos (`C03167`, `C00296` y `C05770`, 1 cada una).
  - `bm01248` combina un fosfonopiruvato neutro con `PEP` (C3H2O6P, −2, paridad impar).
  - `bm00639`, frente a `bm00638` (balanceada en masa, carga +1), difiere en `C20247` menos CO2 frente a `THZP` y en un H[c] reactivo. La suma reproduce el vector.
- **[O] Formiato:** `bm01154` y `bm01174` producen formiato aniónico junto a especies neutras. Sumar 1 H al formiato abriría 10 reacciones balanceadas. En `bm01154`, desprotonar `C05648` también la cerraría sin abrir otras.
- **[O] Flavoproteína genérica:** `C03161` (oxidada) tiene la fórmula PR y `C03024` (reducida) H2R. Difieren en un P, lo que coincide con el P+1 de las tres monooxigenasas.
- **[A] Nitrogenasa (`bm00458`):** el vector es O+3 con H balanceado. Añadir las 3 moléculas de agua que faltarían para hidrolizar 4 ATP deja H−6.
- **[O] Composición (`bm01406`):** `cpd16488` (contenido lipídico genérico, C20H28O) se transforma en 26 lípidos con coeficientes del orden de 1e-5. El residuo es casi la fórmula de `cpd16488`.
- **[A] Recorridos:** `bm01140` → `bm01147` se conectan por `C03167` y suman H−1, carga −1. La suma automática con `bm01163` solo comparte `PYR` y `ACAL`, y no es una ruta. Las parejas por `N2` (`bm00656`, `bm00458`) y por `C05172` (`bm01145`, `bm01144`) se registran, pero tampoco se interpretan como recorridos.
- **[O] Gemelas descartadas:** la gemela de fórmula de `bm01248` (`bm00271`, triosa fosfato isomerasa) es un isómero sin relación.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Patrones (§5 y §6):** registró hipótesis para `bm01178`–`bm01180`, `bm00458`, `bm00656`, `bm01205` y `bm01406`, y un posible desfase de filas en `bm01406`–`bm01408`. Aquí se conservan como hipótesis sin contrastar. La de `bm00458` (agua insuficiente) no basta por sí sola para cerrar la reacción.
- **No evaluables de la clasificación:** `bm01405` y `bm01407` son reacciones de composición sin fórmula. `bm01406` es del mismo tipo, pero sí es evaluable.
- **G6:** `bm01175` también produce formiato aniónico junto a especies neutras. La observación no se transfiere.
- **G4:** `H2SO3` es aquí un producto esperado de la reacción y no se relaciona con las cardiolipina sintasas.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm01248`, `bm01140`, `bm01147`, `bm01144`, `bm00639`, `bm01156`, `bm01662`, `bm01200`, `bm01163` | **[H]** Las especies KEGG están en forma neutra, combinadas con las formas iónicas del modelo |
| H2 | `bm01154`, `bm01174` | **[H]** Falta un H⁺ producto que compense el formiato aniónico. En `bm01154` compite con H1 |
| H3 | `bm01178`, `bm01179`, `bm01180` | **[H]** La fórmula de `C03161` contiene un P que no corresponde a la diferencia entre las formas oxidada y reducida |
| H4 | `bm01205` | **[H]** El tRNA está representado con dos convenciones |
| H5 | `bm01226` | **[H]** El cianuro (CN, carga 0, paridad impar) y el tiocianato están en formas incoherentes con su nombre o con el resto de la ecuación |
| H6 | `bm01406` | **[H]** Los coeficientes de composición no están escalados para conservar los elementos |

**Sin hipótesis interna:**
- `bm00458`: la hipótesis del agua no basta, y no hay otra explicación interna.
- `bm00656`: sus productos (2 E4P y 2 N2) no son coherentes con la reacción.
- `bm01145`: tiene especies con Se no evaluables, y la desprotonación que explicaría `bm01144` no la cierra.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm01140` | H1 en la ruta de fosfonatos |
| 1 | `bm01200` | Caso de 4 protones en H1 |
| 1 | `bm01178` | H3, que afecta a 3 reacciones |
| 2 | `bm01154` | H2 |
| 2 | `bm01226` | H5 |
| 2 | `bm01205` | H4 |
| 2 | `bm01406` | H6 |
| 2 | `bm00458` | Sin hipótesis suficiente |
| 2 | `bm00656` | Sin hipótesis |

No se seleccionan `bm01248`, `bm01147`, `bm01144`, `bm00639`, `bm01156`, `bm01662`, `bm01163`, `bm01179`, `bm01180`, `bm01174` ni `bm01145`. Las preguntas Q01 a Q03 cubren a las diez primeras. `bm01145` no tiene una hipótesis que permita formular una pregunta discriminante.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Carga de 9 especies KEGG; una consulta por especie |
| Q02 | 1 | Fórmulas de la flavoproteína oxidada y reducida |
| Q03 | 2 | H⁺ en la arilformamidasa y la acirreductona dioxigenasa |
| Q04 | 2 | Cianuro y tiocianato |
| Q05 | 2 | Representación de los aminoacil-tRNA |
| Q06 | 2 | Construcción de las reacciones de composición |
| Q07 | 2 | Estequiometría curada de la nitrogenasa |
| Q08 | 2 | Reacción curada de BluB |

## 9. Limitaciones

- G11 no tiene unidad bioquímica: los subgrupos ordenan el trabajo, pero no implican una causa común.
- Los ejercicios de protonación y las descomposiciones son aritméticos.
- Las especies con R, X o Se no son evaluables por paridad.
- Las sumas automáticas por metabolitos compartidos (`PYR`, `ACAL`, `N2`) no son rutas.
- Las hipótesis de Patrones se usan como antecedentes, sin contrastar.

## 10. Conclusiones de la caracterización interna

1. Casi la mitad de G11 (9 de 20) repite el patrón de especies KEGG neutras junto a especies iónicas.
2. Las tres monooxigenasas comparten un P+1 que coincide con la fórmula de la flavoproteína oxidada.
3. Cuatro reacciones (`bm00458`, `bm00656`, `bm01205`, `bm01406`) tienen ecuaciones incoherentes o son seudorreacciones de composición.
4. `bm00458`, `bm00656` y `bm01145` quedan caracterizadas, pero sin hipótesis interna.
