# G3. Activación de ácidos y acil-CoA fuera de las firmas: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa del modelo; **[A]** cálculo aritmético; **[I]** inferencia a partir de los datos internos; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md` (masa y carga por separado, paridad, cancelaciones). No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 11 reacciones de G3 para preparar una posible investigación externa. No se corrige el modelo ni se explican las reacciones una a una si los datos internos no lo permiten.

## 2. Inventario

**[O]** Las 11 reacciones son citosólicas y coinciden con la asignación aprobada (`../internal_G3_G11/group_assignment.tsv`). Por `primary_group`: 4 `solo_H_carga_0`, 2 `solo_H_igual_carga`, 2 `solo_H_otra_relacion` y 3 `otros_elementos_multiple`.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Activación en dos pasos vía acil-adenilato | `bm00392` → `bm00391` (acetato); `bm00394` → `bm00393` (propionato) | Ácido + ATP → acil-adenilato + PPI; acil-adenilato + CoA → acil-CoA + AMP |
| SG2 Ligasas de un paso | `bm01618` (palmitato), `bm01249` (lipoato-proteína), `bm01251` (biotinil-AMP) | ATP → AMP + PPI |
| SG3 Especie incoherente con la ecuación | `bm00223`, `bm01635` | Hidratación de propenoil-CoA; reducción de trans-oct-2-enoil-CoA |
| SG4 Oxidación de 2-metilbutanoil-CoA | `bm01648`, `bm01647` | Deshidrogenación y reoxidación con O2 |

- **[O] Límites:** `bm00391` y `bm00392` tienen límites 0 y 0, es decir, están bloqueadas. `bm00223` y `bm01648` son reversibles; las demás, irreversibles.
- **[O] GPR:** 9 de 11 tienen GPR; `bm01647` y `bm01648` no.
- **[O] Anotaciones:** el nombre de `bm01618` corresponde a una glicolaldehído deshidrogenasa, aunque la ecuación es la de una acil-CoA ligasa, y su GPR incluye `BMD_4716` (*etfA*, flavoproteína de transferencia de electrones). Es una cuestión de anotación, separada del balance.
- **[O] Especies:** 29 metabolitos, 10 de ellos con paridad de electrones impar (`COA`, `ACCOA`, `PROPCOA`, `PMTCOA`, `PRPECO`, `HPCOA`, `MCRCOA`, `C05921`, `ATP`, `PPI`) y 2 con R (`C16237`, `C16240`).

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+2, carga 0 | `bm00392`, `bm00394` |
| H−2, carga 0 | `bm00391`, `bm00393` |
| H−2, carga −2 | `bm01618` |
| H−1, carga −1 | `bm01249` |
| H+2, carga −1 | `bm01251` |
| H−6, carga −3 | `bm01648` |
| C−19 H−27 N−6 O−15 P−3 S−1, carga 0 | `bm00223` |
| C−20 H−29 N−6 O−14 P−3 S−1, carga +4 | `bm01635` |
| C+2 H−22 N+4 O−4 P−2 S−2, carga −4 | `bm01647` |

- **[O]** 10 reacciones son completamente evaluables; `bm01249` lo es solo en parte, porque contiene especies con R.
- **[O]** No faltan fórmulas ni cargas.
- **[A]** Hay 9 vectores distintos, y solo dos se repiten (los dos pasos de SG1).

## 4. Patrones y relaciones

- **[A] SG1:** la suma de cada pareja está balanceada (`internal_relations.tsv`). La pareja del acetato equivale a `bm00279`, una reacción agregada balanceada, pero el modelo no permite esa pareja en ningún sentido, por los límites 0 y 0. La del propionato no tiene equivalente agregado.
- **[A] SG1, ejercicio de H:** restar 2 H a `C05993` o a `C05983` cierra los dos pasos de su pareja y no abre ninguna reacción balanceada (`h_offset_candidates`).
- **[A] SG2, ejercicio de protonación:** en `bm01618` y `bm01249`, ΔH = Δcarga.
  - Desprotonar `C16241` (lipoato, en forma ácida) cerraría `bm01249` sin abrir reacciones balanceadas.
  - En `bm01618` el palmitato (`C00249`, forma ácida) necesitaría perder 2 protones. La gemela `bm01626`, balanceada en masa pero con carga −1, usa el anión `cpd11440` y el acil-CoA `cpd11441` (H33). Frente a ella, `bm01618` difiere en el ácido (+1 H, +1 de carga) y en `PMTCOA` (H62, 1 H menos).
- **[O] SG3:**
  - `HPCOA[c]` tiene el nombre y la fórmula de L-glutamato 5-semialdehído (C5H9NO3) con carga −3. `GLUGSAL[c]` tiene la misma fórmula con carga 0. El vector de `bm00223` equivale a perder un resto de tipo CoA.
  - En `bm01635`, sustituir `AONA` por `C80COA` cierra la reacción, y la gemela tras la sustitución, `bm00490`, está balanceada.
- **[A] SG4:**
  - `bm01648` no tiene aceptor de electrones. La diferencia `C01033` − `MCRCOA` (H6, carga 3) es igual a 2 H de una deshidrogenación más el exceso de `C01033` frente a `COA` registrado en el bloque Acil-CoA y ACP (H+4, carga +3).
  - En `bm01647`, sustituir `C01033` por `FADH2` cierra la reacción.
  - La suma de `bm01648` en sentido inverso y `bm01647` sigue desbalanceada (C+2 H−10 N+4 O−4 P−2 S−2, carga +2).
- **[O] Duplicados de especie:** `MCRCOA[c]` y `MECRCO[c]` tienen la misma fórmula y carga.
- No hay recorridos de 3 o más reacciones ni comparadores con todos los metabolitos no frecuentes compartidos, por eso no se generaron `pathway_sums.tsv` ni `model_comparators.tsv`.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloque Acil-CoA y ACP, formas de CoA:** las especies de tipo `COA` tienen la misma paridad impar. En SG1, `COA` y el acil-CoA siguen la misma convención y no aportan exceso entre sí, así que el residuo se sitúa en el acil-adenilato. No se transfiere la clasificación del bloque.
- **Bloque Acil-CoA y ACP, Q10:** la sustitución `AONA` → `C80COA` también cerraba `bm01621`. Aquí afecta a otra reacción (deshidrogenasa), y en ambos casos es solo aritmética.
- **Bloque Acil-CoA y ACP, exceso de `C01033`:** permite descomponer el vector de `bm01648`, pero cuadrar no demuestra la causa.
- **Bloque ATP → AMP + PPI:** usó `bm01618` y `bm01249` como comparadores. Incluso con ATP −4 y PPI −3, su carga seguía en −1. Cambiar ATP o PPI abriría 162 y 34 reacciones balanceadas, así que la hipótesis de ese bloque no se transfiere.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm00391`–`bm00394` | **[H]** El acil-adenilato tiene 2 H más que la convención del resto, con la misma carga |
| H2 | `bm01618`, `bm01249` | **[H]** El ácido graso y el lipoato están en forma ácida, mientras el resto usa aniones |
| H3 | `bm00223` | **[H]** `HPCOA` lleva la fórmula y el nombre de otro compuesto |
| H4 | `bm01635` | **[H]** `AONA` ocupa el lugar de octanoil-CoA |
| H5 | `bm01648`, `bm01647` | **[H]** La oxidación del acil-CoA está partida en dos reacciones: una sin aceptor y otra con `C01033` donde la aritmética pide `FADH2` |

**Sin hipótesis interna:** `bm01251`. `C05921` (biotinil-5'-AMP) tiene paridad impar y solo aparece en esta reacción, y el vector H+2, carga −1 no corresponde a un cambio de protonación.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm00391` | H1; su pareja tiene un equivalente agregado balanceado |
| 1 | `bm01618` | H2; tiene una gemela balanceada en masa |
| 1 | `bm00223` | H3; colisión aparente de identificador |
| 1 | `bm01635` | H4; también resolvería la pregunta Q10 del bloque Acil-CoA y ACP |
| 1 | `bm01648` | H5 |
| 2 | `bm01249` | Variante de H2 con especies con R |
| 2 | `bm01647` | Variante de H5 |
| 2 | `bm01251` | Caso sin hipótesis |

No se seleccionan `bm00392`, `bm00393` ni `bm00394`: la pregunta Q01 las cubre a través de `bm00391`.

## 8. Preguntas abiertas

Detalle en `selection/open_questions.tsv`.

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Fórmula y carga de acetil-adenilato y propionil-adenilato |
| Q02 | 1 | Formas de palmitato y lipoato en las reacciones curadas |
| Q04 | 1 | Identidad de `HPCOA` |
| Q05 | 1 | `AONA` como identificador erróneo de octanoil-CoA |
| Q03 | 2 | Forma del biotinil-5'-AMP |
| Q06 | 2 | Arquitectura de la oxidación del 2-metilbutanoil-CoA |

## 9. Limitaciones

- Las sustituciones y los ejercicios de H y de protonación son aritméticos: indican qué cambio cerraría la ecuación, no que ese cambio sea correcto.
- Una diferencia de 2 H sin cambio de carga (H1) puede estar en la fórmula o en la carga; los datos internos no lo distinguen.
- La relación entre reacciones se basa en metabolitos compartidos, excluyendo una lista fija de metabolitos frecuentes (README común). No implica una relación enzimática.
- `bm01249` contiene especies con R, y su paridad no es evaluable.
- No se contrastó ninguna anotación KEGG.

## 10. Conclusiones de la caracterización interna

1. G3 no tiene un patrón común: reúne cuatro subgrupos con vectores distintos.
2. En la activación en dos pasos (SG1), el residuo se concentra en los acil-adenilatos, y cada pareja suma un balance exacto.
3. En `bm01618` y `bm01249`, los ácidos aparecen en forma ácida y los vectores tienen ΔH = Δcarga.
4. `bm00223` y `bm01635` contienen una especie cuyo nombre, fórmula o identificador no encaja con la ecuación. `bm01635` repite el patrón de `AONA` del bloque Acil-CoA y ACP.
5. La oxidación del 2-metilbutanoil-CoA (`bm01647`, `bm01648`) no tiene aceptor coherente, y la suma de sus dos reacciones no cierra.
6. `bm01251` queda caracterizada, pero sin hipótesis interna.
