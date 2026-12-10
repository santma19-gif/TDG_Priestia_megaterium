# Caracterización interna de G3 a G11: informe consolidado

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** los nueve informes `preliminary_report.md` y las tablas de `tables/` de esta carpeta (`consolidated_reactions.tsv`, `consolidated_questions.tsv`, `group_summary.tsv`).
- **Etiquetas:** **[O]** observación; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.

Este informe resume los nueve grupos para revisarlos en conjunto. Las hipótesis son internas y no se han contrastado. Ninguna reacción se ha corregido ni clasificado.

## A. Cobertura

| Grupo | Reacciones | Subgrupos | Hipótesis | Sin hipótesis | Representativas (P1/P2) | Preguntas (P1/P2) | Evaluables en parte | Verificación |
|---|---:|---:|---:|---:|---|---|---:|---|
| G3 | 11 | 4 | 5 | 1 | 5/3 | 4/2 | 1 | Sin fallos |
| G4 | 11 | 3 | 3 | 0 | 2/1 | 2/1 | 2 | Sin fallos |
| G5 | 11 | 4 | 6 | 1 | 4/2 | 3/3 | 4 | Sin fallos |
| G6 | 8 | 3 | 3 | 0 | 2/2 | 2/2 | 0 | Sin fallos |
| G7 | 12 | 5 | 7 | 0 | 2/5 | 2/5 | 1 | Sin fallos |
| G8 | 10 | 4 | 3 | 0 | 3/2 | 2/1 | 0 | Sin fallos |
| G9 | 5 | 3 | 3 | 0 | 2/1 | 2/1 | 0 | Sin fallos |
| G10 | 3 | 2 | 2 | 0 | 2/0 | 1/1 | 0 | Sin fallos |
| G11 | 20 | 6 | 6 | 3 | 3/6 | 2/6 | 5 | Sin fallos |
| **Total** | **91** | 34 | 38 | 5 | 25/22 | 20/22 | 13 | |

- **[O]** Se procesaron los 9 grupos y se caracterizaron las 91 reacciones esperadas.
- **[O]** Ninguna reacción es completamente no evaluable. 13 lo son solo en parte, porque contienen especies con R o X, y la paridad de las especies con Mo o Se tampoco es evaluable.
- **[O]** No hay identificadores repetidos, no falta ninguna de las 91 reacciones y no hay reacciones ajenas (`verification_log.txt`).
- **[O]** Cada reacción tiene al menos una hipótesis interna o figura como caracterizada sin hipótesis.

## B. Comparación entre grupos

**Tipos de desbalance** (`consolidated_reactions.tsv`):

| Relación entre H y carga | Reacciones |
|---|---:|
| ΔH = Δcarga (diferencia de protones) | 34 |
| Solo H, con carga 0 | 25 |
| Solo H, otra relación | 12 |
| Otros elementos | 20 |

Los vectores más repetidos son H−1/carga −1 (13), H+1/carga +1 (9), H−2/carga −2 (8) y C−3 H−7 S+1/carga −1 (8, todas en G4). **Compartir un vector no implica compartir causa.** La comparación siguiente solo reúne reacciones de grupos distintos cuando las une una misma representación química o una misma relación estructural.

**Patrones que aparecen en más de un grupo:**

1. **Especies KEGG con carga 0 junto a especies iónicas del modelo.** En cada reacción, la especie con identificador KEGG está sin carga, aunque tenga carboxilos o fosfatos según su nombre. **[A]** En las reacciones con ΔH = Δcarga, cambiar solo esa especie en el número de protones del residuo cierra la reacción, y casi nunca abre reacciones balanceadas. En las demás (`bm01240`, `bm01248`, `bm00639` y las 3 de G10), la especie neutra explica parte del residuo. Reacciones afectadas:
   - G6: 7 (cofactor de molibdeno y queuosina).
   - G8: 6.
   - G9: 5.
   - G10: 3, solo en masa.
   - G11: 9.
   - G7: 4 (`bm01141`, `bm00411`, `bm01166`, `bm01169`).
   - G3: 2 (`bm01618`, `bm01249`).

   En total son 36 reacciones. **[H]** Las especies KEGG estarían en forma neutra, combinadas con las formas iónicas del modelo. En dos recorridos el residuo se compensa: el del cofactor de molibdeno (G6) y la pareja glutamina transaminasa–ω-amidasa (G8).
2. **Especies con 2 H más a la misma carga.** No es un cambio de protonación. Aparece en:
   - G3: los acil-adenilatos `C05993` y `C05983`, 4 reacciones.
   - G7: la β-D-glucosa 6-fosfato `C01172`, 4 reacciones, y la celobiosa 6-fosfato `C04534`, 1.
   - G8: HTPA (`C20258`), 3 reacciones.

   **[A]** En todos los casos, restar 2 H a esa especie cierra sus reacciones sin abrir ninguna balanceada.
3. **Especies o identificadores incoherentes con la ecuación:**
   - G3: `HPCOA` con la fórmula de glutamato semialdehído; `AONA` en `bm01635`; `C01033` donde la aritmética pide `FADH2`.
   - G4: `H2SO3` en lugar de glicerol, en 8 reacciones.
   - G5: `ALA[c]` como producto de `bm01553`.
   - G11: `bm00656`.

   El de `AONA` repite el patrón de `bm01621` del bloque Acil-CoA y ACP.
4. **Versiones duplicadas o rutas paralelas balanceadas:**
   - G4: 8 gemelas con glicerol.
   - G5: `bm00362` para `bm01550`.
   - G7: `bm00270`, `bm00352` y `bm00370`.
   - G8: la ruta del diaminopimelato por DHDP.
   - G3: `bm00279` como agregada del acetato y `bm00490` tras la sustitución de `AONA`.

   **[A]** Estas gemelas permiten descomponer el residuo especie por especie.
5. **Especies con paridad impar ya vistas en bloques anteriores:**
   - Familia de `COA` en G3.
   - `GL3P` en G4.
   - `C04256` y `UDP` en G5.
   - `ATP`, `ADP`, `PPI`, `CTP` y `GTP` en G3, G5, G6, G8, G9, G10 y G11.

   En la mayoría de los casos el residuo se reproduce sin cambiar esas especies, y protonarlas abriría decenas o cientos de reacciones balanceadas.
6. **Formiato aniónico junto a especies neutras (H−1, carga −1):** `bm01175` (G6), `bm01154` y `bm01174` (G11). **[H]** Falta un H⁺ producto.
7. **Polímeros, especies genéricas y seudorreacciones:**
   - G5: teicoicos y peptidoglicano.
   - G7: dextrina.
   - G11: flavoproteína con P en su fórmula, tRNA con dos convenciones y composición de lípidos (`bm01406`).

   Su representación es convencional y difícil de contrastar.

**Anotaciones incoherentes (separadas del balance):**
- `bm01618`: nombre de glicolaldehído deshidrogenasa y gen *etfA*.
- `bm00604`: nombre, EC y GPR de diacilglicerol quinasa.
- `bm01557` y `bm01558`: nombres intercambiados.
- `bm01553`: GPR *rocG*.
- `bm01629`: nombre de acil-ACP transferasa y gen *menH*.
- `bm01406`: nombre de otra enzima.
- `bm00391` y `bm00392`: límites 0 y 0.

## C. Hipótesis y preguntas externas

**Hipótesis principales** (por número de reacciones):
- Especies KEGG neutras (patrón 1): 36 reacciones.
- Sulfito por glicerol en las cardiolipina sintasas (G4 H1): 8.
- 2 H de más a la misma carga (patrón 2): 12.
- Dos representaciones del undecaprenil fosfato (G5 H1): 5.

**Preguntas que una consulta puede resolver para varias reacciones:**

| Pregunta | Reacciones | Tipo |
|---|---:|---|
| G11 Q01: carga de 9 especies KEGG | 9 | Una consulta por especie en ChEBI |
| G4 Q01: producto de la cardiolipina sintasa | 8 | Una reacción curada |
| G8 Q02: carga de 5 especies KEGG | 6 | Una consulta por especie |
| G5 Q01: undecaprenil fosfato | 5 | Una especie |
| G3 Q01, G6 Q01, G7 Q01 | 4 cada una | Especie o familia de especies |
| G8 Q01, G10 Q01, G11 Q02 | 3 cada una | Especie o ruta |

**Preguntas que requieren estudiar varias reacciones:** G6 Q01 (todo el recorrido del cofactor de molibdeno), G8 Q01 (las dos rutas del diaminopimelato), G5 Q02 (polímeros) y G4 Q02. Esta última comparte la especie `CDPGL` con las reacciones de LTA del bloque CDP.

**Casos sin hipótesis interna:**
- `bm01251` (G3): biotinil-AMP con paridad impar.
- `bm01223` (G5): tres explicaciones posibles sin forma de elegir entre ellas.
- `bm00458`, `bm00656` y `bm01145` (G11): ecuaciones incoherentes o especies de Se no evaluables.

## D. Dependencias y limitaciones

**Dependencias con antecedentes,** usados como observaciones y sin transferir sus explicaciones:

| Grupo | Antecedente | Relación |
|---|---|---|
| G3 | Acil-CoA y ACP | Formas de la familia de `COA`; `AONA` (pregunta Q10); exceso de `C01033` |
| G4 | Acil-CoA y ACP, CDP | `GL3P`; `bm01551` y `CDPGL` (reacciones de LTA) |
| G5 | UDP, CDP, Acil-CoA y ACP | `UDP`, `C05897`, `C04881`, `C04256`; hipótesis de LTA y WTA no presupuestas |
| G6 | Siete reacciones críticas | `bm01146` produce `DHP`, sustrato de `bm01175` |
| G9 | Evaluación MEMOTE | Pregunta abierta sobre `CAIR[c]`, que no se investiga aquí |
| G10 y otros | ATP, CDP | Carga de `PPI`, que sigue abierta |
| G11 | Patrones (§5 y §6), no evaluables | Hipótesis registradas; `bm01405` y `bm01407` |

**Solapamientos conceptuales entre grupos:**
- El patrón de especies KEGG neutras atraviesa siete grupos.
- El formiato une G6 y G11.
- El ácido graso genérico `C00162` aparece en G4 y G11.
- `H2SO3` es un producto esperado en G11 y un sustituto aparente del glicerol en G4.

**Datos que faltan:**
- Formas químicas de referencia, que no se consultaron.
- Paridad de las especies con R, X, Mo o Se.
- Modelos plantilla.

**Casos que necesitan revisión manual:**
- `bm01406` (composición).
- `bm00458` y `bm00656`.
- Las reacciones poliméricas de G5 (`bm01565`, `bm01566`, `bm01567`, `bm01570`).
- `bm01148`.
- Cuál de las dos versiones de cada cardiolipina sintasa usan las simulaciones.
- Los nombres intercambiados de `bm01557` y `bm01558`.
- Los límites 0 y 0 de `bm00391` y `bm00392`.

**Limitaciones del procedimiento:**
- Las sumas automáticas de recorridos pueden combinar ramas paralelas, y cada informe indica cuáles se interpretan.
- Las gemelas de fórmula pueden emparejar isómeros sin relación (`bm00435`, `bm00439`, `bm00234`, `bm00271`), que se descartaron.
- Los ejercicios de H y de protonación son aritméticos.

## E. Priorización propuesta para la fase externa

Es una propuesta para revisión. No se ha iniciado ninguna consulta.

1. **Consulta transversal de cargas en ChEBI (patrón 1).** Comprende 12 preguntas: G3 Q02, G6 Q01 y Q03, G7 Q03, Q05 y Q07, G8 Q02, G9 Q01 a Q03, G10 Q01 y G11 Q01. Abarcan unas 35 reacciones de siete grupos con una consulta por especie. La evidencia es muy accesible, y es la que más reacciones puede resolver.
2. **Preguntas que resuelven un grupo entero o casi entero:**
   - G4 Q01 (8 reacciones, una reacción curada).
   - G7 Q01 (4).
   - G3 Q01 (4).
   - G8 Q01 (3).
   - G11 Q02 (3).
3. **Identidad de especies:**
   - G3 Q04 (`HPCOA`).
   - G3 Q05 (`AONA`, que resolvería también la pregunta Q10 del bloque Acil-CoA y ACP).
   - G5 Q06 (producto de `bm01553`).
   - G10 Q02 (`bm01629`).
4. **Preguntas con dependencias de otros bloques:**
   - G4 Q02 (`CDPGL`, ligada a las reacciones de LTA del bloque CDP).
   - G5 Q01 (undecaprenil fosfato).
   - G5 Q03 (`UDP`).
   - G5 Q04 (`C04256`).

   Conviene abordarlas con los antecedentes a la vista, sin reabrir esos bloques.
5. **Representaciones convencionales y casos sin hipótesis.** Su evidencia es menos accesible, y puede no existir una referencia curada:
   - G5 Q02, G7 Q04, G11 Q05 y Q06.
   - G11 Q07 y Q08.
   - G3 Q03 y Q06, G6 Q02 y Q04, G8 Q03, G9 Q02, G11 Q03 y Q04.

Antes de la fase externa queda pendiente decidir si la consulta transversal se hace como una tarea propia o dentro de cada grupo. Esa organización cambia el número de investigaciones, no su contenido.
