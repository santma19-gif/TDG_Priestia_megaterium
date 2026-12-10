# G2. Complejos de 2-oxoácido deshidrogenasa: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna (pasos 1 a 4). Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv` y GFF de DSM 319. Los resultados de bloques anteriores se usan solo como antecedentes.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia a partir de los datos internos; **[H]** hipótesis bioquímica sin contrastar.

Los resultados de G1 no se consideran transferibles a este grupo.

## 1. Universo

**[O]** Las 13 reacciones están entre las 124 pendientes y coinciden con la clasificación de las 234. Todas son de §2 (Protonación) en Patrones: 12 en `solo_H_otra_relacion` y 1 (`bm00287`) en `solo_H_carga_0`. Son citosólicas: 4 reversibles y 9 irreversibles.

| Subgrupo | n | Reacciones | Paso |
|---|---:|---|---|
| SG1 Descarboxilación E1 | 6 | `bm01186` (piruvato), `bm00288` (2-oxoglutarato), `bm01190`, `bm01192`, `bm01194`, `bm01196` (cadena ramificada) | 2-oxoácido + ThDP → CO2 + hidroxialquil-ThDP |
| SG2 Transferencia reductora E1 | 6 | `bm01187`, `bm00287`, `bm01191`, `bm01193`, `bm01195`, `bm01197` | Hidroxialquil-ThDP + lipoil-lisina → ThDP + S-acil-dihidrolipoil-lisina |
| SG3 Reacción agregada | 1 | `bm01188` (2-oxoadipato) | 2-oxoadipato + CoA + NAD → glutaril-CoA + CO2 + NADH + H |

**[O]** Cada reacción de SG1 forma pareja con una de SG2 a través del aducto con ThDP. Hay seis complejos o sustratos: piruvato, 2-oxoglutarato, 2-oxobutanoato, valina, isoleucina y leucina (los cuatro últimos, por la cadena ramificada).

## 2. Patrones de desbalance

| Vector | n | Reacciones |
|---|---:|---|
| H+4, carga +3 | 6 | Cinco descarboxilaciones con oxoácido monoaniónico y `bm01188` |
| H+5, carga +2 | 1 | `bm00288` (2-oxoglutarato, dianiónico) |
| H−3, carga −2 | 5 | Transferencias con oxoácido monoaniónico |
| H−3, carga 0 | 1 | `bm00287` (2-oxoglutarato) |

**Aductos.** **[A]** El vector de cada descarboxilación es el exceso del aducto respecto a ThDP + oxoácido − CO2. **[O]** Los seis aductos (`C05125`, `C05381`, `C21017`, `C15978`, `C15976`, `C15974`) tienen paridad de electrones impar: su fórmula y su carga no corresponden a una misma especie. `THDP[c]` (C12H16N4O7P2S, −2) tiene paridad par. Las especies de lipoilo tienen R y no son evaluables.

**Parejas E1.** **[A]** En las 6 parejas, la suma de la descarboxilación y la transferencia deja exactamente el grado de desprotonación del oxoácido:
- H+1 y carga +1 para los monoaniones.
- H+2 y carga +2 para el 2-oxoglutarato.

Los productos acil-dihidrolipoilo coinciden con el lipoilo más el acilo, con los carboxilos en forma ácida (`intermediate_accounting.tsv`).

**Recorridos completos.** **[A]** E1 en dos pasos, más E2 hacia acil-CoA y E3 (`bm00290`), da en los 6 casos la reacción neta oxoácido + CoA + NAD → acil-CoA + CO2 + NADH + **H**, con **H+1 y carga +1** (`complex_paths.tsv`).
- Los E2 de piruvato y de cadena ramificada (`bm01207`–`bm01211`) están balanceados.
- El recorrido de 2-oxoglutarato usa `bm00289` en sentido inverso, que **el modelo no permite** (límite inferior 0). Se informa solo como cálculo.

**Comparadores internos.** **[O]** El modelo contiene reacciones agregadas **balanceadas** para piruvato (`bm01693`) y 2-oxoglutarato (`bm01688`), sin H⁺ entre los productos. **[A]** Cada recorrido por pasos equivale a la reacción agregada correspondiente más un H[c] producido. No hay reacción agregada para la cadena ramificada.

**`bm01188`.** **[O]** Es una reacción agregada del mismo tipo que `bm01688`, pero desbalanceada (H+4, carga +3). Usa `C00322` (2-oxoadipato, C6H8O5, carga 0) y `C00527` (glutaril-CoA, C26H42N7O19P3S, carga 0). Su GPR es `odhA` y su nombre, «oxoglutarate dehydrogenase».

**GPR.** **[O]** `bm01186` y `bm01190` tienen GPR con AND entre las subunidades α y β de E1; sus parejas (`bm01187`, `bm01191`) y el resto de la cadena ramificada usan OR. La agregada `bm01693` usa AND para las dos subunidades. Las reacciones de 2-oxoglutarato y `bm01188` tienen `odhA` como único gen.

## 3. Relaciones con análisis anteriores (antecedentes, no explicaciones)

- **Bloque Acil-CoA y ACP, S4:**
  - `bm00289` (succinil-CoA → `C16254`) y `bm01215` (glutaril-CoA → `C06157`) fueron investigadas allí, con explicación respaldada y probable respectivamente.
  - Allí se observó que `C16254` tiene la fórmula de KEGG con el carboxilo en forma ácida y que `C00527` está en forma neutra. Ambas especies aparecen en G2.
  - El escenario aritmético E1 de ese bloque, que homogeneizaba el resto CoA, cerraba `bm01188`. Es un cálculo, no una explicación.
- **G1:** no comparte reacciones ni especies con G2. Las conclusiones de G1 no se aplican aquí.
- **Siete críticas:** no comparten especies con G2.

## 4. Hipótesis preliminares

| Hipótesis | Reacciones | Fundamento interno | Limitación |
|---|---|---|---|
| **H1** La representación en dos pasos de E1 omite el protón que consume el oxoácido aniónico | SG1, SG2 | Residuo de la pareja igual a la desprotonación (6 de 6); el recorrido equivale a la agregada balanceada más un H | No dice en qué paso debería estar el H⁺ ni si la carga de los aductos es la correcta |
| **H2** Los aductos con ThDP tienen fórmula y carga de convenciones distintas | SG1, SG2 | Paridad impar en los 6 | Sin referencia externa todavía |
| **H3** La representación por pasos duplica a la agregada | Piruvato y 2-oxoglutarato | Ambas coexisten en el modelo | Puede ser una decisión de modelado sin efecto sobre la función |
| **H4** El desbalance de `bm01188` está ligado a la forma de glutaril-CoA | `bm01188` | Antecedente del bloque Acil-CoA y ACP; análoga a `bm01688` | Falta la forma de referencia del 2-oxoadipato |
| **H5** La lógica GPR de E1 es inconsistente entre pasos | `bm01186`/`bm01187`, `bm01190`/`bm01191` | AND en un paso y OR en su pareja | Es una anotación; no afecta al balance |

Ninguna hipótesis está contrastada.

## 5. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---:|---|---|
| 1 | `bm01186` | Descarboxilación tipo (piruvato); comparador `bm01693` |
| 1 | `bm01187` | Transferencia tipo (piruvato); GPR distinto de su pareja |
| 1 | `bm00288` | 2-oxoglutarato, vector propio (H+5, carga +2) |
| 1 | `bm00287` | 2-oxoglutarato, vector propio; producto `C16254` ya visto en S4 |
| 1 | `bm01188` | Reacción agregada con glutaril-CoA |
| 2 | `bm01190` | 2-oxobutanoato; único de cadena ramificada con AND |
| 2 | `bm01197` | Cadena ramificada (leucina) con OR |

## 6. Limitaciones

- La pertenencia a cada complejo se infirió por el aducto compartido y por el oxoácido.
- El recorrido de 2-oxoglutarato usa una reacción en un sentido que el modelo no permite.
- La paridad de electrones no es evaluable en especies con R.
- `related_reactions.tsv` incluye todas las reacciones que comparten especies con G2, aunque no formen parte de los complejos.

## 7. Preguntas para la fase externa

Q01–Q08 en `tables/open_questions.tsv`. Prioridad alta:
- **Q01:** formas de ThDP y de los aductos.
- **Q02:** H⁺ en los pasos de E1.
- **Q03:** reacciones KEGG equivalentes.

## 8. Archivos

| Archivo | Contenido |
|---|---|
| `tables/reaction_table_13.tsv` | Caracterización individual |
| `tables/metabolites.tsv` | Especies, paridad y anotación KEGG del SBML |
| `tables/intermediate_accounting.tsv` | Aductos, parejas E1 y desprotonación |
| `tables/complex_paths.tsv` | Recorridos completos E1-E2-E3 |
| `tables/lumped_reactions.tsv` | Reacciones agregadas comparables |
| `tables/related_reactions.tsv` | Reacciones que comparten especies |
| `tables/gene_annotation_context.tsv` | Genes del GFF |
| `tables/subgroups.tsv`, `tables/representative_reactions.tsv`, `tables/open_questions.tsv` | Selección para la fase externa |
| `tables/characterization_log.txt` | Comando, versiones, hashes de entrada y resumen |
| `run_log.txt`, `manifest_sha256.tsv`, `verification_log.txt` | Reproducción, hashes y comprobaciones |
| `code/` | Scripts de caracterización, selección y verificación |
