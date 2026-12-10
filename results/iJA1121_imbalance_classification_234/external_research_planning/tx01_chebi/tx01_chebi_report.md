# TX01: informe de la sesión ChEBI

- **Fecha:** 2026-11-13.
- **Alcance:** 12 preguntas y 35 especies de TX01; solo ChEBI y los registros KEGG de la anotación del modelo.
- **Etiquetas:** **[O]** observado en un registro; **[A]** comparación aritmética o estructural; **[I]** interpretación.
- Este informe no asigna niveles a las reacciones. Según la regla D1, que cada forma esté documentada no demuestra que su combinación represente la reacción.

## 1. Resultados generales

| Elemento | Resultado |
|---|---|
| Especies investigadas | 35 |
| Consultas | 163 (35 KEGG, 35 mol de KEGG, 82 registros ChEBI y 11 búsquedas), de las que 160 respondieron y 3 búsquedas no tuvieron resultados |
| Registros ChEBI usados | 82: 53 como candidatos y el resto como formas relacionadas |
| Estado D2 del mejor candidato por especie | 12 Documentada, 18 Inferida, 3 Provisional y 2 No establecida |
| Par fórmula-carga del SBML registrado en ChEBI | 28 de 35 especies |
| Especies con formas de distinta carga en ChEBI | 30 |
| Fórmula del SBML igual a la de KEGG | 35 de 35 |

**[A] Hallazgo principal.** En 28 de las 35 especies, el par fórmula-carga del SBML coincide con una entrada de ChEBI, y en todos esos casos es una forma con carga 0. En 25 de ellas esa forma neutra tiene al menos una forma conjugada con otra carga. En las otras 3 (C01028, C03557 y C15996), ChEBI solo registra formas de carga 0.

**[I]** Esto confirma, para esas especies, la observación interna de TX01: el modelo usa la forma neutra registrada para la especie con identificador KEGG. Que la forma exista no explica la reacción. Según D1, queda por comparar la combinación de formas con la ecuación curada.

## 2. Análisis por especie

Detalle completo en `species_chebi_mapping.tsv` y `species_forms.tsv`.

| Especie (SBML) | Mejor candidato | D2 | ¿Par del SBML en ChEBI? | Observación |
|---|---|---|---|---|
| C00249 (C16H32O2, 0) | CHEBI:15756 | Documentada | Sí | Ácido; conjugado aniónico registrado |
| C16241 (C8H14O2S2, 0) | CHEBI:30314 | Inferida | Sí | Estereocentro; configuración no comparada |
| C05924 (0) | CHEBI:44074 | Inferida | Sí | Molibdopterina |
| C19848 (0) | CHEBI:62728 | Inferida | Sí | Por búsqueda: «molybdopterin adenine dinucleotide», con la misma constitución que el mol de KEGG; sin referencia cruzada en ninguna dirección |
| C18237 (con Mo, 0) | CHEBI:21437 | Provisional | No | Entrada de clase sin estructura ni fórmula en ChEBI |
| C21485 (con Mo, 0) | CHEBI:71353 | No establecida | No | La forma Mo(VI) de ChEBI tiene otra constitución (un O más) |
| C19871 (con Mo, 0) | CHEBI:71343 | No establecida | No | Igual que C21485 |
| C20239 (C7H9N5O3, 0) | CHEBI:61032 | Inferida | No | ChEBI solo registra el carboxilato (−1) |
| C20248 (0) | ~~CHEBI:179152~~ → CHEBI:61125 (corrección del 2026-11-13) | Inferida | Sí | ~~Dos entradas neutras para la misma constitución: CHEBI:61125, curada y conjugada del anión 61036, y CHEBI:179152, de 2 estrellas y sin relación~~ **Corrección del 2026-11-13:** la estructura de CHEBI:179152 no es la del mol de KEGG. Pone un H en C5, un carbono sp3, mientras que KEGG lo pone en N7, y su InChIKey es distinto (`WUOUUTDOPPNBHW` frente a `XIUIRSLBMMTDSK`). El grafo de átomos pesados no detectó esa diferencia. El candidato preferido pasa a ser CHEBI:61125, cuyo InChIKey es idéntico al de KEGG. D2 sigue en Inferida porque no hay referencia cruzada en ninguna dirección (`final_review_2026-11-13/`) |
| C15996 (0) | CHEBI:45075 | Documentada | Sí | — |
| C04261 (con R, 0) | Residuos de fosfohistidina | Provisional | No | Entidad proteica genérica; no se fuerza la equivalencia (D4) |
| C00615 (con R, 0) | Residuos de histidina | Provisional | No | Igual |
| C16737 (C6H10O6, **−1**) | CHEBI:50923 | Inferida | **No** | ChEBI registra el ácido C6H10O6/0 y el anión C6H9O6/−1. El par del SBML, la fórmula del ácido con la carga del anión, no está registrado |
| C04349 (0) | CHEBI:15623 | Inferida | Sí | — |
| C00497 (0) | CHEBI:30796 | Inferida | Sí | KEGG enlaza el ácido y el dianión (15588) |
| C04462 (0) | CHEBI:35266 | Inferida | Sí | KEGG enlaza el ácido y el trianión (15685) |
| C01028 (0) | CHEBI:16570 | Inferida | Sí | El par también coincide con su tautómero zwitteriónico (57820) |
| C00986 (0) | CHEBI:15725 | Documentada | Sí | — |
| C00940 (0) | CHEBI:30882 | Documentada | Sí | KEGG enlaza el ácido y el anión (16769) |
| C02362 (0) | CHEBI:16327 | Documentada | Sí | — |
| C15667 (0) | CHEBI:48000 | Inferida | Sí | — |
| C00802 (0) | CHEBI:16582 | Documentada | Sí | — |
| C01368 (0) | CHEBI:28895 | Inferida | Sí | — |
| C05822 (0) | CHEBI:53013 | Inferida | Sí | — |
| C03427 (0) | CHEBI:17090 | Inferida | Sí | — |
| C04217 (0) | CHEBI:16818 | Inferida | Sí | Geometría de los dobles enlaces no comparada |
| C02798 (0) | CHEBI:30935 | Documentada | Sí | Formas 2− y 3− registradas |
| C03557 (0) | CHEBI:15573 | Documentada | Sí | El par también coincide con su zwitterión (57418) |
| C03167 (0) | CHEBI:18124 | Documentada | Sí | — |
| C05172 (con Se, 0) | CHEBI:29269 / 64331 | Documentada | Sí | Dos entradas neutras sin relación entre sí (ácido selenofosfórico y ácido fosforoselenoico); el grafo no las distingue. **Precisión del 2026-11-13:** (1) el mol de KEGG coincide con el tautómero CHEBI:64331; CHEBI:29269 solo coincide en el nivel del InChI estándar, que unifica los tautómeros. (2) Con el par fórmula-carga, el SBML no permite saber qué tautómero se pretende. (3) Respecto de esa distinción, la correspondencia de la especie del modelo queda no discriminada. El estado Documentada se refiere a la correspondencia KEGG→ChEBI, no a la forma tautomérica del SBML (`final_review_2026-11-13/`) |
| C20247 (0) | CHEBI:62912 | Inferida | Sí | Por búsqueda; sin referencia cruzada |
| C01278 (0) | CHEBI:16993 | Documentada | Sí | — |
| C00296 (0) | CHEBI:17521 | Inferida | Sí | KEGG enlaza el ácido y el anión (29751) |
| C05770 (0) | CHEBI:27609 | Inferida | Sí | — |
| C03589 (0) | CHEBI:17655 | Documentada | Sí | — |

## 3. Análisis por pregunta

Detalle en `question_assessment.tsv`.

| Pregunta | Pares del SBML en ChEBI | Lo que aporta ChEBI | Pendiente | ¿Rhea? |
|---|---|---|---|---|
| G3-Q02 | 2/2 | Palmitato y lipoato del modelo son las formas ácidas registradas | Ecuaciones de las ligasas; carga −1 de la gemela `bm01626` | Sí |
| G6-Q01 | 2/5 | Molibdopterina y MPT-AMP en forma neutra registrada | Formas con Mo sin equivalente estructural (C21485, C19871) o sin estructura (C18237); la paridad no se interpreta | No |
| G6-Q03 | 2/3 | C20248 y C15996 en forma neutra registrada; C20239 neutro no registrado | NH3/NH4⁺ en QueE y QueC | Sí |
| G7-Q03 | 0/2 | Solo entidades de clase | Representación del PTS; especies con R | Sí |
| G7-Q05 | 1/2 | C04349 en forma neutra registrada; el par de C16737 no está registrado | La isomerización que no conserva la fórmula | No |
| G7-Q07 | 1/1 | D-malato del modelo en forma ácida registrada | Ecuación de EC 1.1.1.83 | Sí |
| G8-Q02 | 5/5 | Las cinco especies en forma neutra registrada; C01028 es ambigua entre tautómeros | Convención de NH3[c] | No |
| G9-Q01 | 1/1 | N5-CAIR del modelo en forma neutra registrada | Ecuaciones de PurK y PurE y el protón restante | Sí |
| G9-Q02 | 1/1 | El oxalureato del modelo es el ácido oxalúrico neutro registrado; la pregunta («¿qué carga tiene en ChEBI?») queda respondida | Nada en la pregunta; la reacción sigue sujeta a D1 | No |
| G9-Q03 | 2/2 | 3'-UMP y 3'-CMP en forma neutra registrada | Carga −1 de las gemelas | No |
| G10-Q01 | 2/2 | Difosfatos de prenilo en forma neutra registrada | Carga de PPI (dependencia científica) | No |
| G11-Q01 | 9/9 | Las nueve especies en forma neutra registrada; C05172 y C03557 con ambigüedad de tautómeros | Paridad de C05172 (Se); PEP en `bm01248` | No |

## 4. Casos ambiguos

- **Tautómeros con el mismo par fórmula-carga** (C01028, C03557, C05172): el SBML no permite saber qué tautómero representa. Según D2 no se consideran equivalentes, y la diferencia se conserva en `species_forms.tsv`.
- **Entradas duplicadas** (C20248): ~~hay dos entradas neutras para la misma constitución, la curada y una de 2 estrellas.~~ **Corrección del 2026-11-13:** las dos entradas neutras no tienen la misma estructura. CHEBI:179152 tiene otro InChIKey (H en C5), y solo CHEBI:61125 coincide con KEGG.
- **Candidatos por búsqueda** (C19848, C20239, C20247, C20248): coinciden en constitución, pero no tienen referencia cruzada en ninguna dirección. No pueden pasar de Inferida. *(Corrección del 2026-11-13: en C20248, la coincidencia vale para 61036 y 61125, no para 179152.)*

## 5. Especies sin correspondencia establecida

- **C21485 y C19871**, dinucleótidos con Mo: las entradas Mo(VI) de ChEBI tienen otra constitución, con un O más. La representación del modelo y la de ChEBI difieren en la coordinación del Mo. No se establece equivalencia.
- **C18237**, MoCo: la entrada de ChEBI es de clase y no tiene estructura ni fórmula.
- **C04261 y C00615:** son proteínas genéricas con R. Solo hay residuos de clase en ChEBI.

## 6. Limitaciones de ChEBI y de la sesión

- ChEBI aporta formas y estructuras, no ecuaciones. No puede decir qué forma usa la reacción curada ni resolver NH3/NH4⁺, PPI o la carga de las gemelas.
- La configuración de los estereocentros no se comparó, por falta de un conversor de estructuras. De las 18 especies en Inferida, 15 lo están por este motivo y podrían pasar a Documentada con esa comparación. Las otras 3 (C20239, C20247 y C20248) proceden de búsquedas sin referencia cruzada.
- El grafo de átomos pesados no distingue tautómeros.
- Las especies con Mo, Se o R conservan sus limitaciones (D4).

## 7. Preguntas que requieren Rhea

G3-Q02, G6-Q03, G7-Q03, G7-Q07 y G9-Q01. ChEBI no las resuelve.

## 8. Conclusiones y recomendaciones

1. **[A]** En 28 de 35 especies, la forma del modelo es una forma neutra registrada en ChEBI. En las 28, la correspondencia es Documentada (12) o Inferida (16).
2. **[O]** Las siete especies sin par registrado son las cinco del cofactor de molibdeno y de las proteínas con R, C20239 (solo hay anión en ChEBI) y C16737 (fórmula del ácido con la carga del anión).
3. **[I]** Para avanzar sobre las reacciones, según D1, la siguiente sesión debería comparar estas formas con las ecuaciones curadas (sesión Rhea), empezando por las cinco preguntas pendientes de Rhea.
4. **Decisiones para la revisión:**
   - Si se autoriza un conversor de estructuras para comparar la configuración y elevar las especies Inferidas.
   - Cómo tratar los tautómeros con el mismo par.
   - La cifra de 41 especies solo apareció en la revisión de la matriz entregada en la conversación. La matriz nunca la contuvo, así que no hay nada que corregir en ella. El inventario de TX01 es de 35 especies. *(Corregido el 2026-11-13; véase `final_review_2026-11-13/CHANGELOG.md`.)*
