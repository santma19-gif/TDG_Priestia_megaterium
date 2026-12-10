# Clasificación funcional de las proteínas sin correspondencia detectable: metodología

- **Fecha:** 2026-11-24
- **Fase:** 2. Clasificación funcional descriptiva, a partir de la fase 1 (`annotation_recovery/`).
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable` (NBRC 15308: 733, de ellas 455 cromosómicas y 278 plasmídicas; DSM 319: 362).
- **Código:** `scripts/classify.py` (procedimiento) y `scripts/rules.py` (categorías, reglas y pares complementarios, como datos).
- **Estado:**
  - Clasificación **basada en reglas explícitas** sobre anotaciones automáticas.
  - No es una validación funcional ni un análisis de enriquecimiento.
  - No modifica la fase 1, las clases de presencia-ausencia ni la clasificación del 2026-11-07.

---

## 1. Auditoría previa de los insumos

Detalle en `tables/consistency_checks.tsv`: 17 de 17 controles OK.

- La tabla maestra tiene 1095 proteínas (733 NBRC y 362 DSM), sin identificadores duplicados.
- `protein_id`, `locus_tag`, clase, subtipo y `product` son idénticos a `presence_absence_full/tables/proteins.tsv`.
- Las columnas eggNOG de la tabla maestra son idénticas a los `*.emapper.annotations` originales (comprobado antes de empezar).
- Los md5 de todas las entradas son iguales antes y después de la ejecución.
- **Limitaciones de la fase 1 que se tienen en cuenta:**
  - anotación NCBI asimétrica: DSM no tiene `inference` ni `note`;
  - 247 proteínas sin fila eggNOG, sin causa atribuida;
  - el GFF no contiene EC;
  - las anotaciones son automáticas.

## 2. Categorías

Hay 24 categorías, definidas en `tables/category_definitions.tsv` con su criterio, sus reglas, el cambio respecto a la propuesta inicial y su equivalente en la clasificación del 2026-11-07.

**Cambios respecto a la propuesta inicial (21 grupos):**

| Cambio | Justificación |
|---|---|
| **Nueva: MOVIL** (elementos genéticos móviles) | Transposasas, integrasas, fago y conjugación son numerosas en NBRC (39 cromosómicas y 41 plasmídicas). En «Replicación, reparación y recombinación» habrían mezclado la maquinaria cromosómica con el mobiloma |
| **Fusión: TR_GEN** = «Transporte de membrana y sistemas de secreción» + transporte sin sustrato | Todo el transporte es de membrana, así que la categoría propuesta solapaba con las dos de transporte. Los sistemas de secreción del conjunto son 4 |
| **Nueva: FUNC_GEN** (actividad molecular general sin proceso asignado) | Aplica las reglas 5 y 10. Una «glycosyltransferase» o una «alpha/beta hydrolase» sin sustrato no se fuerzan a un proceso, pero tampoco se pierde que hay una actividad anotada |
| **Nueva: NO_CONCL**, separada de NO_DET | Distingue «el texto indica función desconocida» de «hay texto, pero las reglas no permiten decidir»; por ejemplo, fuentes que discrepan |
| **Ampliada: MET_INORG** (fósforo y azufre) | Fosfonatos, taurina y tiosulfato aparecen como fuentes de P y S y no encajan en las demás categorías metabólicas |
| **Ampliada: ESTRES** (+ defensa y antagonismo) | Toxinas, bacteriocinas, inmunidades y restricción-modificación |
| **Acotada: DIVERSAS** | Solo división y segregación, competencia y microcompartimentos sin ruta. Así no funciona como cajón de sastre |
| Renombradas: MET_ENER, ENVOLT, TR_SOLUT | Para ajustar el nombre a lo que realmente contienen (ver definiciones) |

**Sobre el tamaño de las categorías:** varias tienen menos de 5 proteínas por grupo (TRANSC_TRAD, MET_COF, MET_ENER y MET_NUC). Se conservan porque son procesos bien definidos y distintos de los demás, y porque fusionarlas ocultaría información sin ganar solidez.

## 3. Reglas de asignación

### 3.1 Textos evaluados

| Fuente | Campo | Uso |
|---|---|---|
| NCBI | `/product` del GBFF | Se evalúa siempre |
| eggNOG | `Description` | Se evalúa si hay fila eggNOG |
| eggNOG | `Preferred_name` | Solo si `Description` no da categoría; solo coincide con reglas de símbolos génicos |

**No se usan para asignar:** `COG_category`, KO, rutas KEGG, PFAM ni el contexto génico.
- COG, KO y PFAM se conservan en la tabla. 119 proteínas sin función asignable tienen KO o PFAM (`assignment_summary.tsv`, `NO_DET_con_KO_o_PFAM`).
- **Motivo:** asignar a partir de una letra COG o de un dominio sin descripción supondría convertir familias en funciones (regla 5).
- Es una diferencia deliberada respecto a la clasificación del 2026-11-07, que usaba COG, KEGG y PFAM como respaldo.

### 3.2 Reglas sobre cada texto

En `tables/classification_rules.tsv` hay 63 reglas con categoría, nivel, patrón (expresión regular, sin distinguir mayúsculas), campos y nota. Muchas proceden de las reglas del 2026-11-07 («adapt. …»).

- **Orden:** se evalúan en orden y la primera coincidencia fija la categoría del texto. El orden resuelve solapamientos documentados; por ejemplo:
  - FtsK/SpoIIIE va a DIVERSAS antes que a ESPOR;
  - XerC va a ADN antes que a MOVIL;
  - «ribonucleotide» va a MET_NUC antes que a ADN.
- **Nivel de cada regla:**
  - `directa`: el texto nombra una actividad o sustrato concretos, o un sistema identificado. Produce `funcion_sugerida_directamente`.
  - `general`: el texto nombra una clase, familia o proceso sin sustrato. Produce `asociacion_general`.
  - `no_det`: el texto indica función desconocida (reglas ND01–ND06). Incluye:
    - hipotética;
    - no caracterizada (uncharacterized, UPF, «IMG reference gene»);
    - dominio de función desconocida (DUF);
    - familia, dominio o pliegue sin descriptor (por ejemplo, TIGR04255, YqzL, SMI1/KNR4, DinB family, cupin, TPR o SH3);
    - solo localización (membrane protein, lipoprotein, Psort);
    - solo símbolo («protein xhlA»).
- **Excepción:** «Uncharacterised MFS-type transporter» va a TR_GEN (EXC01), porque el texto nombra un transportador.

### 3.3 Combinación de las dos fuentes

| Situación | Resultado | Marca (`marcas_clasificacion`) |
|---|---|---|
| Ninguna fuente da categoría y alguna tiene texto sin regla | NO_CONCL | `texto_informativo_sin_regla` (0 casos en la ejecución final) |
| Ninguna fuente da categoría | NO_DET | — |
| Solo una fuente da categoría | La de esa fuente | `solo_eggNOG_aporta_funcion` si NCBI dice hipotética, DUF, etc. |
| Ambas, misma categoría | Esa categoría; fuente «concordantes» | — |
| Ambas distintas, y una es genérica (FUNC_GEN o TR_GEN) | La más precisa | `refinamiento_entre_fuentes` |
| Ambas distintas, con distinto nivel (directa > general) | La de mayor nivel; la otra va como secundaria | `discrepancia_resuelta_por_nivel` |
| Ambas distintas, mismo nivel, par complementario (`COMPAT` en `rules.py`, p. ej. TR_CARB–MET_CARB o MOVIL–ADN) | Principal = NCBI **por convención documentada**; secundaria = eggNOG | `categorias_complementarias` |
| Ambas distintas, mismo nivel, no complementarias | **NO_CONCL**; las dos categorías candidatas quedan registradas | `discrepancia_no_resuelta` |

- **Categoría secundaria:** como máximo una, procedente de:
  - la otra fuente, en los casos de las filas anteriores;
  - o, si no, otra regla `directa` de otra categoría que coincida en el mismo texto. Por ejemplo, «ethanolamine two-component response regulator» → SENAL + MET_AA.
- **Precedencias:** el nivel de evidencia, el refinamiento y la convención NCBI en los empates complementarios son reglas explícitas, no elecciones caso a caso. Todos los casos afectados están marcados.

### 3.4 Especificidad e incertidumbre

- **Especificidad** (`especificidad_NCBI`, `especificidad_eggNOG`, `especificidad_global`): `especifica`, `general`, `hipotetica`, `no_caracterizada`, `dominio_funcion_desconocida`, `familia_o_dominio_sin_descriptor`, `solo_localizacion`, `solo_simbolo`, `sin_texto` o `sin_regla_aplicable`.
  - Desarrolla la propuesta de la fase 1 (`annotation_recovery/reports/completeness_rules_proposal.md`).
  - Los casos que allí se dejaron ambiguos se resolvieron con estos **criterios provisionales**:
    - los reguladores de una familia sin diana (p. ej., «XRE family transcriptional regulator») son `general`;
    - los dominios con nombre funcional pero sin proceso (p. ej., «HAMP domain-containing histidine kinase») son `especifica` si nombran la actividad (cinasa de histidina) y `general` si no;
    - las familias nombradas por un símbolo (SMI1/KNR4, DinB family, YolD-like) son `familia_o_dominio_sin_descriptor`;
    - «ethanolamine utilization protein» sin símbolo es `general`, y con símbolo (EutH…), `especifica`;
    - los nombres breves de actividad («catalase», «holin») son `especifica`;
    - las transposasas («transposase», «IS3 family transposase») son `especifica`, porque nombran la actividad (transposición).
- **Incertidumbre** (`indicador_incertidumbre`): indica si el texto usado para asignar contiene putative, probable, possible, predicted, homolog(s) of, related o -like.
  - No cambia la categoría.
  - **Todas las anotaciones son automáticas**, tengan o no esta marca.

## 4. Ejemplos de asignación

| Proteína | Texto | Resultado | Por qué |
|---|---|---|---|
| QCY26171.1 (NBRC) | «PTS galactitol transporter subunit IIC» (NCBI) | TR_CARB, directa | TRC01: sistema PTS nombrado. eggNOG concuerda |
| ADF40502.1 (DSM) | «ethanolamine utilization protein EutH» (NCBI) | MET_AA, directa | AA01: etanolamina con símbolo. eggNOG concuerda |
| QCY24069.1 (NBRC) | «glycosyltransferase family 2 protein» | FUNC_GEN, general | GEN01: actividad sin sustrato. **No** se asigna a envoltura |
| QCY25123.1 (NBRC) | NCBI «XRE family transcriptional regulator»; eggNOG «sequence-specific DNA binding» | REG_TRANS, general | REG02: familia sin diana. eggNOG es genérica (FUNC_GEN), así que hay refinamiento |
| QCY25791.1 (NBRC) | «DUF3888 domain-containing protein» | NO_DET (`dominio_funcion_desconocida`) | ND03 |
| QCY28610.1 (NBRC) | NCBI «hypothetical protein»; eggNOG «Spore germination protein» | ESPOR, directa; fuente eggNOG | Solo eggNOG aporta función; marcado |
| QCY28680.1 | NCBI «molybdopterin-guanine dinucleotide biosynthesis protein MobA» frente a eggNOG «MobA/MobL family» (movilización) | NO_CONCL | Discrepancia no resuelta: MET_COF frente a MOVIL. Es una colisión del nombre «MobA» |

La justificación de cada proteína está en la columna `justificacion` (regla, fuente y texto literal) de `tables/protein_functional_categories.tsv`.

## 5. Relación con la clasificación del 2026-11-07

`functional_differences/` (18 categorías, aprobada el 2026-11-08) **no se modifica**. `tables/crosswalk_2026-11-07.tsv` cruza las dos clasificaciones: 971 de 1095 proteínas caen en categorías equivalentes.

**Diferencias principales**, que se deben a las reglas de esta fase:

| Antes (2026-11-07) | Ahora | Proteínas | Motivo |
|---|---|---:|---|
| PARED | FUNC_GEN | 19 | Glicosiltransferasas sin sustrato: no se asignan a envoltura (regla 5) |
| DEFENSA | NO_DET | 13 | Dominios SMI1/KNR4: familia sin descriptor (regla 5) |
| OMET | FUNC_GEN | 9 | Oxidorreductasas sin sustrato |
| MOVIL | ADN | 6 | «replication protein» sin mención de plásmido |
| MOVIL | NO_DET | 6 | Proteínas nombradas solo por familia (p. ej., YopX) |
| TRANS | ESTRES | 5 | Transportadores de resistencia a antibióticos o canales mecanosensibles: se prioriza la función de resistencia o estrés nombrada |

## 6. Limitaciones del método

- **Lectura del texto.** Las reglas leen texto. Una anotación automática errónea se propaga a la categoría. No hay validación por dominios, estructura ni experimentos.
- **Precisión de las expresiones regulares.** Se revisaron todos los textos distintos que coinciden (342 productos NCBI y las descripciones eggNOG), y se corrigieron, entre otros:
  - `tetR`, que capturaba «tetracycline»;
  - `cysteine`, que capturaba «isoprenylcysteine»;
  - «peroxiredoxin»;
  - «thiamine pyrophosphate-binding», que se tomaba por transporte.

  Aun así, puede quedar algún error en textos poco frecuentes.
- **Criterios de frontera.** Hay casos que dependen de un criterio: esporulación frente a regulación (QCY28504.1), etanolamina frente a propanodiol (ADF40493.1), glicosiltransferasas y SMI1/KNR4. Ver `functional_comparison.md`, §5.
- **Recuento por proteína.** Las copias idénticas (53 `duplicado_en_origen`, sobre todo en plásmidos) cuentan varias veces.
- **Comparabilidad.** Es menor por la asimetría de anotación y de ensamblaje (ver `functional_comparison.md`).
