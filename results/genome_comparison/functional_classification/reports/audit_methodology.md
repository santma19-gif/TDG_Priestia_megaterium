# Auditoría metodológica de la clasificación funcional (Parte 3)

- **Fecha:** 2026-11-25
- **Objeto:** la clasificación funcional de la Parte 2 (`results/genome_comparison/functional_classification/`, 2026-11-24).
- **Pregunta:** ¿la clasificación es suficientemente consistente, transparente y defendible para usarla como herramienta descriptiva en la comparación de NBRC 15308 y DSM 319?
- **Modo:** solo lectura. Las comprobaciones se hicieron con scripts temporales fuera del repositorio.
  - No se modificaron resultados de las Partes 1 y 2, ni las clases de presencia-ausencia, ni Git, ni Obsidian.
  - No se hicieron consultas externas.
  - Este informe es el único archivo nuevo.
- **Marcas:**
  - **[C]** error comprobado con los archivos;
  - **[R]** riesgo o limitación potencial;
  - **[O]** observación descriptiva;
  - **[I]** interpretación;
  - **[CG]** apoyo en conocimiento general, no verificable con los archivos locales.

---

## 1. Resumen ejecutivo

**Integridad.** Es correcta. Las 1095 proteínas, los grupos, los totales, los porcentajes, `unclassified_proteins.tsv`, el crosswalk, las figuras y las cifras de los informes coinciden entre sí, con la Parte 1 y con `presence_absence_full`. No hay errores críticos.

**Metodología.** Es transparente y reproducible. Cada asignación se puede rastrear hasta una regla, una fuente y un texto literal. La auditoría encuentra dos problemas de prioridad **alta** y varios **moderados**:

1. **[C] Las etiquetas «función sugerida directamente» y «asociación general» no miden la especificidad de la anotación.**
   - El nivel pertenece a la regla (la palabra clave que coincide), no al texto.
   - 60 de las 299 asignaciones «directas» se apoyan solo en textos de familia, dominio o «-like»; por ejemplo, «ISL3 family transposase», «Hsp20/alpha crystallin family» o «glycosyl hydrolase, family 5».
   - Al revés, textos que nombran una actividad concreta, como «diguanylate cyclase» o «alcohol dehydrogenase», quedan como «generales».
   - Estas etiquetas determinan además la resolución de 19 discrepancias y la figura 2.
2. **[C/R] Varias diferencias destacadas en `functional_comparison.md` se apoyan en pocos loci y en algunas asignaciones discutibles.** No están mal calculadas, pero se presentan como recuentos de genes sin agregar por bloque y mezclando clases de presencia-ausencia. Ejemplos:
   - 8 de las 12 MET_AA de DSM son un único bloque de etanolamina;
   - el transporte de carbohidratos de NBRC (7) incluye una «PTS mannose IID» de 79 aa con PFAM de holina y una «sugar translocase» con dominios de síntesis de polisacáridos.

**Problemas moderados:**
- categorías secundarias erróneas por coincidencia de subcadena (3 comprobadas);
- patrones regex con riesgo latente (`AraC` coincide con «unch**arac**terized»);
- 4 de las 8 discrepancias no resueltas son probablemente de nomenclatura y no de incompatibilidad;
- PFAM no se usa, lo que oculta al menos un conflicto e ignora señal funcional en proteínas NO_DET;
- la función de eggNOG se acepta para 110 proteínas hipotéticas en NCBI, a veces con descripciones vagas;
- el bloque de etanolamina queda repartido entre cuatro categorías.

**Conclusión (§14).** La clasificación **sirve como herramienta descriptiva con ajustes puntuales**: es consistente en las categorías principales y sus cifras son correctas. No debe usarse todavía en la redacción del TDG para tres cosas:
- la distinción directa/general, como medida de especificidad;
- las comparaciones entre cepas por recuentos de genes, sin agregación por locus ni separación por clase;
- las categorías con menos de 5 proteínas.

## 2. Alcance y archivos auditados

| Archivo | Uso |
|---|---|
| `functional_classification/tables/protein_functional_categories.tsv` | Registros individuales (fuente principal) |
| `…/tables/category_summary.tsv`, `assignment_summary.tsv`, `unclassified_proteins.tsv`, `category_by_pa_class.tsv`, `crosswalk_2026-11-07.tsv`, `category_definitions.tsv`, `classification_rules.tsv`, `consistency_checks.tsv` | Recálculo y contraste |
| `…/scripts/rules.py`, `classify.py` | Reglas, orden y lógica de combinación |
| `…/reports/classification_methodology.md`, `functional_comparison.md`, `figures/fig1*.png`, `fig2*.png` | Cifras y afirmaciones |
| `annotation_recovery/tables/master_annotation_table.tsv` (Parte 1) | Campos originales: PFAM, KO, COG, longitud, e-value, `max_annot_lvl`, `inference` |
| `presence_absence_full/tables/proteins.tsv` | Clases de presencia-ausencia |
| `functional_differences/tables/functional_classification.tsv` (2026-11-07) | Crosswalk y evidencia previa |
| `functional_presence_absence/tables/integrated_proteins.tsv` (2026-11-07) | `KO_en_otra_cepa` (§10) |

El repositorio no tiene `CLAUDE.md` propio. Se aplicaron las instrucciones del vault: solo lectura, trazabilidad y distinguir hechos de interpretación. `docs/metodologia/` solo contiene el criterio de desbalances de iJA1121, que no es pertinente aquí.

## 3. Integridad de los resultados

Todo se recalculó de forma independiente a partir de los registros individuales.

| Verificación | Resultado |
|---|---|
| 1095 filas, 1095 `protein_id` únicos; mismo conjunto que la Parte 1 y que `proteins.tsv` | OK |
| Grupos: NBRC cromosoma 455, NBRC plásmidos 278, DSM 362; grupo coherente con `cepa_origen`/`tipo_replicon` en 1095 de 1095 | OK |
| Clase, subtipo y `locus_tag` idénticos a `proteins.tsv`; `producto_NCBI` y `descripcion_eggNOG` idénticos a la Parte 1 | OK (0 diferencias) |
| `category_summary.tsv`: recuento principal, «principal o secundaria», directas y % en las 24 categorías × 4 grupos | OK (0 diferencias). Los % suman 100,0–100,2 por redondeo |
| `assignment_summary.tsv`: tipos de asignación, discrepancias, marca `solo_eggNOG` | OK |
| `unclassified_proteins.tsv`: 571 filas = NO_DET (563) + NO_CONCL (8), con filas idénticas a la tabla principal | OK |
| Coherencia tipo–categoría: las NO_DET siempre son `no_determinada`; las NO_CONCL siempre `no_concluyente` (8, todas por `discrepancia_no_resuelta`) | OK |
| `crosswalk_2026-11-07.tsv` recalculado desde `functional_differences/…/functional_classification.tsv` | OK (idéntico) |
| Tablas de `functional_comparison.md` (§2 y §3) frente a `category_summary.tsv` y `assignment_summary.tsv` | OK (0 diferencias en recuentos y %) |
| Figuras 1 y 2 frente a las tablas (inspección visual de las etiquetas) | OK |
| md5 de las tablas de las Partes 1 y 2 antes y después de esta auditoría | Sin cambios |

**Errores documentales [C], todos de prioridad menor:**
- **Cifra de equivalencias no reproducible.** `classification_methodology.md` §5 dice que **971** proteínas caen en categorías equivalentes. Con la equivalencia documentada en la columna `equivalente_clasificacion_2026-11-07` de `category_definitions.tsv` salen **973**. Los 971 se calcularon con una tabla de equivalencias ad hoc que no se guardó.
- **Motivo inexacto de MOVIL → NO_DET.** El mismo §5 atribuye las 6 proteínas MOVIL → NO_DET a «proteínas nombradas solo por familia (p. ej., YopX)». En 5 de las 6, NCBI dice «hypothetical protein» y eggNOG no tiene descripción: la clasificación anterior las había asignado **por PFAM** (reglas MOV03 y MOV06 con evidencia `[f]`; QCY25138.1, QCY25144.1, QCY28371.1, QCY28495.1, QCY28668.1). El motivo real es que la Parte 2 no usa PFAM.
- **Revisión de textos sobredeclarada.** La metodología (§6) afirma que se revisaron «todos los textos distintos que coinciden (342 productos NCBI…)». En la Parte 2 solo se revisaron sistemáticamente los textos que recibieron una categoría funcional; los asignados a NO_DET no. Esta auditoría completa esa revisión (§4.1).
- **Nombre de columna engañoso.** La columna `n_textos_con_esta_regla_como_primera` de `classification_rules.tsv` cuenta evaluaciones proteína × fuente, no textos distintos.

## 4. Auditoría de las reglas de clasificación

Se evaluaron las 63 reglas contra los 879 textos distintos del conjunto (NCBI `/product`, `Description` y `Preferred_name` de eggNOG), registrando todas las coincidencias y no solo la primera. Todas las reglas se usan al menos una vez.

### 4.1 Hallazgos sobre las reglas

| Regla o patrón | Categoría | Evidencia que la activa | Problema | Consecuencia | Recomendación | Prioridad |
|---|---|---|---|---|---|---|
| Nivel `directa`/`general` de todas las reglas | — | La palabra clave de la regla | **[C]** El nivel no describe la especificidad del texto (ver §5) | La resolución de discrepancias y la figura 2 dependen de un criterio léxico | Redefinir el nivel con criterios del texto, independientes de la categoría | **Alta** |
| REG02, `AraC` (sin `\b`) | REG_TRANS | «Unch**arac**terized…» (5 textos eggNOG) | **[C]** Coincidencia dentro de otra palabra. Hoy no cambia ninguna principal, porque ND02 y EXC01 se evalúan antes | Asignación errónea si cambia el orden de las reglas | Añadir límite de palabra (`\bAraC\b`) | Moderada |
| AA01, `methionine` | MET_AA | «S-adenosyl**methionine**:2-demethylmenaquinone methyltransferase» (ADF40514.1) | **[C]** Secundaria MET_AA errónea: la SAM es el donador, no el sustrato | Infla MET_AA «principal o secundaria» | Exigir límite de palabra o excluir «adenosylmethionine» | Moderada |
| AA01, `\bcysteine` | MET_AA | «…the AhpC active site cysteine» (QCY28429.1) | **[C]** Secundaria MET_AA errónea | Ídem | Aplicar las secundarias solo a reglas que nombren un sustrato del proceso | Moderada |
| CAR01, `mannose` | MET_CARB | «Dolichyl-phosphate-**mannose**-protein mannosyltransferase» (ADF40909.1) | **[C]** Secundaria MET_CARB errónea (donador) | Ídem | Ídem | Moderada |
| AA01/CAR01/INO01 como secundarias de transporte | MET_AA / MET_CARB / MET_INORG | Transportadores con sustrato nombrado (prolina, LysE, aminoácidos ramificados, galactitol, manosa, taurina) | **[R]** Transporte ≠ metabolismo: 14 transportadores reciben una secundaria metabólica (9 MET_AA, 4 MET_CARB, 1 MET_INORG) | `n_principal_o_secundaria` de MET_AA y MET_CARB sobreestimado | No derivar secundarias de metabolismo a partir de una regla de transporte | Moderada |
| TRS01, `peptide` dentro de otras palabras | TR_SOLUT | «hexa/tetratrico/lanti/pro/glyco**peptide**» | **[R]** Hoy no se activa porque no hay término de transporte en esos textos | Falso positivo latente | Exigir `\b(oligo)?peptides?\b` | Menor |
| TRC02, «sugar» + «transloca» | TR_CARB | «sugar translocase» (QCY24092.1) | **[R]** NCBI tiene `inference` HMM PF13440 y eggNOG PFAM `Polysacc_synt`; ambas apuntan a síntesis o exportación de polisacáridos [CG: familia Wzx/flipasas], no a la captación de azúcar | Una de las 7 TR_CARB de NBRC; discrepancia resuelta «por nivel» frente a ENVOLT | Revisar: probablemente ENVOLT | Moderada |
| DIV01, `chromosome partitioning` | DIVERSAS (directa) | Nombres de COG de superfamilia («COG0489 ATPases involved in chromosome partitioning») | **[R]** Un nombre de COG es una familia amplia, pero recibe nivel directo | Contribuye a la discrepancia de QCY24089.1 (§6) | Tratar las descripciones «COG####…» como generales | Moderada |
| ESP01 antes que REG | ESPOR | «Spo0E like sporulation regulatory protein»; «Negative regulator of protease production and sporulation» (QCY28504.1) | **[O]** Por el orden de las reglas, los reguladores de esporulación van a ESPOR y no a REG_TRANS | QCY28504.1 (MarR/Hpr) sale ESPOR aunque NCBI y eggNOG describen un regulador | Documentar explícitamente la precedencia ESPOR > REG, o invertirla para los reguladores | Menor |
| EST04 antes que TR | ESTRES | «mechanosensitive ion channel» | **[O]** Precedencia documentada en el código, pero no en la metodología | 3 o 4 proteínas | Documentar | Menor |
| ND05 (familias sin descriptor) | NO_DET | SMI1/KNR4, DinB family, pirin, cupin, TPR, SH3, STAS, Xylose isomerase-like TIM barrel… | **[O]** Es coherente con la regla 5. STAS (dominio antagonista de anti-sigma) [CG] podría ser SENAL general | Pocos casos | Conservar; revisar STAS | Menor |
| MOV01–MOV06 | MOVIL | transposase, IS, integrase, phage, Mob, Rep | **[O]** Patrones específicos. No se encontraron falsos positivos en los textos del conjunto | — | Conservar | — |
| REG02 (familias de reguladores) | REG_TRANS (general) | «XRE/MarR/MerR/TetR family transcriptional regulator» | **[O]** Es consistente: todos son «generales» (51 de 66 REG_TRANS) | — | Conservar | — |
| GEN01 (actividad general) | FUNC_GEN | hydrolase, transferase, dehydrogenase, kinase, synthase… | **[R]** Es la regla de último recurso. Recoge actividades con sustrato nombrado que no tienen regla propia («alcohol dehydrogenase», «Lactoylglutathione lyase», «Arylsulfotransferase») | Infravalora algunas categorías metabólicas | Conservar como último recurso; revisar la lista de textos en FUNC_GEN | Menor |

**Dependencia del orden [O].**
- **Cuántos textos se ven afectados.** 250 evaluaciones proteína × fuente coinciden con reglas de más de una categoría. La mayoría combina una categoría concreta con FUNC_GEN o TR_GEN, y en esos casos el orden coloca correctamente primero la categoría concreta.
- **Dónde el orden decide entre categorías sustantivas:**
  - ESPOR frente a REG_TRANS (9);
  - MOVIL frente a REG_TRANS (7);
  - ENVOLT frente a MET_CARB (7);
  - TR_CARB frente a MET_CARB (7);
  - DIVERSAS frente a ESPOR (FtsK/SpoIIIE, 4);
  - REG_TRANS frente a ESTRES (3);
  - MET_NUC frente a ADN (2).
- **Valoración.** Son decisiones deliberadas y razonables, pero **implícitas en el orden de `rules.py`**: no existe una tabla de precedencias.

## 5. Auditoría de los criterios de especificidad

### 5.1 Qué representan realmente las etiquetas

| Etiqueta | Definición implementada | Qué **no** es |
|---|---|---|
| `funcion_sugerida_directamente` | La primera regla que coincide tiene nivel `directa` | Ni una anotación verificada, ni una medida de confianza, ni necesariamente una anotación específica |
| `asociacion_general` | La primera regla que coincide tiene nivel `general` | Ídem |
| `no_determinada` | Reglas ND01–ND06 o ausencia de texto en ambas fuentes | Ausencia de función |
| `no_concluyente` | Solo `discrepancia_no_resuelta` (8). La vía «texto sin regla» quedó con 0 casos | Incompatibilidad biológica demostrada |

### 5.2 Hallazgos

1. **[C] «Directa» no equivale a anotación específica.** En 60 de las 299 asignaciones directas, todos los textos usados contienen marcadores de familia, dominio o «-like»: 23 por MOV01 (familias de transposasas IS), 7 por CAR01 y 6 por MOV02. Ejemplos:
   - «ISL3 family transposase» (10);
   - «YjcZ family sporulation protein»;
   - «Hsp20/alpha crystallin family protein»;
   - «UvrD-like helicase C-terminal domain»;
   - «PEP/pyruvate binding domain protein»;
   - «ErfK YbiS YcfS YnhG family protein», una familia nombrada por símbolos que se asigna como directa a ENVOLT;
   - «Phospholipid methyltransferase» (QCY28572.1), que es el nombre del PFAM `PEMT` y gana «por nivel».
2. **[C] «General» incluye actividades concretas.** 76 asignaciones generales no tienen ningún marcador de familia. Por ejemplo, «diguanylate cyclase» (SEN02 general) frente a «catalase» (EST01 directa), «alcohol dehydrogenase», «Arylsulfotransferase (ASST)» o «amidohydrolase».
   - El criterio es por categoría: casi todo SENAL02, PROT02 y REG02 es general; todo MOV01–MOV06 y ESP01 es directo.
3. **[C] Consecuencia en las discrepancias.** La resolución «por nivel» (19 casos) hereda esta arbitrariedad. **ADF37974.1** es el ejemplo más claro (§6): ganó el texto de familia de NCBI frente a una frase de actividad de eggNOG. El resultado (MET_CARB) es probablemente correcto, pero por otro motivo: la propia fila de eggNOG tiene COG G y PFAM `CBM9_1`.
4. **[O] La especificidad global es coherente con el tipo.** En 1095 de 1095 proteínas `especificidad_global` concuerda con `tipo_asignacion`. Las 8 NO_CONCL tienen especificidad `especifica` o `general` porque ambos textos eran informativos. Es correcto, pero conviene explicarlo.
5. **[O] NO_DET frente a NO_CONCL.** Están bien separadas en la implementación. NO_CONCL solo contiene discrepancias entre fuentes. Pero 4 de las 8 son probablemente de nomenclatura o arquitectura de dominios (§6), y 1 se debe a un hueco de la lógica (ADF40270.1, §6).
6. **[R] Riesgo de mala interpretación.** Los nombres «función sugerida directamente» y «asociación general» se leen fácilmente como niveles de confianza biológica. La figura 2 puede leerse como «NBRC tiene más funciones conocidas con alta confianza».

**Recomendación (alta).**
- Redefinir el nivel con criterios del **texto** y no de la regla. Por ejemplo, «directa» exigiría:
  - (a) una actividad enzimática con sustrato, o un sistema o proteína nombrados por símbolo y función;
  - (b) sin marcadores de familia, dominio o «-like».
- Las descripciones que son nombres de PFAM o COG («COG####…», «PFAM …», «… family», «… domain») pasarían a «general».
- Mientras no se redefina, renombrar las etiquetas como «texto con actividad o sustrato nombrado» y «texto de clase o familia», y no usarlas como medida de especificidad ni de confianza.

## 6. Discrepancias NCBI–eggNOG

### 6.1 Las 8 discrepancias no resueltas (NO_CONCL)

| Proteína | NCBI | eggNOG (Description; PFAM; COG; otros) | Qué se puede concluir con los archivos | Tipo |
|---|---|---|---|---|
| **QCY28680.1** (plásmido CP035097.1, 660 aa) | molybdopterin-guanine dinucleotide biosynthesis protein MobA | MobA/MobL family; PFAM `MobA_MobL`; COG L; Preferred_name *traA* | Todos los campos de eggNOG (PFAM, COG, nombre) y la localización plasmídica son coherentes con una proteína de movilización. La longitud, 660 aa, es muy superior a la de las MobA de molibdopterina [CG: ~200 aa]. **Probable colisión de nombre en el producto NCBI**, no confirmable sin evidencia adicional | Probable error de nomenclatura |
| QCY24089.1 | polysaccharide biosynthesis tyrosine autokinase; EC 2.7.10.2; `inference` HMM TIGR01007 | COG0489 ATPases involved in chromosome partitioning; PFAM `ParA`, `CbiA`, `AAA_31` | NCBI es más específica (HMM + EC). La descripción de eggNOG es el nombre de una superfamilia de ATPasas P-loop [CG: las tirosina-cinasas tipo Wzc pertenecen a ella]. Compatibles | Nomenclatura / superfamilia |
| QCY24676.1 | PLP-dependent aminotransferase family protein | COG1167 reguladores con HTH y dominio aminotransferasa; PFAM `Aminotran_1_2`, `GntR` | Los dos PFAM indican una arquitectura regulador + aminotransferasa [CG: tipo MocR/GabR]. Las dos descripciones son compatibles; eggNOG describe la arquitectura completa | Arquitectura de dominios |
| ADF40387.1 | LD-carboxypeptidase family protein; EC 3.4.17.3 | homologs of microcin C7 resistance protein MccF; PFAM `Peptidase_S66` | Ambas nombran la misma familia (S66). La discrepancia está en qué función representativa se elige (pared o resistencia), no en la proteína | Misma familia |
| ADF38684.1 | putative glutamine amidotransferase | Peptidase C26; PFAM `Peptidase_C26`; KO K07010 | Probablemente la misma familia descrita con dos nombres [CG]. No resoluble sin evidencia adicional | Probable nomenclatura |
| ADF39514.1 (644 aa) | bacillus transposase family protein | LXG domain of WXG superfamily; PFAM `LXG`, `Ntox15`, `PT-TG` | Los tres PFAM de eggNOG son coherentes con una toxina polimórfica LXG; NCBI (canalización antigua de DSM) da un nombre de transposasa. Los archivos favorecen ESTRES, pero no lo confirman | Probable error de anotación de una fuente |
| QCY28688.1 (plásmido) | MarR family transcriptional regulator | Replication protein; sin PFAM; COG S | Información insuficiente en ambas fuentes | Irresoluble con los datos |
| ADF40270.1 | ABC transporter, ATP-binding protein, C-terminal end | ATPases associated with a variety of cellular activities; PFAM `ABC_tran`; KO K01990 | **[C] Hueco en la lógica.** Las dos categorías son genéricas (TR_GEN y FUNC_GEN) y la regla de refinamiento solo se aplica cuando una de las dos es genérica. PFAM y KO de eggNOG son coherentes con NCBI | Hueco de la lógica |

**Valoración.**
- Solo 2 de los 8 casos son incompatibilidades reales o irresolubles: ADF39514.1 y QCY28688.1.
- 4 son de nomenclatura, familia o arquitectura: QCY24089.1, QCY24676.1, ADF40387.1 y ADF38684.1.
- 1 es una probable colisión de nombre: QCY28680.1.
- 1 es un hueco de la lógica: ADF40270.1.

NO_CONCL es una categoría prudente, pero mezcla tipos distintos de casos. **Recomendación (moderada):** añadir a la tabla una subcausa de NO_CONCL; añadir el par REG_TRANS–MET_AA a `COMPAT`; tratar el empate de dos categorías genéricas como TR_GEN si una de ellas es de transporte; y revisar a mano QCY28680.1 y ADF39514.1.

### 6.2 Discrepancias resueltas por nivel (19): casos relevantes

| Proteína | Resultado | Valoración con los archivos |
|---|---|---|
| **ADF37974.1** | MET_CARB (NCBI «glycosyl hydrolase, family 5», directa) frente a SENAL (eggNOG «Hydrolyzes cAMP to 5'-AMP…», general); secundaria SENAL | La descripción de eggNOG contradice sus propios campos: COG **G** (carbohidratos) y PFAM `Big_2`, `CBM9_1` (módulo de unión a carbohidrato). El resultado MET_CARB es coherente con los datos, pero se alcanzó por el nivel léxico (§5). La secundaria SENAL **no está respaldada** |
| ADF40493.1 | MET_CARB (eggNOG PduL, propanodiol) frente a MET_AA (NCBI «ethanolamine utilization protein») | Tiene KO K15024 y PFAM `PTAC`. Está en el bloque de etanolamina (BMD_3660, entre EutN BMD_3658 y EutM BMD_3661). El texto de eggNOG procede del nombre del grupo de ortólogos. Asignar «propanodiol» a una proteína dentro de un locus *eut* es una **sobreinterpretación probable de eggNOG** [I]. No se puede confirmar |
| QCY28504.1 | ESPOR frente a REG_TRANS | PFAM `MarR`, KO K09682, Preferred_name *hpr*. Las dos fuentes describen un regulador; ESPOR se debe al orden de las reglas (§4) |
| QCY24092.1 | TR_CARB frente a ENVOLT | Ver §4 («sugar translocase»). Probablemente ENVOLT |
| QCY28572.1 | MET_LIP frente a PROT | La descripción de eggNOG es el nombre del PFAM `PEMT`, y su `max_annot_lvl` es Clostridia. Es familia, no una actividad verificada |
| IS3 transposase frente a «DNA binding, DNA recombination» (4); HTH frente a «leucine-zipper of insertion element IS481» (3); Rha (1) | MOVIL | Resolución razonable. La descripción eggNOG del tipo «Molecular Function…» es un término GO genérico |

### 6.3 Proteínas hipotéticas en NCBI con función según eggNOG (110)

Se asignan en las tres series (NBRC cromosoma 50, plásmidos 20, DSM 40): 61 directas y 49 generales.

**Rasgos [O]:**
- 96 de 110 se anotan en el nivel Bacilli (`max_annot_lvl`). Las demás proceden de niveles amplios: Bacteria (6), Firmicutes (3), **Archaea (2)**, Clostridia (1) y Negativicutes (1).
- 43 de 110 descripciones son nombres de familia, dominio, COG o PFAM.
- 30 de 110 proteínas tienen menos de 100 aa.
- 11 tienen e-value > 1e-10 (1 > 1e-5).

**Casos de sobreinterpretación probable [R]:**
- ADF38115.1 (55 aa): la descripción de eggNOG es literalmente «amino acid», en el nivel Bacteria, y se asigna MET_AA (general).
- QCY28233.1 y QCY28266.1 (95–99 aa): «peptidyl-tyrosine sulfation», con grupo de ortólogos de nivel **Archaea**.
- QCY25658.1 y QCY25736.1: «chaperone-mediated protein folding» y «self proteolysis». Son nombres de términos GO, no descripciones de proteína.

**Lo que se puede afirmar:** eggNOG transfiere una anotación por ortología. **No se puede afirmar** que la proteína tenga esa función.

**Recomendación (moderada):** para las asignaciones que dependen solo de eggNOG,
- exigir coherencia con COG o PFAM de la misma fila, o rebajarlas a «general»;
- marcar las descripciones que son términos GO o nombres de COG o PFAM;
- excluir de las comparaciones las proteínas de menos de 50 aa, o señalarlas.

### 6.4 Conflictos que la Parte 2 no puede detectar [R]

Las reglas no leen PFAM, así que los conflictos entre el producto NCBI y el PFAM de eggNOG son invisibles cuando la `Description` es «-». En las asignadas hay 6 casos así. Cinco son coherentes (HTH_3 en reguladores XRE). El sexto es:

- **QCY27370.1**, «PTS mannose transporter subunit IID» (TR_CARB): 79 aa, predicción *ab initio* (GeneMarkS-2+), PFAM `Holin_SPP1`, clase 2. La clasificación del 2026-11-07 ya lo señaló como discordante dentro de una región de fago. Los datos locales apuntan a una holina mal nombrada [I]; no se puede confirmar.

## 7. Evaluación de las categorías funcionales

| Decisión | Evidencia de la auditoría | Valoración |
|---|---|---|
| **Glicosiltransferasas sin sustrato → FUNC_GEN** | Las 19 PARED → FUNC_GEN son todas GT (13 del cromosoma de NBRC y 6 de DSM). Coherente con la regla 5 | **Defendible**, pero muy influyente: si fueran ENVOLT, la categoría pasaría de 17 a 30 (6,6 %) en el cromosoma de NBRC y de 8 a 14 (3,9 %) en DSM. La lectura de ENVOLT depende de esta decisión y debe mencionarse siempre |
| **SMI1/KNR4 → NO_DET** | Los 13 casos DEFENSA → NO_DET son todos SMI1/KNR4. Además, 11 NO_DET tienen PFAM SUKH o SMI1 (7 del cromosoma de NBRC, 2 plasmídicas, 2 de DSM) | Defendible por la regla 5, porque el texto no nombra una función. Sensibilidad: ESTRES del cromosoma de NBRC subiría de forma apreciable si se aceptaran como inmunidad [CG] |
| **«replication protein» → ADN** | Las 5 son plasmídicas (CP035095–CP035100) y suponen la mitad de las 10 ADN plasmídicas. Lo mismo ocurre con «chromosome partitioning protein ParA» (3 plasmídicas → DIVERSAS) | **[R]** Es fiel al texto, pero engañoso en el contexto: en plásmidos estas proteínas son con mucha probabilidad de replicación y partición del plásmido [CG]. Recomendación: no reclasificar, pero señalar en la tabla las proteínas plasmídicas con texto «cromosómico» o «de replicación» y presentar ADN y DIVERSAS de los plásmidos con esa advertencia |
| **MOVIL separada de ADN** | 83 directas, sin falsos positivos detectados. La relación MOVIL–ADN está en `COMPAT` | Separación justificada y útil |
| **TR_GEN** (transporte sin sustrato + secreción) | 28 proteínas. Solo 2 se asignan como principal por la regla de secreción, TRG01 (QCY25577.1, QCY25716.1); la metodología dice «4» | Útil. Con tan pocas proteínas de secreción, la fusión está justificada |
| **FUNC_GEN** | 79 proteínas (NBRC 63, DSM 16) | Útil para no forzar procesos. Es una categoría de «nivel de información», no de función: conviene presentarla junto a NO_DET y no entre las funciones |
| **NO_CONCL frente a NO_DET** | Están bien separadas (§5). Pero NO_CONCL mezcla nomenclatura, huecos de la lógica e incompatibilidades (§6.1) | Conservar, con una subcausa |
| **ESTRES** (estrés + defensa + antagonismo) | Junta procesos distintos: estrés oxidativo, resistencia, toxinas e inmunidad | Aceptable con estos recuentos (35 en total). No subdividir salvo que el análisis lo requiera |
| **MET_INORG** (inorgánicos + P + S) | 7 proteínas | Heterogénea, pero útil. Con tan pocos casos, describir por locus |
| Categorías con menos de 5 proteínas por grupo (TRANSC_TRAD, MET_ENER, MET_COF, MET_NUC, DIVERSAS, MOTIL, MET_LIP) | — | Conservarlas como etiqueta está justificado, pero **no** compararlas por porcentajes |
| **Módulos repartidos entre categorías** | El bloque *eut* de DSM (BMD_3655–3672, 15 candidatas) queda en MET_AA 8, MET_CARB 2, SENAL 2, ESTRES 1 y NO_DET 2 | **[R]** Una clasificación por proteína fragmenta los sistemas funcionales. Para comparar entre cepas hace falta además una lectura por locus |

No se recomiendan nuevas subdivisiones. Los problemas detectados son de criterio de nivel y de presentación, no de granularidad.

## 8. Casos representativos

| Criterio evaluado | Caso | Comportamiento | Valoración |
|---|---|---|---|
| GT sin sustrato | QCY24069.1 «glycosyltransferase family 2 protein» | FUNC_GEN, general | Correcto según la regla 5 |
| Hidrolasa general | QCY26716.1 «histidine phosphatase family protein» + eggNOG «Phosphoglycerate mutase» | MET_CARB (refinamiento por eggNOG) | **[R]** La familia de histidina-fosfatasas incluye muchas fosfatasas que no son PGM [CG]; eggNOG puede ser demasiado específico |
| SMI1/KNR4 | «SMI1/KNR4 family protein» + «SMI1-KNR4 cell-wall» | NO_DET | Coherente con la regla 5 |
| MarR/TetR | QCY25123.1 «XRE family…» + eggNOG «sequence-specific DNA binding» | REG_TRANS, general (refinamiento) | Correcto |
| MarR con descripción de esporulación | QCY28504.1 | ESPOR | Dependiente del orden (§4) |
| Elementos móviles | «ISL3 family transposase» (10) | MOVIL, directa | Categoría correcta; nivel discutible (§5) |
| Replicación en plásmido | QCY28367.1 «replication protein» (CP035095.1) | ADN, general | Fiel al texto, engañoso en el contexto (§7) |
| Hipotética + eggNOG | QCY28610.1 + «Spore germination protein» | ESPOR, directa, solo eggNOG | Aceptable; marcado |
| Hipotética + eggNOG vaga | ADF38115.1 (55 aa) + «amino acid» | MET_AA | Sobreinterpretación probable |
| Contradictoria | QCY28680.1 MobA | NO_CONCL | Prudente; los datos locales favorecen MOVIL |
| Asociación general de una actividad concreta | «diguanylate cyclase» | SENAL, general | Nivel inconsistente con «catalase» → directa |
| Posiblemente demasiado específica | QCY27370.1 «PTS mannose IID» (79 aa, PFAM `Holin_SPP1`) | TR_CARB, directa | Probable error de la anotación de origen; el método no puede detectarlo |

## 9. Cruce con presencia-ausencia

Datos de `category_by_pa_class.tsv` y recálculo propio.

**Proteínas con función asignada por clase [O]** (asignadas / total; asignada = ni NO_DET ni NO_CONCL):

| Grupo | 1a | 1b | 1c | 1_ind | 2 | 3 | 4 | 0 |
|---|---|---|---|---|---|---|---|---|
| NBRC cromosoma | 5/8 | 23/66 | 13/24 | — | **140/257 (54 %)** | 9/9 | 37/91 | — |
| NBRC plásmidos | — | — | — | — | — | — | — | 165/278 |
| DSM 319 | 7/10 | **3/131** | 29/58 | 0/5 | **75/121 (62 %)** | 5/6 | 13/31 | — |

**Qué aporta la clasificación funcional [I]:**
1. **La mayor proporción de NO_DET en DSM no es general.** Se concentra en la clase 1b: 128 de las 226 NO_DET de DSM son 1b, y en esa clase solo 3 de 131 proteínas tienen función. Son ORF casi siempre cortos y con correspondencia en una región no anotada de NBRC. **En la clase 2 ocurre lo contrario: DSM tiene más proteínas con función que NBRC** (62 % frente a 54 %).
2. **Varias categorías «diferenciales» tienen correspondencia genómica en la otra cepa.**
   - ESPOR del cromosoma de NBRC: 10 de 15 son de clase 1 o 3. ESPOR de DSM: 6 de 7.
   - TR_SOLUT de DSM: 5 de 12 son de clase 1 o 3.

   La «diferencia funcional» en esos casos refleja anotación, fragmentación o paralogía, no ausencia de señal genómica.
3. **La clase 2 concentra las diferencias metabólicas.** MET_CARB de DSM tiene 12 de 12 en clase 2; MET_CARB del cromosoma de NBRC, 9 de 10; TR_CARB de NBRC, 6 de 7. Son las candidatas más pertinentes para una revisión posterior.
4. **Los plásmidos (clase 0) no son comparables.** Sus categorías dominantes (MOVIL, REG_TRANS, ESTRES, FUNC_GEN) describen el contenido plasmídico, no una diferencia con DSM, cuyos plásmidos no están ensamblados.

## 10. Evaluación de la comparación entre cepas

Para cada afirmación de `functional_comparison.md` §4, se separan (1) lo observado en los recuentos, (2) la interpretación descriptiva razonable y (3) las hipótesis que necesitarían evidencia adicional.

| Afirmación | (1) Observado | (2) Interpretación razonable | (3) Requiere evidencia | Respaldo |
|---|---|---|---|---|
| Más NO_DET en DSM (62 % frente a 50 %) | Correcto | Se debe sobre todo a la clase 1b y a la anotación asimétrica: el 69 % de los productos de DSM son hipotéticos y solo hay fila eggNOG para el 68 %. En la clase 2 la relación se invierte | — | **Respaldada**, si se acompaña del desglose por clase (falta en el informe) |
| MOVIL 39 (cromosoma de NBRC) frente a 3 (DSM) | Correcto. NBRC: 20 en clase 2, 16 en clase 4, 9 solo por eggNOG | Compatible con las regiones de fago e islas de la sintenia | Si DSM tiene proteínas móviles anotadas como hipotéticas (hay 10 NO_DET con PFAM de fago o defensa, todas de NBRC; en DSM no aparece ninguna) | **Respaldada** como diferencia de contenido anotado |
| REG_TRANS más frecuente en plásmidos | Correcto. 19 de 23 (cromosoma de NBRC) y 10 de 12 (DSM) son generales | Descriptiva | — | Respaldada, con poco contenido funcional |
| TR_CARB solo en NBRC (7) | Correcto en recuento | Un bloque PTS de 4 genes (EQG57_16905–16920: galactitol IIB ×2, IIC, y IIA) más un EIIBCA de β-glucósido (EQG57_17595). Los otros 2 son discutibles (QCY27370.1, EQG57_23275; QCY24092.1, EQG57_05655). 5 de 7 tienen KO y ninguno está en el proteoma de DSM | Que DSM carezca de transporte de galactitol | **Parcial**: presentar como ~2 loci, no como 7 funciones |
| MET_INORG: 6 (DSM) frente a 1 | Correcto | Núcleo en clase 2: fosfonatos (BMD_3230–3231, un locus) y taurina (BMD_3325). TQO DoxD sale de una hipotética, solo eggNOG, clase 4; la sulfurtransferasa es un término GO en una «putative lipoprotein» de clase 1c; arseniato reductasa, clase 1c | Ausencia de esas rutas en NBRC | **Parcial**: ~2 loci en clase 2 |
| TR_SOLUT: 12 (DSM) frente a 7 | Correcto | Solo 6 de 12 son de clase 2 (3 de ellas, un operón de aminoácidos ramificados). 4 de 12 tienen algún KO en el proteoma de NBRC | — | **Débil** como diferencia |
| MET_AA: 12 (DSM) frente a 6 | Correcto | 8 de 12 son el bloque *eut* (un locus). 4 de 12 tienen algún KO en NBRC | Que NBRC no use etanolamina | **Parcial**: una diferencia de un bloque, no de 12 funciones |
| MET_CARB similar (12 frente a 10) | Correcto | DSM: ~6 loci (cluster *iol* BMD_3460–3469: 4 genes; BMD_3506–3507: 2 textos de dominio; 2 genes del bloque *eut*; GH31; glucuronato isomerasa; piruvato quinasa; GH5 discrepante). 6 de 12 tienen algún KO en el proteoma de NBRC | — | Respaldada como descripción, con desglose por locus |
| ENVOLT, PROT y ESPOR más en NBRC | Correcto | ENVOLT depende de la decisión sobre las GT (§7). PROT es mayoritariamente general (11 de 12). ESPOR tiene 10 de 15 en clase 1 o 3 | — | **Débil**, salvo ENVOLT de clase 2: 15 de 17, de las que 9 forman el bloque EQG57_05650–05820 |

**Factores que explican parte de las diferencias** (todos están presentes en los datos):
- **Anotación asimétrica.** Mayor proporción de hipotéticas en DSM y menor cobertura de eggNOG.
- **Fragmentación y ORF cortos.** Las clases 1b y 1c concentran la NO_DET de DSM.
- **Ensamblaje.** DSM no tiene plásmidos.
- **Origen cromosómico o plasmídico.** Se trata bien al separar los grupos.
- **Tamaño de los conjuntos.** Los porcentajes se calculan por grupo, lo que es correcto, pero los recuentos son pequeños.
- **Recuento por gen y no por locus.** Este factor no está corregido y es el que más distorsiona.
- **Presencia de KO en la otra cepa.** La comparación funcional no comprueba que la función falte en la otra cepa.

`functional_comparison.md` ya advierte que las diferencias no implican capacidad metabólica. Esta auditoría añade que **varias diferencias destacadas se apoyan en uno o dos loci**.

## 11. Hallazgos priorizados

| ID | Hallazgo | Tipo | Prioridad |
|---|---|---|---|
| H1 | El nivel directa/general es léxico y por regla. 60 directas son de familia o dominio; hay generales con actividad concreta; esto condiciona 19 resoluciones y la figura 2 (§5) | [C] | **Alta** |
| H2 | Las diferencias destacadas se presentan por gen, sin agregar por locus y mezclando clases. Varias se reducen a 1–3 loci; TR_CARB incluye 2 asignaciones discutibles (§10) | [C]/[R] | **Alta** |
| H3 | Secundarias erróneas por subcadena (ADF40514.1, QCY28429.1, ADF40909.1) y secundarias de metabolismo derivadas de transportadores (14) | [C] | Moderada |
| H4 | `AraC` sin límite de palabra coincide con «uncharacterized»; también `peptide`, `methionine`, `cysteine` (§4) | [C] latente | Moderada |
| H5 | NO_CONCL mezcla nomenclatura (4), colisión de nombre (1), hueco de la lógica (1) e incompatibilidad (2) | [C] | Moderada |
| H6 | PFAM no se usa: conflicto oculto (QCY27370.1) y señal funcional ignorada en NO_DET (SUKH/SMI1 11; fago, Rep, toxinas y R-M 10) | [R] | Moderada |
| H7 | Asignaciones solo por eggNOG con descripciones vagas, GO o de nivel taxonómico amplio (ADF38115.1, QCY28233.1, QCY28266.1) | [R] | Moderada |
| H8 | «replication protein» y ParA plasmídicas → ADN y DIVERSAS: fiel al texto, engañoso en el contexto | [R] | Moderada |
| H9 | Precedencias decididas por el orden de `rules.py` sin una tabla explícita (ESPOR > REG, EST > TR, DIV > ESPOR) | [O] | Menor |
| H10 | Errores documentales: 971 frente a 973; motivo MOVIL → NO_DET; revisión de textos sobredeclarada; nombre de columna (§3); «4» proteínas de secreción frente a 2 asignadas por TRG01 (§7) | [C] | Menor |
| H11 | Asignaciones por `Preferred_name` (3: *gvpT*, *larC*, *iolH*) con nivel directo a partir de un símbolo | [O] | Menor |
| H12 | Criterios provisionales de especificidad de la fase 1 aplicados sin decisión del usuario (documentados) | [O] | Menor |

**No se encontró ningún error crítico.** Las cifras, la trazabilidad y la reproducibilidad del cálculo son correctas.

## 12. Recomendaciones metodológicas

No se han implementado. Requieren autorización.

1. **(H1) Redefinir el nivel de evidencia sobre el texto.**
   - Usar una lista explícita de marcadores (familia, dominio, «-like», nombres COG o PFAM, términos GO) que fuerzan «general».
   - Exigir actividad con sustrato o símbolo con función para «directa».
   - Hasta entonces, renombrar las etiquetas y no usarlas como especificidad ni confianza.
2. **(H2) Presentar la comparación entre cepas:**
   - por **locus o bloque**, además de por gen;
   - con desglose por **clase de presencia-ausencia** (al menos clase 2 frente a clases 1/3 frente a 4);
   - marcando las proteínas cuyo KO está en el proteoma de la otra cepa (`integrated_proteins.tsv`).
3. **(H3, H4) Corregir los patrones.**
   - Límites de palabra en `AraC`, `peptide`, `methionine` y `cysteine`.
   - Derivar las secundarias solo de reglas de la misma naturaleza: no de metabolismo a partir de transporte ni a partir del donador de un grupo.
4. **(H5) Subcausa en NO_CONCL.**
   - Añadir REG_TRANS–MET_AA y ENVOLT–PROT a `COMPAT`.
   - Tratar como TR_GEN el empate TR_GEN/FUNC_GEN.
   - Revisión manual documentada de QCY28680.1 y ADF39514.1.
5. **(H6, H7) Capa de verificación con PFAM y COG de eggNOG, como comprobación y no como asignación.**
   - Marcar los conflictos entre producto y PFAM.
   - Exigir coherencia COG/PFAM para las asignaciones que dependen solo de eggNOG.
   - Señalar las descripciones tipo GO o COG y los niveles taxonómicos amplios.
6. **(H8) Marca contextual** para las proteínas plasmídicas con texto de replicación o partición cromosómica, sin reclasificarlas.
7. **(H9, H10) Documentación.**
   - Tabla de precedencias.
   - Corregir el 971, el motivo MOVIL → NO_DET y la frase sobre la revisión de textos.
   - Guardar la tabla de equivalencias del crosswalk.
8. **Decisiones que debe tomar el usuario:** GT → FUNC_GEN o ENVOLT; SMI1/KNR4 → NO_DET o ESTRES; criterios de especificidad de la fase 1.

Las recomendaciones 1–6 implicarían una **nueva ejecución** de la clasificación en una carpeta nueva, sin sobrescribir la Parte 2. Las 3–6 cambian pocas asignaciones; la 1 cambia la distribución directa/general, pero no las categorías principales, salvo en las discrepancias resueltas por nivel.

## 13. Limitaciones de la auditoría

- **Falta de independencia.** La auditoría la realizó el mismo agente que construyó la Parte 2. Se compensó recalculando todo desde los registros y buscando patrones de forma sistemática, pero conviene una revisión del usuario o del director.
- **Solo archivos locales.** No se consultaron bases externas. Las afirmaciones marcadas [CG] (por ejemplo, longitudes típicas o pertenencia a superfamilias) no están verificadas con estos archivos y solo orientan la revisión.
- **Casos no revisados uno a uno.** Las 1095 proteínas no se revisaron individualmente; se priorizaron las reglas, las discrepancias y las categorías que sostienen las diferencias destacadas. Pueden quedar errores en textos poco frecuentes.
- **Figuras.** Se comprobaron por inspección visual contra las tablas; los SVG no se analizaron automáticamente.
- **Contexto génico.** Se usó de forma descriptiva (bloque *eut*, cluster *iol*) para valorar la agregación por locus, no para asignar funciones.

## 14. Conclusión

**La clasificación funcional de la Parte 2 es íntegra, trazable y reproducible.** Sus categorías principales son conceptualmente coherentes y aplican bien las reglas de la fase: no asignar función a hipotéticas, no convertir familias en procesos y separar el mobiloma. **Puede usarse como herramienta descriptiva con ajustes puntuales**, sin necesidad de reconsiderar la metodología. Los ajustes son:

- **Antes de usarla en la redacción del TDG:**
  - (a) redefinir o renombrar el nivel directa/general (H1);
  - (b) presentar las diferencias entre cepas por locus y por clase de presencia-ausencia, con las asignaciones discutibles señaladas (H2);
  - (c) corregir los patrones y las secundarias erróneas (H3, H4).
- **Recomendables:** subcausa de NO_CONCL, capa de verificación con PFAM y COG, y marca contextual para los plásmidos (H5–H8).
- **Decisiones pendientes del usuario:** GT, SMI1/KNR4 y criterios de especificidad.

Con esos ajustes, la clasificación es defendible como **descripción organizada de las anotaciones disponibles**, no como evidencia de diferencias funcionales o metabólicas entre NBRC 15308 y DSM 319.
