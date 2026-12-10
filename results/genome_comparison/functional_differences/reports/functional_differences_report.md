# Caracterización funcional comparativa de las proteínas candidatas NBRC 15308 / DSM 319 — informe

- **Fecha:** 2026-11-07
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`. Sin operaciones Git.
- **Script:** `results/genome_comparison/functional_differences/scripts/classify_functions.py` (python 3.11.14, pandas 2.3.3; ejecutar con `python -I`).
- **Estado:**
  - Clasificación funcional **descriptiva y basada en reglas**.
  - Sin enriquecimiento estadístico, sin hipótesis evolutivas y sin integración con iJA1121.
  - Sin revisión manual proteína por proteína: solo una auditoría de las reglas (§3.4).

Marcas: **[O]** observado en las tablas · **[I]** interpretación preliminar · **[P]** propuesta pendiente de aprobación.

**Unidades.**
- «Proteínas» cuenta cada proteína una vez, por su categoría **principal**.
- «Asignaciones» incluye además las categorías **secundarias**: una proteína puede contar en varias categorías y esas columnas no suman el total.

## 1. Objetivo y alcance

Agrupar las 1095 proteínas candidatas en categorías funcionales comprensibles y describir cómo se distribuyen por cepa y por clase de presencia-ausencia. Se responden cinco preguntas:

- qué funciones hay;
- cuáles predominan;
- cuáles se comparten;
- cómo cambia el panorama según la clase;
- qué grupos parecen diferencias de contenido y cuáles diferencias de anotación.

Las clases no se agrupan como «genes exclusivos»:

| Clase | Lectura que se aplica |
|---|---|
| 1a, 1b, 1c, 1_indeterminado | Hay correspondencia en el locus esperado; la diferencia es de anotación (1b), de integridad (1c) o de similitud por debajo de los umbrales MMseqs2 (1a) |
| 2 | Sin señal detectable en el locus esperado: **posible** diferencia de contenido, no demostrada |
| 3 | Homólogo en otro locus |
| 4 | No concluyente |
| 0 | Plásmidos NBRC; no se comparan con DSM |

## 2. Entradas (solo lectura)

| Archivo | Uso | md5 |
|---|---|---|
| `functional_presence_absence/tables/integrated_proteins.tsv` | Clase de presencia-ausencia y anotación eggNOG por proteína | `7c72e2dc3d3b5e4e9821921573bfe940` |
| `eggnog/NBRC_15308.emapper.annotations` | Anotación de los vecinos; OG y KO del proteoma completo | `f55e6670ca322f2eb53ae795771471cb` |
| `eggnog/DSM_319.emapper.annotations` | Ídem, DSM | `f427e1981ae818709a1728fd2ca83c83` |
| `eggnog/kegg_br08901.json` | Nivel B de las rutas KEGG | `4ed3c0c3b6ec110c399b26adf92cdaba` |
| `data/genomes/gbff_synteny/NBRC_15308.gbff` | Orden de las CDS (contexto génico) | `4652b885fc5b85ba1f86506f8179fa34` |
| `data/genomes/gbff_synteny/DSM_319.gbff` | Ídem, DSM | `cf74003de3231d4b51dc472836e5a474` |

Rutas relativas a `results/genome_comparison/`, salvo los GBFF. Los md5 son idénticos antes y después de la ejecución.

**Controles** (`tables/consistency_checks.tsv`): 19 controles, 19 OK, sin inconsistencias que afecten la comparación. [O]

- 1095 filas sin duplicados.
- Las 8 clases presentes.
- Description, Preferred_name, COG, KO, PFAMs y KEGG_TC de la tabla integrada idénticos a los archivos eggNOG.
- Todas las candidatas tienen CDS en el GBFF y su `locus_tag` coincide.
- Cada proteína tiene exactamente una categoría principal y la suma da 1095.

## 3. Metodología

### 3.1 Categorías

Se partió de la estructura propuesta y se añadieron **tres categorías** [P], porque muchas proteínas no encajaban sin forzarlas:

| Código | Categoría | Motivo del ajuste |
|---|---|---|
| CARB | Metabolismo de carbohidratos | — |
| AA | Metabolismo de aminoácidos | — |
| NUC | Metabolismo de nucleótidos | — |
| LIP | Metabolismo de lípidos | — |
| COF | Metabolismo de cofactores y vitaminas | — |
| **OMET** | Metabolismo energético, redox y de otros compuestos (C, N, P, S) | Etanolamina/BMC, fosfonatos, taurina y oxidorreductasas no encajan en las categorías metabólicas iniciales |
| PARED | Pared celular y envoltura | — |
| TRANS | Transporte de nutrientes, metabolitos e iones | — |
| REG | Regulación y señalización | — |
| ESTRES | Estrés y respuesta ambiental | — |
| ESPOR | Esporulación y germinación | — |
| MOTIL | Motilidad, quimiotaxis y estructuras celulares | — |
| COMP | Competencia y comunicación celular | — |
| **DEFENSA** | Defensa, antagonismo y resistencia | Restricción-modificación, toxinas LXG/Rhs, proteínas de inmunidad y resistencia a antimicrobianos son numerosas y no son «estrés» |
| **INFO** | Replicación, reparación, expresión génica y división | ADN polimerasas, helicasas, FtsK/SpoIIIE y proteínas ribosómicas no tenían categoría |
| MOVIL | Elementos móviles, fagos y transferencia genética | — |
| OTRAS | Otras funciones (actividad general sin sustrato o proceso definido) | — |
| DESC | Función desconocida o insuficientemente caracterizada | — |

### 3.2 Reglas de asignación

`tables/classification_rules.tsv` lista 70 reglas con su categoría, subcategoría, nivel, campos y patrón.

- **Campos evaluados:**
  - `Description` y `Preferred_name` de eggNOG;
  - `product` de NCBI (PGAP), salvo «hypothetical protein»;
  - `PFAMs`.
- **Apoyo adicional:** KO, EC, KEGG_TC y la ruta KEGG del KO, con el filtro del 2026-10-20 y sin mapas eucariotas ni quorum sensing, biofilm o dos componentes.
- **Nivel de cada regla:** «específica» (función concreta, p. ej. *glucuronate isomerase*, *Phosphotransferase system, galactitol-specific*) o «genérica» (actividad sin sustrato o proceso, p. ej. *Glycosyl transferase family 2*, *Acetyltransferase (GNAT)*, *SMI1/KNR4*).
- **Mayúsculas:** los símbolos de genes (`manA`, `thiT`, `livM`) y los acrónimos de familia (`AraC`, `TetR`, `GNAT`) se evalúan distinguiendo mayúsculas, para evitar coincidencias dentro de palabras («Unch**arac**terised», «**tetr**acycline»).
- **Categoría principal:** la de la regla con mayor prioridad, en este orden:
  1. reglas específicas antes que genéricas;
  2. coincidencias en la descripción o el nombre eggNOG antes que las basadas solo en PFAM o en el producto NCBI;
  3. el orden de la lista de reglas.
- **Categorías secundarias:** las demás reglas que coincidieron y la categoría derivada de la ruta KEGG. Se conservan porque una proteína puede tener varias funciones (p. ej., PTS → TRANS + CARB).
- **Sin coincidencias:**
  - si hay una ruta KEGG o KEGG_TC, se usa (confianza media);
  - si no, si la descripción indica función desconocida o un dominio genérico, la proteína es DESC;
  - si no, se usa la letra COG distinta de S/R (confianza baja).
- **DESC** se subdivide en: `sin_fila_eggnog`, `solo_ortologo_eggnog`, `hipotetica_o_DUF`, `dominio_generico`, `COG_S_o_R` y `sin_descripcion_informativa`.

### 3.3 Confianza

| Nivel | Criterio |
|---|---|
| alta | Regla específica sobre la descripción eggNOG o el producto NCBI **y** apoyo independiente: KO/EC/TC, ruta KEGG concordante o coincidencia en eggNOG y NCBI a la vez |
| media | Regla específica sin ese apoyo; asignación por ruta KEGG; o regla específica solo sobre nombre o PFAM con KO de apoyo |
| baja | Regla genérica; asignación solo por COG; solo nombre o PFAM sin apoyo; o **discordancia entre fuentes** |

**Discordancia:** dos reglas específicas de categorías incompatibles basadas en campos distintos (p. ej., producto NCBI frente a PFAM). Hay 3 casos (§7). Además, `notas_confianza` señala:

- solo producto NCBI (42 proteínas);
- COG no concordante;
- presencia de términos de función desconocida;
- posible fragmento (1c o cobertura parcial);
- proteína corta.

### 3.4 Auditoría de las reglas

La primera versión se revisó proteína por proteína en todas las categorías asignadas. Se corrigieron estos errores sistemáticos antes de generar los resultados:

- coincidencias insensibles a mayúsculas dentro de palabras;
- reglas genéricas que ganaban a específicas;
- «Two-component *E. faecalis* cytolysin» clasificada como sistema de dos componentes;
- aroE («aromatic amino acids») clasificada como compuestos aromáticos;
- «glycosyl hydrolase» sin regla de carbohidratos;
- «tetR family» confundida con resistencia a tetraciclina;
- funciones no captadas: VirD4, Imm/SUKH, Replication-relaxation, HK97, XhlA, anclaje a pared.

### 3.5 Contexto génico

- **Orden de las CDS:** se toma de los GBFF (solo CDS con `protein_id`; las CDS pseudo no rompen las rachas).
- **Vecinos:** para cada candidata se registran las 3 CDS vecinas a cada lado con su nombre o descripción eggNOG (`contexto_vecinos_pm3`; `*` marca vecinas candidatas).
- **Rachas:** son candidatas adyacentes sin genes intermedios (`racha_id`, `racha_n`).
- **El contexto no se usa para asignar.** En las proteínas DESC de rachas ≥ 3 se anota `categoria_sugerida_por_contexto` cuando al menos dos vecinas de la racha comparten una categoría con confianza alta o media. Hay 130 sugerencias: MOVIL 95, ESPOR 12, TRANS 10 y otras.

### 3.6 Funciones compartidas y diferenciales

Se compararon dos niveles, KO y grupo ortólogo eggNOG del nivel Bacilli (`OG_Bacilli`, 91061). Para cada uno se registra:

- si aparece en candidatas de ambas cepas o de una sola;
- si está en el **proteoma completo** de la otra cepa (columnas `en_proteoma_*`).

## 4. Resultados por cepa [O]

`tables/category_by_strain.tsv`. Proteínas por categoría principal (% de las candidatas de la cepa) y asignaciones totales (principal + secundarias):

| Categoría | NBRC (733) | NBRC cromosoma / plásmidos | NBRC asignaciones | DSM (362) | DSM asignaciones |
|---|---|---|---|---|---|
| CARB | 10 (1,4 %) | 10 / 0 | 28 | 9 (2,5 %) | 21 |
| AA | 14 (1,9 %) | 7 / 7 | 30 | 7 (1,9 %) | 15 |
| NUC | 6 (0,8 %) | 3 / 3 | 7 | 2 (0,6 %) | 3 |
| LIP | 8 (1,1 %) | 7 / 1 | 9 | 0 | 1 |
| COF | 2 (0,3 %) | 1 / 1 | 6 | 5 (1,4 %) | 8 |
| OMET | 14 (1,9 %) | 5 / 9 | 22 | 18 (5,0 %) | 25 |
| PARED | 33 (4,5 %) | 31 / 2 | 36 | 15 (4,1 %) | 15 |
| TRANS | 32 (4,4 %) | 24 / 8 | 46 | 25 (6,9 %) | 35 |
| REG | 65 (8,9 %) | 30 / 35 | 75 | 20 (5,5 %) | 20 |
| ESTRES | 12 (1,6 %) | 5 / 7 | 15 | 6 (1,7 %) | 6 |
| ESPOR | 22 (3,0 %) | 15 / 7 | 22 | 7 (1,9 %) | 7 |
| MOTIL | 4 (0,5 %) | 3 / 1 | 6 | 3 (0,8 %) | 3 |
| COMP | 1 (0,1 %) | 1 / 0 | 1 | 2 (0,6 %) | 2 |
| DEFENSA | 26 (3,5 %) | 18 / 8 | 28 | 9 (2,5 %) | 11 |
| INFO | 20 (2,7 %) | 7 / 13 | 32 | 0 | 1 |
| MOVIL | 91 (12,4 %) | 42 / 49 | 94 | 3 (0,8 %) | 5 |
| OTRAS | 55 (7,5 %) | 34 / 21 | 109 | 9 (2,5 %) | 37 |
| DESC | 318 (43,4 %) | 212 / 106 | — | 222 (61,3 %) | — |
| **Total** | **733** | 455 / 278 | | **362** | |

**Confianza** (`tables/confidence_by_category.tsv`): alta 253, media 155, baja 147 (NBRC 120, DSM 27), DESC 540.

- Las categorías con más proporción de confianza baja son OTRAS (todas, por definición) y DEFENSA (20 de 35, sobre todo los dominios SMI1/KNR4).
- TRANS (44 de 57 alta), REG (48 de 85 alta) y MOVIL (43 de 94 alta) son las más sólidas.

Observaciones:

- Más de la mitad de las candidatas DSM (61,3 %) y el 43,4 % de las NBRC no tienen función definida.
- En DSM, 191 de las 222 DESC no tienen fila eggNOG o solo tienen ortólogo. 127 de ellas están en la clase 1b.
- **NBRC:** las categorías más numerosas son MOVIL, REG, OTRAS, PARED y TRANS. En MOVIL y REG, más de la mitad está en plásmidos (49 de 91 y 35 de 65).
- **DSM:** TRANS, REG, OMET y PARED.
- **Solo en candidatas NBRC:** LIP e INFO. INFO está sobre todo en plásmidos.
- **En proporción, más en DSM:** OMET (5,0 % frente a 1,9 %) y COF (1,4 % frente a 0,3 %).

## 5. Resultados por clase de presencia-ausencia [O]

`tables/category_by_class_NBRC.tsv`, `category_by_class_DSM.tsv` y `category_by_class_long.tsv` (proteínas, categoría principal). Proteínas con función asignada, es decir, no DESC:

| Clase | NBRC | DSM |
|---|---|---|
| 1a | 4 de 8 | 7 de 10 |
| 1b | 23 de 66 | 3 de 131 |
| 1c | 14 de 24 | 31 de 58 |
| 1_indeterminado | — | 0 de 5 |
| 2 | 152 de 257 | 80 de 121 |
| 3 | 9 de 9 | 5 de 6 |
| 4 | 41 de 91 | 14 de 31 |
| 0 | 172 de 278 | — |

### A. Clase 2: sin señal en el locus esperado

**DSM (80 asignadas).** Por categoría:

| Categoría | Proteínas |
|---|---|
| OMET | 15 |
| TRANS | 16 |
| REG | 11 |
| CARB | 9 |
| PARED | 7 |
| COF | 5 |
| AA | 4 |
| DEFENSA | 4 |
| OTRAS | 5 |
| ESTRES, ESPOR, MOVIL, NUC | 1 cada una |

Rachas contiguas (`tables/contiguous_functional_groups.tsv`):

- BMD_3657–3664 y BMD_3667–3672: etanolamina / microcompartimentos BMC (eutN, eutL, eutC, eutH, BMC; ANTAR y pdtaS como reguladores). 14 proteínas, todas de clase 2.
- BMD_3229–3231: fosfonatos (phnW, phnX).
- BMD_3419–3422: lar (larB, larC, NAD sintasa).
- BMD_3460–3462: inositol (iolH, iolG) y transportador MFS.
- BMD_2940–2942: transportador ABC de aminoácidos ramificados (livM y compañeras).
- BMD_1807–1819: 13 proteínas: ycnJ/CopC, ycnI, ycgQ, ycgR.
- BMD_3505–3507: MFS y yvkC.
- BMD_1109–1121: transporte multidroga (hetA), asnB, glicosiltransferasas y biosíntesis de polisacárido. Clases 2, 1a y 4.

**NBRC (152 asignadas).** Por categoría:

| Categoría | Proteínas |
|---|---|
| PARED | 26 |
| MOVIL | 21 |
| OTRAS | 21 |
| REG | 18 |
| TRANS | 18 |
| DEFENSA | 15 |
| CARB | 9 |
| AA | 5 |
| INFO | 5 |
| OMET | 4 |
| ESTRES | 3 |
| LIP | 3 |
| ESPOR | 2 |
| COF, MOTIL | 1 cada una |

Rachas contiguas:

- EQG57_05650–05825, en varias rachas: azúcares de superficie y ácidos teicoicos (tuaG, tagGH, gmd, fcl, manA, glicosiltransferasas, heparinasa).
- EQG57_16905–16925: PTS de galactitol (gatC y subunidades IIB).
- EQG57_23230–23535: **62 proteínas contiguas de clase 2** con proteínas de fago, transposasas, reguladores y xhlA.
- EQG57_14105–14135, 14400–14415 y 14505–14555: proteínas de inmunidad (SMI1/KNR4, Imm47/48, SUKH) y toxinas.
- EQG57_01355–01370: pdxA.
- EQG57_18710–18725: racD y reguladores.

**KO en el proteoma de la otra cepa, dentro de la clase 2** (proteínas con KO):

| Cepa | KO ausente del otro proteoma | KO presente en otra proteína de la otra cepa |
|---|---|---|
| DSM | 37 (OMET 12, TRANS 8, REG 4, CARB 3, COF 3…) | 14 (CARB 6, OMET 2, TRANS 2…) |
| NBRC | 38 (TRANS 10, PARED 6, MOVIL 5, OTRAS 5…) | 15 |

En DSM, 6 de las 9 proteínas CARB de clase 2 tienen un KO que sí existe en NBRC en otra proteína.

### B. Clases 1: correspondencia en el locus esperado

**DSM (41 asignadas; 31 en 1c).**

- ESPOR 6: germinación gerKA/gerKB (5, todas 1c) y un regulador Stage 0 (1b).
- REG 8: reguladores LysR, MerR-like, sigma-54, cAMP-binding; todos 1c.
- DEFENSA 5: LXG, Rhs/vgr, tet3 y MccF (1c); desaminasa tipo toxina (1a).
- PARED 5, TRANS 3, OTRAS 3, ESTRES 2 (proteína de choque frío 1a, arsC 1c), AA 2.
- COMP 2: comGA, dprA; ambas 1c.
- MOTIL 3: flagelina flaA (1a), un fragmento de flagelina (1c) y gvpT (1b).

**NBRC (41 asignadas).**

- ESPOR 10: reguladores Spo0E-like, cotD, SpoV, YjcZ, gerPA, gerK, SpoIVA-like. En su mayoría 1b.
- REG 5, TRANS 5 (putP, AbgT, bglP, canal mecanosensible), PARED 4.
- INFO 2: rpmJ/bL36 (1b) y FtsJ.
- NUC 2: nrdA ×2 (1c). LIP 2.
- ESTRES 1: katE (1c).

**Función compartida en el locus:** la flagelina (K02406) es la única función que aparece como 1a en ambas cepas (fliC en NBRC, flaA en DSM).

### C. Clase 3: homólogo en otro locus

- **NBRC (9):** dgoD (CARB), aminotransferasa (AA), nitrilasa (OMET), holina y amidasa de fago (MOVIL, PARED), reguladores (REG 2), yvaM.
- **DSM (5):** yugO (transporte de K⁺), proteína de unión a soluto, yeaB (TRANS 3), pbpF (PARED) y flavodoxina (OMET).

### D. Clase 4: no concluyente

- **NBRC (41 asignadas de 91):** MOVIL 18. Incluye la racha EQG57_11230–11350, con 14 proteínas de fago (terminasa, portal, cápside, cola, tape measure, holina) en clase 4 (23) y 3 (2). También REG 5 y ESPOR 3 (Spo0E-like).
- **DSM (14 de 31):** TRANS 3, ESTRES 3 (yoqW ×2, respuesta SOS; proteína de resistencia a cromato), PARED 2.

### E. Clase 0: plásmidos NBRC (descrita aparte, sin comparar con DSM)

172 asignadas de 278:

- REG 35: reguladores transcripcionales 30, entre ellos varias copias de sinR/SinI, hpr, MerR, XRE, TetR y ArsR.
- MOVIL 49: transposasas 21, replicación y mantenimiento del plásmido 12, integrasas y resolvasas 10, conjugación y movilización 5.
- OTRAS 21 e INFO 13: polC, polYB, helicasas, FtsK/SpoIIIE.
- OMET 9 (oxidorreductasas genéricas en su mayoría), AA 7 (prolina racemasa, ornitina ciclodeaminasa, homoserina deshidrogenasa, glutamato sintasa).
- DEFENSA 8: endonucleasas de restricción, citolisina de dos componentes, exportador de policétidos.
- TRANS 8, ESPOR 7 (gerKB, SpoIIP, YhcN, Spo0E-like, lytB) y ESTRES 7 (Hsp20 ×2, rubreritrina, alquil-hidroperoxidasa, «stress protein»).

## 6. Funciones compartidas y diferenciales [O]

`tables/shared_vs_strain_specific_functions.tsv` y `subcategory_by_strain_class.tsv`:

| Nivel | Total | En candidatas de ambas cepas | Solo candidatas NBRC (de ellas, en el proteoma DSM) | Solo candidatas DSM (de ellas, en el proteoma NBRC) |
|---|---|---|---|---|
| KO | 183 | 4 | 114 (45) | 65 (25) |
| OG_Bacilli | 663 | 7 | 448 (30) | 208 (29) |

- **KO en candidatas de ambas cepas:**
  - flagelina K02406 (1a / 1a);
  - gerKB K06296 (NBRC 1c y 0 / DSM 1c ×5);
  - integrasa K04763 (NBRC 2 / DSM 1b);
  - K01990, ATPasa ABC (NBRC 0 / DSM 2).
- **OG en candidatas de ambas cepas:** germinación (2 OG), transposasa IS (is18), LXG y 3 OG sin descripción.
- **Subcategorías presentes en candidatas de una sola cepa** (columna `representacion` de `subcategory_by_strain_class.tsv`):
  - solo DSM: fosfonatos, compuestos azufrados, resistencia a metales, respuesta SOS, competencia y metabolismo central de carbono;
  - solo NBRC: ácidos teicoicos, PTS, proteínas de fago, replicación de plásmidos, conjugación, restricción-modificación, cubierta de espora, estrés oxidativo, compuestos aromáticos y todas las subcategorías INFO.
- **Etanolamina/BMC aparece en ambas cepas**, pero de forma muy distinta: 9 proteínas en DSM (clase 2, contiguas) y una sola en NBRC, la «eutB» plasmídica (clase 0), cuya descripción es solo «Pyridoxal-phosphate dependent enzyme».
- **Transposasas:** 33 en NBRC y 1 en DSM (clase 2).
- Las subcategorías amplias (regulador transcripcional, transportador secundario, glicosiltransferasa) aparecen en ambas cepas, en distintas clases.

## 7. Proteínas sin función suficientemente definida [O]

`tables/undefined_function_proteins.tsv`: **687 proteínas** = 540 DESC (NBRC 318, DSM 222) + 147 con confianza baja (NBRC 120, DSM 27).

| Subtipo DESC | NBRC | DSM |
|---|---|---|
| sin_fila_eggnog | 116 | 114 |
| solo_ortologo_eggnog | 121 | 77 |
| hipotetica_o_DUF | 62 | 17 |
| dominio_generico | 10 | 9 |
| COG_S_o_R | 5 | 3 |
| sin_descripcion_informativa | 4 | 2 |

Discordancias entre fuentes (confianza baja):

- **EQG57_23275:** el producto NCBI dice «PTS mannose transporter subunit IID» y el PFAM, Holin_SPP1. Está dentro de la racha de fago de clase 2.
- **EQG57_27985:** el dominio LytTr de eggNOG indica regulador; el producto NCBI, transportador ABC.
- **EQG57_29465:** eggNOG indica MobA/MobL (movilización); el producto NCBI, biosíntesis de molibdopterina. MobA es un nombre ambiguo entre ambas funciones.

## 8. Interpretación preliminar [I]

Separada de los resultados. No explica causas ni infiere fisiología.

1. **Grupos con apariencia de diferencia de contenido génico.** Son los que reúnen tres condiciones:
   - clase 2;
   - varias proteínas contiguas con función coherente;
   - KO ausente del proteoma de la otra cepa.

   En DSM: etanolamina/BMC, fosfonatos (phn), lar, transportador liv y el bloque ycn/ycg. En NBRC: el bloque de azúcares de superficie y ácidos teicoicos, el PTS de galactitol y la región de fago de 62 proteínas.

   Siguen siendo candidatos: la clase 2 no demuestra ausencia y no se han revisado manualmente.
2. **Grupos que corresponden principalmente a diferencias de anotación o integridad** (clases 1). En DSM: germinación (gerK) y reguladores, sobre todo 1c (posibles fragmentos en NBRC). En NBRC: pequeñas proteínas de esporulación (1b, regiones no anotadas en DSM) y la flagelina (1a en ambas). No deben leerse como funciones presentes en una sola cepa.
3. **Funciones presentes en la otra cepa con otra proteína.** En la clase 2, 14 proteínas DSM y 15 NBRC tienen un KO que sí está en el proteoma de la otra cepa; las CARB de DSM son un caso notable (6 de 9). A nivel de KO no constituyen una ausencia de función, aunque pueden diferir en especificidad o contexto.
4. **Mobiloma.** Las categorías MOVIL, INFO y buena parte de REG en NBRC están dominadas por los plásmidos (clase 0) y por regiones de fago (clases 2 y 4). Es una diferencia de contenido descrita, sin interpretación sobre su origen.
5. **Defensa y antagonismo.** Las proteínas de inmunidad y toxinas de NBRC de clase 2 son numerosas (15), pero casi todas tienen confianza baja (asignación por dominio). Requieren revisión antes de cualquier lectura.

## 9. Limitaciones

1. La clasificación se basa en **palabras clave** sobre anotaciones existentes (eggNOG 2.1.13, PGAP de NCBI y PFAM). Hereda sus errores. Por ejemplo, `Preferred_name` se transfiere desde ortólogos: la proteína plasmídica «eutB» (EQG57_29215) solo tiene la descripción «Pyridoxal-phosphate dependent enzyme», y phnB3 lleva una descripción de metiltransferasa de ubiquinona.
2. No hay revisión manual proteína por proteína, solo una auditoría de las reglas (§3.4). La columna `evidencia` permite rastrear cada asignación.
3. Las categorías son una propuesta [P] con tres añadidos: OMET, DEFENSA e INFO. Los límites entre categorías son convenciones:
   - el glutamato racemasa racD está en AA y no en PARED;
   - los transportadores de sustratos específicos están en TRANS, con el metabolismo como categoría secundaria.
4. El 49 % de las candidatas no tiene función definida (540) y otro 13 % tiene confianza baja (147). Las conclusiones por categoría se apoyan en una minoría de las proteínas.
5. Los recuentos son por proteína y las copias idénticas cuentan varias veces, sobre todo en los plásmidos (53 duplicados en origen según presencia-ausencia).
6. **Contexto:** las rachas exigen adyacencia estricta y no cierran circularmente los replicones; una CDS que cruza el origen queda al final del replicón. Las sugerencias por contexto no se usan para asignar.
7. Los KO y OG se comparan contra el proteoma anotado por eggNOG. Las proteínas no anotadas de la otra cepa cuentan como ausencia.
8. No hay prueba estadística: «más numeroso» describe recuentos, no sobrerrepresentación.

## 10. Preguntas abiertas [P]

1. ¿Se aceptan las categorías añadidas (OMET, DEFENSA, INFO) o se prefiere fusionarlas con otras?
2. ¿Se revisan manualmente primero los bloques de clase 2 con función coherente (§8.1) y las proteínas DEFENSA de confianza baja?
3. ¿Se usan las 130 sugerencias por contexto (sobre todo MOVIL) para una revisión dirigida de las DESC en regiones de fago y plásmido?
4. ¿Se añade una anotación independiente (KofamKOALA, InterProScan) para las 540 DESC o solo para las de interés?
5. ¿Qué subconjunto pasa a la siguiente etapa (relación con el modelo metabólico, interpretación de causas), una vez decidido el alcance?

## 11. Archivos generados

| Archivo | Contenido |
|---|---|
| `scripts/classify_functions.py` | Script único (reglas, controles, salidas) |
| `tables/functional_classification.tsv` | 1095 proteínas: cepa, clase, tipo de evidencia comparativa, categoría principal y secundarias, subcategoría, confianza, notas, reglas y evidencia, anotaciones, contexto, racha |
| `tables/categories.tsv`, `classification_rules.tsv` | Categorías (con los ajustes marcados) y reglas |
| `tables/category_by_strain.tsv` | Proteínas por categoría y cepa (principal, alta/media, cualquier asignación; cromosoma/plásmido) |
| `tables/category_by_class_NBRC.tsv`, `category_by_class_DSM.tsv`, `category_by_class_long.tsv` | Categoría × clase |
| `tables/category_by_comparative_evidence.tsv` | Categoría × tipo de evidencia (clase 2 dividida por presencia del KO en el otro proteoma) |
| `tables/subcategory_by_strain_class.tsv` | Subcategoría × cepa × grupo de clase; representación en una o ambas cepas |
| `tables/shared_vs_strain_specific_functions.tsv` | KO y OG_Bacilli compartidos o de una cepa, con presencia en los proteomas |
| `tables/contiguous_functional_groups.tsv` | Rachas de ≥ 3 candidatas contiguas con ≥ 2 asignadas |
| `tables/undefined_function_proteins.tsv` | 687 proteínas DESC o de confianza baja |
| `tables/confidence_by_category.tsv` | Confianza por categoría |
| `tables/consistency_checks.tsv`, `reports/run_log.txt` | Controles, versiones y md5 |
