# Bloque ATP → AMP + PPI de iJA1121: investigación externa

- **Fecha:** 2026-11-09.
- **Alcance:** las 19 reacciones de `preliminary_report.md`, sin repetir esa caracterización.
- **Modelo:** `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, sin modificar.
- **Tabla de evidencia:** `external/tables/evidence_by_reaction.tsv`.
- **Registro de consultas:** `external/tables/query_register.tsv`.

Desbalance = productos − reactivos. Cada veredicto se da en tres dimensiones: **explicación del desbalance**, **respaldo bioquímico** y **respaldo funcional**. Las referencias bibliográficas proceden de resúmenes obtenidos de PubMed.

## 1. Síntesis

| Subgrupo | Reacciones | Explicación del desbalance | Respaldo bioquímico | Respaldo funcional en DSM 319 y NBRC 15308 |
|---|---:|---|---|---|
| Lys-PG | 9 | Probable: H[c] neto −1 sin respaldo | Parcial: omite el tRNA | Sin respaldo: *mprF* sin homología detectable |
| D-Ala-LTA | 7 | Probable: amina del producto sin protonar | Parcial: omite el transportador | Sin respaldo: *dltBCD* sin homología detectable |
| D-Ala-LTA, variantes | 2 | No resuelta | Parcial | Sin respaldo |
| D-Ala-WTA | 1 | Probable: amina del producto sin protonar | Parcial: otro polímero en el EC | Sin respaldo |

**Ninguna reacción queda validada funcionalmente.** La firma numérica común, ΔH = Δcarga = −1 por ATP, no corresponde a una causa química común.

**Criterio de «Probable».** Sigue el del bloque CDP: las referencias existen a nivel de clase, sin entradas exactas para estos lípidos o polímeros. En Lys-PG, las cadenas acilo se cancelan exactamente entre aceptor y producto en las 9 reacciones, de modo que lineales y ramificadas no difieren en este aspecto.

## 2. Aspectos transversales

### ATP, AMP y PPI

| Metabolito | SBML | ChEBI | KEGG | BiGG | Resultado |
|---|---|---|---|---|---|
| `ATP[c]` | C10H12N5O13P3, −3 | CHEBI:30616: igual, **−4** | C10H16N5O13P3 | Igual, −4 | Fórmula coincide; carga no |
| `AMP[c]` | C10H12N5O7P, −2 | CHEBI:456215: igual, −2 | C10H14N5O7P | Igual, −2 | Coincide |
| `PPI[c]` | HO7P2, −2 | CHEBI:33019: igual, **−3** | H4P2O7 | Igual, −3 | Fórmula coincide; carga no |
| `LYS[c]` | C6H15N2O2, +1 | CHEBI:32551: igual, +1 | C6H14N2O2 | Igual; cargas 0 y +1 | Coincide |
| `DALA[c]` | C3H7NO2, 0 | CHEBI:57416: igual, 0 | C3H7NO2 | Igual, 0 | Coincide |

Las discrepancias de ATP y PPI **no explican estos desbalances**: al aplicar las cargas de ChEBI, Δcarga no cambia en ninguna de las 19 reacciones, porque ATP y PPI tienen el mismo coeficiente y se cancelan.

### Homología

Referencias de *B. subtilis* 168, comprobación recíproca contra su proteoma, BLASTp y tBLASTn contra proteomas y genomas. Control de sensibilidad con todas las secuencias revisadas de Firmicutes archivadas y MMseqs2 a sensibilidad máxima. Resultados: `external/tables/homology_interpretation.tsv`.

| Gen | DSM 319 | NBRC 15308 | Control de sensibilidad |
|---|---|---|---|
| *mprF* | Sin homología detectable | Sin homología detectable | 13 referencias, 0 aciertos |
| *dltA* | Solo similitud parcial no recíproca (`BMD_2317`) | Solo similitud parcial no recíproca (`EQG57_12125`) | Los candidatos corresponden a otras ligasas |
| *dltB* | Sin homología detectable | Sin homología detectable | 3 referencias, 0 aciertos |
| *dltC* | Sin homología detectable | Sin homología detectable | 100 referencias, 0 aciertos |
| *dltD* | Sin homología detectable | Sin homología detectable | 3 referencias, 0 aciertos |
| *dltE* | Recíproco: `BMD_0913` | Recíproco: `EQG57_04665` | No aplica |
| *lysS* | Recíproco: `BMD_0098` | Recíproco: `EQG57_00490` | No aplica |
| *degU* | Recíproco: `BMD_5108` | Recíproco: `EQG57_26710` | No aplica |

Distinción aplicada:

- **Ausencia de anotación:** ningún gen con ese nombre en el GFF.
- **Ausencia de homología detectable:** ningún acierto significativo con estas búsquedas.
- **Ausencia demostrada:** no establecida. Podrían existir enzimas no homólogas o secuencias muy divergentes.

### `BMD_5108`

Es ortólogo de DegU en *B. subtilis* (81,9 % de identidad, 99,1 % de cobertura, recíproco). Según PubMed, DegU es un regulador transcripcional del sistema DegS/DegU ([DOI](https://doi.org/10.1186/1471-2180-8-8), [DOI](https://doi.org/10.1371/journal.pone.0014653)). **No es una enzima de D-alanilación conocida**, y su uso como GPR de las 9 reacciones de D-Ala-LTA no tiene respaldo. No se comprobó si DegU regula genes relacionados.

UniProt no devolvió entradas para `BMD_5108` ni para DSM 319 con las búsquedas usadas.

### MetaCyc

Dos intentos agotaron el tiempo de espera. No se le atribuye información.

## 3. Lys-PG (`bm00588`, `bm00591` y variantes acílicas)

`H + ATP + LYS + PG → AMP + PPI + Lys-PG`. Desbalance H −1, carga −1.

**Referencias**

- [RHEA:20792](https://www.rhea-db.org/rhea/20792): tRNA(Lys) + L-lisina + ATP = L-lisil-tRNA(Lys) + AMP + difosfato (EC 6.1.1.6).
- [RHEA:10668](https://www.rhea-db.org/rhea/10668): L-lisil-tRNA(Lys) + PG = lisil-PG + tRNA(Lys) (EC 2.3.2.3).
- Según PubMed, MprF de *S. aureus* sintetiza Lys-PG con lisil-tRNA y PG como sustratos ([DOI](https://doi.org/10.1016/S0378-1097(03)00921-2)). En *B. subtilis*, la pérdida de *mprF* afecta a sus lípidos con carga positiva ([DOI](https://doi.org/10.1128/JB.00720-08)).
- BiGG [LYSLG_BS](http://bigg.ucsd.edu/universal/reactions/LYSLG_BS) (iYO844) es una reacción agrupada con H⁺ como **producto** y un producto de una carga menos.

**Análisis**

- Las dos reacciones de Rhea cierran con ChEBI, y su suma también, **sin H⁺ neto**.
- El producto del SBML coincide con CHEBI:75792 (carga +1, aminas protonadas) en las 9 reacciones.
- Con H[c] neto 0 se cierran masa y carga, tanto con las cargas del SBML como con las de ChEBI.

**Veredictos**

- **Explicación: Probable.** El coeficiente neto de H⁺ del modelo no tiene respaldo. Es un defecto de la ecuación, no de la representación de los metabolitos.
- **Bioquímico: Parcial.** La suma neta coincide con dos reacciones conocidas, pero el modelo omite el tRNA.
- **Funcional: Sin respaldo.** *mprF* no tiene homología detectable en ninguna cepa. No se halló evidencia experimental de Lys-PG en estas cepas: las búsquedas en PubMed sobre *B. megaterium* no devolvieron resultados pertinentes. *lysS* está presente, pero el modelo no incluye lisil-tRNA.

`bm00591` no difiere de `bm00588`. Ninguna tiene una entrada exacta.

**Hipótesis.** El modelo pudo combinar el producto protonado con un coeficiente de H⁺ tomado de otra convención; iYO844 lo tiene como producto y con especie menos protonada.

## 4. D-Ala-LTA (`bm01607`, `bm01608`, `bm01614` y familia)

`24 ATP + 24 D-Ala + LTA → 24 AMP + 24 PPI + D-Ala-LTA`. Desbalance H −24, carga −24.

**Referencias**

- [RHEA:55132](https://www.rhea-db.org/rhea/55132): holo-proteína transportadora + D-alanina + ATP = D-alanil-proteína + AMP + difosfato, **sin H⁺ neto**. Sus pasos [RHEA:55136](https://www.rhea-db.org/rhea/55136) y [RHEA:55140](https://www.rhea-db.org/rhea/55140) consumen y liberan un H⁺.
- CHEBI:138620 representa el residuo D-alanilo con amina protonada.
- Según PubMed, en *B. subtilis* el operón *dlt* es responsable de la D-alanilación de LTA y WTA, y *dltE* no la afecta ([DOI](https://doi.org/10.1074/jbc.270.26.15598)). Los ésteres de D-alanina se describen con carga positiva ([DOI](https://doi.org/10.1089/mdr.1996.2.123)). DltC es la proteína transportadora ([DOI](https://doi.org/10.1128/jb.178.13.3869-3876.1996)).
- BiGG [LIPO3S24_BS](http://bigg.ucsd.edu/universal/reactions/LIPO3S24_BS) sigue otra convención: combina varios pasos, con H2O y más H⁺.
- Rhea no devolvió reacciones con LTA en estas búsquedas.

**¿Protón omitido o amina protonada?** La evidencia favorece la **amina protonada**. La ruta de referencia no libera H⁺ neto, la especie transportadora tiene amina protonada y el residuo se describe como catiónico. Protonar las n aminas del producto cierra masa y carga. Falta, sin embargo, una reacción curada para el producto final en LTA.

**Veredictos (caso regular, 7 reacciones)**

- **Explicación: Probable.** Es una diferencia en la representación del producto.
- **Bioquímico: Parcial.** La vía existe, pero la ecuación agrupa los pasos y omite el transportador.
- **Funcional: Sin respaldo.** *dltB*, *dltC* y *dltD* no tienen homología detectable, *dltA* no tiene candidato recíproco y el GPR es DegU. Según PubMed, el LTA de *B. megaterium* se describe con galactosa y sin D-alanina entre sus componentes, y unido directamente al acilglicerol ([DOI](https://doi.org/10.1128/jb.167.2.508-516.1986)). La cepa no se precisa en el resumen.

**Variantes `bm01608` y `bm01614`: No resuelta.** Comparten el déficit, pero sus productos se apartan de la familia y un coeficiente de H[c] compensa exactamente la diferencia. Solo se consumen en `bm01407`. No hay referencia externa para estas especies.

**Dependencia.** Los aceptores proceden de las reacciones de LTA con CDP-glicerol, que siguen como hipótesis pendiente. Si esa ruta no representa la síntesis real, estas reacciones heredan esa incertidumbre.

## 5. D-Ala-WTA (`bm01562`)

`45 ATP + 45 D-Ala + cpd15661 → 45 AMP + 45 PPI + cpd15663`. Desbalance H −45, carga −45.

**Referencias**

- EC 6.1.1.13 en KEGG: D-alanina--poli(fosforribitol) ligasa, [R02718](https://www.kegg.jp/entry/R02718), sobre **poli(ribitol fosfato)**, con intermediario tioéster.
- EC 6.2.1.54 en KEGG: ligasa D-alanina--proteína transportadora (*dltA*).
- Rhea no tiene entradas para EC 6.1.1.13.
- BiGG [TECA2S](http://bigg.ucsd.edu/universal/reactions/TECA2S) (iSB619): sin H⁺ por D-Ala y con producto de amina protonada. Cierra en elementos.

**Veredictos**

- **Explicación: Probable.** Misma lectura que D-Ala-LTA; `cpd15663` tiene las aminas neutras.
- **Bioquímico: Parcial.** El EC describe otro polímero, y el paso por transportador se omite. Su pertinencia para una cadena de glicerofosfato es solo parcial.
- **Funcional: Sin respaldo.** Mismas ausencias de homología, y sin GPR.

**Dependencia.** Su aceptor procede de `bm01563`, cuya función no está validada.

## 6. Interpretación

**¿Qué explica el desbalance de cada subgrupo?**
- Lys-PG: un coeficiente neto de H[c] que la ruta de referencia no respalda.
- D-Ala-LTA y D-Ala-WTA: el producto se representa con aminas neutras.
- Variantes: sin explicación.

**¿Causa común o firma numérica?** Solo firma numérica.

**Diferencias**

| | Lys-PG | D-Ala-LTA | D-Ala-WTA |
|---|---|---|---|
| Donante de referencia | Lisil-tRNA | D-alanil-transportador | D-alanil-transportador |
| Amina del producto en el SBML | Protonada | Neutra | Neutra |
| Lugar de la inconsistencia | Ecuación | Producto | Producto |
| GPR | Sin GPR | DegU | Sin GPR |
| Depende de otro bloque | No | Sí, CDP | Sí, `bm01563` |

**Inconsistencias**

- **En la representación de metabolitos:** cargas de ATP y PPI (sin efecto aquí); aminas neutras de los productos D-alanilados; fórmulas de `cpd15774` y `cpd15780`.
- **En las ecuaciones:** H[c] neto en Lys-PG; coeficientes compensatorios en las variantes; ausencia de tRNA y de transportador.
- **En las anotaciones:** GPR con DegU; EC 6.1.1.13 sobre otro polímero.

**Respaldo bioquímico con incertidumbre funcional.** Las 19: cada transformación se relaciona con química conocida en otras especies, pero nada la demuestra en DSM 319 o NBRC 15308.

**Dependen de hipótesis pendientes.** Las 9 de D-Ala-LTA, de LTA con CDP-glicerol. `bm01562` depende de `bm01563`.

## 7. Conclusiones

**Se sostienen**

1. Las cargas de ATP y PPI no causan estos desbalances.
2. El H[c] neto de Lys-PG no tiene respaldo en las reacciones de referencia.
3. Los cuatro subgrupos no comparten una causa química.
4. `BMD_5108` es ortólogo de DegU, no una enzima conocida de esta vía.
5. No se detectó homología con *mprF*, *dltB*, *dltC* ni *dltD* en las dos cepas.

**Permanecen abiertas**

- Si DSM 319 y NBRC 15308 producen Lys-PG o D-alanilan sus polímeros.
- Si existen enzimas alternativas no homólogas.
- Qué representan `cpd15774` y `cpd15780`.
- El origen de estas ecuaciones en la reconstrucción.

## 8. Limitaciones

- MetaCyc no estuvo disponible.
- La bibliografía se revisó en resúmenes de PubMed.
- Iwasaki 1986 no precisa la cepa en su resumen y no es una prueba de ausencia en DSM 319 o NBRC 15308.
- Las búsquedas de homología dependen de las referencias y los umbrales usados; no demuestran ausencia.
- Lípidos y polímeros solo tienen referencias de clase.
- UniProt no devolvió entradas de DSM 319 con las búsquedas usadas.
- Algunas reacciones de BiGG tienen metabolitos con varias fórmulas o cargas; se marcan como no concluyentes (`external/tables/external_reaction_balance.tsv`). `preliminary_report.md` indicaba que TECA2S cierra en carga; ese resultado depende de elegir −2 para `cdpglyc`.
- La solicitud citaba `tables/representative_reactions.tsv` y `tables/external_questions.tsv`; esos archivos están en la raíz del bloque.

## 9. Preguntas abiertas

- ¿Producen estas cepas Lys-PG? Requiere análisis de lípidos.
- ¿Contienen D-alanina sus ácidos teicoicos? Requiere análisis químico.
- ¿Existe una vía alternativa no homóloga?
- ¿Por qué `BMD_5108` se asoció a estas reacciones?
- ¿Cuál es el LTA real de DSM 319 y qué implica para los bloques UDP y CDP?
- ¿Es accesible MetaCyc por otra vía?

## 10. Referencias bibliográficas

Según PubMed, a partir de resúmenes:

- Staubitz P et al. *FEMS Microbiol Lett* 2004. PMID 14769468. [DOI](https://doi.org/10.1016/S0378-1097(03)00921-2)
- Salzberg LI, Helmann JD. *J Bacteriol* 2008. PMID 18820022. [DOI](https://doi.org/10.1128/JB.00720-08)
- Perego M et al. *J Biol Chem* 1995. PMID 7797557. [DOI](https://doi.org/10.1074/jbc.270.26.15598)
- Debabov DV et al. *J Bacteriol* 1996. PMID 8682792. [DOI](https://doi.org/10.1128/jb.178.13.3869-3876.1996)
- Wecke J et al. *Microb Drug Resist* 1996. PMID 9158734. [DOI](https://doi.org/10.1089/mdr.1996.2.123)
- Iwasaki H et al. *J Bacteriol* 1986. PMID 3733670. [DOI](https://doi.org/10.1128/jb.167.2.508-516.1986)
- Tsukahara K, Ogura M. *BMC Microbiol* 2008. PMID 18197985. [DOI](https://doi.org/10.1186/1471-2180-8-8)
- Jers C et al. *PLoS One* 2011. PMID 21304896. [DOI](https://doi.org/10.1371/journal.pone.0014653)
