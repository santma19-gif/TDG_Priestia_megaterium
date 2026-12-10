# Bloque CDP de iJA1121: origen de los desbalances estequiométricos

- **Fecha:** 2026-11-09.
- **Alcance:** las 19 reacciones con firma `+CDPGL[c]|-CMP[c]` o `+CMP[c]|-SER[c]` en `../tables/reaction_classification_234.tsv`.
- **Modelo:** `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml` (SHA-256 `2d13f6d31b96b54fc2f220a2854305bdf0578f95adaf04b1522c169d2ab805d6`).
- **Estado:** investigación para revisión. No se corrigió el modelo ni se integró en Obsidian.

Desbalance = productos − reactivos.

## Resumen

| Nivel de evidencia sobre el desbalance | Reacciones | Cuáles |
|---|---:|---|
| **Respaldado** | 4 | `bm00623`, `bm00624`, `bm00625`, `bm01563` |
| **Probable** | 15 | 6 de fosfatidilserina con acilos ramificados y 9 de LTA con CDP-glicerol |
| **No resuelto** | 0 | Ninguna a nivel de reacción; quedan preguntas abiertas en §8 |

**Ninguna reacción queda validada funcionalmente.** Explicar por qué una ecuación no cierra no demuestra que represente la función bioquímica correcta. Las nueve reacciones de LTA son una **hipótesis pendiente**.

El bloque contiene tres subgrupos independientes. No comparten una causa única, salvo la discrepancia de carga de `CMP[c]`, que no causa el desbalance elemental.

## 1. Caracterización

| Reacción | Subgrupo | Ecuación | Desbalance | Carga | Evidencia del desbalance | Estado funcional |
|---|---|---|---|---:|---|---|
| `bm00534` | PS ramificada | SER + cpd15683 → H + CMP + cpd15689 | H −1 | 0 | Probable | No evaluada |
| `bm00535` | PS ramificada | SER + cpd15684 → H + CMP + cpd15690 | H −1 | 0 | Probable | No evaluada |
| `bm00536` | PS ramificada | SER + cpd15685 → H + CMP + cpd15691 | H −1 | 0 | Probable | No evaluada |
| `bm00537` | PS ramificada | SER + cpd15686 → H + CMP + cpd15692 | H −1 | 0 | Probable | No evaluada |
| `bm00538` | PS ramificada | SER + cpd15687 → H + CMP + cpd15693 | H −1 | 0 | Probable | No evaluada |
| `bm00539` | PS ramificada | SER + cpd15688 → H + CMP + cpd15694 | H −1 | 0 | Probable | No evaluada |
| `bm00623` | PS lineal | SER + cpd15423 → H + CMP + cpd15553 | H −1 | 0 | Respaldado | No evaluada |
| `bm00624` | PS lineal | SER + cpd15419 → H + CMP + cpd15555 | H −1 | 0 | Respaldado | No evaluada |
| `bm00625` | PS lineal | SER + cpd15421 → H + CMP + cpd15557 | H −1 | 0 | Respaldado | No evaluada |
| `bm01580` | LTA | cpd15728 + 24 CDPGL ⇌ 24 CMP + cpd15746 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01581` | LTA | cpd15729 + 24 CDPGL ⇌ 24 CMP + cpd15747 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01582` | LTA | cpd15730 + 24 CDPGL ⇌ 24 CMP + cpd15748 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01583` | LTA | cpd15731 + 24 CDPGL ⇌ 24 CMP + cpd15749 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01584` | LTA | cpd15732 + 24 CDPGL ⇌ 24 CMP + cpd15750 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01585` | LTA | cpd15733 + 24 CDPGL ⇌ 24 CMP + cpd15751 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01586` | LTA | cpd15734 + 24 CDPGL ⇌ 24 CMP + cpd15752 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01587` | LTA | cpd15735 + 24 CDPGL ⇌ 24 CMP + cpd15753 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01588` | LTA | cpd15736 + 24 CDPGL ⇌ 24 CMP + cpd15754 | H −24 | 0 | Probable | Hipótesis pendiente |
| `bm01563` | WTA | 45 CDPGL + C04881 ⇌ 45 CMP + cpd15661 | H −47 | 0 | Respaldado | Coherente con Rhea; no validada en DSM 319 |

Detalle por reacción, sustituciones y reservas: `tables_final/reaction_table_19.tsv`.

## 2. Contraste de metabolitos

| Metabolito | SBML | ChEBI | KEGG | BiGG | Resultado |
|---|---|---|---|---|---|
| `CMP[c]` | C9H12N3O8P, −1 | CHEBI:60377: igual, **−2** | C00055: C9H14N3O8P | Igual, −2 | Fórmula coincide; **carga no** |
| `CDPGL[c]` | C12H19N3O13P2, −2 | CHEBI:58311: igual, −2 | C00513: C12H21N3O13P2 | Igual, −2 | Coincide |
| `SER[c]` | C3H7NO3, 0 | CHEBI:33384: igual, 0 | C00065: igual | Igual, 0 | Coincide |
| `C04881[c]` | C71H118N2O17P2, −2 | CHEBI:132210: **C71H116N2O17P2**, −2 | C04881: igual al SBML | `unagama`: C71H116N2O17P2, −2 | **Fórmula difiere en 2 H** |
| CDP-diacilglicerol (9) | Ver tabla | CHEBI:58332 (clase): coherente, −2 | C00269 (clase) | Exactos para las 3 lineales | Coherente |
| Fosfatidilserina (9) | Ejemplo C34H64NO10P, **−2** | CHEBI:57262 (clase): C34H65NO10P, **−1** | C02737 (clase, neutra) | `ps140`: C34H65NO10P, −1 | **1 H menos y carga distinta** |

Con carga −1, `CMP[c]` tiene 167 electrones, número impar. ChEBI representa CMP(2−), con 168. Otros metabolitos con igual problema (fórmula correcta, carga distinta): `CTP[c]`, `GL3P[c]` y `PPI[c]`.

## 3. Fosfatidilserina sintasa (9 reacciones)

**Casos representativos:** `bm00623` (lineal) y `bm00534` (ramificada).

**Comprobado**

- [RHEA:16913](https://www.rhea-db.org/rhea/16913) es CDP-diacilglicerol + L-serina = fosfatidilserina + CMP + H⁺. Con ChEBI cierra en masa y carga.
- El SBML **ya incluye el H⁺** de esa reacción; a diferencia de UDP, no se trata de un protón omitido.
- La fosfatidilserina del SBML tiene 1 H menos que la especie de ChEBI/BiGG y carga −2.
- Con la fosfatidilserina de ChEBI y CMP −2, las nueve reacciones cierran en masa y carga.
- Para las lineales, BiGG tiene especies exactas ([PSSA140](http://bigg.ucsd.edu/universal/reactions/PSSA140), [PSSA160](http://bigg.ucsd.edu/universal/reactions/PSSA160), [PSSA180](http://bigg.ucsd.edu/universal/reactions/PSSA180)).
- KEGG R01800 usa formas neutras y no incluye H⁺.

**Control interno**

- Las 9 fosfatidilserina descarboxilasas (`bm00540`–`bm00545`, `bm00620`–`bm00622`) cierran con la especie del SBML usando 2 H⁺.
- [RHEA:20828](https://www.rhea-db.org/rhea/20828) usa 1 H⁺ con PS(1−).
- Existen, por tanto, dos representaciones coherentes por separado. Con PS(1−), ambas reacciones cierran con 1 H⁺. Con la especie del SBML, las descarboxilasas cierran, pero la sintasa necesitaría 2 H⁺.

**Evaluación**

- **Respaldado (3 lineales):** la discrepancia entre la especie del SBML y la referencia explica el H −1.
- **Probable (6 ramificadas):** el mismo razonamiento se apoya en entradas de clase. No hay entrada específica para estos acilos.
- **No resuelto:** qué pieza difiere respecto de la intención de los autores, la especie o el coeficiente de H⁺.

## 4. LTA con CDP-glicerol (9 reacciones)

**Caso representativo:** `bm01580`.

**Comprobado**

- El producto menos el aceptor es exactamente 24 unidades de C3H6O5P, la unidad de glicerofosfato de ChEBI.
- ΔH = −24 coincide con las 24 unidades transferidas.
- La química unitaria CDP-glicerol = CMP + residuo + H⁺ cierra con los datos de ChEBI y RHEA:13565.
- BiGG [LIPO4S24_BS](http://bigg.ucsd.edu/universal/reactions/LIPO4S24_BS) (iYO844) incluye 1 H⁺ por unidad. Es elementalmente balanceada.

**Reservas**

- No hay una reacción curada en Rhea para este donante y este aceptor.
- Los EC anotados, 2.7.8.33 y 2.7.8.35, corresponden en Rhea a transferencias desde UDP-GlcNAc.
- KEGG asocia el EC 2.7.8.20 a fosfatidilglicerol como donante (R05081, R12900). Rhea no tiene entradas para ese EC.
- Según PubMed, las enzimas LtaS de *B. subtilis* usan fosfatidilglicerol ([DOI](https://doi.org/10.1111/j.1365-2958.2010.07472.x)), igual que LtaS en *S. aureus* ([DOI](https://doi.org/10.1073/pnas.1217337110)). No hay datos de DSM 319.

**Evaluación**

- **Probable:** el déficit de H⁺ por unidad es coherente con las referencias.
- **Hipótesis pendiente:** que estas reacciones representen la síntesis real de LTA en DSM 319. La bibliografía indica otro donante, de modo que su función **no debe darse por validada**.

## 5. Ácido teicoico de pared (`bm01563`)

**Comprobado**

- Es una reacción agrupada: [RHEA:33815](https://www.rhea-db.org/rhea/33815) (1 unidad) y [RHEA:13565](https://www.rhea-db.org/rhea/13565) (n = 44).
- `cpd15661[c]` coincide con la plantilla de CHEBI:132224 para n = 44, en fórmula y carga esperada (−47).
- `C04881[c]` tiene la fórmula neutra de KEGG con carga −2. ChEBI y BiGG tienen 2 H menos.
- ΔH = −47 = −45 (uno por unidad) − 2 (por la fórmula de `C04881[c]`).
- Con la fórmula de ChEBI y CMP −2, quedan H −45 y carga −45, que cierran con 45 H⁺.

**Evaluación:** **Respaldado** para el desbalance. La reacción es coherente con Rhea, pero no está validada en DSM 319 y no tiene GPR.

## 6. Excepciones

- **`bm01563`:** se mantiene separada por los 2 H adicionales de su aceptor.
- **`bm01551`** (`GL3P + CTP ⇌ PPI + CDPGL`; H +1): **está fuera de las 19**. [RHEA:13361](https://www.rhea-db.org/rhea/13361) tiene H⁺ como sustrato. Con las cargas de ChEBI, quedan H +1 y carga +1, compatible con un H⁺ como reactivo.

## 7. Discrepancia de carga de `CMP[c]`

- **Comprobado:** presente en las 19 reacciones. Fórmula correcta y carga −1 frente a −2.
- **No explica el desbalance elemental**, porque la carga no interviene en él. Sí explica por qué la carga parece balanceada.
- **No basta por sí sola.** En 23 reacciones de control con `CMP[c]`, usar −2 mejora el balance de carga en 12 y lo empeora en 11. Dentro de las 19, cambiarla aislada abre un desbalance de carga, que solo se cierra junto con el resto de sustituciones.
- **Control de fosfatidilglicerol sintasa:** 9 reacciones cierran sin H⁺, aunque [RHEA:12593](https://www.rhea-db.org/rhea/12593) lo incluye. Su producto tiene 1 H más que ChEBI y carga −2. **Una reacción balanceada no implica que use la misma representación que la referencia.**

## 8. Interpretación

**Regularidades matemáticas**

- ΔH = −n en las 9 de LTA.
- ΔH = −1 en las 9 de fosfatidilserina.
- El patrón numérico no basta como explicación: las dos primeras familias tienen causas diferentes.

**No resuelto**

1. Qué pieza de las reacciones de fosfatidilserina difiere de la intención original.
2. Si existe en DSM 319 la síntesis de LTA con CDP-glicerol que representa el modelo.
3. El origen de la carga de `CMP[c]` y de las demás cargas discrepantes.
4. Cuándo aparecieron estas discrepancias, ya que no existe una versión previa a la exportación.

**Hipótesis sin demostrar**

- `C04881[c]` y `C05897[c]` conservan la fórmula neutra de KEGG.
- Las reacciones de LTA derivan de iYO844, donde tienen estructura equivalente, y se perdió el H⁺ al adaptarlas.
- Los nombres de `bm00619` y `bm00622`–`bm00625` no corresponden a su ecuación o a sus acilos, lo que sugiere un desfase en esa zona del modelo. Por ejemplo, `bm00623` se llama «n-C16:0» y usa C14.

## 9. Limitaciones y discrepancias registradas

- **MetaCyc:** la consulta agotó el tiempo de espera. No se le atribuye información.
- **Rhea:** las páginas rechazan clientes automáticos; los datos proceden de su servicio TSV.
- **CHEBI:17156:** consulta errónea mía; la entrada no corresponde a CDP-glicerol y no se usó.
- **BiGG:** `PSSA_BS` y `PSSA1_BS` no existen (404). En `LIPO4S24_BS`, los campos de carga no cierran (+2160), por lo que solo se usó el balance elemental.
- **Bibliografía:** solo resúmenes de PubMed. No se buscaron homólogos de LtaS ni datos de *B. megaterium*.
- **ChEBI para lípidos:** los acilos concretos se infirieron de entradas de clase.
- **Corte del SSD:** ocurrió a las 20:57:55. `diskutil verifyVolume` terminó sin errores el 2026-11-09 y `verification_log.txt` no registra fallos.
- **Tablas preliminares:** `tables/` se conserva y queda sustituida por `tables_final/`. Clasificaba las 19 reacciones como «Respaldado»; esta versión aplica niveles distintos.
- **Bloque UDP:** BiGG `LIPO1S24_BS` y `LIPO2S24_BS` son equivalentes combinados para sus 18 reacciones de LTA, que se describieron sin equivalente externo. No se modificaron esos archivos.

## 10. Referencias

Consultas: `tables_final/query_register.tsv`. Según PubMed, a partir de resúmenes:

- Wörmann ME et al. *Mol Microbiol* 79(3):566-83. PMID 21255105. [DOI](https://doi.org/10.1111/j.1365-2958.2010.07472.x)
- Richter SG et al. *PNAS* 110(9):3531-6. PMID 23401520. [DOI](https://doi.org/10.1073/pnas.1217337110)
