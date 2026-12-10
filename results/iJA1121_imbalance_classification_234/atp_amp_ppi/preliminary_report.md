# Bloque ATP → AMP + PPI de iJA1121: caracterización preliminar

- **Fecha:** 2026-11-09.
- **Alcance:** las 19 reacciones con firma `+AMP[c]|+PPI[c]|-ATP[c]|-DALA[c]` (10) o `+AMP[c]|+PPI[c]|-ATP[c]|-LYS[c]` (9) en `../tables/reaction_classification_234.tsv`.
- **Modelo:** `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, comprobado por SHA-256 al ejecutar el script.
- **Estado:** **caracterización interna, sin consultas externas nuevas.** Solo se reutilizan respuestas archivadas del bloque CDP (`tables/archived_pertinent_queries.tsv`). Este informe no asigna niveles de evidencia ni evalúa la función de las reacciones.

Desbalance = productos − reactivos. Las explicaciones de este informe son candidatas aritméticas o hipótesis, salvo que se indique otra cosa.

## 1. Conclusión preliminar

Las 19 reacciones comparten una firma numérica, **ΔH = Δcarga = −1 por ATP**, pero **no forman un único patrón**. Hay cuatro subgrupos, y dos de ellos no responden a la misma aritmética.

## 2. Reacciones

| Reacción | Subgrupo | Ecuación | Desbalance | Carga | EC | GPR |
|---|---|---|---|---:|---|---|
| `bm00588` | Lys-PG | H + ATP + LYS + cpd15538 → AMP + PPI + cpd15782 | H −1 | −1 | — | — |
| `bm00589` | Lys-PG | H + ATP + LYS + cpd15536 → AMP + PPI + cpd15783 | H −1 | −1 | — | — |
| `bm00590` | Lys-PG | H + ATP + LYS + cpd15540 → AMP + PPI + cpd15784 | H −1 | −1 | — | — |
| `bm00591` | Lys-PG | H + ATP + LYS + cpd15722 → AMP + PPI + cpd15785 | H −1 | −1 | — | — |
| `bm00592` | Lys-PG | H + ATP + LYS + cpd15723 → AMP + PPI + cpd15786 | H −1 | −1 | — | — |
| `bm00593` | Lys-PG | H + ATP + LYS + cpd15724 → AMP + PPI + cpd15787 | H −1 | −1 | — | — |
| `bm00594` | Lys-PG | H + ATP + LYS + cpd15725 → AMP + PPI + cpd15788 | H −1 | −1 | — | — |
| `bm00595` | Lys-PG | H + ATP + LYS + cpd15726 → AMP + PPI + cpd15789 | H −1 | −1 | — | — |
| `bm00596` | Lys-PG | H + ATP + LYS + cpd15727 → AMP + PPI + cpd15790 | H −1 | −1 | — | — |
| `bm01607` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15746 → 24 AMP + 24 PPI + cpd15773 | H −24 | −24 | — | `BMD_5108` |
| `bm01609` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15748 → 24 AMP + 24 PPI + cpd15775 | H −24 | −24 | — | `BMD_5108` |
| `bm01610` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15749 → 24 AMP + 24 PPI + cpd15776 | H −24 | −24 | — | `BMD_5108` |
| `bm01611` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15750 → 24 AMP + 24 PPI + cpd15777 | H −24 | −24 | — | `BMD_5108` |
| `bm01612` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15751 → 24 AMP + 24 PPI + cpd15778 | H −24 | −24 | — | `BMD_5108` |
| `bm01613` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15752 → 24 AMP + 24 PPI + cpd15779 | H −24 | −24 | — | `BMD_5108` |
| `bm01615` | D-Ala-LTA | 24 ATP + 24 DALA + cpd15754 → 24 AMP + 24 PPI + cpd15781 | H −24 | −24 | — | `BMD_5108` |
| `bm01608` | D-Ala-LTA, variante | 24 ATP + 24 DALA + cpd15747 → 2 H + 24 AMP + 24 PPI + cpd15774 | H −24 | −24 | — | `BMD_5108` |
| `bm01614` | D-Ala-LTA, variante | H + 24 ATP + 24 DALA + cpd15753 → 24 AMP + 24 PPI + cpd15780 | H −24 | −24 | — | `BMD_5108` |
| `bm01562` | D-Ala-WTA | 45 ATP + 45 DALA + cpd15661 → 45 AMP + 45 PPI + cpd15663 | H −45 | −45 | 6.1.1.13 | — |

Todas son irreversibles y citosólicas. Tabla completa: `tables/reaction_table_19.tsv`.

## 3. Subgrupos

| Subgrupo | Reacciones | Unidades | H[c] neto | Residuo añadido por unidad | Producto |
|---|---:|---:|---:|---|---|
| Lys-PG | 9 (3 con acilos lineales, 6 ramificados) | 1 | −1 | C6H14N2O, carga +2 | Coincide con lo esperado |
| D-Ala-LTA | 7 | 24 | 0 | C3H5NO, carga 0 | Coincide con lo esperado |
| D-Ala-LTA, variante | 2 | 24 | +2 y −1 | No entero | **Se aparta de lo esperado** |
| D-Ala-WTA | 1 | 45 | 0 | C3H5NO, carga 0 | Coincide con lo esperado |

**Tipo de enlace (inferido de nombres y fórmulas, sin verificar externamente):** éster aminoacílico. Lisina o D-alanina se incorporan a un grupo hidroxilo del aceptor, con activación por ATP.

## 4. Patrones observados

**El núcleo ATP → AMP + PPI no parece ser la fuente.**
- De 20 reacciones del modelo con ATP, AMP y PPI fuera de este bloque, 18 están balanceadas en masa (`tables/internal_comparators.tsv`).
- ATP y PPI tienen carga −3 y −2, frente a −4 y −3 en las entradas archivadas de BiGG y ChEBI. Tienen número impar de electrones (259 y 89).
- Esas diferencias **se cancelan**: al usar −4 y −3, Δcarga no cambia en ninguna de las 19 reacciones.

**El agua no lo explica.** El desbalance contiene solo H; omitir agua introduciría también O.

**La misma firma numérica tiene dos lecturas distintas:**

| | Lys-PG | D-Ala-LTA y D-Ala-WTA |
|---|---|---|
| H[c] en la ecuación | Ya está como reactivo | No aparece |
| Amina del producto | Protonada (residuo +2) | Neutra (residuo 0) |
| Arreglo aritmético | H[c] neto = 0 cierra masa y carga | Añadir n H⁺ como producto o protonar n aminas del producto cierra ambos |

Las dos familias usan convenciones opuestas de protonación en su producto. Esto es una observación del SBML, no una explicación bioquímica.

**Variantes `bm01608` y `bm01614`.** Respecto de sus análogas:

| Reacción | Producto SBML | Producto esperado | H[c] neto |
|---|---|---|---|
| `bm01608` | C187H342N24O159P24, −26 | C187H344N24O159P24, −24 | +2 |
| `bm01614` | C189H349N24O159P24, −23 | C189H348N24O159P24, −24 | −1 |

El coeficiente de H[c] compensa exactamente la diferencia del producto, de modo que ΔH y Δcarga quedan iguales al resto de la familia. **Hipótesis:** un ajuste puntual de fórmula y coeficiente. No se puede confirmar con los datos internos.

## 5. Anotaciones y contexto genómico

Búsqueda local en el GFF de DSM 319 (`tables/gene_annotation_context.tsv`):

- **`BMD_5108`**, único gen de las 9 reacciones de D-Ala-LTA, está anotado como **DegU**, un regulador de dos componentes. No es un gen *dlt*.
- Solo aparece anotado `dltE` (`BMD_0913`). No aparecen *dltA*–*dltD* ni *mprF*. Esto no demuestra su ausencia.
- `lysS` (`BMD_0098`) está anotado, pero el modelo no tiene un metabolito lisil-tRNA.
- Las 9 reacciones de Lys-PG no tienen EC ni GPR. `bm01562` tiene EC 6.1.1.13 y no tiene GPR.

**Relación con otros bloques.** Los aceptores de D-Ala-LTA (`cpd15746`–`cpd15754`) son los productos de las reacciones de LTA del bloque CDP, cuya función sigue como hipótesis pendiente. El aceptor de `bm01562` (`cpd15661`) es el producto de `bm01563`. Observación colateral: los GPR contiguos `BMD_5109`, `BMD_5112` y `BMD_5115`, usados en LTA en los bloques UDP y CDP, están anotados como *degS*, *tagO* y *tagA*.

## 6. Evidencia archivada pertinente

Sin consultas nuevas (ver `tables/archived_bigg_reactions.tsv`):

- **BiGG `LIPO3S24_BS`** (iYO844), D-Ala en LTA: incluye H2O y 4800 H para 2400 unidades. Cierra en elementos; sus campos de carga no cierran.
- **BiGG `TECA2S`** (iSB619), D-Ala en WTA: cierra en elementos y carga, con solo 26 H.

Ambas combinan varios pasos y usan convenciones distintas. **No resuelven el problema** y deben contrastarse con Rhea o ChEBI.

## 7. Dos preguntas que se mantienen separadas

1. **¿Por qué no cierra la ecuación?** Queda pendiente del contraste externo; este informe solo identifica las piezas candidatas.
2. **¿Representa la reacción la función que pretende modelar?** No evaluado. Hay señales que revisar: el GPR de D-Ala-LTA, la ausencia de GPR en Lys-PG y la falta de un metabolito lisil-tRNA.

## 8. Limitaciones

- No se consultó ninguna fuente externa nueva. MetaCyc no se ha intentado en este bloque.
- ATP y AMP no están archivados en ChEBI; se usaron sus entradas de BiGG.
- La búsqueda de genes depende del texto de la anotación del GFF.
- El tipo de enlace se infirió de nombres y fórmulas.

## 9. Archivos y reproducción

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/atp_amp_ppi/code/characterize_atp_amp_ppi.py --outdir <carpeta_vacia>
```

Dos ejecuciones dieron resultados idénticos. El script no usa la red. Propuesta de casos: `representative_reactions.tsv`. Preguntas pendientes: `external_questions.tsv`.
