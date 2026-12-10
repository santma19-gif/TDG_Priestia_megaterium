# Comparación gapseq DSM 319 vs iJA1121

Comparación directa entre el modelo gapseq de *P. megaterium* DSM 319 y el modelo
publicado iJA1121 (misma cepa). Pruebas P0.1, P0.2 y P1, ejecutadas el 2026-12-09
con autorización del usuario. Los modelos de entrada no se modifican.

- Entorno: `/Volumes/TDG_SSD/conda_envs/memote` (Python 3.10.22, cobra 0.32.1, optlang 1.9.1, GLPK).
- Entradas (SHA-256 en cada `reports/*_log.txt`):
  - `models/gapseq/DSM_319_gapseq.xml` (idéntico a `results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic.xml`)
  - `results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic-draft.xml`, `-medium.csv` y `.gff`
  - `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml` (idéntico a `data/models/iJA1121/iJA1121.xml`)
  - `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff`

Ejecutar desde la raíz del repositorio, en este orden:

```bash
PY=/Volumes/TDG_SSD/conda_envs/memote/bin/python
$PY results/model_comparison_DSM319/code/p01_inventory.py
$PY results/model_comparison_DSM319/code/p02_medium_mapping.py
$PY results/model_comparison_DSM319/code/p1_growth.py   # lee tablas de P0.2
```

## P0.1 Inventario estructural (`p01_inventory.py`)

Las categorías tienen la misma definición en ambos modelos (`common.reaction_category`): intercambio, demanda y
sumidero según COBRApy; biomasa = reacción objetivo; transporte = metabolitos en más de un compartimento; interna =
resto. En gapseq, una reacción viene del *gap-filling* si está en el modelo final y no en el borrador.

| Categoría | gapseq DSM 319 | (de ellas, gap-filling) | iJA1121 |
|---|---:|---:|---:|
| Interna | 2249 | 87 | 1321 |
| Transporte | 326 | 11 | 204 |
| Intercambio | 194 | 10 | 182 |
| Demanda | 1 | 0 | 1 |
| Biomasa | 1 | 0 | 1 |
| **Total** | **2771** | **108** | **1709** |
| Metabolitos (únicos sin compartimento) | 2249 (2047) | | 1349 (1171) |
| Compartimentos | c0, e0, p0 | | c, e |
| Genes declarados | 1057 | | 1121 |

- iJA1121 declara 1121 genes, pero 13 identificadores no son genes: son restos de las reglas GPR
  (`and/or`, `or`, `BMD_`, `18`…). Tiene 1108 locus tags válidos, todos del cromosoma CP001982.
- GCA_000025805.1 contiene solo el cromosoma CP001982.1.
- Los genes de gapseq (ORF de pyrodigal) se tradujeron a locus tags NCBI por codón de parada y hebra: 992 con
  coordenadas exactas, 63 con el mismo codón de parada y otro inicio, 2 sin CDS en NCBI.
- Genes: 754 en ambos modelos, 301 solo en gapseq y 354 solo en iJA1121.
- Tres reacciones que el autor de iJA1121 clasifica como "Exchange reaction" conectan c y e, así que aquí cuentan
  como transporte (por ejemplo `bm01677` y `bm01682`, que liberan metanol y formamida directamente al medio).

Tablas: `p01_summary.tsv`, `p01_reaction_inventory.tsv` (todas las reacciones, con categoría, gap-filling, EC y
GPR), `p01_gene_mapping.tsv`.

## P0.2 Mapeo del medio (`p02_medium_mapping.py`)

El medio de iJA1121 tiene 15 entradas abiertas. 13 tienen equivalente en gapseq, verificado por KEGG, nombre y
fórmula (tabla `p02_medium_mapping.tsv`, con la evidencia de cada fila).

- El amonio se mapea a `cpd00013`: iJA1121 anota KEGG C00014 (amoníaco), pero la fórmula (H4N, +1) es la del ion amonio.
- El metanol (METHOL) se mapea a `cpd00116`, por nombre y fórmula; iJA1121 no anota su código KEGG.
- La formamida (FORMIE) y el shikimato-3-fosfato (SME3P) no tienen intercambio ni transporte en gapseq.

Papel de esas tres entradas en iJA1121 (`p02_ija1121_special_exchanges.tsv`):

| Entrada | FVA en el óptimo | Crecimiento con la entrada cerrada |
|---|---|---:|
| Metanol | [0, 0] | 0.238116 (sin cambio) |
| Formamida | [0, ~0] | 0.238116 (sin cambio) |
| Shikimato-3-fosfato | [−0.079, −0.079]: se consume | 0.232006 (−2.6 %) |

Compuestos del medio de gapseq ausentes del de iJA1121 (`p02_gapseq_only_medium.tsv`): acetato, Mn²⁺, Zn²⁺,
Cu²⁺, Cl⁻, Co²⁺, H₂S, Ni²⁺ y Fe³⁺. El `medium.csv` de gapseq coincide con el medio guardado en el SBML.

## P1 Crecimiento (`p1_growth.py`)

Límites de iJA1121: glucosa 5 y el resto de las entradas 1000 mmol gDW⁻¹ h⁻¹. Los compuestos añadidos en B también
se abren a 1000.

| Escenario | Medio | iJA1121 | gapseq DSM 319 |
|---|---|---:|---:|
| C | medio propio de cada modelo | 0.238116 | 0.607724 |
| A | medio publicado de iJA1121 (gapseq: 13 de 15 entradas) | 0.238116 | 0 |
| A1 | 13 entradas comunes en ambos | 0.232006 | 0 |
| A2 | A1 sin metanol | 0.232006 | 0 |
| B1 | A1 + Mn²⁺, Zn²⁺, Cu²⁺, Cl⁻, Co²⁺, Fe³⁺ | — | 19.291477 |
| B2 | A2 + Mn²⁺, Zn²⁺, Cu²⁺, Cl⁻, Co²⁺, Fe³⁺ | — | 0.498308 |

- En A, A1 y A2, gapseq no puede producir 12 de los 87 componentes de su biomasa
  (`p1_gapseq_biomass_precursors_A.tsv`): los seis iones, ACP, cobamida (`cpd00166`), peptidoglicano y tres ácidos
  teicoicos. Con los seis iones añadidos (B2) el modelo crece.
- Los seis iones son requeridos de forma individual (`p1_scenario_B_leave_one_out.tsv`); el acetato, el H₂S y el
  níquel no.
- **B1 no es interpretable como crecimiento con glucosa.** gapseq consume las 1000 unidades de metanol que el medio
  de iJA1121 deja abiertas y las oxida con O₂ (pFBA exploratorio: −1000 metanol, −865 O₂, +514 H₂O₂, +165 formiato,
  +92 CO₂). iJA1121 no consume metanol. Por eso se añadieron A2 y B2.
- Los valores de crecimiento no se comparan en términos absolutos: las reacciones de biomasa de los dos modelos tienen
  composición y costos de mantenimiento distintos.

Tablas: `p1_growth.tsv`, `p1_media.tsv` (entradas exactas de cada escenario), `p1_gapseq_biomass_precursors_A.tsv` y
`p1_scenario_B_leave_one_out.tsv`.

## Decisión (2026-12-09)

El usuario aprobó el escenario común para las pruebas siguientes: **A2 para iJA1121 frente a B2 para gapseq**. En A2
el shikimato-3-fosfato queda cerrado en iJA1121. Registro en el vault:
`Decisiones/2026-12-09 Escenario común A2 vs B2 para comparar gapseq DSM 319 e iJA1121.md`.

## Validación, fase 1: traducciones (2026-12-10)

> **Nota sobre fechas (añadida el 2026-12-09):** en esta sección y en las siguientes, «2026-12-10» es la fecha UTC de los registros de ejecución. En hora local (UTC−5), todo ocurrió el 2026-12-09, entre las 22:33 y las 22:55, incluidas las aprobaciones y decisiones del usuario atribuidas al 2026-12-10. El vault usa la fecha local. Los encabezados y el texto originales se conservan sin cambios.

Prepara las tablas de traducción para las pruebas V1 (flujos ¹³C) y V2 (Biolog), con los datos de
`data/experimental/iJA1121_Aminian-Dehkordi_2019/`. No se ejecutó ninguna simulación. Las decisiones del usuario
del 2026-12-09 fueron:
- consumo de glucosa de 1.52 para V1;
- dos variantes de iJA1121 en Biolog, con el SBML publicado como principal;
- incluir V4;
- umbral absoluto de crecimiento (1e-6) como principal y relativo (≥ 1 %) como variante.

```bash
PY=/Volumes/TDG_SSD/conda_envs/memote/bin/python
$PY results/model_comparison_DSM319/code/v0_map_13C_reactions.py      # candidatas V1
$PY results/model_comparison_DSM319/code/v0_propose_13C_mapping.py    # propuesta curada V1
$PY results/model_comparison_DSM319/code/v0_map_biolog_compounds.py   # traducción V2
```

**V1 (16 reacciones).** Cada reacción experimental se define como una conversión neta entre clases de compuestos
KEGG. `v0_13C_reaction_mapping_candidates.tsv` lista las candidatas de cada modelo.
`v0_13C_reaction_mapping_proposal.tsv` registra la decisión propuesta para cada una, con su justificación y su
orientación. Reglas principales:
- **PEP → piruvato (4):** incluye los PTS, porque enolasa (159 %) y PEP → piruvato (155 %) solo cuadran si se suma el piruvato del PTS.
- **Acetato (11):** se mide como secreción por el intercambio de acetato. En iJA1121, la acetato quinasa y la acetil-CoA sintetasa son irreversibles hacia el consumo; solo la acilfosfatasa (`bm00377`) produce acetato.
- **Nodo anaplerótico (12, 15, 16):** se traduce a enzimas concretas (piruvato carboxilasa, enzima málica y PEP carboxiquinasa), porque la Fig. 10 las representa por separado. Se excluyen la PEP carboxilasa, la oxalacetato descarboxilasa y la transcarboxilasa.
- **Fosfoglicerato mutasa de iJA1121 (`bm00275`):** su EC está guardado como un solo texto ("5.4.2.11,5.4.2.12"); se incluye manualmente.

**Estado:** pendiente de revisión del usuario.

**V2 (69 fuentes).** `v0_biolog_compound_mapping_candidates.tsv` busca cada fuente por tres vías:
- sinónimos escritos a mano;
- el identificador ModelSEED de la base de gapseq 6dd10631 (`dat/seed_metabolites_edited.tsv`), buscado directamente en gapseq;
- el KEGG de esa base, buscado en iJA1121.

Resultado: 37 fuentes con intercambio en ambos modelos, 13 solo en iJA1121, 4 solo en gapseq, 12 en ninguno y
3 polímeros. Correcciones manuales:
- **Ácido múcico:** ModelSEED anota `cpd01246` con el KEGG del glucarato (C00818), así que se descarta su coincidencia con `GLUCARATE[e]` de iJA1121.
- **Nombres no evidentes en ModelSEED:** rafinosa = "Melitose"; mio-inositol = "L-Inositol" (C00137).
- **D-arabitol:** la única coincidencia es L-arabitol, que es otro compuesto; no tiene equivalente.

iJA1121 predice crecimiento en la Fig. 3 para 4 fuentes que no tienen intercambio en el SBML publicado:
β-metil-D-glucósido, lactona del ácido L-galactónico, metil piruvato y ácido bromosuccínico.

**Estado:** pendiente de revisión del usuario.

## Validación, fase 2: V1, V3 y V4 (2026-12-10)

Las tablas de traducción de la fase 1 fueron aprobadas por el usuario el 2026-12-10. Escenario: iJA1121 en A2 y gapseq en B2, con los medios leídos de `tables/p1_media.tsv` (`code/validation_common.py`).

```bash
PY=/Volumes/TDG_SSD/conda_envs/memote/bin/python
$PY results/model_comparison_DSM319/code/v1_13C_fluxes.py
$PY results/model_comparison_DSM319/code/v3_chemostat.py
$PY results/model_comparison_DSM319/code/v4_formaldehyde.py
```

### V1 · Flujos ¹³C (`v1_13C_fluxes.tsv`, `v1_13C_summary.tsv`)

Glucosa fijada en 1.52 mmol/gDW/h. El rango de cada reacción se calcula optimizando directamente la suma orientada de las reacciones incluidas (conversión neta), no sumando rangos individuales. Valores en % del consumo de glucosa.

| | iJA1121 | gapseq DSM 319 |
|---|---:|---:|
| Crecimiento máximo (h⁻¹) | 0.0705 | 0.1515 |
| Valor medido dentro de FVA 100 % | 6/16 | 7/16 |
| Valor medido dentro de FVA ≥ 90 % | 12/16 | 16/16 |
| Intervalos FVA 90 % no acotados | 2 | 2 |
| Mediana del ancho de FVA 90 % (intervalos acotados) | 92 % | 262 % |
| Error absoluto medio de pFBA | 33.8 % | 27.1 % |
| Reacciones con \|error pFBA\| ≤ 10 % | 3 | 5 |

- **iJA1121, reacciones fuera de FVA 90 %:** 5, 6 y 9 (pentosas fosfato no oxidativas, dato de 21–22 %, intervalos con máximo de 18.5–19.9) y 12 (piruvato carboxilasa, dato de 57 %, intervalo de 0–40).
- **gapseq:** todas las reacciones caen dentro de FVA 90 %, pero con intervalos unas 3 veces más anchos.
- **Control frente a la Fig. 10:** el FVA de iJA1121 reproduce aproximadamente los intervalos del artículo (por ejemplo, glucosa → G6P 0–99.2; aldolasa −16.2 a 135 frente a −16 a 136; citrato sintasa −698 a 182 frente a −723 a 193). En las reacciones 5, 6 y 9, en cambio, los intervalos al 90 % son casi el espejo de los publicados (−41.5 a 18.5 frente a −19 a 41). Esto es compatible con que el artículo haya usado el sentido opuesto al de la Tabla 3 para esas tres reacciones. No se verificó.
- **Hallazgo sobre la reacción 10 en iJA1121:** con pFBA, el piruvato pasa a acetil-CoA por la piruvato oxidasa (`bm00374`, poxL, 141 %) y la fosfotransacetilasa en sentido inverso (`bm00375`), no por las piruvato deshidrogenasas traducidas (0 %). Además, `bm01162` (NADP, en sentido inverso) y `bm00397` (NAD) forman un ciclo a través del malonato semialdehído que convierte NADPH en NADH sin producir acetil-CoA neto. La traducción aprobada no cubre la ruta de la piruvato oxidasa; pendiente de decisión del usuario.
- **gapseq:** la PEP carboxiquinasa (reacción 16) funciona al revés, como carboxilasa (pFBA −35 %; dato de 0).

### V3 · Quimiostato (`v3_chemostat.tsv`)

| Condición | μ medido | μ iJA1121 (pred/medido) | μ gapseq (pred/medido) |
|---|---:|---:|---:|
| DSM319 | 0.106 | 0.0705 (0.67) | 0.1515 (1.43) |
| MS941 c1 | 0.110 | 0.0752 (0.68) | 0.1615 (1.47) |
| MS941 c2 | 0.426 | 0.2399 (0.56) | 0.5153 (1.21) |
| WH320 | 0.096 | 0.0608 (0.63) | 0.1306 (1.36) |
| WH323 | 0.107 | 0.0710 (0.66) | 0.1525 (1.43) |

- **Rendimiento constante:** 0.0464 gDW/mmol en iJA1121 y 0.0997 en gapseq, frente a 0.068–0.082 medidos. Ninguno de los dos modelos aplica un mantenimiento mínimo obligatorio, así que el crecimiento predicho es proporcional a la glucosa.
- **Correlación del artículo:** el Pearson R = 0.99 publicado (con intercepto forzado a cero) se obtendría con cualquier modelo de rendimiento constante; no mide la exactitud absoluta.

### V4 · Formaldehído (`v4_formaldehyde.tsv`)

Entrada de formaldehído directa al citosol (sink), glucosa fijada en 1.52.

- **Resultado:** **ambos modelos aumentan el crecimiento con el formaldehído**, de forma lineal. iJA1121 pasa de 0.0705 a 0.1479 con 10 mmol/gDW/h, y gapseq de 0.1515 a 0.3176. Lo mismo ocurre en los modos permitido y forzado.
- **Ruta:** en ambos, el formaldehído entra a la vía de la ribulosa monofosfato por la hexulosa-6-fosfato sintasa (EC 4.1.2.43). En iJA1121 es `bm00300` (BMD_1519, BMD_0891, …) y en gapseq `rxn03643_c0`.
- **No se reproduce la Fig. 9 del artículo** (crecimiento constante en iJA1121). iJA1121 no tiene formaldehído extracelular. Si el intercambio del artículo se añadió en el exterior sin transportador, el formaldehído no podía entrar; esto no se verificó.
- **Límite de la prueba:** FBA no representa la toxicidad. Un modelo con la vía de la ribulosa monofosfato siempre podrá asimilar formaldehído si se le permite entrar.

### V1 · Enmienda de la reacción 10 (2026-12-10)

Decisión del usuario (2026-12-10): ampliar la reacción 10 para incluir la ruta de la piruvato oxidasa. En `code/v0_map_13C_reactions.py` se añadieron las conversiones piruvato → acetil fosfato y piruvato → acetato, así como los EC 1.2.3.3 y 1.2.5.1. Con esto, la propuesta regenerada incluye `bm00374` (iJA1121) y `rxn09167_c0` (gapseq). Los resultados anteriores se conservan con el sufijo `_traduccion_original` (`tables/v1_13C_fluxes_traduccion_original.tsv`, `tables/v1_13C_summary_traduccion_original.tsv`, `reports/v1_13C_fluxes_log_traduccion_original.txt`). La tabla de arriba corresponde a la traducción original.

| | iJA1121 original → enmendada | gapseq original → enmendada |
|---|---:|---:|
| Reacción 10, pFBA (dato 114 %) | 0 → 141 % (error −114 → +27) | 79.5 → 79.5 % (sin cambio) |
| Reacción 10, FVA 90 % | 0 a ∞ → −∞ a ∞ | −163 a 248 (sin cambio) |
| Error absoluto medio de pFBA | 33.8 → 28.3 % | 27.1 → 27.1 % |
| Dentro de FVA 90 % | 12/16 → 12/16 | 16/16 → 16/16 |

- En gapseq, `rxn09167_c0` (piruvato oxidasa con ubiquinona-8) no lleva flujo en la solución pFBA, así que los valores no cambian.
- **Discrepancia de signo de las reacciones 5, 6 y 9:** queda registrada como discrepancia y la orientación **no se modifica** (decisión del usuario, 2026-12-10). Los intervalos de iJA1121 en esas tres reacciones son casi el espejo de los de la Fig. 10. Sigue sin verificarse si el artículo usó el sentido opuesto al de la Tabla 3.

## Validación, fase 2: V2 Biolog (2026-12-10)

```bash
$PY results/model_comparison_DSM319/code/v2_biolog.py
```

- **Traducción:** `tables/v0_biolog_compound_mapping_candidates.tsv` (aprobada el 2026-12-10).
- **Condición:** medio del escenario (A2 o B2) sin glucosa; la fuente se ofrece con un consumo máximo de 5 mmol/gDW/h. Si la fuente no tiene intercambio en el modelo, se predice "no crece".
- **Umbrales:**
  - absoluto: μ > 1e-6 (principal);
  - relativo: ≥ 1 % del crecimiento con glucosa a 5, es decir, 0.00232 en iJA1121 y 0.00498 en gapseq.
- **Variante (b) de iJA1121:** SBML más los transportadores hipotéticos de la Table S1. No se ejecutó porque es idéntica a (a):
  - los transportadores de D-glucuronato (`Rt_bm01700`), N-acetil-manosamina (`Rt_bm01655`), β-hidroxibutirato (`Rt_bm01696`) y propionato (`Rt_bm01665`) ya están en el SBML publicado;
  - el metil piruvato no existe como metabolito en iJA1121 (`MPYR` es mercaptopiruvato, KEGG C00957).
- **Salidas:** `tables/v2_biolog.tsv` (por fuente), `tables/v2_biolog_summary.tsv` (métricas) y `reports/v2_biolog_log.txt`.

| Modelo | Fuentes | VP | VN | FP | FN | Exactitud | Sensibilidad | Especificidad | MCC |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| iJA1121 | 69 | 44 | 19 | 1 | 5 | 0.913 | 0.898 | 0.950 | 0.808 |
| iJA1121 | 56 fuera de Table S1 | 34 | 19 | 1 | 2 | 0.946 | 0.944 | 0.950 | 0.885 |
| gapseq DSM 319 | 69 | 29 | 16 | 4 | 20 | 0.652 | 0.592 | 0.800 | 0.356 |
| gapseq DSM 319 | 56 fuera de Table S1 | 25 | 16 | 4 | 11 | 0.732 | 0.694 | 0.800 | 0.474 |

- **Umbrales:** los dos umbrales dan resultados idénticos. Ninguna fuente con crecimiento queda entre 1e-6 y el 1 %.
- **iJA1121, falsos negativos:**
  - β-metil-D-glucósido, lactona del ácido L-galactónico, metil piruvato y ácido bromosuccínico no tienen metabolito en el modelo;
  - el ácido propiónico tiene intercambio y transportador, pero el modelo no crece.
- **iJA1121, falso positivo:** ácido α-cetoglutárico.
- **gapseq, falsos negativos:** 20. De ellos, 16 no tienen intercambio:
  - dextrina, gentiobiosa, turanosa, β-metil-glucósido, N-acetil-manosamina, F6P, ácido piroglutámico, ácido galacturónico, lactona galactónica, ácido glucurónico, ácido quínico, metil piruvato, ácido bromosuccínico, β-hidroxibutirato, α-cetobutirato y acetoacetato.

  Los otros 4 tienen intercambio pero el modelo no crece: salicina, mio-inositol, L-histidina y ácido α-hidroxibutírico. El déficit de gapseq se debe sobre todo a la falta de transportadores o intercambios.
- **gapseq, falsos positivos:** N-acetil-D-galactosamina, ácido N-acetil-neuramínico, D-serina y ácido α-cetoglutárico.
- **Control frente a la Fig. 3:** las predicciones de iJA1121 calculadas aquí con el SBML difieren de las publicadas en 6 de las 69 fuentes:
  - las 4 sin metabolito en el modelo (la Fig. 3 las da como crecimiento);
  - D-serina (la Fig. 3 da crecimiento; el SBML no crece);
  - ácido α-cetoglutárico (la Fig. 3 da no crecimiento; el SBML crece).

  Por eso la exactitud de iJA1121 en la Fig. 3 no se reproduce con el SBML publicado. La causa no se verificó: podría ser otra versión del modelo u otras condiciones.
- **Sesgo a favor de iJA1121:** el modelo se corrigió con 13 de estas fuentes (Table S1). En las 56 restantes, iJA1121 mantiene un MCC de 0.885 y gapseq tiene 0.474.

## Inventario de archivos (añadido el 2026-12-09)

Lista completa de lo que hay en esta carpeta. Cada script escribe su registro en `reports/<script>_log.txt`, con los SHA-256 de sus entradas y la hora de fin en UTC.

| Script (`code/`) | Tablas (`tables/`) | Registro (`reports/`) |
|---|---|---|
| `p01_inventory.py` | `p01_reaction_inventory.tsv`, `p01_gene_mapping.tsv`, `p01_summary.tsv` | `p01_inventory_log.txt` |
| `p02_medium_mapping.py` | `p02_medium_mapping.tsv`, `p02_medium_candidates.tsv` (candidatos automáticos por KEGG y nombre, antes de la curación que da `p02_medium_mapping.tsv`), `p02_gapseq_only_medium.tsv`, `p02_ija1121_special_exchanges.tsv` | `p02_medium_mapping_log.txt` |
| `p1_growth.py` | `p1_growth.tsv`, `p1_media.tsv`, `p1_scenario_B_leave_one_out.tsv`, `p1_gapseq_biomass_precursors_A.tsv` | `p1_growth_log.txt` |
| `v0_map_13C_reactions.py` | `v0_13C_reaction_mapping_candidates.tsv` | `v0_map_13C_reactions_log.txt` |
| `v0_propose_13C_mapping.py` | `v0_13C_reaction_mapping_proposal.tsv` | `v0_propose_13C_mapping_log.txt` |
| `v0_map_biolog_compounds.py` | `v0_biolog_compound_mapping_candidates.tsv` | `v0_map_biolog_compounds_log.txt` |
| `v1_13C_fluxes.py` | `v1_13C_fluxes.tsv`, `v1_13C_summary.tsv` | `v1_13C_fluxes_log.txt` |
| `v2_biolog.py` | `v2_biolog.tsv`, `v2_biolog_summary.tsv` | `v2_biolog_log.txt` |
| `v3_chemostat.py` | `v3_chemostat.tsv` | `v3_chemostat_log.txt` |
| `v4_formaldehyde.py` | `v4_formaldehyde.tsv` | `v4_formaldehyde_log.txt` |
| `p6_reaction_matching.py` (añadido el 2026-12-10) | `p6_metabolite_mapping.tsv`, `p6_reaction_pairs.tsv`, `p6_reaction_classification.tsv`, `p6_summary.tsv`, `p6_by_subsystem.tsv`, `p6_control_V1.tsv`, `p6_review_pairs.tsv`, `p6_review_central_unpaired.tsv` | `p6_reaction_matching_log.txt` |
| `p6b_untranslated_candidates.py` (añadido el 2026-12-10) | `p6b_untranslated_candidates.tsv` | `p6b_untranslated_candidates_log.txt` |
| `p4_blocked_reactions.py` (añadido el 2026-12-10) | `p4_blocked_reactions.tsv`, `p4_summary.tsv`, `p4_by_subsystem.tsv`, `p4_shared_discordant.tsv` | `p4_blocked_reactions_log.txt` |
| `p3_gene_essentiality.py` (añadido el 2026-12-10) | `p3_gene_essentiality.tsv`, `p3_summary.tsv`, `p3_discordant.tsv` | `p3_gene_essentiality_log.txt` |
| `p2_pfba_comparison.py` (añadido el 2026-12-10) | `p2_pfba_shared_fluxes.tsv`, `p2_exchanges.tsv`, `p2_atp_balance.tsv`, `p2_furch_chemostat.tsv` (2026-12-10, posterior), `p2_summary.tsv` | `p2_pfba_comparison_log.txt` |

Los módulos compartidos son `common.py` y `validation_common.py`.

**Versiones anteriores a la enmienda de la reacción 10:** se conservan con el sufijo `_traduccion_original`. Son salidas de los mismos scripts antes de ampliar la reacción 10:
- `tables/v0_13C_reaction_mapping_candidates_traduccion_original.tsv`
- `tables/v0_13C_reaction_mapping_proposal_traduccion_original.tsv`
- `tables/v1_13C_fluxes_traduccion_original.tsv`
- `tables/v1_13C_summary_traduccion_original.tsv`
- `reports/v0_map_13C_reactions_log_traduccion_original.txt`
- `reports/v0_propose_13C_mapping_log_traduccion_original.txt`
- `reports/v1_13C_fluxes_log_traduccion_original.txt`

La carpeta `code/__pycache__/` la genera Python; ya está excluida por `.gitignore` (regla `__pycache__/`).

## P6 Emparejamiento de reacciones (2026-12-10)

Responde a la pregunta original del usuario: qué reacciones tiene cada modelo que el otro no tiene. P0.1 solo había contado las reacciones; P6 las empareja. El diseño se presentó el 2026-12-09 y se aprobó el 2026-12-10, y el usuario dio P6 por cerrado el mismo día (fechas en hora local). Los detalles del método, las decisiones y las cifras intermedias están en el docstring de `code/p6_reaction_matching.py`.

```bash
$PY results/model_comparison_DSM319/code/p6_reaction_matching.py
$PY results/model_comparison_DSM319/code/p6b_untranslated_candidates.py   # lee tablas de P6
```

### Método

Como iJA1121 no anota identificadores de reacción (solo EC), el emparejamiento parte de los metabolitos.

**Paso 0. Traducción de metabolitos de iJA1121 a gapseq.** Rutas, en orden:
- traducción manual (20 metabolitos);
- identificador de ModelSEED (155);
- KEGG (736);
- BiGG más fórmula (9);
- nombre más fórmula (20).

Quedan **231 de 1171 sin traducir**. Los estereoisómeros y anómeros de glucosa, G6P, F6P, FBP, R5P e isocitrato se tratan como un solo metabolito. El periplasmo de gapseq cuenta como exterior.

**Firma de una reacción:** la estequiometría neta, sin H₂O, y sin H⁺ salvo en los transportes. Es independiente del sentido y de la escala.

| Capa | Criterio | Clase |
|---|---|---|
| 1 | Misma firma | compartida |
| 2 | Misma firma tras igualar cofactores (NAD/NADP, quinonas y FAD, ATP/GTP, ferredoxina/flavodoxina) o el número de H⁺ en los transportes | compartida con diferencia de cofactor |
| 3 | Comparten gen o EC, y Jaccard ≥ 0.5 en los metabolitos principales | probable |
| 4 | Comparten gen **y** EC, Jaccard > 0, y ninguna de las dos tiene pareja en las capas 1 a 3 | agrupación distinta |
| 4s | X = Y ± Z (Y y Z del otro modelo) o X ± Y = W (Y del mismo modelo, W del otro); las tres reacciones comparten un gen | agrupación distinta |
| — | Ninguna; se marca `enzima_compartida` si comparte gen y EC sin cumplir la capa 4 | solo en su modelo |

- **Intercambios:** se comparan por el metabolito que intercambian.
- **Biomasa:** queda fuera.
- **Excepciones manuales (`EXCEPCIONES`):** 15 parejas rechazadas y 1 forzada a la capa 4.

### Historia de las correcciones

Todas fueron aprobadas por el usuario el 2026-12-10.

1. **Capa 4 original** (gen y EC compartidos): 2968 parejas, sobre todo de enzimas promiscuas, con 1910 parejas sin ningún metabolito principal común. Daba 604 reacciones de gapseq en «agrupación distinta». **Corrección:** exigir Jaccard > 0 y que ninguna de las dos reacciones tenga pareja en las capas 1 a 3.
2. **Revisión de las 47 parejas centrales de la capa 3:**
   - **A.** Estereoisómeros y anómeros pasan a la capa 1 (5 parejas).
   - **B.** Las variantes de gapseq con otros donadores de fosfato siguen en la capa 3 (16 parejas).
   - **C.** FAD/FADH₂ se iguala a quinona/quinol en la capa 2 (16 parejas con otro aceptor de electrones).
   - **D.** 9 parejas rechazadas, más MenD forzada a la capa 4.
3. **Capa 4s** («suma de dos reacciones»). Sin condición génica explicaba 125 reacciones, muchas por rutas alternativas con la misma conversión neta o por ciclos de nucleótidos. Se añadió la condición de que las tres reacciones compartan un gen. Además se rechazaron 5 descomposiciones de aminotransferasas y de la cistationina γ-sintasa (6 parejas).
4. **Traducciones manuales.** `p6b_untranslated_candidates.py` buscó candidatos con la misma fórmula sin H para los 251 metabolitos sin traducir. Se aceptaron 20 como el mismo compuesto. Se excluyó la cobalto-precorrina 5A, porque KEGG C11541 se llama «Cobalt-precorrin 5» sin distinguir 5A de 5B.
5. **Errores del código corregidos:**
   - las excepciones se aplicaban solo a la primera fila de una pareja repetida;
   - la etiqueta de la capa 2 quedaba vacía cuando solo cambiaba el número de H⁺;
   - la clase `trivial_periplasmo` pasó a llamarse `sin_firma`.

### Resultado final

| Clase | iJA1121 | gapseq DSM 319 |
|---|---:|---:|
| Compartida | 1057 | 1111 |
| Compartida con diferencia de cofactor | 25 | 83 |
| Probable | 45 | 118 |
| Agrupación distinta (capas 4 y 4s) | 56 | 68 |
| **Solo en su modelo** | **521** | **1387** |
| … con enzima compartida (mismo gen y EC, otro sustrato) | 24 | 498 |
| … sin genes | 170 | 241 |
| … del *gap-filling* | — | 54 |
| Sin firma (agua, mutarrotaciones) | 4 | 3 |
| **Total (sin biomasa)** | **1708** | **2770** |

**Exclusivas por categoría:**

| Categoría | iJA1121 | gapseq |
|---|---:|---:|
| Internas | 349 | 1125 |
| Transportes | 90 | 169 |
| Intercambios | 81 | 92 |
| Demandas | 1 | 1 |

**Exclusivas de iJA1121 por subsistema del autor:**

| Subsistema | Reacciones |
|---|---:|
| Ácidos grasos y lípidos | 146 |
| Transporte | 83 |
| Intercambio | 82 |
| Aminoácidos | 52 |
| Cofactores y vitaminas | 48 |
| Carbohidratos | 45 |
| Pared celular | 36 |

**Parejas por capa:**

| Capa | Parejas |
|---|---:|
| 1 | 1018 |
| 2 | 141 |
| 3 | 162 |
| 4 | 254 |
| 4s | 41 |
| Intercambio | 104 |
| Rechazadas | 15 |
| Enzima (no cuentan para la clase) | 2608 |

**Control con V1:** 27 de las 31 reacciones de iJA1121 incluidas en V1 tienen pareja en las capas 1 a 3 con una reacción de gapseq de la misma conversión. Las 4 restantes no tienen equivalente en gapseq: los PTS de arbutina, salicina y N-acetilmurámico, y la piruvato oxidasa `bm00374` (EC 1.2.3.3, que produce acetil fosfato; la de gapseq es EC 1.2.5.1 y produce acetato).

### Hallazgos

Las tablas son la evidencia; las interpretaciones están marcadas como tales.

- **Aceptor de electrones en iJA1121.** La succinato deshidrogenasa (`bm00293`) y la malato:quinona oxidorreductasa (`bm00446`) reducen FAD libre. En gapseq, esas mismas reacciones usan menaquinona o ubiquinona (capa 2). Interpretación: afecta a cómo llegan esos electrones a la cadena respiratoria. No verificado.
- **Exclusivas centrales de iJA1121:**
  - la ruta acetato por piruvato oxidasa más acetil fosfatasa (`bm00374`, `bm00377`);
  - los PTS de arbutina, salicina y N-acetilmurámico;
  - la 4-hidroxi-2-oxoglutarato aldolasa (`bm00381`);
  - la CoA-transferasa del acetoacetato (`bm00501`).
- **Exclusivas centrales de gapseq:**
  - **sin genes:** fosfocetolasa (`rxn01187`), PDH2 con FMN (`rxn10951`) y alanina aminotransferasa (`rxn00191`);
  - **con genes:** oxalacetato descarboxilasa, fosfofructoquinasa dependiente de PPi, isocitrato deshidrogenasa con NAD, ciclo del metilcitrato y 12 CoA-transferasas con succinil-CoA o acetil-CoA;
  - 7 PTS de otros azúcares.
- **Lípidos:** gapseq no tiene ningún metabolito con la fórmula de los lípidos específicos de *B. megaterium* de iJA1121: ácidos lipoteicoicos, diglucosil-diacilgliceroles, cardiolipinas «(B.megaterium)» y acil-ACP de cadena ramificada.
  - **Aclaración (2026-12-10, tras P3):** la frase anterior se refiere a las especies concretas de iJA1121 (palmitoil, miristoil, iso-C14, iso-C15, anteiso-C15 e iso-C16). gapseq **sí** tiene ácidos lipoteicoicos, de otras especies (estearoil, iso-C17 y anteiso-C17), y los incluye en su reacción de biomasa.
- **Enzima compartida:** 498 exclusivas de gapseq usan un gen y un EC que también están en iJA1121, aplicados a otros sustratos. Interpretación: anotación más amplia de enzimas promiscuas en gapseq.

### Limitaciones

1. **Metabolitos sin traducir: 231.**
   - 153 no tienen candidato con su fórmula en gapseq; es una ausencia confirmada.
   - 78 tienen candidatos que, por nombre, son otros isómeros. Ninguno se revisó en una base química.

   En total, 280 de las 521 exclusivas de iJA1121 involucran algún metabolito sin traducir; en 172 de ellas no hay ningún candidato.
2. **Capa 3, revisada solo en el metabolismo central.** En las 47 parejas centrales, 10 eran incorrectas. De la capa 3 depende la clase de 45 reacciones de iJA1121 y 118 de gapseq. Cota: si todas fueran incorrectas, las exclusivas subirían como mucho a 566 y 1505.
3. **Capa 4 no revisada:** 254 parejas, casi todas de elongación de ácidos grasos. De ella y de la 4s depende la clase de 56 reacciones de iJA1121 y 68 de gapseq.
4. **Muestras sin revisar:** las de 20 parejas de las capas 1 y 2, en `p6_review_pairs.tsv`. La capa 1 es una coincidencia exacta. La capa 2 no cambia el conteo de exclusivas.
5. **Las ecuaciones a medio paso no se resuelven** si intervienen proteínas portadoras de fosfato que iJA1121 no modela, como los pasos EIIB del PTS en gapseq.
6. **Contenido, no función.** P6 compara qué reacciones contiene cada modelo, no si pueden llevar flujo. Eso corresponde a P4 (reacciones bloqueadas), que no se ha hecho.

## P4 Reacciones bloqueadas (2026-12-10)

Autorizado por el usuario («Sí, sigamos con P4»). Las decisiones del método se tomaron por defecto y se informaron al usuario. P4 complementa a P6: P6 dice qué reacciones contiene cada modelo y P4 dice cuáles pueden llevar flujo.

```bash
$PY results/model_comparison_DSM319/code/p4_blocked_reactions.py   # lee tablas de P1 y P6; unos 2 minutos
```

### Método

- **Reacción bloqueada:** su flujo mínimo y su flujo máximo son 0 en un FVA sin exigir crecimiento. Se calculó con `cobra.flux_analysis.find_blocked_reactions` y la tolerancia por defecto (`model.tolerance` = 1e-7).
- **Dos condiciones:**
  - **medio:** iJA1121 en A2 y gapseq en B2, con los medios de `tables/p1_media.tsv` y glucosa con consumo máximo 5;
  - **abierto:** todos los intercambios abiertos en ambos sentidos (`open_exchanges=True`). Mide el bloqueo estructural, que no depende del medio.
- **Cruce con P6:** fracción de reacciones bloqueadas por clase de P6, y parejas compartidas (capas 1, 2 e intercambio) bloqueadas en un solo modelo.

### Resultado

| | iJA1121 | gapseq DSM 319 |
|---|---:|---:|
| Reacciones | 1709 | 2771 |
| Bloqueadas con el medio | 565 (33.1 %) | 1219 (44.0 %) |
| Bloqueadas con todo abierto | 325 (19.0 %) | 1043 (37.6 %) |
| Internas bloqueadas con todo abierto | 266 de 1321 (20.1 %) | 948 de 2249 (42.2 %) |
| Transportes bloqueados con todo abierto | 27 de 204 (13.2 %) | 54 de 326 (16.6 %) |
| Exclusivas de P6 | 521 | 1387 |
| Exclusivas bloqueadas con todo abierto | 121 (23.2 %) | 758 (54.7 %) |
| **Exclusivas no bloqueadas con todo abierto** | **400** | **629** |
| Exclusivas no bloqueadas con el medio | 290 | 525 |

- **gapseq, exclusivas con enzima compartida** (mismo gen y EC que una reacción de iJA1121, pero otro sustrato): 357 de 498 están bloqueadas con todo abierto.
- **gapseq, reacciones del *gap-filling*:** 8 de 108 bloqueadas con todo abierto (7.4 %), frente a 1035 de 2662 en el resto (38.9 %).
- **iJA1121, exclusivas no bloqueadas con todo abierto, por subsistema:**

  | Subsistema | Reacciones |
  |---|---:|
  | Ácidos grasos y lípidos | 138 |
  | Transporte | 72 |
  | Intercambio | 67 |
  | Pared celular y cápsula | 35 |
  | Aminoácidos | 27 |
  | Carbohidratos | 21 |
  | Cofactores y vitaminas | 19 |

- **Parejas compartidas bloqueadas en un solo modelo** (`p4_shared_discordant.tsv`):

  | Condición | Ninguna bloqueada | Ambas | Solo en iJA1121 | Solo en gapseq |
  |---|---:|---:|---:|---:|
  | Medio | 826 | 190 | 135 | 112 |
  | Todo abierto | 925 | 92 | 95 | 151 |

- **Discrepancias en el metabolismo central:**
  - bloqueadas solo en iJA1121: butiril-CoA:acetato CoA-transferasa (`bm00398`), PLP sintasa (`bm00793`), tagatosa-1,6-bisfosfato aldolasa (`bm00424`, solo con todo abierto), PTS de lactosa (`Rt_bm00993`) y PTS de N-acetilglucosamina (`Rt_bm00991`, solo con el medio);
  - bloqueadas solo en gapseq: 4-hidroxi-2-oxoglutarato aldolasa (`rxn15044`), PTS de salicina (`rxn05647`, solo con todo abierto) y succinato deshidrogenasa con ubiquinona-6 (`rxn09417`).
- **Demanda de gapseq:** su única reacción de demanda (`DM_cpd01042_c0`, sumidero de p-cresol) está bloqueada en las dos condiciones.

### Interpretación

Hipótesis, sin verificar:

- **gapseq:** más de la mitad de sus exclusivas no puede llevar flujo ni siquiera con el medio abierto. Gran parte son anotaciones amplias de enzimas promiscuas que quedan desconectadas del resto de la red. La diferencia de contenido entre los modelos (1387 frente a 521 exclusivas) se reduce a 629 frente a 400 si solo se cuentan las que pueden funcionar.
- **iJA1121:** sus exclusivas no bloqueadas se concentran en lípidos y pared celular, coherente con los lípidos específicos de *B. megaterium* que gapseq no tiene (P6).
- **PTS de lactosa en iJA1121:** está bloqueado, aunque en V2 el modelo crece con lactosa. Debe usar otra vía de entrada. No se verificó.

### Limitaciones

1. **Tolerancia:** el resultado depende de la tolerancia de 1e-7. No se probó otra.
2. **Condición abierta:** abre todos los intercambios, pero no añade los metabolitos que no tienen intercambio. Una reacción bloqueada en esa condición puede deberse a que falta un intercambio, y no necesariamente a un hueco interno.
3. **No se usa FVA sin ciclos (*loopless*):** una reacción que solo lleva flujo dentro de un ciclo interno cuenta como no bloqueada.

## P3 Esencialidad de genes (2026-12-10)

Autorizado por el usuario («Sí, añade la línea fechada y sigamos con P3»). Las decisiones del método se tomaron por defecto y se le informaron.

```bash
$PY results/model_comparison_DSM319/code/p3_gene_essentiality.py   # lee tablas de P0.1, P1 y P6; unos 20 s
```

### Método

- **Eliminación de genes:** uno a la vez, con `cobra.flux_analysis.single_gene_deletion`, en el medio de la comparación (iJA1121 en A2, gapseq en B2).
- **Gen esencial:** crecimiento ≤ 1e-6 (umbral principal) o < 1 % del crecimiento sin eliminar (variante). Es el mismo criterio que el usuario aprobó para V2.
- **Comparación por locus tag:**
  - los genes de gapseq se traducen con `p01_gene_mapping.tsv`;
  - de iJA1121 solo cuentan los 1108 identificadores válidos;
  - quedan sin comparar 13 identificadores no válidos de iJA1121 y 2 genes de gapseq sin locus tag. Ninguno de ellos es esencial.
- **Causa de una discrepancia** (gen esencial en el modelo A y no en el B). Se usan las reacciones que el gen inactiva en cada modelo y sus parejas de P6 (capas 1 a 4s e intercambio):
  - **sin pareja:** ninguna de las reacciones inactivadas en A tiene pareja en B;
  - **isoenzima o GPR distinta en B:** hay parejas, pero ninguna queda inactivada al eliminar el gen en B;
  - **ruta alternativa en B:** alguna pareja queda inactivada en B, pero B crece igualmente.

### Resultado

Los dos umbrales dan el mismo resultado.

| | iJA1121 | gapseq DSM 319 |
|---|---:|---:|
| Crecimiento sin eliminar (h⁻¹) | 0.232006 | 0.498308 |
| Genes esenciales | 125 | 135 |
| … entre los 754 compartidos | 113 | 132 |
| … entre los genes que solo tiene ese modelo | 12 de 354 | 3 de 301 |

**Genes compartidos (754):**

| Esenciales en ambos | Solo en iJA1121 | Solo en gapseq | No esenciales en ninguno |
|---:|---:|---:|---:|
| 78 | 35 | 54 | 587 |

- **Concordancia global:** 0.882.
- **Índice de Jaccard sobre los esenciales:** 0.467.

**Causas de las discrepancias:**

| Causa | Esencial solo en iJA1121 | Esencial solo en gapseq |
|---|---:|---:|
| Isoenzima o GPR distinta en el otro modelo | 20 | 13 |
| Ruta alternativa en el otro modelo | 14 | 39 |
| Sin pareja | 1 | 2 |

**Qué hacen los genes discrepantes:**
- **Esenciales solo en gapseq:** 24 de 54 son de síntesis de cofactores y vitaminas según el subsistema de iJA1121. Por ejemplo, tiamina, riboflavina, pantotenato y CoA, hemo, folato y cobamida. Otros 14 no inactivan ninguna reacción en iJA1121, porque allí tienen isoenzimas.
- **Esenciales solo en iJA1121:** 14 de 35 son de aminoácidos (arginina por acetilornitina, lisina por acetil-diaminopimelato, histidina y aromáticos) y 7 de nucleótidos.
- **Esenciales en genes que solo tiene un modelo:**
  - en iJA1121, ácidos grasos ramificados, ácidos lipoteicoicos y glicolípidos (BMD_0404, 1450, 1644, 2007, 2572, 4207, 4575, 5108, 5109 y 5115), además de BMD_0096 (dihidroneopterina aldolasa) y BMD_0275 (FGAM sintasa);
  - en gapseq, BMD_0554 (tiazol sintasa), BMD_4572 (fosfatidilglicerofosfato fosfatasa) y BMD_5164 (CTP sintasa).

**Composición de la biomasa:**

| | Reactivos | Cofactores |
|---|---:|---|
| iJA1121 | 46 | Solo NAD⁺, NADP⁺, NADPH, 10-formil-THF y menaquinol-8, más un componente genérico de ácido lipoteicoico |
| gapseq | 87 | FAD, tiamina difosfato, CoA, hemo, PLP, SAM, riboflavina, cobamida, sirohemo, menaquinona-8, THF y 5-metil-THF, además de ácidos lipoteicoicos de varias especies |

### Interpretación

Hipótesis, sin verificar:

- **Biomasa y cofactores.** La mayoría de los genes esenciales solo en gapseq se explican por la composición de la biomasa, no por la red. iJA1121 no exige esos cofactores, así que su síntesis no es esencial en ese modelo. En esos casos, la etiqueta automática «ruta alternativa» describe mal la causa.
- **Aminoácidos y nucleótidos.** Los genes esenciales solo en iJA1121 reflejan rutas sin redundancia en iJA1121, para las que gapseq anota isoenzimas o rutas alternativas.

### Limitaciones

1. **Sin datos experimentales.** No hay datos de esencialidad para *P. megaterium* en el proyecto, así que P3 compara modelo con modelo y no mide exactitud. Contrastar con *B. subtilis* sería ampliar el alcance y requiere decisión del usuario.
2. **Clasificación automática de causas.** Depende de las parejas de P6. No distingue una ruta alternativa real de una diferencia en los requisitos de la biomasa.
3. **Un solo medio.** Un gen puede ser esencial en A2/B2 y no en otro medio.

## P2 Comparación de flujos pFBA (2026-12-10)

Autorizado por el usuario («Sí, añade la línea fechada y sigamos con P2»). Las decisiones del método se tomaron por defecto y se le informaron. El diagnóstico del ATP se añadió al script después de presentarlo («Sí, añade el diagnóstico al script y documenta P2»).

```bash
$PY results/model_comparison_DSM319/code/p2_pfba_comparison.py   # lee tablas de P6; unos 30 s
```

### Método

- **Condición:** iJA1121 en A2 y gapseq en B2, con la glucosa fijada en 5 mmol/gDW/h (`validation_common.set_conditions`). pFBA al crecimiento máximo. Los flujos se expresan en % del consumo de glucosa.
- **Reacciones comparadas:** las parejas de P6 de las capas 1 y 2 y de intercambio. Si una reacción de iJA1121 tiene varias parejas en gapseq, se suman sus flujos orientados.
- **Orientación de una pareja:** signo relativo del coeficiente del primer metabolito común (misma clase de P6 y mismo compartimento, sin H⁺ ni H₂O).
- **Metabolismo central:** además, FVA con el crecimiento ≥ 99.9999 % del máximo. Una diferencia es **forzada** si los intervalos de los dos modelos no se solapan.
- **Reacción activa:** |flujo| > 1e-6.
- **Diagnóstico del ATP** (función `atp_diagnostic`):
  1. balance de ATP[c] en la solución pFBA, separando la fosforilación oxidativa (reacciones que usan H⁺ o Na⁺ extracelular) del resto;
  2. búsqueda de una ATP sintasa en iJA1121 (EC 3.6.3.14 o 7.1.2.2, o reacciones con ATP[c] y H⁺[e]);
  3. prueba en memoria, que no se guarda: añadir a iJA1121 una ATP sintasa genérica, ADP + Pi + n H⁺[e] → ATP + H₂O + (n−1) H⁺[c], con n = 3 y 4 y con la entrada de H⁺ desde el medio abierta o cerrada.

### Resultado

| | iJA1121 | gapseq DSM 319 |
|---|---:|---:|
| Crecimiento (h⁻¹) | 0.232006 | 0.498308 |
| Consumo de O₂ (% de la glucosa) | 422 | 166 |
| Secreción de CO₂ (% de la glucosa) | 432 | 200 |
| Consumo de NH₃ (% de la glucosa) | 37 | 85 |
| Flujo total pFBA (mmol/gDW/h) | 378.5 | 248.5 |
| ATP producido por glucosa | 4.07 | 5.63 |
| … por fosforilación oxidativa | 0 | 3.28 |
| ATP exigido por la reacción de biomasa (coeficiente) | 56.9 | 41.3 |

**Reacciones compartidas:** se compararon 1082 reacciones de iJA1121; todas pudieron orientarse.

| Activas en ambos | Solo en iJA1121 | Solo en gapseq | En ninguno |
|---:|---:|---:|---:|
| 246 | 141 | 128 | 567 |

- 12 de las activas en ambos tienen signo opuesto. Siete son síntesis de ácidos lipoteicoicos con flujo casi nulo en iJA1121; las demás son la hexulosa-6-fosfato sintasa e isomerasa, la fosfoglucomutasa y la alcohol deshidrogenasa (NADP⁺).
- Correlación sobre las reacciones activas en algún modelo: Pearson 0.824, Spearman 0.421.

**Metabolismo central:** 67 parejas comparadas (26 activas en ambos, 4 solo en iJA1121, 6 solo en gapseq, 31 en ninguno). Mediana de la diferencia absoluta: 17.5 % de la glucosa. Hay 10 diferencias forzadas:

| Reacción (iJA1121) | iJA1121 % | gapseq % | FVA iJA1121 | FVA gapseq |
|---|---:|---:|---|---|
| Succinato deshidrogenasa (`bm00293`) | 138.8 | 44.3 | 138.8 a 143.8 | 44.2 a 51.7 |
| PEP carboxiquinasa (`bm00282`) | 0 | −35.2 | 0 a 694.3 | −52.7 a −35.2 |
| Fosfoglicerato quinasa (`bm00273`) | 185.2 | 158.4 | 180.7 a 185.2 | 153.6 a 164.8 |
| Enolasa (`bm00276`) | 180.7 | 153.7 | 180.7 a 185.2 | 153.6 a 161.1 |
| Fosfoglicerato mutasa (`bm00275`) | −180.7 | −153.7 | −185.2 a −180.7 | −161.1 a −153.6 |
| Triosa fosfato isomerasa (`bm00271`) | −92.5 | −79.7 | −186.9 a −92.5 | −89.7 a −76.0 |
| DAHP sintasa (`bm00172`) | 1.5 | 4.2 | 1.5 | 4.2 |
| 1-desoxi-D-xilulosa-5-fosfato sintasa (`bm01120`) | 0.009 | 0.96 | 0.0 | 1.0 |
| Dihidroorotato oxidasa (`bm00873`) | 0.59 | 0 | 0.6 | 0 |
| Síntesis de piridoxina (`bm00793`) | 0 | 0.044 | 0 | ≈ 0.04 (la tabla muestra 0.0 por redondeo a un decimal) |

Otras diferencias grandes **no forzadas** (el FVA de al menos un modelo admite el valor del otro):
- citrato sintasa: 131.6 frente a 59.1;
- malato deshidrogenasa: 140.7 frente a 50.4;
- piruvato deshidrogenasa (`bm01693`): 0 frente a 79.3. En iJA1121 el acetil-CoA sale de la fosfato acetiltransferasa en sentido inverso (`bm00375`, −144.7). Las tres tienen intervalos FVA muy amplios en iJA1121, de hasta ±20000.

**Diagnóstico del ATP:**

- **iJA1121 no tiene reacción de ATP sintasa.**
  - La búsqueda por EC o por ATP[c] junto con H⁺[e] no encuentra ninguna.
  - El gen al que gapseq asigna su ATP sintasa (`CP001982_1_5059`, locus `BMD_5136`) no está en iJA1121, según `p01_gene_mapping.tsv`.
- **Todo el ATP de iJA1121 es de nivel de sustrato:** fosfoglicerato quinasa 1.85, succinil-CoA sintetasa 1.38 y piruvato quinasa 0.74 mol por mol de glucosa.
- **La cadena respiratoria de iJA1121 sí lleva flujo.** Las oxidasas (`bm00449`–`bm00452`) bombean H⁺ hacia [e], y esos protones salen por el intercambio de H⁺. El modelo secreta 169 % de H⁺ respecto a la glucosa.
- **gapseq:** usa la F1-ATPasa con H⁺ (`rxn08173_c0`, 1.85 ATP por glucosa) y la ATP sintasa de Na⁺ (`rxn90055_c0`, 1.43), ambas con el gen `CP001982_1_5059`.
- **Prueba con una ATP sintasa añadida a iJA1121:** el crecimiento sube a entre 9.15 y 9.58 h⁻¹ en las cuatro variantes, con la sintasa en su límite de 1000. Esto ocurre incluso con la entrada de H⁺ cerrada.
  - El H⁺[e] sale sobre todo de dos transportadores de treonina reversibles con H⁺ en sentidos opuestos (`Rt_bm01075`, `Rt_bm01076`), que juntos sacan H⁺ sin coste, y de la captación de K⁺ (`Rt_bm01010`).
  - Es decir, iJA1121 contiene ciclos de protones que no tienen efecto mientras falte la ATP sintasa.

### Interpretación

Hipótesis, sin verificar:

- **Energía.** La falta de fosforilación oxidativa explicaría a la vez el menor crecimiento de iJA1121 con la misma glucosa, su mayor oxidación de carbono (más CO₂, O₂ y flujo por el ciclo de Krebs) y su menor rendimiento en V3. Así, la diferencia de crecimiento entre los modelos vendría más de la producción de energía que de las rutas de carbono.
- **Glucólisis.** Las diferencias forzadas en la glucólisis baja son pequeñas (15–20 %) y son coherentes con que gapseq desvía más carbono a la biomasa.
- **Diseño o error.** No se sabe si la ausencia de ATP sintasa en iJA1121 es una decisión de diseño (por ejemplo, para ajustar los rendimientos con un balance de protones simplificado) o un error. MEMOTE ya había señalado fallos en la prueba de ciclos generadores de energía de iJA1121 (7 de 16 metabolitos).

### Limitaciones

1. **Una sola condición.** Glucosa en A2/B2. El resultado puede cambiar con otra fuente de carbono.
2. **Solo capas 1, 2 e intercambio de P6.** Las parejas probables (capas 3, 4 y 4s) no se comparan.
3. **pFBA da una solución entre varias.** Por eso se marca qué diferencias son forzadas. Los intervalos FVA de varias reacciones de iJA1121 son muy amplios, lo que apunta a ciclos internos.
4. **La ATP sintasa de prueba es genérica.** Se usa solo como diagnóstico; no se propone añadirla al modelo.
5. **Falta verificar** en el artículo de iJA1121 y su material suplementario si la ausencia de ATP sintasa se explica allí.

### Verificación en la publicación de iJA1121 (2026-12-10)

Pedida por el usuario («Verifica en el artículo lo de la ATP sintasa»). Responde a la limitación 5.

- **Artículo** (Aminian-Dehkordi et al. 2019, *Sci Rep* 9:18762; texto completo de la copia en Zotero, con referencias): no menciona ATP sintasa, ATPasa, fosforilación oxidativa, protones, respiración, P/O ni mantenimiento (GAM/NGAM). Sobre la energía solo dice que el subsistema de metabolismo energético tuvo los menores cambios (sobre todo números EC y GPR). La biomasa se tomó de iMZ1055: *"the biomass producing reaction of the iMZ1055 model is used, which in turn is based on the biomass composition of the B. subtilis model"*.
- **Supplementary Information** (`41598_2019_55041_MOESM1_ESM.pdf`, 6 páginas; descargado de nuevo, SHA-256 igual al registrado en `data/experimental/iJA1121_Aminian-Dehkordi_2019/README.md`; texto extraído con Ghostscript; no se copió al repositorio): ninguno de esos términos aparece, ni tampoco «energy» o «biomass».
- **SBML publicado:** el subsistema «Energy metabolism» tiene 21 reacciones (`bm00445`–`bm00463`, más `bm01176` y `bm01226`) con numeración continua y ninguna ATP sintasa. Los genes vecinos de `BMD_5136` (operón *atp*) no están en iJA1121.
- **Artículo de iMZ1055** (Zou et al. 2013; copia en Zotero): GAM = 56.82 y NGAM = 3.96 mmol ATP/gDW/h, citando a Fürch et al. 2007. El coeficiente de ATP de la biomasa de iJA1121 (56.9) coincide con ese GAM. La reacción de mantenimiento de iJA1121 (`bm01114`) tiene límite inferior 0, así que el NGAM no se aplica en el SBML publicado; no se comprobó con qué condiciones simuló el artículo. El texto de Zou et al. tampoco menciona la ATP sintasa.

**Conclusión:** la ausencia de ATP sintasa en iJA1121 **no está documentada ni justificada** en la publicación. No hay pruebas de que sea una decisión de diseño. Hipótesis, sin verificar: es una omisión, quizá heredada de iMZ1055.

**Pendiente:** conseguir el SBML de iMZ1055 para saber si la reacción ya faltaba allí (hubo una búsqueda previa en BioModels y NCBI, en `results/iJA1121_imbalance_classification_234/acyl_coa_acp/external/raw_round2/`); revisar GAM y NGAM en Fürch et al. 2007.

**Decisión del usuario (2026-12-10):** no se revisa iMZ1055 («No vamos a buscar en iMZ1055 eso siento ya no es nuestro objeto de estudio»). El origen de la falta de ATP sintasa queda sin resolver y se anota como limitación. Se mantiene pendiente revisar GAM y NGAM en Fürch et al. 2007.

### Revisión de Fürch et al. 2007 y contraste con su quimiostato (2026-12-10)

Autorizado por el usuario («Sí, documenta la revisión de Fürch en los cuatro sitios»). Fuente: Fürch T, Hollmann R, Wittmann C, Wang W, Deckwer W-D (2007). *Comparative study on central metabolic fluxes of Bacillus megaterium strains in continuous culture using ¹³C labelled substrates*. Bioprocess Biosyst Eng 30:47–59. DOI 10.1007/s00449-006-0095-7. Copia en Zotero (registrada allí como 2006, año de la versión en línea).

**Qué dice el artículo:**
- **NGAM.** El 3.96 mmol ATP/gBM/h que usa iMZ1055 es el término de mantenimiento `me` de la Ec. 14, estimado con las dos velocidades de crecimiento de MS941 en quimiostato limitado por carbono.
- **GAM.** El 56.82 de iMZ1055 (y el 56.9 de la biomasa de iJA1121) equivale a 1000/17.6. El 17.6 gBM/mol es el `Ymax_ATP` de MS941 en la Tabla 6. Por tanto, sus unidades son mmol ATP/gBM, no mmol ATP/gDW/h como escribe Zou et al.
- **Supuesto de ese cálculo.** El flujo de ATP se calculó suponiendo que *"the catabolically produced NADH2 is oxidized in the respiratory chain with an P-to-O ratio of 1.33"*. Los autores advierten que ese valor no tiene por qué estar justificado.
- **Datos de DSM319** (Tabla 2), en quimiostato limitado por carbono:
  - D = 0.106 h⁻¹;
  - qglc = 1.52 mmol/gBM/h;
  - qCO2 = 4.60 mmol/gBM/h (50.4 % del carbono);
  - qAc = 0.15 mmol/gBM/h;
  - YX/S = 0.39 g/g;
  - no se publica el consumo de O₂.

**Contraste** (función `furch_chemostat`, tabla `p2_furch_chemostat.tsv`). Glucosa fijada en 1.52 mmol/gBM/h y FBA de crecimiento. El NGAM se aplica como límite inferior de `bm01114` (iJA1121) o de `rxn00062_c0` (gapseq). No se modifica ningún modelo.

| | Crecimiento (h⁻¹) | CO₂ (mmol/gBM/h) | O₂ (mmol/gBM/h) | YX/S (g/g) |
|---|---:|---:|---:|---:|
| **Experimento (Fürch, DSM319)** | **0.106** | **4.60** | no medido | **0.39** |
| iJA1121 tal como se publicó (NGAM 0) | 0.071 | 6.56 | 6.42 | 0.26 |
| iJA1121 con NGAM = 3.96 | 0.025 | 8.23 | 8.18 | 0.09 |
| gapseq tal como se generó (NGAM 0) | 0.152 | 3.05 | 2.52 | 0.55 |
| gapseq con NGAM = 3.96 | 0.128 | 4.01 | 3.57 | 0.47 |

**Interpretación** (hipótesis, sin verificar):
- **Dónde queda el experimento.** El experimento queda entre los dos modelos tal como se publicaron: iJA1121 crece de menos y oxida de más, y gapseq crece de más y oxida de menos.
- **iJA1121 es incoherente por dentro.** Su GAM se calculó suponiendo fosforilación oxidativa, pero el modelo no tiene ATP sintasa. Con el NGAM medido en el mismo trabajo, su crecimiento cae a la cuarta parte del observado. Esto podría explicar por qué el NGAM quedó en 0 en el SBML publicado.
- **gapseq con NGAM.** Con el NGAM se acerca al experimento (crecimiento 0.128 frente a 0.106 y CO₂ 4.01 frente a 4.60), aunque su biomasa no usa el GAM de Fürch (coeficiente de ATP 41.3).

**Límites:**
- `Ymax_ATP` y `me` son de MS941, no de DSM319. El artículo informa de que las cepas se comportan de forma muy parecida.
- El contraste usa un solo punto experimental.
- El acetato observado (0.15) no se impuso en las simulaciones.

**Pendiente:** los flujos ¹³C numéricos de Fürch (Tabla 3 y siguientes) para V1 no se han revisado.

## V1 · Verificación con Fürch et al. 2007 y flujo 17 (2026-12-10)

Autorizado por el usuario («Sí, haz los puntos 1 y 2»). Fuente: Fürch et al. 2007, *Bioprocess Biosyst Eng* 30:47–59 (copia en Zotero, registrada como 2006). Ver también la sección P2, «Revisión de Fürch et al. 2007».

### Fuente de los 16 flujos de V1

Los 16 valores de la Fig. 10 / Tabla 3 del artículo de iJA1121 son los flujos netos de DSM319 de la **Tabla 4 de Fürch** (quimiostato limitado por carbono, D = 0.106 h⁻¹), normalizados al consumo de glucosa. Coinciden todos:

| n | Reacción (Tabla 3 de iJA1121) | Fig. 10 | Fürch, Tabla 4 (DSM319) |
|---|---|---:|---|
| 2 | Glucosa → G6P | 100 | mGluc 100 |
| 1 | G6P ↔ F6P | 31 | m1 − m1r = 31 − 0 |
| 8 | F6P → triosas | 75 | m2 75 |
| 7 | GAP → 3PG/2PG | 157 | m3 − m3r = 168 − 11 |
| 3 | 2PG ↔ PEP | 159 | m4 − m4r = 189 − 30 |
| 4 | PEP → piruvato | 155 | m5 155 |
| 5 | E4P + X5P → GAP + F6P | 21 | m7 − m7r = 68 − 47 |
| 6 | GAP + S7P → E4P + F6P | 21 | m8 − m8r = 21 − 0 |
| 9 | X5P + R5P → GAP + S7P | 22 | m9 − m9r = 23 − 1 |
| 10 | piruvato → acetil-CoA | 114 | m10 114 |
| 11 | acetil-CoA → acetato | 10 | m11 10 |
| 12 | piruvato carboxilasa | 57 | m12 57 |
| 13 | citrato sintasa | 90 | m13 90 |
| 14 | fumarato ↔ malato | 82 | m14 82 |
| 15 | enzima málica | 38 | m15 38 |
| 16 | PEPCK | 0 | m16 0 |

Así queda verificada la transcripción de la Fig. 10 contra la fuente primaria. También queda confirmada la condición que el usuario eligió para V1 (glucosa 1.52 mmol/gDW/h, la de DSM319 en la Tabla 2 de Fürch).

### Signo de las reacciones 5, 6 y 9

Actualiza la discrepancia registrada arriba (Control frente a la Fig. 10 y Enmienda de la reacción 10).

- **Experimento.** Fürch escribe m7, m8 y m9 en el mismo sentido que la Tabla 3 de iJA1121, y en las tres el flujo directo es mayor que el inverso. Por tanto, **el dato experimental es positivo en el sentido escrito en la Tabla 3**: las pentosas sobrantes de la rama oxidativa vuelven a hexosas y triosas.
- **Modelos.** Las reacciones de iJA1121 (`bm00301`, `bm00302`, `bm00303`) están escritas en ese mismo sentido (orientación +1), así que el signo negativo que da el SBML es real: −1.7, −0.1 y −0.1 % en pFBA.
- **Qué sigue sin explicar.** El intervalo de FVA publicado (0.69; −19 a 41 al 90 %) tiene el signo opuesto al que da el SBML publicado. No se sabe por qué.
- Hipótesis, sin verificar: la causa del signo del modelo está en el flujo 17 (abajo). Si no hay flujo por la rama oxidativa, no sobran pentosas, y el modelo usa la parte no oxidativa en sentido contrario, para fabricarlas.

### Flujo 17: rama oxidativa de las pentosas fosfato

- **Dato.** m6 de Fürch (G6P → P5P + CO₂) = **65 %** en DSM319. La Tabla 3 de iJA1121 no lo incluye.
- **Traducción** (constantes `M6` y `M6_TERMS` del script): suma de las 6-fosfogluconato deshidrogenasas descarboxilantes, que es el paso que libera el CO₂ de m6.
  - iJA1121: `bm00298` (NADP⁺) + `bm01167` (NAD⁺);
  - gapseq: `rxn01115_c0` (NADP⁺) + `rxn11040_c0` (NAD⁺).
- La tabla de traducción aprobada (`v0_13C_reaction_mapping_proposal.tsv`) no se modificó.
- Al volver a ejecutar el script, las 16 filas originales y las métricas del resumen sin sufijo no cambiaron; se comprobó con `diff`.

| | Experimento | FVA 100 % | FVA 90 % | pFBA |
|---|---:|---|---|---:|
| iJA1121 | 65 | 0 a 0 | 0 a 60 (fuera) | 0 |
| gapseq DSM 319 | 65 | 0 a 0 | 0 a 244 (dentro) | 0 |

Resumen con el flujo 17 (métricas con sufijo `_17` en `v1_13C_summary.tsv`):

| | Dentro FVA 100 % | Dentro FVA 90 % | Error absoluto medio de pFBA |
|---|---|---|---|
| iJA1121 | 6/17 | 12/17 | 30.5 % |
| gapseq | 7/17 | 17/17 | 29.4 % |

Interpretación, hipótesis sin verificar:
- Con crecimiento máximo, ninguno de los dos modelos usa la rama oxidativa, aunque la cepa envía por ella dos tercios de la glucosa. Fürch (Tabla 5) señala que en *B. megaterium* esa fracción es mucho mayor que en *B. subtilis*: 49–58 % frente a 21 %.
- Para la optimización de crecimiento, la rama oxidativa pierde carbono como CO₂. Los modelos obtienen el NADPH por otras vías.

