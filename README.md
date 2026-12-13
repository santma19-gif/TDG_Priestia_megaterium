# TDG — Modelos metabólicos de *Priestia megaterium*

Trabajo de grado **en curso (informe de avance)**. El repositorio reúne los scripts, modelos, tablas y registros del trabajo.

## Descripción

El trabajo compara modelos metabólicos de escala genómica de *Priestia megaterium* reconstruidos de forma automatizada con **gapseq** con la reconstrucción curada manualmente **iJA1121** (Aminian-Dehkordi et al., 2019). Para ello se comparan los genomas y proteomas de las cepas, se reconstruyen los modelos, se evalúa su calidad con **MEMOTE** y su consistencia estequiométrica, y se compara el comportamiento funcional de los modelos (crecimiento, flujos y esencialidad) mediante análisis de balance de flujo (FBA).

Los resultados son preliminares y pueden cambiar antes de la versión final del trabajo.

## Diseño

| Papel | Cepa | Ensamblaje (NCBI) | Motivo |
|---|---|---|---|
| Cepa de estudio | NBRC 15308 (= ATCC 14581, cepa tipo) | GCA_006094495.1 (ASM609449v1) | Cepa objetivo del trabajo |
| Cepa puente | DSM 319 | GCA_000025805.1 (ASM2580v1) | Es la cepa de iJA1121; permite comparar gapseq con el modelo curado sobre el mismo genoma |

La lógica es: (1) comparar gapseq DSM 319 con iJA1121 (misma cepa) para conocer el comportamiento de gapseq frente a una reconstrucción curada; (2) comparar los genomas de DSM 319 y NBRC 15308 para saber qué parte de esa comparación es trasladable a la cepa de estudio.

La cepa LVN01 se evaluó al inicio como candidata y se descartó por la fragmentación de su ensamblaje; sus resultados BUSCO se conservan en `results/strain_selection/LVN01/`.

## Estructura

```text
TDG_Priestia_megaterium/
├── README.md
├── Resultados_inventario_TDG.md        # inventario de resultados, fuentes y versiones (2026-12-09)
├── docs/
│   ├── genome_comparison/              # procedimientos RBH, regiones HSP de tBLASTn, matriz de evidencias
│   └── metodologia/                    # criterio de clasificación de desbalances
├── models/
│   ├── gapseq/                         # SBML finales: NBRC_15308_gapseq.xml, DSM_319_gapseq.xml
│   ├── iJA1121/                        # SBML de iJA1121 (material suplementario del artículo)
│   └── bactabolize/                    # prueba exploratoria (ver más abajo)
├── scripts/
│   ├── strain_selection/               # comparación BUSCO de ensamblajes y gráficos
│   ├── genome_comparison/              # RBH, categorías, sintenia, genes únicos
│   └── circular_nbrc.py                # mapa circular de NBRC 15308
└── results/
    ├── strain_selection/               # BUSCO: 8 ensamblajes de ATCC 14581 y LVN01
    ├── genome_comparison/
    │   ├── mmseqs/                     # búsquedas MMseqs2, RBH y categorías de proteínas
    │   ├── synteny/                    # BLASTn genoma contra genoma y figuras de sintenia
    │   ├── pilot_presence_absence/     # piloto de presencia-ausencia (tBLASTn)
    │   ├── presence_absence_full/      # análisis completo de presencia-ausencia
    │   ├── presence_absence_verification/
    │   ├── functional_presence_absence/
    │   ├── eggnog/                     # anotaciones eggNOG-mapper
    │   ├── annotation_recovery/
    │   ├── functional_classification/
    │   ├── kegg_association/
    │   ├── functional_differences/
    │   ├── class2_block_review/
    │   ├── comparison_figures/
    │   ├── unique_genes/               # análisis anterior (2026-10-20), sustituido
    │   └── resumen_comparacion_genomas.xlsx
    ├── gapseq/                         # salidas de gapseq por cepa (rutas, medio)
    ├── memote/                         # informes MEMOTE (HTML)
    ├── gapseq_stoichiometric_consistency/
    ├── iJA1121_imbalance_classification_234/
    ├── model_comparison_DSM319/        # comparación funcional gapseq DSM 319 vs iJA1121
    └── bactabolize/                    # prueba exploratoria
```

Muchas carpetas de `results/` siguen el esquema `code/`, `tables/`, `reports/` y un `README.md`.

## Análisis y dónde están

| Análisis | Carpeta | Documentación |
|---|---|---|
| Selección de cepa (BUSCO, 8 ensamblajes de ATCC 14581 y LVN01) | `results/strain_selection/`, `scripts/strain_selection/` | `results/strain_selection/README.md` |
| Comparación de proteomas (MMseqs2, RBH) | `results/genome_comparison/mmseqs/`, `scripts/genome_comparison/` | `docs/genome_comparison/2026-11-05_procedimientos_RBH_A_B.md` |
| Sintenia (BLASTn, pyGenomeViz) | `results/genome_comparison/synteny/`, `scripts/genome_comparison/synteny*.py` | Sin README propio; entorno en `results/genome_comparison/synteny/environment_sintenia.yml` |
| Presencia-ausencia (tBLASTn) | `results/genome_comparison/pilot_presence_absence/`, `presence_absence_full/`, `presence_absence_verification/`, `functional_presence_absence/` | `pilot_presence_absence/reports/pilot_report.md`, `presence_absence_full/reports/full_analysis_report.md`, `presence_absence_verification/reports/verification_report.md`, `functional_presence_absence/reports/integration_report.md`; `docs/genome_comparison/2026-11-07_definicion_regiones_genomicas_HSP_tblastn.md` |
| Clasificación funcional (eggNOG / KEGG) | `results/genome_comparison/eggnog/`, `annotation_recovery/`, `functional_classification/`, `kegg_association/`, `functional_differences/`, `class2_block_review/` | `annotation_recovery/README.md`, `functional_classification/README.md`, `kegg_association/README.md`, `functional_differences/reports/functional_differences_report.md`, `class2_block_review/reports/class2_block_review_report.md` |
| Reconstrucción con gapseq | `results/gapseq/`, `models/gapseq/` | Sin README propio; resumen en `Resultados_inventario_TDG.md` (§2.4) |
| Evaluación de calidad con MEMOTE | `results/memote/` | Resumen en `Resultados_inventario_TDG.md` (§2.5) |
| Consistencia estequiométrica de iJA1121 (clasificación de 234 desbalances) | `results/iJA1121_imbalance_classification_234/` | `results/iJA1121_imbalance_classification_234/README.md`; `docs/metodologia/criterio_clasificacion_desbalances.md` |
| Consistencia estequiométrica de los modelos gapseq | `results/gapseq_stoichiometric_consistency/` | `results/gapseq_stoichiometric_consistency/README.md` |
| Comparación funcional gapseq DSM 319 vs iJA1121 (inventario, medio, crecimiento, pFBA, esencialidad, reacciones bloqueadas, emparejamiento de reacciones, validación con datos de Fürch et al. 2007) | `results/model_comparison_DSM319/` | `results/model_comparison_DSM319/README.md` |

Las rutas de la columna «Documentación» de la sección de comparación genómica son relativas a `results/genome_comparison/`.

## Datos de entrada

| Dato | Origen |
|---|---|
| Genoma y proteoma de NBRC 15308 | NCBI, GCA_006094495.1 |
| Genoma y proteoma de DSM 319 | NCBI, GCA_000025805.1 |
| Modelo iJA1121 | Aminian-Dehkordi J., Mousavi S. M., Jafari A., Mijakovic I., Marashi S.-A. (2019). Manually curated genome-scale reconstruction of the metabolic network of *Bacillus megaterium* DSM319. *Scientific Reports* **9**, 18762. https://doi.org/10.1038/s41598-019-55041-w. Material suplementario (archivo `41598_2019_55041_MOESM2_ESM.xml`), copiado sin cambios en `models/iJA1121/` |
| Datos experimentales de validación (Biolog, quimiostato y flujos ¹³C de DSM 319) | Transcritos del artículo de iJA1121; ver la subsección siguiente |

### Datos experimentales de validación

Los scripts de validación de `results/model_comparison_DSM319/code/` leen cuatro tablas de `data/experimental/iJA1121_Aminian-Dehkordi_2019/`, carpeta que **no se versiona**. **Los valores se transcribieron a mano** de tablas y figuras del artículo de Aminian-Dehkordi et al. (2019), no de archivos de datos publicados. El `README.md` de esa carpeta explica cómo se transcribió y verificó cada tabla, y `SHA256SUMS` registra la huella de cada archivo.

| Archivo | Contenido y origen | Lo leen |
|---|---|---|
| `fig3_biolog_69_carbon_sources.tsv` | Biolog GEN III, crecimiento en 69 fuentes de carbono (Fig. 3 del artículo). Transcrito de la imagen y verificado visualmente | `v0_map_biolog_compounds.py`, `v2_biolog.py` |
| `tableS1_gapfilling_carbon_sources.tsv` | Fuentes de carbono corregidas en el *gap-filling* de iJA1121 (Table S1 del material suplementario). Transcrito del PDF; **sin verificación visual** | `v2_biolog.py` |
| `table2_chemostat.tsv` | Quimiostato en M9 con glucosa (Tabla 2 del artículo) | `v3_chemostat.py` |
| `fig10_13C_fluxes_fva.tsv` | 16 flujos ¹³C del metabolismo central con sus intervalos de FVA (Fig. 10 y Tabla 3 del artículo). Transcrito de la imagen y verificado visualmente | `v0_map_13C_reactions.py`, `v1_13C_fluxes.py` |

Fuentes:

- **Biolog GEN III y Table S1:** material suplementario de Aminian-Dehkordi et al. (2019), *Sci Rep* 9:18762, https://doi.org/10.1038/s41598-019-55041-w.
- **Quimiostato y flujos ¹³C:** Fürch T., Hollmann R., Wittmann C., Wang W., Deckwer W.-D. (2007). *Bioprocess Biosyst Eng* 30:47–59, https://doi.org/10.1007/s00449-006-0095-7. Estos datos se transcribieron de la Tabla 2 y la Fig. 10 del artículo de iJA1121, que los toma de Fürch. Los 16 flujos de la Fig. 10 se cotejaron con la Tabla 4 de Fürch (`results/model_comparison_DSM319/README.md`, sección V1). Los valores del quimiostato de DSM 319 de Fürch y el flujo 17 (rama oxidativa de las pentosas fosfato) están escritos en `p2_pfba_comparison.py` y `v1_13C_fluxes.py`.

La carpeta `data/` (genomas, anotaciones y otros datos crudos) **no se versiona**: los ensamblajes son públicos y se descargan de NCBI con las accesiones indicadas. Varios scripts esperan los genomas en `data/genomes/<cepa>/`.

Tampoco se versionan las salidas pesadas o regenerables (bases de datos de BLAST y MMseqs2, `*.RDS` y SBML intermedios de gapseq, GenBank de antiSMASH y Bactabolize, respuestas brutas de APIs externas); ver `.gitignore`. Siguen disponibles en la copia de trabajo local.

## Entornos y versiones

| Herramienta | Versión | Fuente |
|---|---|---|
| gapseq | 2.1.0 (commit `6dd10631`), base de secuencias 1.5 | SBML de `models/gapseq/`; cabeceras de `results/gapseq/` |
| BUSCO | 6.0.0 (linaje `bacillaceae_odb12`) | `results/strain_selection/README.md` |
| MMseqs2 | 18.8cc5c | `docs/genome_comparison/2026-11-05_procedimientos_RBH_A_B.md` |
| BLAST+ | 2.17.0 | `results/genome_comparison/*/reports/commands_and_versions.log` |
| eggNOG-mapper | 2.1.13 (modo diamond) | `results/genome_comparison/annotation_recovery/reports/commands_and_versions.log` |
| MEMOTE | 0.17.0 (**inferida**: no aparece en los informes; es la instalada en el entorno usado) | `Resultados_inventario_TDG.md` (§2.5.2) |
| Python / COBRApy (MEMOTE, consistencia y comparación de modelos) | 3.10.22 / 0.32.1 (optlang 1.9.1, solver GLPK) | `results/gapseq_stoichiometric_consistency/reports/run_log.txt`; `results/model_comparison_DSM319/README.md` |
| Python (comparación genómica) | 3.11 (Biopython 1.88, pandas 2.3.3) | Registros de `results/genome_comparison/` |

Entorno conda exportado: [`results/genome_comparison/synteny/environment_sintenia.yml`](results/genome_comparison/synteny/environment_sintenia.yml) (BLAST+, pyGenomeViz, presencia-ausencia y figuras). Los demás entornos no se exportaron; la lista completa de versiones y fuentes está en `Resultados_inventario_TDG.md` (§2.7).

Algunos registros y scripts contienen rutas absolutas de la máquina donde se ejecutaron (`/Users/...`, `/Volumes/TDG_SSD/...`); para reproducirlos hay que ajustar esas rutas.

## Bactabolize

`models/bactabolize/` y `results/bactabolize/` contienen una prueba exploratoria con Bactabolize. Está fuera del alcance de este informe de avance y no se usa en los análisis anteriores.

## Licencia

- El código del repositorio se distribuye bajo la licencia MIT (ver [`LICENSE`](LICENSE)).
- El modelo iJA1121 (`models/iJA1121/`) no es obra propia. Proviene del material suplementario de Aminian-Dehkordi et al. (2019), publicado en acceso abierto en *Scientific Reports*, y debe citarse a sus autores.
- Los genomas y los datos experimentales pertenecen a sus fuentes originales: NCBI y los artículos citados.

## Estado

En curso. Última actualización del repositorio: 2026-12-13.
