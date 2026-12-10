# Selección de la cepa de trabajo: evidencias

Esta carpeta conserva los archivos que respaldan la evaluación de *Priestia megaterium* LVN01 y la comparación de ocho ensamblajes de NBRC 15308 = ATCC 14581 con BUSCO.

La decisión y su interpretación se documentan en el vault de Obsidian: `Decisiones/2026-11-04 Selección de la cepa NBRC 15308.md`.

Los archivos se copiaron el 2026-11-04 desde la carpeta de usuario, sin modificarlos. Los originales permanecen en sus rutas. Los análisis no se volvieron a ejecutar.

## Contenido

```text
scripts/strain_selection/
├── compare_atcc14581_assemblies.py
├── grafico_desde_csv.py
└── grafico_lvn01.py

results/strain_selection/
├── README.md
├── SHA256SUMS
├── LVN01/
│   ├── assembly_data_report.jsonl
│   ├── busco_linajes.png
│   └── bacillaceae_odb12/, bacillales_odb12/, bacillus_odb12/
└── atcc14581_assemblies/
    ├── comparacion_busco.csv
    ├── comparacion_grafico.png
    └── GCA_*/                     (8 ensamblajes)
```

Cada carpeta de linaje o de ensamblaje contiene:

| Archivo | Contenido |
|---|---|
| `short_summary*.txt` | Resumen de BUSCO: valores C, S, D, F y M, y estadísticas del ensamblaje |
| `busco.log` | Registro de la ejecución, con el comando usado |
| `full_table.tsv` | Estado de cada marcador |
| `missing_busco_list.tsv` | Marcadores ausentes |
| `assembly_data_report.jsonl` | Metadatos de NCBI. En LVN01 está en la raíz de `LVN01/` |

## Procedencia de los archivos

| Copia | Original |
|---|---|
| `scripts/strain_selection/compare_atcc14581_assemblies.py` | `~/Downloads/compare_atcc14581_assemblies.py` |
| `scripts/strain_selection/grafico_desde_csv.py` | `~/Downloads/grafico_desde_csv.py` |
| `scripts/strain_selection/grafico_lvn01.py` | `~/plot_busco/grafico.py` (renombrado) |
| `atcc14581_assemblies/comparacion_busco.csv` | `~/comparacion_ATCC14581/comparacion_busco.csv` |
| `atcc14581_assemblies/comparacion_grafico.png` | `~/comparacion_ATCC14581/comparacion_grafico.png` |
| `atcc14581_assemblies/GCA_*/` | `~/comparacion_ATCC14581/GCA_*/` |
| `LVN01/<linaje>/` | `~/resultados_busco/Priestia_LVN01_BUSCO*/` |
| `LVN01/assembly_data_report.jsonl` | `~/anotacion_ncbi/ncbi_dataset/data/assembly_data_report.jsonl` |
| `LVN01/busco_linajes.png` | `~/plot_busco/busco_linajes.png` |

`~` corresponde a `/Users/mattew`. La fecha de modificación de cada archivo se conservó al copiarlo.

Existe otra versión del gráfico en `~/Downloads/comparacion_grafico.png`. Se ve igual, pero sus bytes difieren y no se copió. La copia maestra es la de `~/comparacion_ATCC14581/`, que es la ruta de salida del script.

## Scripts

Se conservan sin modificaciones.

| Script | Última modificación | Función |
|---|---|---|
| `compare_atcc14581_assemblies.py` | 2026-09-29 23:52 | Descarga ocho ensamblajes con NCBI datasets, ejecuta BUSCO y resume los resultados en un CSV |
| `grafico_desde_csv.py` | 2026-09-30 12:47 | Genera el gráfico de barras a partir del CSV y marca un ensamblaje como `*elegido*` |
| `grafico_lvn01.py` | 2026-09-24 13:05 | Genera `busco_linajes.png` con valores de LVN01 escritos dentro del script |

### Limitaciones de ejecución

**Estos scripts no son reproducibles desde el repositorio tal como están.**

- Sus rutas son específicas del equipo original: `~/comparacion_ATCC14581`, `~/busco_manual/bacillaceae_odb12` y `~/miniconda3/envs/`.
- `compare_atcc14581_assemblies.py` necesita los entornos conda `ncbi-datasets` y `busco`, y escribe fuera del repositorio.
- El dataset del linaje no está en el repositorio. Las corridas usaron `--offline` con el dataset local.
- Los genomas FASTA no están incluidos. Se pueden obtener por accesión, pero NCBI puede haber cambiado sus registros.
- `grafico_desde_csv.py` lee y escribe en `~/comparacion_ATCC14581/`.
- `grafico_lvn01.py` no lee los resúmenes de BUSCO, y escribe en la carpeta desde la que se ejecute.

### Qué no hacen

- La lista de ocho accesiones y sus etiquetas están escritas a mano en el script. Su origen no está documentado.
- Ningún script selecciona un ensamblaje. `ELEGIDO = "GCA_006094495.1"` es un valor fijo escrito en `grafico_desde_csv.py`.
- No se evalúan ANI, anotación, capacidad metabólica ni DSM 319.
- La etiqueta `ASM609449v1_referencia_ANI` no está respaldada por los informes ANI conservados.

## Parámetros registrados

Comando de las ocho corridas, según `busco.log`:

```bash
busco -i <genoma.fna> -m genome -o BUSCO_<accesión> -c 4 -f \
  -l /Users/mattew/busco_manual/bacillaceae_odb12 --offline
```

- BUSCO 6.0.0, Prodigal 2.6.3 y hmmsearch 3.4.
- Linaje `bacillaceae_odb12`: 617 marcadores, OrthoDB 12.1, creado el 2026-05-22.
- Corridas: 2026-09-29, de 23:52:46 a 23:54:09.
- NCBI datasets 18.37.0 es la versión instalada en el entorno al 2026-11-04. No se confirmó que fuera la misma en la descarga.

Los archivos ZIP de los genomas son de las 23:48, anteriores a esta versión del script (23:52). Por eso no se puede afirmar que esta versión hiciera la descarga. El comando de BUSCO y el orden de las corridas sí coinciden con ella.

## Verificaciones realizadas el 2026-11-04

- Los valores del CSV coinciden con los ocho resúmenes de BUSCO.
- Los recuentos de `full_table.tsv` coinciden con los resúmenes.
- `GCA_006094495.1`, `GCA_000832985.1` y `GCA_017086525.1` tienen los mismos 5 marcadores ausentes, los mismos 12 duplicados, el mismo conjunto de completos de copia única y ningún fragmentado.
- El genoma evaluado de `GCA_006094495.1` es idéntico a `data/genomes/NBRC_15308/genomic.fna` (SHA-256 `3397bcb7…`).

### Valor C de los gráficos

Los gráficos calculan C como la suma de S y D ya redondeados. BUSCO lo calcula a partir de los recuentos. Por eso pueden diferir en 0,1 puntos.

Ejemplo con `GCA_006094495.1`:

| Valor | Cálculo | Resultado |
|---|---|---|
| S | 600/617 | 97,2 % |
| D | 12/617 | 1,9 % |
| C en el gráfico | 97,2 + 1,9 | 99,1 % |
| C en BUSCO | 612/617 | 99,2 % |

Esto ocurre en 6 de los 8 ensamblajes de la comparación y en `bacillus_odb12` de LVN01 (71,8 % frente a 71,7 %). Para citar resultados deben usarse los valores de BUSCO.

## Comprobar la integridad

Desde la raíz del repositorio:

```bash
shasum -a 256 -c results/strain_selection/SHA256SUMS
```

`SHA256SUMS` cubre los 59 archivos copiados, incluidos los scripts. No incluye este README, que no es una copia, ni a sí mismo.

## No se copió

Genomas FASTA, archivos ZIP, datasets de linajes, resúmenes en JSON, salidas intermedias de BUSCO (`hmmer_output`, `busco_sequences`, `prodigal_output`) y los demás registros. Permanecen en las rutas originales.

## Git

Nada de esta carpeta se ha agregado a Git. `.gitignore` incluye una excepción para `results/strain_selection/**/busco.log`, de modo que estos registros pueden versionarse; los demás archivos `.log` siguen ignorados.

## Alcance

BUSCO estima la integridad de un ensamblaje a partir de marcadores conservados. No evalúa capacidad metabólica. Estos resultados no establecen que NBRC 15308 sea superior a DSM 319.
