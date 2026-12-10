# Bloque CDP de iJA1121

Investigación de las 19 reacciones con firma `+CDPGL[c]|-CMP[c]` o `+CMP[c]|-SER[c]`. Resultados e interpretación: `cdp_report.md`.

No se modifica el SBML ni los informes MEMOTE. Los recálculos son aritméticos y no corrigen el modelo.

## Archivos

| Ruta | Contenido |
|---|---|
| `cdp_report.md` | Informe principal |
| `verification_log.txt` | Resultado de las comprobaciones de reproducibilidad e integridad |
| `tables_final/` | Tablas definitivas |
| `tables/` | Tablas preliminares, sustituidas por `tables_final/`; se conservan sin cambios |
| `raw/`, `raw_supplement/`, `raw_supplement2/`, `raw_supplement3/` | Respuestas externas originales y sus manifiestos |
| `code/fetch_external.py`, `fetch_supplement.py`, `fetch_supplement2.py`, `fetch_supplement3.py` | Consultas externas |
| `code/analyze_cdp.py` | Análisis |
| `code/verify_outputs.py` | Verificación independiente |

### `tables_final/`

| Archivo | Contenido |
|---|---|
| `reaction_table_19.tsv` | Una fila por reacción: subgrupo, desbalances, sustituciones, evidencia, función y reservas |
| `metabolite_contrast.tsv` | SBML frente a ChEBI, KEGG y BiGG |
| `lipid_class_contrast.tsv` | CDP-diacilglicerol y fosfatidilserina frente a las entradas de clase |
| `external_reaction_balance.tsv` | Balance de reacciones Rhea con datos de ChEBI |
| `exceptions.tsv` | `bm01563` y `bm01551` |
| `cmp_charge_effect.tsv` | Efecto de usar carga −2 en `CMP[c]` |
| `control_reactions.tsv`, `pg_synthase_control.tsv` | Reacciones de control del modelo |
| `literature_references.tsv` | Bibliografía usada |
| `query_register.tsv` | Registro completo de las 161 consultas |
| `analysis_log.txt` | Recuentos |

## Reproducción

Desde la raíz del repositorio:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/cdp/code/analyze_cdp.py --outdir <carpeta_vacia>
```

El análisis no consulta la red. Se niega a escribir en una carpeta con contenido.

Para repetir las consultas externas se debe indicar una carpeta nueva, porque las bases de datos pueden cambiar. Los scripts no sobrescriben manifiestos.

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/cdp/code/fetch_supplement3.py \
  --raw <carpeta_nueva> --archived results/iJA1121_imbalance_classification_234/cdp/raw
```

La verificación compara `tables_final/` con una segunda ejecución:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/cdp/code/verify_outputs.py \
  --run2 <segunda_ejecucion> --log <archivo>
```

## Criterios de interpretación

| Nivel | Criterio |
|---|---|
| **Respaldado** | Una referencia externa o evidencia química suficiente explica el desbalance de esa especie o reacción |
| **Probable** | La explicación es coherente con los datos, pero solo a nivel de clase o con referencias indirectas |
| **No resuelto** | La información disponible no permite determinar el origen |

El estado funcional se evalúa por separado. **Una ecuación que se pueda balancear no valida la función de la reacción.**

Convención: desbalance = productos − reactivos, con la orientación escrita en el SBML.

## Consultas registradas

- 158 consultas previas, conservadas sin repetirse.
- 3 consultas nuevas en `raw_supplement3/`: Rhea para EC 4.1.1.65 y dos entradas de ChEBI.
- CHEBI:15378 y CHEBI:57262 ya estaban archivadas y no se volvieron a consultar.
