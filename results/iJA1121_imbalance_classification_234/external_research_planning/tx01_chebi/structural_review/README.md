# TX01: revisión estructural de las correspondencias KEGG–ChEBI

- **Fecha:** 2026-11-13.
- **Alcance:** las 35 especies de TX01 y sus 86 registros de ChEBI ya archivados en `../raw/` (55 candidatos y 31 formas relacionadas). No se hicieron consultas nuevas. No se consultó Rhea, no se trabajó en TX02 ni en preguntas de G3–G11, y no se asignan niveles a las reacciones.
- **Encargo:** (1) comparar la estereoquímica con un conversor de estructuras y revisar los estados D2 cuando la evidencia lo justifique; (2) dejar explícita la ambigüedad tautomérica de C01028, C03557 y C05172; (3) corregir la cifra de 41 especies. El punto 3 está en `../../CHANGELOG_2026-11-13_inventario_35.md`.
- **Informe:** `structural_review_report.md`.
- **Resultados de TX01:** no se modificaron. Esta revisión es un complemento. Los estados D2 revisados están en `d2_changes.tsv`, y `../species_chebi_mapping.tsv` conserva los estados originales.

## Herramienta y entorno

| Elemento | Valor |
|---|---|
| Conversor | RDKit 2024.9.6 (`rdkit` de PyPI) |
| InChI | InChI estándar (`InChI=1S`), calculado por el módulo InChI incluido en RDKit |
| Python | 3.11.14 |
| Entorno | `.venv/`, entorno virtual aislado dentro de esta carpeta (174 MB) |
| Dependencias fijadas | `requirements_lock.txt`: rdkit 2024.9.6, numpy 2.4.6 y pillow 13.0.0 |

El entorno se creó con el intérprete del entorno conda `bioprocesos`, pero es independiente: ese entorno no se modificó y no se instaló nada de forma global.

```bash
/Users/mattew/miniconda3/envs/bioprocesos/bin/python3 -m venv .venv
.venv/bin/pip install rdkit==2024.9.6
.venv/bin/pip freeze > requirements_lock.txt
```

Para recrearlo: `python3.11 -m venv .venv && .venv/bin/pip install -r requirements_lock.txt`.

**Sugerencia:** si se versiona esta carpeta, conviene excluir `.venv/` de Git, porque se puede reconstruir desde el lock. No se hizo ningún cambio en Git.

## Método

1. **Estructura de KEGG.** RDKit lee el mol archivado de KEGG (`../raw/`) y calcula su InChI estándar, su InChIKey y un SMILES canónico con cargas. Los mol que contienen átomos R no se pueden evaluar.
2. **Estructura de ChEBI.** Se usa el InChIKey registrado en ChEBI. Para el SMILES canónico, RDKit procesa el SMILES de ChEBI de la misma manera que el de KEGG.
3. **Comparación por bloques del InChIKey:**
   - El **bloque 1** (14 caracteres) codifica la constitución, con los H móviles normalizados.
   - El **bloque 2** (8 caracteres) codifica la estereoquímica: configuración de los estereocentros y geometría de los dobles enlaces.
   - El **carácter final** codifica la protonación.
4. **Categorías de resultado:**

| Resultado | Condición |
|---|---|
| Coincidencia completa | El InChIKey es idéntico |
| Constitución y estereoquímica idénticas, con distinta protonación | Bloques 1 y 2 iguales; el carácter final difiere |
| Coincidencia parcial | Bloque 1 igual; una de las dos fuentes no especifica la estereoquímica |
| Incompatibilidad estereoquímica | Bloque 1 igual y bloque 2 distinto, con estereoquímica especificada en ambas |
| Constitución distinta | Bloque 1 distinto |
| No evaluable | Mol con R, o entrada de ChEBI sin InChIKey |

5. **Tautómeros.** El InChI estándar trata los tautómeros como la misma estructura, así que no puede separarlos. Para distinguirlos se comparan los SMILES canónicos con cargas (`tautomer_review.tsv`). Ninguna de las dos comparaciones puede saber qué tautómero representa el SBML, porque los dos tienen el mismo par fórmula-carga.
6. **Revisión de D2.** Solo se reevaluaron las 15 especies que TX01 dejó en Inferida por no haber comparado la estereoquímica. Una especie pasa a **Documentada** solo si cumple todos estos requisitos:
   - el candidato está enlazado desde KEGG;
   - ChEBI enlaza de vuelta a KEGG;
   - los bloques 1 y 2 coinciden;
   - el resultado es una coincidencia completa o solo difiere la protonación;
   - la entrada de ChEBI tiene el mismo par fórmula-carga que el SBML.

   Si falta un requisito, la especie se queda en Inferida y se registra el motivo. Las otras 20 especies no se reevaluaron.

## Archivos

| Archivo | Contenido |
|---|---|
| `structural_comparison.tsv` | Una fila por especie y registro de ChEBI (86): papel del registro, InChIKey de KEGG y de ChEBI, igualdad de los bloques, carácter de protonación, estereocentros, SMILES canónicos, InChI, resultado, estado D2 de TX01 y fuentes |
| `tautomer_review.tsv` | Seis filas, dos por cada caso de tautomería: SMILES, InChIKey, relación registrada en ChEBI, si KEGG dibuja ese tautómero, par del SBML, si el SBML los distingue y conclusión |
| `d2_changes.tsv` | Las 15 especies reevaluadas: estado antes y después, si cambió, requisitos, evidencia y justificación |
| `structural_review_report.md` | Resultados, limitaciones y propuestas pendientes |
| `verification_log.txt` | Resultado de `code/verify_structural.py` |
| `requirements_lock.txt` | Versiones exactas del entorno |
| `code/compare_structures.py` | Comparación sin red; lee `../raw/` y las tablas de TX01 |
| `code/verify_structural.py` | Comprobaciones de alcance, integridad y reproducibilidad |

## Reproducción

Desde la raíz del repositorio:

```bash
SR=results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/structural_review
$SR/.venv/bin/python -I -B $SR/code/compare_structures.py --outdir $SR
$SR/.venv/bin/python -I -B $SR/code/verify_structural.py --rebuild <carpeta vacía> --baseline <sha256 previos> --git-before <git status previo>
```
