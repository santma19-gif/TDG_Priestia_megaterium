# TX01: revisión final de pendientes (2026-11-13)

- **Alcance:** los cinco pendientes que dejó la revisión estructural (P1–P5) y la comprobación de coherencia de C01028. Se trabajó en documentación y en interpretación.
  - No se repitieron las 163 consultas de ChEBI y KEGG ni las 86 comparaciones estructurales.
  - No se hicieron consultas externas nuevas: los registros archivados bastaron.
  - No se inició Rhea ni TX02, no se trabajó en otros grupos y no se asignan niveles a las reacciones.
- **Referencias metodológicas:**
  - D1–D4: `../../planning_methodological_decisions.md`.
  - Criterio 1.0: `docs/metodologia/criterio_clasificacion_desbalances.md`.

  Ninguno de los dos se modificó.

## Método

1. Antes de modificar nada se registraron los hashes SHA-256 de 3367 archivos del repositorio (sin `.git` ni `.venv`), el resultado de `git status --porcelain` y los hashes de 68 archivos del vault de Obsidian. Están en el directorio temporal de la sesión.
2. Cada caso se revisó con los registros archivados:
   - de TX01: `../raw/` y las tablas `species_*`;
   - de la revisión estructural: `../structural_review/*.tsv`.
3. En cada especie se separan cuatro aspectos: compatibilidad estructural, referencias cruzadas, identidad química y correspondencia con la representación del SBML.
4. Solo se corrigieron afirmaciones incorrectas o ambiguas de `../tx01_chebi_report.md`:
   - Los textos incorrectos se tachan, no se borran.
   - Cada corrección lleva fecha.
   - Se guardó una copia previa en `previous_versions/`.

   Las tablas de resultados no se modificaron.
5. La verificación se hace con `code/verify_final.py`, con la biblioteca estándar de Python y sin red.

## Archivos

| Archivo | Contenido |
|---|---|
| `final_review_report.md` | Análisis de cada pendiente y decisión adoptada |
| `decision_log.tsv` | Una fila por pendiente (P1–P5, más C01028): decisión, estado D2, candidato preferido, evidencia, justificación, archivos afectados y estado |
| `CHANGELOG.md` | Texto anterior y corregido de cada cambio, con su justificación y los hashes |
| `previous_versions/tx01_chebi_report.md` | Copia íntegra del informe de TX01 antes de esta revisión |
| `code/verify_final.py` | Comprobaciones de contenido, integridad y alcance |
| `verification_log.txt` | Resultado de la verificación |

## Reproducción

Desde la raíz del repositorio:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/final_review_2026-11-13/code/verify_final.py \
  --baseline <sha256 previos> --git-before <git status previo> --obsidian-before <sha256 del vault>
```
