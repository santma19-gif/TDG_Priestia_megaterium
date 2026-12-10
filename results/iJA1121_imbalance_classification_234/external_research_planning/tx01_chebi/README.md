# TX01: correspondencia de especies con ChEBI

- **Fecha de consulta:** 2026-11-13 (UTC en `raw/query_register.tsv`).
- **Alcance:** las 12 preguntas de TX01 y sus 35 especies (`../cross_group_questions.tsv`, columna `species_to_query`). Solo ChEBI y los registros de KEGG COMPOUND, que son la anotación del modelo. No se consultó Rhea ni se trabajó en TX02 ni en otros temas.
- **Estado:** sesión terminada, pendiente de revisión. **No se asignan niveles a las reacciones**: solo se establecen correspondencias químicas y el alcance de la evidencia de ChEBI.
- **Informe:** `tx01_chebi_report.md`.

## Método

1. **Candidatos.** Para cada especie se descargó su registro KEGG, que es la anotación del SBML, y su archivo mol. Los candidatos de ChEBI son las entradas que KEGG enlaza en DBLINKS. Si KEGG no enlaza ninguna, se toman todos los resultados de la búsqueda en ChEBI por el nombre de KEGG, no solo el primero.
2. **Formas.** Desde cada candidato se recorrieron hasta tres pasos de las relaciones «is conjugate acid of», «is conjugate base of» e «is tautomer of». Cada forma se registra por separado (`species_forms.tsv`).
3. **Constitución.** Se compara el grafo de átomos pesados del mol de KEGG con el del SMILES de ChEBI: elementos y conectividad, sin H ni órdenes de enlace, que cambian con la protonación y la tautomería. El isomorfismo se calcula con un algoritmo propio (`code/analyze_tx01.py`), porque el entorno no tiene RDKit ni Open Babel y no se instaló software.
4. **Estereoquímica.** Se compara la especificación, no la configuración: capas `/t` y `/b` del InChI de ChEBI frente a los enlaces en cuña del mol de KEGG. Sin un conversor de estructuras no se puede comparar la configuración de los estereocentros.
5. **Reciprocidad.** Se comprueba si la entrada de ChEBI enlaza de vuelta al identificador KEGG.
6. **Pares fórmula-carga.** El par del SBML se compara con el de cada forma, como recuento de elementos.

## Criterios de correspondencia (D2, `../planning_methodological_decisions.md`)

| Estado | Regla aplicada en esta sesión |
|---|---|
| **Documentada** | KEGG enlaza a ChEBI, ChEBI enlaza de vuelta, la constitución es idéntica y ninguna de las dos fuentes especifica estereoquímica |
| **Inferida** | Constitución idéntica, pero la estereoquímica no se pudo comparar, falta la reciprocidad o el candidato procede de una búsqueda |
| **Provisional** | Coincidencia sin corroboración estructural, o entidad genérica (R) o de clase sin estructura comparable (D4) |
| **No establecida** | Constitución distinta, o sin candidato |

**Limitación de la regla:** las especies con estereocentros quedan como máximo en Inferida, porque su configuración no se comparó. Si hace falta elevar alguna a Documentada, se necesita un conversor de estructuras (RDKit u Open Babel), que requiere una autorización aparte.

## Archivos

| Archivo | Contenido |
|---|---|
| `species_chebi_mapping.tsv` | Una fila por especie y candidato: identificadores, fórmulas y cargas, SMILES, InChI, InChIKey, estereoquímica, constitución, reciprocidad, protonación, relación de representación, D2, justificación, ambigüedad y fuente |
| `species_forms.tsv` | Formas conjugadas y tautómeras, cada una con su par fórmula-carga y si coincide con el SBML |
| `question_assessment.tsv` | Una fila por pregunta: especies, D2, pares documentados, hallazgos, parte pendiente, necesidad de Rhea y limitaciones |
| `source_registry.tsv` | Las 163 consultas: fuente, registro, URL, fecha, estado HTTP, hash, dato usado, especies y preguntas |
| `raw/` | Respuestas originales y `query_register.tsv` |
| `code/fetch_tx01.py`, `code/analyze_tx01.py`, `code/verify_tx01.py` | Descarga reanudable, análisis sin red y verificación |
| `tx01_chebi_report.md`, `verification_log.txt` | Informe y comprobaciones |

## Discrepancias y limitaciones

- **El encargo citaba 41 especies; el inventario tiene 35.** La cifra de 41 procede de un error de la revisión final de la matriz. Si se suman las especies de contexto de la columna `species` de la matriz (AIR, CAIR, NH3, PEP, PMTCOA, IPP, GERGDP, DEKEGLU, KDG, H) salen 44. Se investigaron las 35 del inventario sin ampliarlo. La matriz no se ha modificado.
- **Búsquedas sin resultado:** tres búsquedas de ChEBI devolvieron HTTP 404, que la API usa cuando no hay resultados. Las búsquedas alternativas para las dos especies con R sí respondieron.
- **Límites del grafo de átomos pesados:** no distingue tautómeros ni posiciones de H. Cuando hay varios candidatos con la misma constitución, se marca la ambigüedad.
- **Alcance de ChEBI:** no aporta ecuaciones curadas, convenciones de NH3/NH4⁺ en las reacciones, la carga de PPI en el modelo ni la procedencia de las formas.

## Reproducción

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/fetch_tx01.py      # red; reanudable
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/analyze_tx01.py    # sin red
python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/verify_tx01.py --rebuild <vacía> --baseline <sha256>
```
