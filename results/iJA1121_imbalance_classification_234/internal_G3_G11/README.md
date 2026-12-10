# Caracterización interna de G3 a G11: scripts comunes y consolidado

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna de los grupos G3 a G11 (91 reacciones). Sin consultas externas y sin niveles de evidencia.
- **Informe consolidado:** `consolidated_report.md`.
- **Resultados por grupo:** una carpeta por grupo, con su `preliminary_report.md` y su `README.md`.

| Grupo | Carpeta | Reacciones |
|---|---|---:|
| G3 Activación de ácidos y acil-CoA fuera de las firmas | `../acid_activation_acyl_coa/` | 11 |
| G4 Fosfolípidos y glicerol | `../phospholipids_glycerol/` | 11 |
| G5 Envoltura: undecaprenilo y azúcares-nucleótido | `../envelope_nucleotide_sugars/` | 11 |
| G6 Cofactores derivados de GTP | `../gtp_cofactors/` | 8 |
| G7 Carbohidratos centrales y ciclo de Krebs | `../central_carbohydrates/` | 12 |
| G8 Aminoácidos y amidas | `../amino_acids_amides/` | 10 |
| G9 Purinas y nucleótidos | `../purines_nucleotides/` | 5 |
| G10 Isoprenoides | `../isoprenoids/` | 3 |
| G11 Casos individuales y vías pequeñas | `../individual_cases/` | 20 |

## Asignación de las reacciones

`group_assignment.tsv` contiene las 91 reacciones con su grupo. Procede del plan de los 11 grupos que el usuario aprobó el 2026-11-13 («Apruebo la planificación definitiva de los 11 grupos»). La versión definitiva del plan remite a las listas de la propuesta previa, y la columna `plan_listing` conserva el texto original de esas listas, con rangos como `bm00391`–`bm00394` ya expandidos.

Antes de analizar se comprobó que las 91 son exactamente las 234 reacciones menos las de los bloques UDP, CDP, ATP y Acil-CoA y ACP (por firma), menos G1 (`ACP_fragmento`) y menos G2, y que no hay solapes. La misma regla usa `oxoacid_dehydrogenase/code/characterize_oxoacid_dehydrogenase.py`.

## Scripts (`code/`)

| Script | Función |
|---|---|
| `characterize_group.py --group Gn` | Caracterización automática: inventario, vectores, especies impares o con R, ejercicios de H y de protonación, gemelas, relaciones internas, recorridos, comparadores, genes y antecedentes. Escribe en `<grupo>/tables/` |
| `selection_tables.py --group Gn` | Contenido redactado tras revisar las tablas: subgrupos, comparación con antecedentes, hipótesis, casos sin hipótesis, representativas y preguntas. Escribe en `<grupo>/selection/` |
| `verify_group.py --group Gn --rerun1 <vacía> --rerun2 <vacía>` | Verificación del grupo y reproducción en dos carpetas vacías. Escribe `<grupo>/verification_log.txt` y, si no hay fallos, `<grupo>/manifest_sha256.tsv` |
| `consolidate.py` | Tablas consolidadas, cobertura global y estado de verificación de los 9 grupos. Escribe `tables/`, `verification_log.txt` y `manifest_sha256.tsv` en esta carpeta |

Todos se ejecutan desde la raíz del repositorio con `python3 -I -B`, no consultan la red y se detienen si la carpeta de salida no está vacía. `characterize_group.py` también se detiene si el SHA-256 del SBML no es el esperado.

## Reglas de la caracterización automática

- **Vector:** productos − reactivos, con `classify_ija1121_imbalances.py`. Masa y carga van en columnas separadas.
- **Evaluabilidad:** `completa` si todas las especies tienen fórmula y carga y ninguna contiene R o X; `parcial_generica` si hay especies con R o X; `incompleta` si falta alguna fórmula o carga. La paridad de las especies con Mo o Se no es evaluable, aunque la reacción figure como completa.
- **Ejercicio de H:** procede de `tables/h_offset_candidates.tsv` de la clasificación.
- **Ejercicio de protonación:** solo cuando ΔH = Δcarga. Lista qué especie cerraría la reacción cambiando k protones y cuántas reacciones internas balanceadas se abrirían. Es aritmético.
- **Relaciones internas:**
  - Una pareja es consecutiva si comparte un metabolito no frecuente con signos opuestos tal como está escrita.
  - Con el mismo signo, solo cuenta si una de las dos reacciones es reversible y ninguna otra reacción del grupo contiene ese metabolito (`consecutiva_invirtiendo`).
  - Si no, solo se registra el metabolito compartido.
  - Se indica si el sentido está permitido y si el balance neto existe como reacción del modelo.
- **Metabolitos frecuentes excluidos de las relaciones:** H, H2O, ATP, ADP, AMP, PPI, PI, NAD, NADH, NADP, NADPH, CO2, NH4, O2, GTP, GDP, CTP, CDP, CMP, UTP, UDP, UMP, CoA, glutamato, glutamina, 2-oxoglutarato, FAD y FADH2 (todos en `[c]`).
- **Recorridos:** componentes de 3 o más reacciones conectadas por relaciones consecutivas, sumadas una vez cada una. **Pueden combinar ramas paralelas**, y cada informe indica qué recorridos se interpretan.
- **Comparadores:** reacciones del modelo que comparten todos los metabolitos no frecuentes (o todos menos uno, si son 3 o más). Se excluyen las seudorreacciones con coeficientes no enteros.
- **Gemelas tras la sustitución:** reacciones del modelo con los mismos metabolitos no frecuentes después de aplicar la sustitución aritmética de la clasificación.
- **Antecedentes:** tablas derivadas de los bloques anteriores (no las respuestas originales) que mencionan cada especie o reacción. Mencionar no implica una explicación compartida.
- **Tablas vacías:** no se generan, y el registro lo indica.

## Reproducción completa

```bash
for g in G3 G4 G5 G6 G7 G8 G9 G10 G11; do
  python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/verify_group.py --group $g --rerun1 <vacía_$g_1> --rerun2 <vacía_$g_2>
done
python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/consolidate.py --outdir <vacía>
```

`verify_group.py` regenera las tablas del grupo en las carpetas indicadas y las compara byte a byte con las archivadas.

## Archivos de esta carpeta

| Ruta | Contenido |
|---|---|
| `group_assignment.tsv` | Asignación de las 91 reacciones |
| `consolidated_report.md` | Informe consolidado |
| `tables/consolidated_reactions.tsv` | Una fila por reacción: grupo, subgrupo, vector, relación H-carga, evaluabilidad, hipótesis, prioridad y preguntas |
| `tables/consolidated_questions.tsv` | Las 42 preguntas para la fase externa |
| `tables/group_summary.tsv` | Resumen por grupo y estado de verificación |
| `verification_log.txt`, `manifest_sha256.tsv` | Comprobaciones globales y hashes |
