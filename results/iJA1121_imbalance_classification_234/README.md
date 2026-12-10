# Clasificación de las 234 reacciones con desbalance elemental de iJA1121

- **Fecha:** 2026-11-09.
- **Entrada:** `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml` (SHA-256 `2d13f6d31b96b54fc2f220a2854305bdf0578f95adaf04b1522c169d2ab805d6`) y `results/memote/reporte_iJA1121.html`.
- **Estado:** clasificación exploratoria. No corrige el modelo y no contiene contraste con bases de datos externas.

Las etiquetas describen propiedades de los datos. **No son explicaciones bioquímicas.**

## Reproducción

Desde la raíz del repositorio:

```bash
/Volumes/TDG_SSD/conda_envs/memote/bin/python -I -B \
  results/iJA1121_imbalance_classification_234/code/classify_ija1121_imbalances.py \
  --outdir <carpeta_de_salida> --cobra-check
```

El script se detiene si el SHA-256 del SBML no coincide. Solo escribe en `--outdir`. Sin `--cobra-check` no necesita cobra ni memote. Dos ejecuciones independientes produjeron archivos idénticos.

## Validación

Registrada en `tables/validation_log.txt`:

| Comprobación | Resultado |
|---|---|
| Reacciones / metabolitos | 1709 / 1349 |
| Internas (sin 183 de frontera ni biomasa) | 1525; igual a `get_internals` de MEMOTE |
| Sin fórmula | 4 |
| Desbalance elemental | 241, incluidas las 7 críticas |
| Universo clasificado | 234 |
| Lista de masa del informe (245) | Igual a 241 + 4 y a la función de MEMOTE |
| Lista de carga del informe (266) | Igual al cálculo y a la función de MEMOTE |

## Archivos en `tables/`

| Archivo | Contenido |
|---|---|
| `reaction_classification_234.tsv` | Tabla completa, una fila por reacción, 40 columnas |
| `tabla_clasificacion_234.md` | Vista legible: ecuación, vector, carga, grupo y etiquetas |
| `pattern_counts.tsv` | Recuento por grupo principal y por etiqueta |
| `imbalance_families.tsv` | Reacciones con idéntico vector y carga |
| `currency_signature_families.tsv` | Reacciones con la misma firma de metabolitos frecuentes |
| `metabolite_hubs.tsv` | Presencia de cada metabolito en reacciones desbalanceadas y balanceadas |
| `h_offset_candidates.tsv` | Ejercicio aritmético de cambio de H en un metabolito |
| `feature_enrichment.tsv` | Frecuencia de desbalance con y sin cada característica |
| `reaction_number_bins.tsv` | Desbalance por tramos de 100 identificadores |
| `critical_reactions_reference_7.tsv` | Las 7 críticas con las mismas columnas; excluidas de la clasificación |
| `not_evaluable_reactions_4.tsv` | Las 4 sin fórmula; excluidas |
| `charge_only_context.tsv` | 154 reacciones con desbalance solo de carga; fuera del universo |
| `validation_log.txt` | Registro de la validación |

## Convenciones

- Desbalance = productos − reactivos, con la orientación escrita en el SBML.
- `primary_group` es un grupo organizativo con precedencia: ACP, H2SO3, polímero, relación H-carga, otros elementos. Solo sirve para ordenar la tabla.
- `tags` no es excluyente: una reacción puede tener varias etiquetas.

## Definición de las etiquetas

| Etiqueta | Regla |
|---|---|
| `solo_H`, `otros_elementos` | El vector contiene solo H, o algún otro elemento |
| `H:H_igual_carga`, `H:carga_0`, `H:otra_relacion` | Relación entre ΔH y Δcarga en las de solo H |
| `formula_generica_RX` | Algún participante contiene R o X |
| `polimero_o_macromolecula` | Algún participante con C ≥ 100, o nombre que coincide con la expresión del script |
| `coef_alto`, `coef_no_entero` | Coeficiente ≥ 10 en valor absoluto, o no entero |
| `especie_electrones_impares` | Participante CHNOPS con número impar de electrones según fórmula y carga |
| `alias_formula_*` | Otro identificador con la misma anotación KEGG o nombre, en el mismo compartimento |
| `gemela_mismos_ids_*` | Otra reacción con los mismos metabolitos y coeficientes, sin contar H[c] ni H[e] |
| `gemela_formula_balanceada` | Otra reacción balanceada con las mismas fórmulas sin H. **Empareja también isómeros** |
| `gemela_balanceada_un_metabolito` | Lo anterior, difiriendo en un solo metabolito |
| `fragmento_ACP`, `H2SO3_cardiolipina` | Vector con la forma descrita en el script |
| `arit_coeficiente_cierra` | Cambiar el coeficiente de un participante cerraría la reacción |
| `arit_sustitucion_cierra` | Sustituir un participante por otro metabolito del modelo cerraría la reacción |
| `arit_multiplo_metabolito` | El vector es múltiplo de la fórmula de un metabolito del modelo |
| `arit_paridad_alinea_H_y_carga` | Ajustar en ±1 la carga de las especies impares haría coincidir ΔH y Δcarga |
| `nombre_no_congruente` | El nombre menciona ACP, CoA, NAD, tRNA o quinasa, y falta el participante esperado. **Heurística con falsos positivos** |
| `id_KEGG_C_presente` | Algún participante con identificador `C00000[...]` |

## Limitaciones

- Las etiquetas `arit_*` son coincidencias aritméticas. No indican que ese cambio sea correcto.
- Una asociación entre una etiqueta y el desbalance no demuestra causa.
- `h_offset_candidates.tsv` lista alternativas no acumulables: varios metabolitos pueden cerrar las mismas reacciones.
- La carga ausente de `HCN[e]` se trata como 0, igual que en cobra.

## Criterio para las investigaciones por bloque (actualización del 2026-11-13)

Las investigaciones de las subcarpetas clasifican la explicación de cada desbalance con niveles de evidencia. Desde el 2026-11-13, el criterio común es `docs/metodologia/criterio_clasificacion_desbalances.md` (versión 1.0, provisional). Se ha aplicado retrospectivamente a `oxoacid_dehydrogenase/` (G2) y `acyl_coa_acp/` mediante la simulación de `criterion_2026-11-13/`. Los bloques `udp_sugars/`, `cdp/`, `atp_amp_ppi/` y `acp_fatty_acid/` no se han reevaluado con él.
