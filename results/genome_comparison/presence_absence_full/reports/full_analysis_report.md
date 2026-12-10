# Análisis completo de presencia/ausencia genómica (1095 candidatas) — informe

- **Fecha:** 2026-11-07
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`, rama `docs/rbh-procedures`, HEAD `9048801`. Sin operaciones Git.
- **Protocolo:** el de la segunda ejecución de verificación (`presence_absence_verification/reports/verification_protocol.md`), sin cambios. P3 = 10 bits; «`sobre_ruido`» significa suma de cadena > ruido de cadena + 10 bits.
- **Estado:** resultados automáticos. **No se hizo revisión manual dirigida.** Las clases son evidencia genómica sobre el locus correspondiente, no conclusiones biológicas.

Marcas: **[O]** observado en las tablas · **[I]** interpretación · **[P]** propuesta pendiente de aprobación.

## 1. Proteínas procesadas

| Cepa | Replicón | n |
|---|---|---|
| NBRC 15308 | CP035094.1 (cromosoma) | 455 |
| NBRC 15308 | CP035095.1 (plásmido) | 218 |
| NBRC 15308 | CP035096.1 | 40 |
| NBRC 15308 | CP035097.1 | 8 |
| NBRC 15308 | CP035098.1 | 8 |
| NBRC 15308 | CP035099.1 | 3 |
| NBRC 15308 | CP035100.1 | 1 |
| DSM 319 | CP001982.1 (cromosoma) | 362 |
| **Total** | | **1095** (1062 secuencias únicas) |

- El conjunto coincide exactamente con `gene_categories_v3.tsv` (`sin_correspondencia_detectable`) y con `unique_*.faa`.
- Hay 8 proteínas sin ningún HSP con E ≤ 10.

## 2. Clases y subtipos (recuento bruto)

| Clase | Cromosoma NBRC (455) | DSM (362) | Plásmidos NBRC (278) | Total |
|---|---|---|---|---|
| 0 No evaluable | — | — | 278 | 278 |
| 1a Gen anotado | 8 | 10 | — | 18 |
| 1b Región no anotada | 66 | 131 | — | 197 |
| 1c Posible fragmentado o pseudogenizado | 24 | 58 | — | 82 |
| 1_indeterminado | 0 | 5 | — | 5 |
| 2 Sin señal detectable en el locus correspondiente | 257 | 121 | — | 378 |
| 3 Homólogo solo en otro locus | 9 | 6 | — | 15 |
| 4 No concluyente | 91 | 31 | — | 122 |

**Clase por longitud** (cromosómicas y DSM):

| Clase | Corta | Intermedia | Larga |
|---|---|---|---|
| 1a | 8 | 6 | 4 |
| 1b | **177** | 17 | 3 |
| 1c | 34 | 26 | 22 |
| 1_indeterminado | 5 | 0 | 0 |
| 2 | 61 | 205 | 112 |
| 3 | 2 | 7 | 6 |
| 4 | 40 | 60 | 22 |

**Contexto disponible** (cromosómicas y DSM):

| Grupo | Intervalo entre anclas | Solo proyección | No identificable |
|---|---|---|---|
| Cromosoma NBRC | 355 | 6 | 94 |
| DSM | 319 | 9 | 34 |

**Motivos de la clase 4:**
- 94: sin intervalo, sin proyección y sin homólogos significativos;
- 19: alguna fundadora significativa fuera del locus no está en una CDS de socio RBH de otra proteína;
- 7: solo hay señal cercana al ruido en el locus;
- 2: hay proyección, pero ninguna cadena sobre el ruido.

**Señales de 1c en la cadena principal (82):**
- feature pseudo, sola o combinada: 54;
- parada interna, sola o combinada: 32;
- cambio de marco, solo o combinado: 24.

En **18** casos la única señal es la parada interna.

## 3. Marcas

| Marca | Cromosoma NBRC | DSM | Plásmidos | Total |
|---|---|---|---|---|
| `homólogos_en_otros_loci` | 128 | 124 | 87 | 339 |
| `proteína_corta` | 137 | 190 | 69 | 396 |
| `patrón_multicopia` | 22 | 24 | 15 | 61 |
| `homólogo_fuera_no_ocupado` | 29 | 26 | — | 55 |
| `duplicado_en_origen` | 16 | 0 | 37 | 53 |
| `cobertura_parcial` | 12 | 8 | — | 20 |
| `varias_cadenas_en_locus` | 3 | 10 | — | 13 |
| `mejor_cadena_global_fuera_del_locus` | 5 | 3 | — | 8 |
| `solo_CDS_hebra_opuesta` | 4 | 4 | — | 8 |
| `señal_1c_en_HSP_débil` | 1 | 1 | — | 2 |

## 4. Recuentos brutos y por secuencia única

- **Secuencias únicas:** 1062 (cromosoma NBRC 451, DSM 362, plásmidos 260). Tabla `tables/duplicates.tsv`: 20 grupos de duplicados exactos dentro de las 1095.
- **Concordancia de los duplicados:**
  - 8 grupos concordantes, todos plasmídicos (clase 0);
  - 12 grupos discordantes: 11 combinan una copia cromosómica y otra plasmídica (0|2: 8; 0|4: 2; 0|3: 1), y 1 combina dos copias cromosómicas (2|4).
  - [I] La discordancia es esperable: copias idénticas en loci distintos tienen contextos distintos.
- **Por secuencia única, dentro de cada grupo:**
  - cromosoma NBRC: 2 = 253, 4 = 90, discordante(2|4) = 1; el resto como en bruto;
  - plásmidos: 0 = 260;
  - DSM: sin cambios.
- **Total por secuencia única:**
  - 0 = 249, 1a = 18, 1b = 197, 1c = 82, 1_indeterminado = 5, 2 = 366, 3 = 14, 4 = 119;
  - discordantes = 12.

## 5. Revisión dirigida

**290 proteínas en `tables/review_queue.tsv`:** 157 del cromosoma NBRC, 133 de DSM y 0 plasmídicas. Una proteína puede tener varios motivos.

| Motivo | Cromosoma NBRC | DSM | Total |
|---|---|---|---|
| `clase_4` | 91 | 31 | 122 |
| `subtipo_1c` | 24 | 58 | 82 |
| `homólogo_fuera_no_ocupado` | 29 | 26 | 55 |
| `cobertura_parcial` | 12 | 8 | 20 |
| `varias_cadenas_en_locus` | 3 | 10 | 13 |
| `patrón_multicopia` (clase 1) | 2 | 7 | 9 |
| `mejor_cadena_global_fuera_del_locus` | 5 | 3 | 8 |
| `subtipo_indeterminado` | 0 | 5 | 5 |
| `señal_1c_en_HSP_débil` | 1 | 1 | 2 |

Todavía no se ha aplicado el criterio de relevancia para el modelo metabólico: falta definir la lista de referencia (decisión pendiente desde la revisión del protocolo).

## 6. Comparación con la verificación

- [O] **Equivalencia:** las 50 candidatas comunes con la verificación son **idénticas** en todas las columnas de `proteins.tsv` (salvo `conjunto`) y en todas sus cadenas (`tables/comparison_with_verification.tsv`). Las búsquedas, las permutaciones (misma semilla) y las reglas reproducen exactamente la segunda ejecución.
- [O] **Proporciones**, completo frente a verificación:

  | Clase | Cromosoma NBRC (n = 455 / 20) | DSM (n = 362 / 20) |
  |---|---|---|
  | 2 | 56,5 % / 60 % | 33,4 % / 35 % |
  | 4 | 20,0 % / 20 % | 8,6 % / 25 % |
  | 1b | 14,5 % / 10 % | 36,2 % / 25 % |
  | 1c | 5,3 % / 5 % | 16,0 % / 10 % |

  [I] Son compatibles teniendo en cuenta que la verificación tenía 20 proteínas por grupo.

## 7. Limitaciones y problemas encontrados

1. **[I] La clase 2 no es una ausencia biológica.** Indica que no hay señal por encima del ruido en el intervalo entre anclas (378 proteínas).
   - La verificación mostró un control en clase 2 cuyo ortólogo estaba fuera de un intervalo amplio (93,9 kb).
   - Los 55 casos con `homólogo_fuera_no_ocupado` son los candidatos a ese escenario y están en revisión.
2. **[I] La clase 1b está dominada por proteínas cortas** (177 de 197). Es compatible con ORF pequeños no anotados en el genoma destino, como en el piloto, pero no se ha comprobado.
3. **[I] Asimetría de anotación.** La señal «feature pseudo» se concentra en las búsquedas DSM → NBRC: NBRC tiene 145 CDS pseudo (PGAP 2019) y DSM 24. En parte, 1c depende de la canalización de anotación de cada cepa.
4. **[I] Paradas en los extremos.** En 18 casos, 1c se activa solo por una parada interna. La verificación mostró que una lectura a través de la parada terminal (QCY24494.1) activa esta señal. No se ha cuantificado cuántos de los 18 son de ese tipo; corresponde a la revisión dirigida.
5. **[O] Plásmidos con contexto calculable.** La clase 0 se asigna por replicón, tal como se aprobó. Sin embargo, 55 proteínas de CP035095.1 tienen un intervalo de anclas en el cromosoma de DSM, 6 plasmídicas tienen proyección BLASTn, y 3 tienen una cadena significativa en ese contexto. Por ejemplo, QCY28492.1: proyección del 100 % y cadena de 144 bits en el locus.
   - [I] Parte de CP035095.1 podría tener una región homóloga en el cromosoma de DSM.
   - **No se cambió ninguna clase.** Se registra para que el usuario decida si la regla 0 debe seguir aplicándose por replicón.
6. **Limitaciones heredadas:**
   - las anclas derivan de los mismos RBH de MMseqs2;
   - el megablast existente solo cubre identidades ≥ 80 %;
   - el ensamblaje de DSM 319 no tiene plásmidos;
   - el máximo de 10 permutaciones es inestable en una minoría de proteínas (lo que eleva el ruido, en sentido conservador);
   - los controles RBH validan ortólogos conservados, no divergentes.
7. **No hubo problemas técnicos.** Las ejecuciones terminaron sin errores y las verificaciones internas (identificadores, recuentos por grupo y parámetros) se cumplieron.

## 8. Archivos, comandos y parámetros

Todo lo nuevo está en `results/genome_comparison/presence_absence_full/`. Los md5 de las 39 entradas (genomas, proteomas, anotaciones, v3, RBH, BLASTn, únicos, scripts y tablas del piloto y de la verificación, y `.gitignore`) son idénticos antes y después.

| Ruta | Contenido |
|---|---|
| `scripts/01_prepare_inputs.py` | Conjunto de 1095 y 10 permutaciones por proteína (misma semilla que la verificación) |
| `scripts/02_run_tblastn.sh` | Copia de la verificación; solo cambian rutas y comentarios |
| `scripts/03_classify.py` | Importa funciones y parámetros de `presence_absence_verification/scripts/03_classify.py`; reproduce su bucle por proteína |
| `inputs/` | `full_set.tsv`, consultas, permutaciones, `git_status_before.txt`, `input_checksums_before.md5` |
| `databases/`, `alignments/` | Bases BLAST y 4 salidas tBLASTn |
| `tables/` | `proteins`, `chains`, `chain_features`, `hsp`, `noise`, `summary`, `review_queue`, `duplicates`, `comparison_with_verification` |
| `reports/` | `commands_and_versions.log` y este informe |

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
PY=/Volumes/TDG_SSD/conda_envs/sintenia/bin/python3
F=results/genome_comparison/presence_absence_full
$PY -I -B $F/scripts/01_prepare_inputs.py
bash $F/scripts/02_run_tblastn.sh      # 28 s
$PY -I -B $F/scripts/03_classify.py    # 4 s
```

- **Búsqueda:** tBLASTn 2.17.0+ con `-db_gencode 11 -evalue 10 -seg no -soft_masking false -max_target_seqs 500`.
- **Parámetros**, comprobados en tiempo de ejecución frente a los aprobados: P1 = 10, P3 = 10 bits, P5 = 3 × qlen nt, P6 = 20 %, P7 = 20 %, P8 = 50 %, mayoría > 0,5, P9 = 100 kb, P11 = 3 loci con ≥ 80 %, P12 = 50 %, P13 = 100 aa.

**Fin de esta fase.** No se inicia la revisión manual dirigida ni ninguna comparación adicional sin autorización.
