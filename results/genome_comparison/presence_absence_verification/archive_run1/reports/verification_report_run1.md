# Verificación del protocolo de presencia/ausencia — informe

- **Fecha:** 2026-11-07
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`, rama `docs/rbh-procedures`, HEAD `9048801`. Sin operaciones Git.
- **Reglas:** `reports/verification_protocol.md`
- **Alcance:** 310 proteínas:
  - las 110 del piloto;
  - 200 de controles RBH nuevos (100 pares cromosómicos).

  **No se procesaron las 1095 candidatas.**

Marcas: **[O]** observado en las tablas · **[I]** interpretación · **[P]** propuesta pendiente de aprobación.

## 1. Archivos

Todo lo nuevo está en `results/genome_comparison/presence_absence_verification/`. No se modificó ningún archivo previo: los md5 de las 24 entradas, de los scripts y de las tablas del piloto, y de `.gitignore`, son idénticos antes y después.

| Ruta | Contenido |
|---|---|
| `scripts/01_prepare_inputs.py` | Conjunto de verificación, controles RBH nuevos y 10 permutaciones por proteína |
| `scripts/02_run_tblastn.sh` | Bases BLAST y tBLASTn con `-seg no` |
| `scripts/03_classify.py` | Cadenas, loci, E1–E5, clases y tablas de verificación |
| `inputs/` | `verification_set.tsv`, consultas, permutaciones, `git_status_before.txt`, `input_checksums_before.md5` |
| `databases/`, `alignments/` | Bases y 4 salidas tBLASTn |
| `tables/` | `hsp`, `chains`, `chain_features`, `noise`, `proteins`, `controls_check`, `known_cases_check`, `pilot_comparison`, `margin_sensitivity`, `summary`, `regression_hsp_vs_pilot` |
| `reports/` | `verification_protocol.md`, `commands_and_versions.log`, este informe |

## 2. Comandos

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
PY=/Volumes/TDG_SSD/conda_envs/sintenia/bin/python3
V=results/genome_comparison/presence_absence_verification
$PY -I -B $V/scripts/01_prepare_inputs.py
bash $V/scripts/02_run_tblastn.sh        # 9,5 s
$PY -I -B $V/scripts/03_classify.py
```

- **Búsqueda:** tBLASTn 2.17.0+ con `-db_gencode 11 -evalue 10 -seg no -soft_masking false -max_target_seqs 500`.
- **Parámetros:** P1 = 10, P3 = 10 bits (provisional), P5 = 3 × qlen nt, P6 = 20 %, P7 = 20 %, P8 = 50 %, mayoría > 0,5, P9 = 100 kb, P11 = 3, P12 = 50 %, P13 = 100 aa.
- **Semillas:** `20261107:verif_RBH:<estrato>` y `20261107:verif_null:<cepa>:<proteína>:<k>`.

Durante el desarrollo, `03_classify.py` se ejecutó dos veces. La primera tenía un error en la etiqueta: anteponía la clase al subtipo («11b») en las tablas de comparación. Se corrigió con la función `label()` y se volvieron a generar solo las tablas de ese script. Las clases asignadas no cambiaron.

## 3. Regresión con el piloto

- [O] Los HSP de las 110 proteínas del piloto son **idénticos** a la salida `-seg no` del piloto (replicón, coordenadas, consulta y bitscore): 110/110.

## 4. Controles RBH

| Grupo | n | Éxito | Subtipo |
|---|---|---|---|
| Controles del piloto, cromosómicos | 36 | 36 | 1a: 36 |
| Controles del piloto, pares plasmídicos (solo E1/E2) | 4 | 4 | NBRC → clase 0 (2); DSM → 1a (2) |
| Controles nuevos (100 pares) | 200 | **198** | 1a: 197; 1c: 1 |

- **Separación de los controles en el locus:**
  - suma mínima de 69,3 bits;
  - diferencia mínima con el ruido de 44,7 bits;
  - cociente mínimo de 2,76.

**Fallos (1 par, VRBH030 — proteína hipotética de 60 aa con 4–5 loci sobre el ruido):**
- [O] **QCY25160.1 → clase 2.**
  - Las anclas (QCY25135.1 y QCY25165.1) definen en DSM un intervalo de **93,9 kb**, cerca del límite de 100 kb.
  - El socio ADF39244.1 queda fuera de ese intervalo y no hay proyección BLASTn.
  - La cadena sobre el socio (102 bits) se registra con la marca `homólogos_en_otros_loci`.
  - [I] Las anclas no reflejan la vecindad real; es un reordenamiento local o una zona con pocos RBH.
- [O] **ADF39244.1 → clase 3.**
  - Las anclas están separadas 256 kb, así que no hay intervalo ni proyección.
  - La mejor cadena (103 bits) está sobre el propio socio QCY25160.1, que **no** está ocupado por otro RBH.
  - La clase 3 la activa una cadena **secundaria** (68,2 bits) sobre EQG57_10395, socio RBH de ADF38882.1.
  - [I] Revela que la regla «alguna cadena sobre el ruido en una CDS de otro socio» es más laxa que el nombre «homólogo **solo** en otro locus». Ver §8.

**Discrepancia de subtipo (1 control):**
- [O] QCY24494.1 → 1c por una parada interna en la posición ~158 de 161 de la consulta.
- [I] El alineamiento continúa 3 aa más allá del codón de parada de la CDS de DSM (ADF38374.1, PaaI). Es una lectura a través de la parada terminal, no una interrupción interna.
- El criterio permisivo acordado lo envía a revisión; no se modificó.

## 5. Casos conocidos del piloto (18/20 coinciden)

| Caso | Esperado | Obtenido |
|---|---|---|
| QCY26928.1, QCY26362.1, ADF38047.1, ADF40243.1, ADF40127.1, ADF39721.1 | 1b | 1b |
| QCY28252.1 | 1c | 1c (cambio de marco y pseudo) |
| QCY25294.1 | 1c | 1c (cambio de marco y dos CDS) |
| ADF39703.1 | 1c | 1c (pseudo) |
| ADF40603.1 | 1c | 1c (marcos 1/3) |
| QCY26563.1 | 1a | 1a |
| ADF38613.1 | 1a | 1a (por proyección) |
| QCY24790.1 | 3 o 2, nunca 1 | 2 + `homólogos_en_otros_loci` |
| QCY25762.1 | 2 | 2 |
| QCY28593.1 / QCY28565.1 | 0 | 0 |
| ADF38603.1 | 1a + `patrón_multicopia` | 1a + `patrón_multicopia` |
| QCY24758.1 | — + `duplicado_en_origen` | 3 + `duplicado_en_origen` |
| **ADF38315.1** | 1b + `solo_CDS_hebra_opuesta` | 1b, **sin la marca** |
| **QCY25951.1** | 2 + `homólogos_en_otros_loci` | 2 + `duplicado_en_origen` |

Las dos discrepancias son **errores de mis expectativas**, no de las reglas:
- **ADF38315.1:** la CDS de la hebra opuesta cubre el 13,5 % de la huella, por debajo de P7. Según la regla acordada no cuenta, y por eso la marca no se activa.
- **QCY25951.1:** las 8 copias de la transposasa ISL3 están en el **genoma de origen** (NBRC), no en DSM. La marca correcta es `duplicado_en_origen`.

Las expectativas se registraron antes de ejecutar y no se cambiaron.

## 6. Comparación con los patrones A–D del piloto (`-seg no`, 110 proteínas)

| Patrón del piloto | Clase nueva |
|---|---|
| A (en contexto) | 1a 47; 1b 7; 1c 9; 1_indeterminado 1; 0 4 (controles y parciales plasmídicos NBRC) |
| B (fuera de contexto) | 2 9; 3 2; 4 3; 0 3 (plasmídicas NBRC); 1c 1 (ADF38196.1); 1a 1 (ADF37978.1) |
| C (≈ ruido) | 2 11; 4 5; 0 7 |

[I] Lo que muestra la comparación:
- **El patrón B no se convierte en clase 1.** La única excepción es ADF37978.1 (glicosiltransferasa de familia): su mejor cadena global está fuera del locus, pero una cadena secundaria de 53,5 bits (cobertura del 46,5 %) cae en el intervalo entre anclas. Entra en revisión por `patrón_multicopia` y `cobertura_parcial`.
- **ADF38196.1 pasa a 1c** por paradas cerca del extremo N-terminal, dentro de la proyección.
- **Un subtipo indeterminado:** QCY26492.1 (60 aa). La cadena cubre el 97,5 % de la CDS ADF40426.1, pero esa CDS solo cubre el 40 % de la huella, porque el alineamiento se extiende más allá de la CDS anotada.

## 7. Ruido de cadena y margen P3

| Longitud | n | Ruido de cadena: mín. / mediana / máx. | Ruido de HSP (mediana) |
|---|---|---|---|
| Corta | 105 | 22,7 / 26,9 / 41,2 | 26,9 |
| Intermedia | 107 | 25,8 / 30,0 / 43,5 | 29,6 |
| Larga | 98 | 28,5 / 31,6 / 53,1 | 31,6 |

- [O] **Efecto del encadenamiento en las permutaciones:** el ruido de cadena supera al de HSP en 18 de 310 proteínas (máximo +21,5 bits). En las demás coinciden.
- [O] **Inestabilidad del máximo de 10 permutaciones** (máximo − mediana): mediana de 3,4, percentil 90 de 7,6 y máximo de 24,8 bits. Supera 10 bits en 23 de 310 proteínas. Esa cola **eleva** el ruido, así que actúa en sentido conservador.
- [O] **Separación de las candidatas:** fuera de los controles, solo **1** proteína tiene su mejor cadena en el locus en la banda (0, 20] bits sobre el ruido (ADF37982.1, +9,3 → clase 4). Las demás cadenas en el locus superan el ruido en más de 20 bits, y casi todas en más de 40.
- [O] **Sensibilidad del margen** (proteínas no control, `tables/margin_sensitivity.tsv`):
  - de 0 a 10 bits cambian 3 proteínas (una 1a → 4 y dos 3 → 4);
  - de 10 a 20 bits **no cambia ninguna clase**;
  - en los controles no cambia nada de 0 a 20 bits.

**Recomendación [P]:** mantener **P3 = 10 bits**. Está en una meseta estable (10–20 bits), cubre el percentil 90 de la inestabilidad (7,6) y no afecta a ningún control. No lo modifiqué.

## 8. Problemas, limitaciones y decisiones pendientes

1. **[P] `patrón_multicopia` (P11) no es específico.**
   - [O] Lo reciben 97 de 200 controles nuevos y 19 de 40 del piloto. No se debe a la hebra (ninguna fundadora comparte ADN con otra de la hebra opuesta), sino a homólogos reales de familia: la mediana del cociente entre loci secundarios y principal es 0,18.
   - Por eso infla la cola de revisión: 95 de los 96 controles nuevos en revisión lo están solo por esta marca.
   - **Alternativas evaluadas, sin aplicar:**
     - (a) contar solo los loci con suma ≥ 0,8 × la fundadora principal: 7 de 240 controles marcados; conserva ADF38196.1 (14), QCY23850.1 (23), ADF38597.1 (3) y QCY28593.1 (3);
     - (b) como disparador de revisión de la clase 1, usar «mejor cadena global fuera del locus correspondiente», que ya está registrada: 0 de 236 controles; marca ADF37978.1 y ADF38196.1.
   - **Recomiendo (a) para la marca y (b) como disparador.** El 0,8 tiene precedente en el piloto (cociente del segundo locus), pero sigue siendo una elección: requiere su aprobación.
2. **[P] La regla de la clase 3 es más laxa que su nombre.** Hoy basta con *una* cadena sobre el ruido en una CDS de otro socio RBH (ADF39244.1).
   - Propongo exigir que **todas** las fundadoras sobre el ruido estén en CDS de socios RBH de otras proteínas; si no, clase 4.
   - Con esa regla, ADF39244.1 y ADF38597.1 pasarían a 4, y QCY24758.1 seguiría en 3.
3. **[P] Subtipo `1_indeterminado`.** Las reglas 1a/1b/1c no cubren «una sola CDS que alcanza P7 pero cubre < 50 % de la huella» (QCY26492.1, 1 de 310).
   - Recomiendo mantenerlo como etiqueta explícita que va a revisión, sin forzarlo a 1a ni a 1c.
4. **[I] Las paradas en los extremos activan 1c.** Ocurre en QCY24494.1 (lectura a través de la parada terminal) y en ADF38196.1 (cerca del N-terminal).
   - Es coherente con el criterio permisivo acordado y la revisión lo resuelve. No propongo cambiarlo.
5. **[I] Anclas amplias.** El fallo de QCY25160.1 se produce con un intervalo de 93,9 kb; los intervalos de clase 2 de las candidatas miden entre 222 y 14 547 nt.
   - No propongo un umbral nuevo. La clase 2 con un homólogo sobre el ruido fuera del intervalo, en una CDS **no** ocupada por otro socio RBH, identifica este caso.
   - Hay 4 casos así en la verificación: QCY24790.1, ADF40661.1, QCY24789.1 y QCY25160.1. Usarlo como disparador de revisión es su decisión.
6. **[O] `varias_cadenas_en_locus`** no aparece en ninguna proteína. En los 310 casos, las cadenas alternativas que comparten HSP no coexisten como cadenas distintas dentro del locus de la principal.
7. **Limitaciones:**
   - Las anclas derivan de los mismos RBH de MMseqs2.
   - El megablast existente solo cubre identidades ≥ 80 %.
   - Los controles RBH validan ortólogos conservados, no divergentes.
   - El conjunto de verificación no es una muestra de las 1095.

**Esta fase termina aquí.** Las 1095 candidatas no se procesarán sin su autorización.
