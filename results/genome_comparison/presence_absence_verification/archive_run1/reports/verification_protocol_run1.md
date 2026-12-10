# Protocolo de presencia/ausencia genómica: reglas implementadas en la verificación

- **Fecha:** 2026-11-07
- **Estado:** protocolo acordado con el usuario en las revisiones del 2026-11-07. **P3 (margen de 10 bits) es provisional.**
- **Implementación:** `scripts/03_classify.py`. Reutiliza sin cambios, por importación, las funciones de lectura de `pilot_presence_absence/scripts/03_analyze.py`.
- **Alcance de esta fase:** controles RBH y los 110 casos del piloto. **No incluye las 1095 candidatas.**

Coordenadas 1-based inclusivas. «Sentido de transcripción» quiere decir que las coordenadas de la hebra − se invierten.

## Búsqueda

tBLASTn 2.17.0 con `-db_gencode 11 -evalue 10 -seg no -soft_masking false -max_target_seqs 500`. La configuración principal es `-seg no` y no se repite la búsqueda con SEG.

## E1. Similitud frente al ruido individual

- **P1:** 10 permutaciones de todos los residuos de cada proteína (composición idéntica), buscadas contra el mismo genoma.
- **Ruido de HSP:** máximo bitscore de un HSP de las permutaciones. Solo sirve para la marca `señal_1c_en_HSP_débil`.
- **Ruido de cadena (P2):** máxima suma de cadena obtenida con **el mismo constructor** sobre los HSP de las permutaciones.
- **Estado de una cadena:**
  - `sobre_ruido`: suma > ruido + **P3 = 10 bits**;
  - `banda`: ruido < suma ≤ ruido + 10;
  - `bajo_ruido`: suma ≤ ruido.

## E2. Cadenas

1. **Separación:** por replicón y hebra. Todos los HSP (E ≤ 10) son elegibles; no hay filtro por bitscore individual.
2. **Orden total:** inicio en el sentido de transcripción, `qstart`, `qend`, bitscore descendente e índice de fila.
3. **Compatibilidad entre *i* y *j*** (con *i* antes que *j*):
   - `qstart_i < qstart_j` y `qend_i < qend_j`;
   - solape de consulta ≤ 20 % del HSP más corto (P6);
   - *j* empieza y termina después de *i* en el sentido de transcripción;
   - hueco genómico ≤ 3 × qlen nt (P5).
4. **Construcción:** programación dinámica hacia delante y hacia atrás. Para cada HSP se toma la mejor cadena que lo contiene. En empate se elige el predecesor o sucesor de menor índice.
5. **Alternativas:** un HSP puede estar en varias cadenas. Solo se eliminan las cadenas idénticas (misma tupla de HSP). La suma se recalcula sobre identificadores únicos.
6. **Huella:** unión de los intervalos genómicos alineados de sus HSP. Los solapes cuentan una vez y los huecos entre HSP no se incluyen. `nt_entre_HSP` y `nt_solape_entre_HSP` se registran como descriptores.
7. ***d* = *G_s* − 3*G_q*** en cada unión: descriptor, no criterio.

## E3. Locus correspondiente

- **Intervalo entre anclas (P9):**
  - se toman los socios RBH de las CDS ancladas más próximas a cada lado del gen de origen;
  - deben estar en el mismo replicón destino y separados ≤ 100 kb;
  - el intervalo va **entre** los dos socios, sin incluirlos.
- **Proyección BLASTn:**
  - piezas proyectadas contiguas, por replicón y hebra esperada (la hebra del gen de origen combinada con la orientación del HSP megablast);
  - se usan los megablast existentes (≥ 80 % de identidad).
- **Criterio de pertenencia:** una cadena está en el locus correspondiente si |*I*_cadena ∩ *I*| / mín(|*I*_cadena|, |*I*|) > 0,5 con el intervalo entre anclas o con alguna pieza de proyección. En la proyección se exige además el mismo replicón y la hebra coherente.

## E4. Anotaciones

- Se registran todas las features (GBFF) que solapan la huella, con el porcentaje de la huella y de la feature.
- Una feature **cuenta** si cubre ≥ 20 % de la huella (P7).

## E5. Multiplicidad

- **Loci no transitivos:**
  - las cadenas se ordenan por suma (empates: menor coordenada, menor id);
  - cada cadena se une a la fundadora con la que comparte más de la mitad del más corto de los dos intervalos alineados;
  - si no hay ninguna, funda un locus nuevo.
- **`patrón_multicopia` (P11):** ≥ 3 loci cuya fundadora está `sobre_ruido`.
- **`varias_cadenas_en_locus`:** el locus de la cadena principal contiene más de una cadena.
- **`comparte_ADN_con`:** ≥ 1 nt alineado en común. Es descriptiva.
- **Duplicados en el origen:** identidad exacta de secuencia (md5) en el proteoma de origen completo.

## Clases (en orden)

| Clase | Condición |
|---|---|
| 0 No evaluable | Proteína de un plásmido NBRC frente a DSM 319 (ensamblaje solo cromosómico) |
| 1 Correspondencia en el locus correspondiente | Hay alguna cadena `sobre_ruido` en el locus correspondiente. La **principal** es la de menor id (mayor suma) entre ellas |
| 4 No concluyente (a) | Solo hay cadenas en `banda` en el locus correspondiente |
| 2 Sin señal detectable en el locus correspondiente | Hay intervalo entre anclas y ninguna cadena por encima del ruido en el locus |
| 4 No concluyente (b) | Hay proyección, pero ninguna cadena por encima del ruido en ella |
| 3 Homólogo solo en otro locus | Sin intervalo ni proyección, y hay una cadena `sobre_ruido` cuya CDS contada es el socio RBH de **otra** proteína |
| 4 No concluyente (c) | Todo lo demás |

**Subtipos de la clase 1**, evaluados sobre la cadena principal:
- **1c:** cambio de marco entre HSP, `*` en `sseq`, dos o más CDS en la misma hebra que alcanzan P7, **o** una feature pseudo en la misma hebra que alcanza P7.
- **1a:** exactamente una CDS no pseudo en la misma hebra que alcanza P7 y cubre ≥ 50 % de la huella (P8).
- **1b:** ninguna feature en la misma hebra alcanza P7.
- **1_indeterminado:** las demás combinaciones. Se envía a revisión.

**Marcas** (no cambian la clase):
- `homólogos_en_otros_loci`
- `patrón_multicopia`
- `varias_cadenas_en_locus`
- `cobertura_parcial` (< 50 %, P12)
- `solo_CDS_hebra_opuesta`
- `señal_1c_en_HSP_débil`
- `duplicado_en_origen`
- `proteína_corta` (< 100 aa, P13)

**Revisión dirigida (`motivo_revision`):**
- 1c y 1_indeterminado;
- clase 4;
- clase 1 con `patrón_multicopia`, `varias_cadenas_en_locus` o `cobertura_parcial`;
- `señal_1c_en_HSP_débil`.
