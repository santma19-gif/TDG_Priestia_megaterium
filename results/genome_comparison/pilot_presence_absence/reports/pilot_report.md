# Piloto de presencia/ausencia genómica mediante tBLASTn — informe

- **Fecha de ejecución:** 2026-11-07
- **Repositorio:** `/Volumes/TDG_SSD/TDG_Priestia_megaterium`, rama `docs/rbh-procedures`, HEAD `9048801`, sin commits ni cambios en archivos previos.
- **Protocolo:** `reports/pilot_protocol.md`
- **Comandos y versiones:** `reports/commands_and_versions.log`
- **Alcance:** solo el conjunto piloto (110 proteínas y 12 controles barajados). **No se ejecutó la comparación completa de las 1095 proteínas.**

Convenciones del informe:
- **[O]** resultado observado en las tablas.
- **[I]** interpretación.
- **[P]** propuesta pendiente de aprobación.

Ninguna etiqueta de este informe es una categoría biológica definitiva.

---

## 1. Verificaciones previas

| Comprobación | Resultado |
|---|---|
| SSD montado | Sí. `/Volumes/TDG_SSD`, 442 GiB libres |
| Git | Rama `docs/rbh-procedures`, HEAD `9048801`. Estado previo guardado en `inputs/git_status_before.txt`. Al terminar, `git status` es idéntico; la única entrada nueva es el directorio no rastreado del piloto |
| Integridad de entradas | md5 de las 14 entradas y de `.gitignore` guardados en `inputs/input_checksums_before.md5` y **sin cambios** al terminar |
| BLAST+ | `makeblastdb`, `tblastn` y `blastdbcmd` 2.17.0+ (`/Volumes/TDG_SSD/conda_envs/sintenia/bin/`) |
| Python / Biopython | Python 3.11.17, Biopython 1.88 (mismo entorno) |
| Coherencia de identificadores | Los 5596 IDs de NBRC y los 5100 de DSM coinciden entre `protein.faa`, CDS con `protein_id` del GBFF y `gene_categories_v3.tsv`. Las 110 proteínas piloto concuerdan con `unique_*.faa` (pertenencia a la categoría `sin_correspondencia_detectable`) |
| GBFF frente a GFF | Coincidencia exacta tras contar las features por ID (`tables/annotation_crosscheck.tsv`). Se aclararon dos diferencias aparentes del recuento inicial, que no son inconsistencias: (1) 6 CDS funcionales de NBRC con ubicación compuesta (`join`) ocupan dos líneas del GFF; (2) el pseudogén tRNA de DSM (BMD_3554) figura en el GFF como `pseudogenic_tRNA` |

Formatos verificados antes de usarlos:
- `RBH_A_forward.tsv`: TSV con cabecera; columnas `NBRC_protein` y `DSM_protein`.
- `gene_categories_v3.tsv`: TSV con cabecera; columnas `cepa`, `replicon`, `protein_id`, `categoria` y `socio_RBH_A_forward`.
- Tablas BLASTn: sin cabecera, 10 columnas (`qseqid qstart qend sseqid sstart send pident length evalue bitscore`). Proceden de megablast con `-perc_identity 80 -evalue 1e-10` (`scripts/circular_nbrc.py`, `synteny_v4.py`).

---

## 2. Decisiones operativas tomadas en el piloto

Todas son exploratorias y requieren revisión.

| Aspecto | Decisión | Motivo |
|---|---|---|
| Clases de longitud | corta < 100 aa; intermedia 100–299; larga ≥ 300 | Estratificar la selección y comparar el comportamiento |
| Semilla | `20261107`; `random.Random(f"{semilla}:{grupo}:{estrato}")` sobre listas ordenadas por `protein_id` | Selección reproducible. Se verificó volviendo a ejecutar el script en un directorio temporal: los 6 archivos de `inputs/` son idénticos byte a byte |
| E-value de búsqueda | 10 | Conservar HSP débiles y contrastarlos con los controles barajados |
| Filtro de baja complejidad | Dos ejecuciones completas: `-seg yes` (valor por defecto) y `-seg no` | Comparación pedida por el protocolo |
| Código genético | `-db_gencode 11` | Bacteriano. Solo cambia los codones de inicio frente al código 1 |
| Agrupación de HSP en loci | Mismo replicón y hebra, separación ≤ 3 × qlen nt **y** solape de consulta ≤ 20 % del HSP | La primera versión, solo por proximidad, unía HSP de ruido y copias en tándem (familia GerKB). Ver §10 |
| Cobertura combinada | Unión no redundante de los intervalos `qstart–qend` del locus | No se suman los solapes |
| Locus principal | El que contiene el HSP de mayor bitscore | — |
| Etiqueta de anotación | Feature (GBFF) con mayor solape con el locus. Si menos del 50 % del locus cae dentro de ella, se añade el sufijo `_solape_parcial` | Evita llamar `CDS_anotada` a un locus que solo roza una CDS vecina (p. ej., ADF38315.1, 13,5 %) |
| Contexto BLASTn | Proyección lineal del gen de origen a través de los HSP megablast existentes. **No se repitió el BLASTn** | Evidencia complementaria; no interviene en ninguna etiqueta |
| Flancos | CDS vecinas más próximas con categoría `RBH_compartido`; intervalo de flanqueo si sus socios están en el mismo replicón destino a ≤ 100 kb | Evidencia posicional |
| Ruido de referencia | Máximo bitscore de los controles barajados de la misma dirección y ejecución | Referencia descriptiva, no umbral |

---

## 3. Conjunto piloto (punto 1)

La lista completa está en `inputs/pilot_set.tsv`, con identificador, cepa, replicón, longitud, categoría v3, producto, estrato, criterio y semilla. Los controles barajados están en `inputs/controls_shuffled.tsv`.

| Grupo | n | Composición (corta / intermedia / larga) | Criterio |
|---|---|---|---|
| `control_RBH` | 20 pares = 40 proteínas | NBRC cromosómica: 6/6/6. NBRC plasmídica: 2 pares (QCY28657.1–ADF38652.1 y QCY28593.1–ADF38603.1) | `RBH_A_forward.tsv`, estratificado por la longitud de la proteína NBRC |
| `cand_NBRC_cromosoma` | 20 | 7/7/6 | De las 455 `sin_correspondencia_detectable` de CP035094.1 |
| `cand_DSM` | 20 | 7/7/6 | De las 362 de CP001982.1 |
| `cand_NBRC_plasmido` | 10 | 5 de CP035095.1 (2/2/1) y 1 de cada uno de CP035096–CP035100 | De las 278 plasmídicas; todos los plásmidos representados |
| `parcial_NBRC` | 10 | Cromosoma 3/3/2 y 2 plasmídicas (ambas intermedias, las únicas disponibles) | 81 `correspondencia_parcial` |
| `parcial_DSM` | 10 | 4/4/2 | 120 `correspondencia_parcial` |
| **Controles barajados** | 12 | 2 por clase de longitud y cepa | Permutación de todos los residuos (composición idéntica) de proteínas RBH del piloto: lado NBRC de los pares impares y lado DSM de los pares pares. Se buscan contra el mismo genoma destino que su original, en archivos separados |

No se sustituyó ni se inventó ningún identificador.

Observación [O]: **QCY24758.1 (cromosoma) y QCY28565.1 (plásmido CP035095) tienen secuencias idénticas** (711 aa). Las dos están en el conjunto y dan resultados idénticos.

---

## 4. Bases de datos y comandos (punto 2)

```bash
BIN=/Volumes/TDG_SSD/conda_envs/sintenia/bin
P=results/genome_comparison/pilot_presence_absence
$BIN/makeblastdb -in data/genomes/NBRC_15308/genomic.fna -dbtype nucl -parse_seqids \
    -out $P/databases/NBRC_15308_genome -title "NBRC_15308_GCA_006094495.1_cromosoma_y_6_plasmidos"
$BIN/makeblastdb -in data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/GCA_000025805.1_ASM2580v1_genomic.fna \
    -dbtype nucl -parse_seqids -out $P/databases/DSM_319_genome -title "DSM_319_GCA_000025805.1_cromosoma"

# para cada SEG en {yes, no} y cada par consulta/base:
$BIN/tblastn -query <consultas.faa> -db <base> -db_gencode 11 -evalue 10 -seg <yes|no> -soft_masking false \
    -max_target_seqs 500 -num_threads 8 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp sframe qseq sseq" \
    -out <salida.tsv>
```

- `blastdbcmd -entry all` confirma 7 secuencias en NBRC (CP035094.1–CP035100.1, longitudes esperadas) y 1 en DSM (CP001982.1, 5.097.447 pb).
- Los demás parámetros quedaron en el valor por defecto de tblastn 2.17.0: `-comp_based_stats 2`, `-word_size 6`, matriz BLOSUM62, `-gapopen 11` y `-gapextend 1`.
- Tiempo total, incluidas ambas bases: unos 4 s.
- El log repite los argumentos sin comillas en las líneas `$ ...`; la llamada real usó `-outfmt` entre comillas.
- `-parse_seqids` hace que tBLASTn escriba `sseqid` como `gb|CP035094.1|`. La tabla de HSP conserva el valor original y añade `replicon_destino` normalizado.

Ejecución completa:

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I $P/scripts/01_select_pilot.py
bash $P/scripts/02_run_tblastn.sh
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I $P/scripts/03_analyze.py
```

Los tres scripts abortan si alguna salida ya existe.

---

## 5. HSP recuperados (punto 3)

| Dirección | `-seg yes` | `-seg no` |
|---|---|---|
| NBRC → genoma DSM (60 consultas) | 555 | 601 |
| DSM → genoma NBRC (50 consultas) | 575 | 605 |
| Controles barajados NBRC → DSM (6) | 14 | 14 |
| Controles barajados DSM → NBRC (6) | 23 | 28 |

- Por grupo (`seg yes` / `seg no`): `control_RBH` 383/419, `cand_NBRC_cromosoma` 124/146, `cand_DSM` 168/178, `cand_NBRC_plasmido` 66/66, `parcial_NBRC` 173/180, `parcial_DSM` 216/217.
- Tabla completa (una fila por HSP, con todas las métricas, locus asignado y feature solapada): `tables/hsp_annotated.tsv`.
- HSP de los controles: `tables/hsp_controls_shuffled.tsv`.

**Controles barajados [O]:**
- 10 de los 12 controles tienen algún HSP con E ≤ 10.
- Sus mejores HSP tienen E entre 0,11 y 8,2, bitscore entre 21,9 y 31,2, identidad entre 28 y 47 % y longitud entre 19 y 97 aa.
- Ningún HSP de control llega a E ≤ 1e-3.
- El máximo de bitscore es 30,4 con SEG y 30,4/31,2 sin SEG (→DSM/→NBRC). Quitar SEG no aumentó de forma apreciable el ruido de los controles.
- [I] Con 12 controles, esto solo indica el orden de magnitud del ruido. No basta para estimar una distribución nula.

---

## 6. Controles RBH (punto 4)

Tablas: `tables/protein_summary_seg_*.tsv`, filas con `grupo = control_RBH`.

| Métrica | `-seg yes` | `-seg no` |
|---|---|---|
| Locus principal sobre la CDS del socio RBH | 40/40 | 40/40 |
| Etiqueta de anotación | `CDS_anotada` 40/40 | 40/40 |
| Mejor HSP en el mismo marco que la CDS del socio | 40/40 | 40/40 |
| Locus dentro de la proyección BLASTn | 40/40 | 40/40 |
| Identidad del mejor HSP | 81,1–100 % | 80,1–100 % |
| Bitscore mínimo | 82,0 | 117,0 |
| Cobertura combinada < 100 % | 9 (mínimo 89,2 %) | 4 (mínimo 93,0 %) |
| Dentro del intervalo de flanqueo | 33 (6 sin intervalo, 1 fuera) | igual |

[O] Todos los controles se resolvieron con un único HSP en el locus principal. La regla de agrupación no unió fragmentos espurios.

[O] Casos particulares:
- **QCY26563.1 → ADF38613.1 (BMD_1760):** el socio está en la proyección BLASTn, pero fuera del intervalo de flanqueo (CP001982.1:1.754.109–1.791.843, 33 CDS). [I] Es probable que un flanco RBH no sea el vecino real (reordenamiento local o asignación de un parálogo). Ilustra que el criterio de flancos puede fallar aunque el locus sea correcto.
- **QCY28593.1 / ADF38603.1** (proteína de germinación GerKB, plásmido NBRC frente a cromosoma DSM): el destino contiene varias copias en tándem con bitscore similar (cociente del segundo locus de 0,998 y 0,763).
- 7 de 40 controles tienen un segundo locus con bitscore ≥ 80 % del principal. [I] Esa observación indica familias, pero **no es específica**: aparece también en verdaderos ortólogos.

[I] El procedimiento recupera el ortólogo esperado en el 100 % de los controles, en ambas direcciones y para todas las clases de longitud.

---

## 7. Candidatos sin correspondencia proteómica detectable (punto 5)

Para resumir, cada proteína se describe con un **patrón de evidencia** [P]. Es descriptivo, no una categoría biológica:

- **A — región en contexto sinténico:** bitscore mayor que el máximo de los barajados, y locus principal dentro de la proyección BLASTn o del intervalo de flanqueo.
- **B — similitud fuera de contexto:** bitscore mayor que el de los barajados, pero el locus no está en la posición correspondiente.
- **C — no se distingue de los barajados:** bitscore ≤ máximo de los controles.
- **D — sin HSP** con E ≤ 10.

| Grupo (n) | A | B | C | D |
|---|---|---|---|---|
| `cand_NBRC_cromosoma` (20), seg yes | 3 | 7 | 9 | 1 |
| `cand_NBRC_cromosoma` (20), seg no | 3 | 7 | 10 | 0 |
| `cand_DSM` (20), seg yes | 6 | 9 | 5 | 0 |
| `cand_DSM` (20), seg no | 7 | 7 | 6 | 0 |
| `cand_NBRC_plasmido` (10), ambas | 0 | 3 | 7 | 0 |
| `parcial_NBRC` (10), ambas | 9 | 1 | 0 | 0 |
| `parcial_DSM` (10), ambas | 9 | 1 | 0 | 0 |
| `control_RBH` (40), ambas | 40 | 0 | 0 | 0 |

### 7.1 Patrón A en candidatos (10 casos con `-seg no`)

| Proteína | aa | Destino (locus) | Identidad / cobertura | Anotación en destino | Intervalo de flanqueo |
|---|---|---|---|---|---|
| QCY26928.1 (YjcZ family) | 61 | CP001982.1:3.882.985–3.883.167 (−) | 98,4 % / 100 % | región no anotada | solo las 2 CDS flanco |
| QCY26362.1 | 85 | CP001982.1:3.339.636–3.339.890 (−) | 96,5 % / 100 % | región no anotada | solo las 2 CDS flanco |
| QCY28252.1 (AbgT transporter) | 507 | CP001982.1:2.921.614–2.922.623 (−), 2 HSP en marcos −2/−1 | 100 % / 69 % | **pseudogén** BMD_2946 («aminobenzoyl-glutamate transport protein, frameshift») | 3 CDS + 1 pseudo |
| ADF38047.1 | 44 | CP035094.1:1.234.656–1.234.787 (+) | 97,7 % / 100 % | región no anotada | solo las 2 CDS flanco |
| ADF39703.1 | 61 | CP035094.1:3.014.152–3.014.334 (−) | 98,4 % / 100 % | **pseudogén** EQG57_15225 (FlaR) | 2 CDS + 2 pseudo |
| ADF40243.1 | 56 | CP035094.1:3.485.138–3.485.305 (−) | 96,4 % / 100 % | región no anotada | solo las 2 CDS flanco |
| ADF40127.1 | 37 | CP035094.1:3.387.984–3.388.094 (+) | 97,3 % / 100 % | región no anotada | solo las 2 CDS flanco |
| ADF38315.1 | 42 | CP035094.1:1.496.237–1.496.362 (+) | 100 % / 100 % | 86,5 % fuera de features; roza la CDS EQG57_07450 en hebra opuesta | solo las 2 CDS flanco |
| ADF39721.1 | 47 | CP035094.1:3.031.863–3.032.003 (−) | 95,7 % / 100 % | región no anotada | solo las 2 CDS flanco |
| ADF40603.1 | 106 | CP035094.1:3.817.899–3.818.196 (+), 2 HSP en marcos 1/3 | 39,3 % / 91,5 % | CDS EQG57_19695 (hipotética, `correspondencia_parcial` con QCY26680.1) | 3 CDS. Solo es A con `-seg no`; con `-seg yes` es B |

[I] En 7 de los 10 casos, una secuencia casi idéntica (≥ 95 %, cobertura total) ocupa la posición sinténica y en el otro genoma **no hay ninguna CDS anotada** entre los dos genes flanco. Esto sugiere que la «ausencia» se debe a la anotación (ORF pequeños no anotados en el genoma destino) y no a la ausencia de la región. En 2 casos la región existe, pero está anotada como pseudogén.

[I] ADF40603.1 es distinto: la identidad es baja y la región tiene una CDS anotada, así que requiere revisión manual.

### 7.2 Patrón B

[O] Identidades del 23 al 40 %. La CDS solapada casi siempre es `RBH_compartido` con **otra** proteína de la cepa de origen. Ejemplos: QCY24790.1 → ADF39078.1, socio RBH de QCY25223.1; QCY24758.1/QCY28565.1 → ADF41213.1, socio de QCY27266.1.

[I] Esto es compatible con homología de familia o de dominio con un locus distinto, **no** con una copia correspondiente del gen.

### 7.3 Patrón C/D

[O] En C, los mejores HSP tienen E entre 0,05 y 7,3 y bitscore ≤ 31.

[O] QCY25762.1 (68 aa, EQG57_14685) no tiene ningún HSP con SEG y solo uno de ruido sin SEG (E = 7, 22 bits). Sus flancos RBH (QCY25760.1→ADF39594.1 y QCY25770.1→ADF39610.1) delimitan en DSM un intervalo de 15,3 kb con 17 CDS, y el gen no tiene cobertura BLASTn.

[I] Es el candidato del piloto más próximo a una «ausencia en una región variable», pero el intervalo contiene genes, así que hay que revisar la composición de esa región en ambas cepas.

### 7.4 Plásmidos NBRC

[O] Ninguno de los 10 candidatos tiene patrón A, y ninguno tiene cobertura BLASTn. Los 3 casos B tienen identidades del 24 al 46 % frente a CDS cromosómicas de DSM.

[I] Es coherente con que esas secuencias no estén en el ensamblaje de DSM 319. Sin embargo, el ensamblaje de DSM solo contiene el cromosoma, por lo que **no permite concluir la ausencia en la cepa**.

### 7.5 Grupos `correspondencia_parcial`

[O] 18 de 20 tienen patrón A, y varios con 2 HSP en marcos contiguos sobre una sola región:
- QCY25294.1 → ADF39158.1/ADF39157.1, marcos −2/−1.
- QCY25341.1, marcos 1/2.
- QCY23662.1, marcos −2/−1.
- ADF41621.1, marcos −3/−2.

[I] QCY25294.1 reproduce el caso documentado en la nota del vault «Propuesta de recategorización»: un gen NBRC representado por dos ORF contiguos en DSM. Esto valida la regla de agrupación para fragmentos.

[O] Los dos casos B son ADF38196.1 (139 HSP, familia repetida; locus principal fuera de la proyección) y QCY24789.1 (fuera del intervalo de flanqueo, sin proyección).

---

## 8. Proteínas cortas frente a largas (punto 6)

Comparación detallada: `tables/seg_comparison.tsv`.

| | Corta (< 100 aa) | Intermedia | Larga |
|---|---|---|---|
| Proteínas con algún cambio entre `seg yes` y `seg no` | 12 / 37 | 12 / 41 | 14 / 32 |

[O] SEG reduce el bitscore y la cobertura **también en verdaderos ortólogos**. Por ejemplo:
- QCY27591.1: 82 → 123 bits.
- ADF40127.1 (37 aa): 37,4 → 70,1 bits.
- QCY26959.1: cobertura 89,2 → 100 %.

[O] Sin SEG cambió el locus principal de 5 proteínas (QCY25737.1, QCY24112.1, QCY25951.1, ADF40603.1, ADF38597.1); todas tienen bitscore bajo o son de familias. QCY25762.1 pasó de «sin HSP» a 1 HSP de ruido.

[O] En el patrón A predominan las proteínas cortas: 8 de 10, con 37–85 aa e identidades ≥ 95 %. Sus E-values (1e-5 a 1e-45) son mucho peores que los de proteínas largas con la misma identidad, porque el E-value depende de la longitud.

[I] En proteínas cortas, el E-value y el bitscore subestiman la evidencia. Una identidad casi completa en la posición sinténica es más informativa que el E-value.

[I] El ruido de los barajados ronda los 22–31 bits, con independencia de la longitud. Un HSP real de una proteína de 37 aa (70 bits) se separa bien, pero queda mucho más cerca del ruido que uno de una proteína larga. Por eso las proteínas cortas deben interpretarse con criterios propios.

---

## 9. Coincidencias con CDS, pseudogenes y regiones no anotadas (punto 7)

Locus principal, `-seg no`:

| Grupo | CDS_anotada | CDS hebra opuesta | Solape parcial | Pseudogén | Región no anotada | Sin HSP |
|---|---|---|---|---|---|---|
| control_RBH (40) | 40 | 0 | 0 | 0 | 0 | 0 |
| cand_NBRC_cromosoma (20) | 13 | 2 | 1 | 1 | 3 | 0 |
| cand_DSM (20) | 12 | 2 | 1 (hebra opuesta) | 1 | 4 | 0 |
| cand_NBRC_plasmido (10) | 6 | 3 | 0 | 0 | 1 | 0 |
| parcial_NBRC (10) | 7 | 0 | 2 | 0 | 1 | 0 |
| parcial_DSM (10) | 9 | 0 | 1 (hebra opuesta) | 0 | 0 | 0 |

[I] En los patrones B y C, la etiqueta `CDS_anotada` **no indica que el gen esté presente**: casi siempre es un HSP débil o de familia sobre una CDS que ya tiene su propio ortólogo en la otra cepa.

[I] La etiqueta de anotación debe leerse siempre junto con el patrón de evidencia.

Los pseudogenes solo aparecen en casos A con alta identidad (QCY28252.1 sobre BMD_2946 y ADF39703.1 sobre EQG57_15225). Se distinguen de las CDS funcionales porque proceden de features `CDS` con `/pseudo` del GBFF, y sus recuentos se verificaron contra el GFF.

---

## 10. Casos para revisión de sintenia (punto 8)

| Caso | Motivo |
|---|---|
| QCY25762.1 | Sin HSP real; flancos RBH conservados con 17 CDS intermedias en DSM. Posible región variable |
| QCY28252.1, ADF39703.1 | Región homóloga presente como pseudogén. Confirmar extensión y desplazamiento de marco |
| QCY26928.1, QCY26362.1, ADF38047.1, ADF40243.1, ADF40127.1, ADF38315.1, ADF39721.1 | ORF probablemente no anotado en la posición sinténica. Revisar codones de inicio y parada (fase posterior con Prodigal/pyrodigal) |
| ADF40603.1 | Identidad baja en la posición sinténica, sobre una CDS con `correspondencia_parcial` a otra proteína; depende de SEG |
| ADF40661.1 | Hay intervalo de flanqueo (CP035094.1:3.865.471–3.867.181), pero el locus está a 2 Mb (DUF1311, EQG57_09310) |
| ADF38196.1 | 139 HSP (familia repetida). El gen tiene proyección BLASTn, pero el locus principal está en otro lugar |
| QCY28516.1, ADF39564.1, QCY24789.1 | Locus dentro de la proyección BLASTn, pero fuera del intervalo de flanqueo |
| QCY26563.1 (control) | Socio correcto fuera del intervalo de flanqueo; posible fallo del criterio de flancos |

---

## 11. Limitaciones y problemas encontrados (punto 9)

### Problemas detectados y corregidos durante el piloto

Las tablas se regeneraron borrando solo los archivos que el propio script había creado en `tables/`.
1. **Identificador del sujeto.** Con `-parse_seqids`, `sseqid` sale como `gb|ACC|`. En la primera ejecución, ningún locus se cruzó con las anotaciones: todo salía como «región no anotada» y ningún control coincidía con su socio. Se normalizó la accesión.
2. **Agrupación solo por proximidad.** Unía HSP de ruido (E = 1,7) y copias en tándem (familia GerKB) al locus principal. Se añadió la condición de complementariedad en coordenadas de consulta.
3. **Etiqueta de anotación con cualquier solape.** Se añadió el sufijo `_solape_parcial`.

### Limitaciones metodológicas

- El BLASTn existente está filtrado a ≥ 80 % de identidad. «Sin proyección» significa que no hay conservación nucleotídica alta, **no** que no haya homología.
- Los flancos se derivan de los mismos RBH de MMseqs2. No son una evidencia independiente de la clasificación proteica. Además, el límite de 100 kb y el criterio «RBH más próximo» pueden fallar en reordenamientos (QCY26563.1).
- tBLASTn no modela desplazamientos de marco dentro de un HSP; los fragmentos se infieren agrupando HSP. miniprot 0.18 solo está en `/Users/mattew/miniconda3/envs/busco` (disco interno), no en los entornos del SSD; no se usó.
- 12 controles barajados no bastan para estimar una distribución nula por clase de longitud.
- El piloto no es una muestra estadística: con 20 o 10 por grupo, las proporciones de §7 son orientativas.
- No se trataron alineamientos que crucen el origen de replicones circulares.
- La comprobación de marco usa solo el mejor HSP y no se aplica a features compuestas.
- No se comparó `-comp_based_stats` con otros valores distintos del predeterminado (2).
- Las anotaciones proceden de canalizaciones distintas (PGAP 2019 en NBRC; TU Braunschweig 2015 en DSM). Esto es coherente con los ORF pequeños no anotados del §7.1, pero el piloto no lo demuestra.
- El ensamblaje de DSM 319 no incluye plásmidos.

---

## 12. Recomendaciones para el análisis completo (punto 10) [P]

1. **Usar `-seg no` como búsqueda principal.**
   - Motivo: mejoró la sensibilidad en los controles (bitscore mínimo de 82 → 117; 4 en lugar de 9 con cobertura < 100 %) y en candidatos cortos, sin aumentar el ruido de los barajados (30,4 → 31,2 bits).
   - Conservar `-seg yes` como ejecución secundaria para marcar diferencias. Coste despreciable: unos 4 s por cada 120 consultas.
2. **Mantener E ≤ 10 en la búsqueda** y no filtrar por E-value ni identidad en esa etapa. La decisión debe basarse en la combinación de evidencias, no en un corte único.
3. **Construir una referencia de ruido empírica antes de fijar umbrales.** Por ejemplo, un control barajado por cada proteína consultada (unos 1100 más), o varias permutaciones por clase de longitud. Así se estima, por clase y dirección, la distribución del mejor bitscore bajo la hipótesis nula. Los 31 bits del piloto son solo orientativos.
4. **Evaluar cada proteína con evidencias separadas** y no con una sola métrica:
   - (a) puntuación frente al ruido;
   - (b) cobertura combinada no redundante del locus;
   - (c) contexto posicional (proyección BLASTn o intervalo de flanqueo);
   - (d) anotación del locus (CDS, pseudogén, región no anotada);
   - (e) indicios de familia (CDS solapada con socio RBH distinto, loci alternativos).

   Los patrones A–D de este informe pueden servir de base, pero deben aprobarse antes de usarlos como categorías.
5. **Criterios específicos para proteínas cortas (< 100 aa):** dar más peso a la identidad casi completa con cobertura total en posición sinténica que al E-value. Revisar después, con Prodigal o pyrodigal, el ORF de las regiones no anotadas (inicio, parada, RBS).
6. **Mantener la agrupación de HSP con complementariedad de consulta** (≤ 3 × qlen nt y solape de consulta ≤ 20 %). Funcionó con fragmentos (QCY25294.1) y con tándems (GerKB). Conviene revisar sus dos parámetros con más casos.
7. **Flancos:** conservarlos como evidencia complementaria. Revisar el límite de 100 kb y considerar 2–3 vecinos RBH por lado para hacerlo robusto a reordenamientos locales.
8. **Plásmidos:** tratar por separado las 278 candidatas plasmídicas. Su «ausencia» solo es interpretable respecto al ensamblaje cromosómico de DSM 319. Decidir el tratamiento corresponde al usuario.
9. **Secuencias duplicadas:** identificar las proteínas idénticas entre las 1095 (como QCY24758.1 y QCY28565.1) y documentarlas para no contar dos veces el mismo resultado.
10. **Incluir controles RBH** en la ejecución completa (por ejemplo, 50–100 pares estratificados) como verificación continua del procedimiento.

**Decisiones pendientes del usuario:**
- Parámetros SEG, E-value y referencia de ruido.
- Definición formal de los patrones de evidencia.
- Umbral de solape con features (50 %).
- Límite de flancos.
- Tratamiento de plásmidos y duplicados.
- Si se añade una revisión con Prodigal/pyrodigal o miniprot.

---

## 13. Inventario de archivos del piloto

| Ruta (relativa a `pilot_presence_absence/`) | Contenido |
|---|---|
| `inputs/pilot_set.tsv` | 110 proteínas con metadatos, criterio y semilla |
| `inputs/queries_*.faa` | Consultas por dirección (60 NBRC y 50 DSM) |
| `inputs/controls_shuffled*.{faa,tsv}` | 12 controles barajados y su procedencia |
| `inputs/git_status_before.txt`, `input_checksums_before.md5` | Estado de Git y md5 previos |
| `databases/` | Bases BLAST de NBRC (7 secuencias) y DSM (1 secuencia) |
| `alignments/` | 8 salidas tBLASTn originales (2 direcciones × 2 SEG × consultas/controles) |
| `tables/hsp_annotated.tsv` | Una fila por HSP biológico, con anotación, locus y marco |
| `tables/protein_summary_seg_{yes,no}.tsv` | Tabla consolidada por proteína |
| `tables/seg_comparison.tsv` | Comparación SEG sí/no por proteína |
| `tables/controls_shuffled_summary.tsv`, `hsp_controls_shuffled.tsv` | Resultados de los controles |
| `tables/group_summary.tsv` | Recuentos descriptivos por grupo y clase de longitud |
| `tables/annotation_crosscheck.tsv` | Verificación GBFF frente a GFF |
| `scripts/01_select_pilot.py`, `02_run_tblastn.sh`, `03_analyze.py` | Procedimiento completo |
| `reports/pilot_protocol.md`, `commands_and_versions.log`, `pilot_report.md` | Protocolo, registro de ejecución e informe |
