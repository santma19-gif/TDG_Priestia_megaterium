# Procedimientos para identificar proteínas compartidas entre NBRC 15308 y DSM 319 (MMseqs2 + RBH)

**Fecha de elaboración:** 2026-11-05
**Tipo de documento:** nota aclaratoria de metodología y registro de decisión
**Base:** auditoría de solo lectura de la comparación de proteomas (2026-11-05). No se volvió a ejecutar MMseqs2 ni ningún script de análisis.

**Convención de evidencia**

- **[V]** Verificado en scripts, historial de comandos o archivos de resultados.
- **[R]** Reconstruido durante la auditoría (cálculo en memoria sobre los TSV existentes, sin generar archivos).
- **[I]** Inferencia no comprobada directamente.

---

## A. Contexto de la comparación

### Mejor hit y mejor hit recíproco (RBH)

- **Mejor hit:** para cada proteína consultada (*query*), el alineamiento con la mejor puntuación entre todos sus hits en el otro proteoma.
- **Mejor hit recíproco (RBH):** un par de proteínas (a, b) en el que b es el mejor hit de a, y a es el mejor hit de b en la búsqueda inversa.

Los RBH se usan como candidatos a ortólogos. No demuestran por sí solos ortología ni equivalencia funcional.

### Proteomas de entrada [V]

| Cepa | Archivo | Proteínas |
|---|---|---:|
| NBRC 15308 (GCA_006094495.1) | `data/genomes/NBRC_15308/protein.faa` | 5.596 |
| DSM 319 (GCA_000025805.1) | `data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa` | 5.100 |

### Búsquedas bidireccionales [V]

Los comandos están registrados en el historial de la shell del usuario. Se ejecutaron con MMseqs2 18.8cc5c, con `OUT="results/genome_comparison/mmseqs"`:

```bash
mmseqs createdb "$NBRC" "$OUT/NBRC_15308_db"
mmseqs createdb "$DSM"  "$OUT/DSM_319_db"

mmseqs search "$OUT/NBRC_15308_db" "$OUT/DSM_319_db" "$OUT/NBRC_vs_DSM" "$OUT/tmp_NBRC_vs_DSM" -s 7.5 -e 1e-5
mmseqs search "$OUT/DSM_319_db" "$OUT/NBRC_15308_db" "$OUT/DSM_vs_NBRC" "$OUT/tmp_DSM_vs_NBRC" -s 7.5 -e 1e-5

mmseqs convertalis <queryDB> <targetDB> <resultDB> <salida>.tsv \
  --format-output "query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits"
```

| Dirección | Archivo | Filas | Queries con ≥ 1 hit |
|---|---|---:|---:|
| NBRC → DSM | `results/genome_comparison/mmseqs/NBRC_vs_DSM.tsv` | 29.006 | 5.045 |
| DSM → NBRC | `results/genome_comparison/mmseqs/DSM_vs_NBRC.tsv` | 28.977 | 4.836 |

Parámetros de la búsqueda:

- Sensibilidad `-s 7.5` y E-value ≤ 10⁻⁵. El E-value máximo observado en los TSV es 9,98 × 10⁻⁶ [V].
- No se fijaron umbrales de identidad ni de cobertura en la búsqueda [V].
- Los demás parámetros quedaron con sus valores por defecto [I].

### Métricas y umbrales

Las métricas se calculan en `scripts/genome_comparison/analyze_rbh.py` [V]:

- **Identidad:** `pident` reportado por MMseqs2 (0–100 %, un decimal).
- **Cobertura de consulta:** `(qend − qstart + 1) / longitud de la query × 100`.
- **Cobertura del objetivo:** `(tend − tstart + 1) / longitud del target × 100`.
- Las longitudes provienen de los archivos `protein.faa`.

Umbrales aplicados en el TDG [V]:

- Identidad ≥ 30 %.
- Cobertura de consulta ≥ 80 %.
- Cobertura del objetivo ≥ 80 %.

La cobertura se mide por el intervalo entre el inicio y el fin del alineamiento. Los residuos que quedan frente a gaps internos cuentan como cubiertos. En los 4.595 alineamientos RBH en la dirección NBRC → DSM, 103 contienen columnas con gap; la mediana es de 2 columnas [R].

---

## B. Procedimiento A: filtrado posterior a la identificación de RBH

Implementación: `scripts/genome_comparison/analyze_rbh.py` [V].

1. Para cada query se elige el mejor hit entre **todos** sus alineamientos con E ≤ 10⁻⁵. Los criterios de orden son:
   - mayor bit score;
   - menor E-value;
   - mayor identidad;
   - mayor longitud alineada.
2. Se cruzan los mejores hits de ambas direcciones (*inner join* uno a uno). Resultado: **4.595 pares RBH** (`RBH.tsv`).
3. Los umbrales se aplican **después**, sobre `RBH.tsv`. `RBH.tsv` conserva las métricas de las dos direcciones (`*_forward` y `*_reverse`).

Hay dos variantes, según qué métricas se evalúan:

| Variante | Condición sobre `RBH.tsv` | Pares |
|---|---|---:|
| **A-forward** | `pident_forward ≥ 30` y `NBRC_coverage_forward_pct ≥ 80` y `DSM_coverage_forward_pct ≥ 80` | 4.500 [V] |
| **A-ambas** | Condición de A-forward **y** `pident_reverse ≥ 30` y `DSM_coverage_reverse_pct ≥ 80` y `NBRC_coverage_reverse_pct ≥ 80` | 4.498 [V] |

La variante A-forward es la que implementan los scripts posteriores. La variante A-ambas aparece únicamente en la hoja `3_Umbrales` de `results/genome_comparison/resumen_comparacion_genomas.xlsx`, generada por `build_summary_excel.py` [V].

---

## C. Procedimiento B: filtrado previo a la identificación de RBH

1. Se descartan los alineamientos que no cumplen identidad ≥ 30 %, cobertura de consulta ≥ 80 % y cobertura del objetivo ≥ 80 %. El filtro se aplica en cada dirección por separado.
2. Entre los alineamientos restantes se elige el mejor hit de cada query, con los mismos criterios de orden que en A.
3. Se identifican los RBH. Resultado: **4.500 pares**.

**Origen y estado del procedimiento B:**

- Está descrito en la nota del vault *Comparación Cepa DSM319 y NBRC 15308 = ATCC 14581*, sección "Comparación entre RBH originales y RBH con filtrado previo".
- **No se encontró en el repositorio ningún script que lo implemente.**
- Durante la auditoría se reconstruyó en memoria a partir de los TSV existentes, y reprodujo las cifras de esa nota [R].
- B **no** es un procedimiento oficial del TDG.

Con el filtrado previo, si el mejor hit original de una proteína no cumple los umbrales, puede pasar a ocupar su lugar otro candidato que sí los cumple. Por eso B no es un subconjunto de A.

---

## D. Comparación de resultados

| Conjunto | Descripción | Número de pares |
|---|---|---:|
| A sin filtrar | RBH antes de aplicar umbrales | 4.595 [V] |
| A-forward | RBH filtrados con métricas NBRC → DSM | 4.500 [V] |
| A-ambas | RBH que cumplen los umbrales en ambas direcciones | 4.498 [V] |
| B | Filtrado previo a la selección de mejores hits | 4.500 [R] |

Relaciones entre conjuntos [R]:

- **A-forward y B tienen el mismo tamaño (4.500), pero no contienen los mismos pares.**
  - Cada uno tiene 2 pares que no están en el otro.
  - Comparten 4.498.
- **A-ambas ⊂ A-forward.** Comparten 4.498 pares. Exigir los umbrales también en la dirección inversa no añade pares y solo elimina 2.
- **A-ambas coincide exactamente con la intersección A ∩ B** (4.498 pares).
- De los 4.595 RBH originales, 97 no aparecen en B, y B contiene 2 pares que no son RBH en A.

### Pares de A-forward que no están en A-ambas

En los dos casos los umbrales se cumplen en la dirección NBRC → DSM y fallan en la dirección inversa [V, datos de `RBH.tsv` y de los TSV de MMseqs2]:

| Métrica | QCY26539.1 – ADF38555.1 | QCY28590.1 – ADF38600.1 |
|---|---|---|
| Locus / producto | EQG57_18915 / BMD_1699; MFS transporter | EQG57_29100 / BMD_1746; hypothetical protein |
| Identidad NBRC→DSM / DSM→NBRC | 31,0 % / **29,4 %** | 76,5 % / 80,9 % |
| Cobertura NBRC (fwd / rev) | 93,42 % / 95,70 % | 80,00 % / **76,00 %** |
| Cobertura DSM (fwd / rev) | 91,18 % / 93,14 % | 100,00 % / 95,00 % |
| Longitud alineada (fwd / rev) | 372 / 380 | 60 / 57 |
| E-value (fwd / rev) | 6,61e-49 / 2,98e-45 | 1,07e-25 / 2,17e-26 |
| Bit score (fwd / rev) | 178 / 168 | 96 / 97 |
| Criterio incumplido | identidad en la dirección inversa | cobertura de NBRC en la dirección inversa |

### Pares de B que no están en A

Pares: QCY24733.1 – ADF41354.1 y QCY26675.1 – ADF38656.1.

- Su pertenencia a B y su ausencia de A se verificaron [R].
- Sus métricas detalladas y su explicación se documentan en la nota del vault citada en la sección C. Esos valores no se volvieron a comprobar en esta auditoría.
- En ambos casos, el mejor hit original de una de las proteínas tenía alta identidad pero cobertura < 80 %. Al excluirlo, otro candidato pasó a ser el mejor hit recíproco.

---

## E. Selección metodológica final

**Decisión registrada el 2026-11-05 por el autor del TDG**, tras revisar la auditoría de los procedimientos A y B:

1. **A-forward es el procedimiento principal.**
2. **Los 4.500 pares de A-forward son el conjunto de referencia** de proteínas compartidas para los análisis posteriores.
3. **A-ambas (4.498 pares)** se documenta como criterio alternativo más estricto y como análisis de sensibilidad.
4. **B (4.500 pares)** se conserva solo como procedimiento exploratorio. Sirve para ilustrar la diferencia entre filtrar antes o después de identificar los RBH. No es equivalente a A-forward ni se usa como resultado oficial.

### Justificación

- **Secuencia metodológica.** A identifica primero las relaciones recíprocas sin imponer umbrales y después evalúa su calidad. Así, el criterio RBH no depende de los umbrales elegidos y estos actúan solo como filtro de confianza.
- **Coherencia con los análisis ya realizados.** Todos los resultados posteriores existentes se generaron con A-forward (ver la sección siguiente).
- **Diferencia cuantitativa mínima.** A-ambas difiere de A-forward en 2 de 4.500 pares (0,04 %).

**Precaución.** Que la diferencia numérica sea pequeña no implica que carezca de consecuencias biológicas. Los dos pares involucrados (un transportador MFS y una proteína hipotética) no se han evaluado específicamente. No debe afirmarse que su inclusión o exclusión es irrelevante hasta hacerlo.

### Relación con registros anteriores

La nota del vault *Comparación Cepa DSM319 y NBRC 15308 = ATCC 14581* contiene una "Decisión metodológica" anterior:

- 4.595 RBH como conjunto principal de coincidencias recíprocas;
- 4.498 como subconjunto de alta confianza.

La presente nota no modifica ese registro. Lo complementa precisando cuál de los conjuntos filtrados se utiliza como referencia en los análisis posteriores (A-forward, 4.500). En esa misma nota y en la Wiki, la expresión "4.500 pares… cobertura ≥ 80 % en ambas proteínas" se refiere a A-forward: "ambas proteínas" no equivale a "ambas direcciones".

---

## Trazabilidad

### Archivos que sustentan el procedimiento A [V]

| Elemento | Ruta |
|---|---|
| Búsquedas MMseqs2 (TSV) | `results/genome_comparison/mmseqs/NBRC_vs_DSM.tsv`, `DSM_vs_NBRC.tsv` |
| Selección de mejores hits y RBH | `scripts/genome_comparison/analyze_rbh.py` |
| Mejores hits | `results/genome_comparison/mmseqs/NBRC_best_hits.tsv` (5.045), `DSM_best_hits.tsv` (4.836) |
| RBH con métricas de ambas direcciones | `results/genome_comparison/mmseqs/RBH.tsv` (4.595) |

### Resultados posteriores que utilizan los 4.500 pares de A-forward [V]

Scripts que aplican el filtro A-forward directamente sobre `RBH.tsv`:

| Script | Uso / salida |
|---|---|
| `scripts/genome_comparison/classify_genes.py` | `results/genome_comparison/mmseqs/gene_categories.tsv` (4.500 "compartido" por cepa) |
| `scripts/genome_comparison/count_shared.py` | Conteo de compartidos por replicón (solo salida en consola) |
| `scripts/genome_comparison/synteny.py` | `results/genome_comparison/synteny/sintenia.png/.svg` |
| `scripts/genome_comparison/synteny_genes_dotplot.py` | `pares_ortologos_posicion.tsv` (4.500 pares), `pares_hebra_opuesta.tsv`, `sintenia_genes_dotplot.png/.svg` |

Scripts que dependen indirectamente de A-forward, a través de `gene_categories.tsv` → `gene_categories_v2.tsv`:

- `reclassify_partial.py` → `gene_categories_v2.tsv`
- `find_blocks.py` → `gene_blocks.tsv`
- `extract_unique.py` → `results/genome_comparison/unique_genes/unique_genes.tsv`
- `unique_metabolism.py`
- `synteny_v2.py`, `synteny_v3.py`, `synteny_v4.py`
- `scripts/circular_nbrc.py`
- `build_summary_excel.py` → `resumen_comparacion_genomas.xlsx`. Las hojas `2_Embudo_RBH` y `4_Categorias` usan A-forward. La hoja `3_Umbrales` presenta A-forward y A-ambas.

### Datos no verificados o inferidos

- **Parámetros por defecto de MMseqs2** (`--seq-id-mode`, `--max-seqs`, modo de alineamiento) [I]. Solo `-s 7.5` y `-e 1e-5` están registrados explícitamente.
- **Definición de `pident`:** se asume identidades / longitud del alineamiento, que es el valor por defecto de MMseqs2 [I].
- **Correspondencia entre comandos y archivos:** se deduce de que coinciden rutas, columnas, número de filas y fechas. El historial de la shell no registra marcas de tiempo legibles para cada comando [I].
- **Métricas de los pares exclusivos de B:** tomadas de la nota del vault; no se recomprobaron [I].
- **Efecto de adoptar A-ambas en análisis posteriores.** Si se adoptara A-ambas, los cuatro genes de los dos pares pasarían probablemente a la categoría "similar_sin_RBH" [I]. El efecto sobre `gene_blocks.tsv` no puede determinarse sin volver a ejecutar el análisis.
- **Empates totales.** En tres queries de DSM que forman RBH (ADF39632.1, ADF39640.1, ADF37973.1), el empate en bit score, E-value, identidad y longitud alineada es total. El par elegido depende del orden del archivo [V]. Esto no afecta la diferencia entre A-forward y A-ambas.

## Fuentes internas

- Auditoría de solo lectura de la comparación de proteomas (conversación con Claude Code, 2026-11-05).
- `scripts/genome_comparison/analyze_rbh.py`, `classify_genes.py`, `count_shared.py`, `synteny*.py`, `synteny_genes_dotplot.py`, `reclassify_partial.py`, `build_summary_excel.py`, `scripts/circular_nbrc.py`.
- `results/genome_comparison/mmseqs/` (TSV de búsqueda, mejores hits, `RBH.tsv`, `gene_categories*.tsv`) y `results/genome_comparison/synteny/pares_ortologos_posicion.tsv`.
- Historial de la shell del usuario (`~/.zsh_history`), comandos `mmseqs createdb`, `search` y `convertalis`.
- Vault Obsidian: `Identificación de Cepa/Comparación Cepa DSM319 y NBRC 15308 = ATCC 14581.md` e `Identificación de Cepa/Sintenia y clasificación de genes, _P. megaterium_ DSM 319 vs NBRC 15308.md`.
