# Consistencia estequiométrica de los modelos gapseq

- **Fecha de ejecución:** 2026-12-02 (UTC); ver `reports/run_log.txt`.
- **Solicitado por el usuario:** aplicar a los modelos gapseq la parte del análisis
  hecho para iJA1121 que indica (1) si hay reacciones que rompen la matriz
  estequiométrica y (2) qué tipo de fallo estequiométrico tienen las reacciones
  desbalanceadas. **Sin clasificar causas** (no se aplica el criterio de clasificación
  del 2026-11-13, ni agrupación en bloques, ni contraste con bases de datos).
- **Archivos de entrada:** no se modificaron.

## Entradas

| Modelo | SBML | SHA-256 | Informe MEMOTE |
|---|---|---|---|
| NBRC 15308 | `models/gapseq/NBRC_15308_gapseq.xml` (idéntico a `results/gapseq/NBRC_15308/genomic.xml`) | `200a34b1…94536c9` | `results/memote/reporte_NBRC_15308_gapseq.html` |
| DSM 319 | `models/gapseq/DSM_319_gapseq.xml` (idéntico a `results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic.xml`) | `c2116f24…6fbb89` | `results/memote/reporte_DSM_319_gapseq.html` |

Los `*-draft.xml` no se analizaron porque no tienen informe MEMOTE.

## Método

Entorno `/Volumes/TDG_SSD/conda_envs/memote` (Python 3.10.22, cobra 0.32.1,
memote 0.17.0, optlang 1.9.1, solver GLPK). El script llama a las mismas funciones
que usan las pruebas de MEMOTE:

1. `consistency.check_stoichiometric_consistency`: LP de Gevorgyan et al. (2008);
   busca una masa ≥ 1 por metabolito que se conserve en todas las reacciones
   internas (todas menos frontera y biomasa). No usa fórmulas, cargas ni
   direccionalidad.
2. `consistency.find_unconserved_metabolites`.
3. `find_mass_unbalanced_reactions` y `find_charge_unbalanced_reactions` sobre las
   reacciones internas.
4. Para cada reacción desbalanceada: diferencia elemental (productos − sustratos,
   según los coeficientes del SBML), diferencia de carga, si el desbalance es solo
   de H, metabolitos sin fórmula o sin carga, y símbolos que no son elementos.
5. Recuento de fórmulas con símbolos no elementales (distintos de R y X).

Reproducir (desde la raíz del repositorio):

```
/Volumes/TDG_SSD/conda_envs/memote/bin/python \
    results/gapseq_stoichiometric_consistency/code/analyze_consistency.py
```

## Resultados

**[O] Reproducción.** En ambos modelos, la consistencia estequiométrica, los
metabolitos no conservados (0) y las listas de reacciones con desbalance de masa y
de carga coinciden exactamente con los informes MEMOTE.

### 1. ¿Hay reacciones que rompen la matriz?

**[O] No.** El LP es factible en los dos modelos (2605 reacciones internas en
NBRC 15308; 2575 en DSM 319). MEMOTE informa 0 metabolitos no conservados y 0
conjuntos mínimos inconsistentes. Como el conjunto completo de reacciones internas
es consistente, cualquier subconjunto también lo es: no existe ninguna reacción, ni
combinación de reacciones, que rompa la matriz. Por eso no aplican aquí los
experimentos de eliminación ni la búsqueda de reacciones críticas hechos con iJA1121.

### 2. Tipo de fallo de las reacciones desbalanceadas

Las mismas cuatro reacciones, con ecuación, fórmulas, cargas y límites idénticos,
aparecen en ambos modelos (solo cambia el gen de la GPR). Δ = productos − sustratos
tal como están escritos en el SBML.

| Reacción | Ecuación (nombres) | Límites | Masa | Carga | Δ elemental | Δ carga | Tipo de fallo observado |
|---|---|---|---|---|---|---|---|
| `rxn11975_c0` | H2O + Formate + Estradiol + Oxidized flavoprotein ⇐ O2 + Reduced flavoprotein + 19-Oxotestosterone | [−1000, 0] | Falla | Falla | H = +1 | +1 | **Falta un protón.** El lado derecho tiene un H⁺ más que el izquierdo. En el sentido en que la reacción puede llevar flujo (derecha → izquierda), los productos tienen un H⁺ de menos. |
| `rxn12029_c0` | 2 O2 + 2 Reduced flavoprotein + Irinotecan → 2 H2O + 2 Oxidized flavoprotein + NPC + Glutaral | [0, 1000] | Falla | Falla | H = +1 | +1 | **Falta un protón** del lado de los sustratos. NPC (`cpd16357_c0`, C28H31N4O6, carga +1) es el único metabolito con carga. |
| `rxn06596_c0` | O2 + Carboxylic acid + Reduced flavoprotein → H2O + Oxidized flavoprotein + alpha-Hydroxy fatty acid | [0, 1000] | Falla | Cierra | C = +2; H = +4 | 0 | **Desbalance de C y H (C2H4), no de protones.** Participan metabolitos genéricos con R: Carboxylic acid `CO2R` (−1) y alpha-Hydroxy fatty acid `C3H4O3R` (−1). R está balanceado (1 = 1), pero el esqueleto explícito difiere en C2H4. |
| `rxn06302_c0` | D-Alanine + Crosslinked peptideglycan ⇌ Murein | [−1000, 1000] | Falla | Cierra | A = −1; C = +29; H = +41; N = +4; O = +16; R = +2 | 0 | **Fórmula ausente disfrazada.** `cpd12795_c0` (Crosslinked peptideglycan) tiene la fórmula literal `NA`, que cobra lee como N = 1 y un elemento «A» = 1. El desbalance refleja esa fórmula marcador frente a Murein (`C32H48N6O18R2`). |

Desbalances de carga: solo `rxn11975_c0` y `rxn12029_c0`. En ambas, ΔH = Δcarga =
+1, que es la firma de un H⁺ ausente; ningún otro elemento está desbalanceado.

### 3. Fórmulas marcador en el modelo

**[O]** MEMOTE informa 0 metabolitos sin fórmula, pero cuatro metabolitos tienen
fórmulas con símbolos que no son elementos químicos (iguales en ambos modelos):

| Metabolito | Fórmula | Reacciones | Efecto en las pruebas de balance |
|---|---|---|---|
| `cpd12795_c0` Crosslinked peptideglycan | `NA` | `rxn06302_c0` | Causa el desbalance de masa de esa reacción |
| `cpd11416_c0` Biomass | `NA` | `bio1`, `EX_cpd11416_c0` | Ninguno: ambas reacciones quedan fuera de las internas |
| `cpd11632_c0` / `cpd11632_e0` hn | `Z` | `rxn31154_c0`, `EX_cpd11632_e0` | Ninguno: el transporte pone `Z` en ambos lados |

Además, 270 metabolitos de cada modelo tienen R o X en la fórmula.

### 4. Comparación con las reacciones desbalanceadas de iJA1121

Añadido el 2026-12-01 (hora local). Script `code/compare_with_ija1121.py`; salida en
`tables/ija1121_comparison.tsv` y `reports/ija1121_comparison_log.txt`.

**Pregunta:** ¿alguna reacción desbalanceada de gapseq DSM 319 aparece entre las 399
reacciones desbalanceadas de iJA1121 (245 de masa ∪ 266 de carga, según su informe
MEMOTE)?

**Método.** Las reacciones de iJA1121 solo anotan el número EC (claves `ec-code` y
`pubmed`), por lo que no se pueden comparar por ModelSEED ni por KEGG reaction. Una
reacción de iJA1121 es candidata si comparte el EC o un compuesto KEGG no general
(se excluyen agua, OH⁻, O2, H⁺, CO2 y la flavoproteína reducida u oxidada). Es
equivalente si cada metabolito no general de cada lado tiene un identificador KEGG
presente en la otra reacción.

**[O] Resultado: una sola equivalencia.** `rxn06596_c0` ≡ `bm01180`: EC 1.14.14.1,
C00162 + C03024 + O2 → C05102 + C03161 + H2O.

| | gapseq DSM 319 (`rxn06596_c0`) | iJA1121 (`bm01180`) |
|---|---|---|
| Masa / carga | Falla / cierra | Falla / cierra |
| Δ | C +2, H +4 | C +1, H +2, P +1 |
| Ácido graso → α-hidroxiácido | `CO2R` (−1) → `C3H4O3R` (−1) | `CHO2R` (0) → `C2H3O3R` (0) |
| Flavoproteína oxidada | `R` | `PR` (aporta P +1; también causa el desbalance de `bm01178` y `bm01179`) |
| Límites | [0, 1000] | [−1000, 1000] |

Las otras tres reacciones no tienen equivalente:

- `rxn11975_c0` y `rxn12029_c0`: iJA1121 no contiene sus compuestos específicos
  (C00951, C05295, C16641, C16543 y C12518). Sus candidatas solo comparten el EC
  1.14.14.1 o el formato.
- `rxn06302_c0`: sus candidatas solo comparten el EC 2.6.1.21 (`bm00154` y `bm00191`,
  transaminasas balanceadas) o la D-alanina. Como contexto, el registro lista las
  reacciones de peptidoglicano de iJA1121 (`bm01565`–`bm01567` y `bm01570`, por un
  H; `bm01569`, con coeficientes fraccionarios); ninguna es la misma reacción.

**Limitación.** El emparejamiento depende de las anotaciones EC y KEGG. Una reacción
equivalente con otros identificadores o sin anotación podría no detectarse.

## Alcance y limitaciones

- La consistencia estequiométrica no usa fórmulas; estos desbalances no la afectan.
- «Desbalance» significa que las fórmulas del SBML no cierran. Una fórmula
  inexacta y una ecuación incorrecta producen el mismo síntoma; no se determinó
  cuál de las dos ocurre en cada caso.
- En `rxn06596_c0` y `rxn06302_c0` participan metabolitos genéricos (R) o fórmulas
  marcador. El balance elemental no puede decidir si la reacción es correcta.
- No se investigó el origen de los desbalances (base de datos ModelSEED, plantilla de
  gapseq u otro) ni se compararon con KEGG, MetaCyc u otras bases. Fuera del alcance pedido.

## Archivos

- `code/analyze_consistency.py`: script del análisis.
- `tables/unbalanced_reactions.tsv`: una fila por modelo y reacción desbalanceada,
  con Δ elemental, Δ carga, indicador «solo H», ecuaciones, fórmulas y cargas.
- `reports/run_log.txt`: salida completa de la ejecución, con versiones y hashes.
- `code/compare_with_ija1121.py`: comparación con las reacciones desbalanceadas de iJA1121.
- `tables/ija1121_comparison.tsv`: una fila por par de reacciones candidato gapseq–iJA1121,
  con EC y KEGG compartidos, la indicación de equivalencia y los Δ de ambas reacciones.
- `reports/ija1121_comparison_log.txt`: salida completa de la comparación.
- `reports/git_status_before.txt` y `reports/git_status_after.txt`.
