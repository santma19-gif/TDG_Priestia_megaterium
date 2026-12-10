# Asociación con rutas KEGG de las proteínas sin correspondencia detectable

- **Fecha:** 2026-11-25
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable` (NBRC 15308: 455 cromosómicas y 278 plasmídicas; DSM 319: 362).
- **Script:** `scripts/kegg_association.py`. Las instrucciones están en `../README.md`.
- **Fuentes, todas locales y ya existentes:**
  - anotación NCBI de la Parte 1 (`annotation_recovery/`);
  - eggNOG-mapper 2.1.13 (KO, rutas, módulos y reacciones);
  - jerarquía de rutas KEGG `eggnog/kegg_br08901.json`;
  - orden de las CDS en los GFF;
  - categoría funcional de la Parte 2, solo como contexto.
- **Sin consultas externas** y sin anotaciones nuevas. Ningún archivo de entrada se modificó (md5 en `input_md5.tsv`).

Marcas: **[O]** observado · **[I]** interpretación · **[L]** limitación.

---

## 1. Criterios

Son los acordados con el usuario el 2026-11-25.

1. **Hipotéticas.** Las proteínas cuyo producto NCBI es «hypothetical protein» o «conserved hypothetical protein» se interpretan como hipotéticas y **no se asocian a ninguna ruta**.
   - Si eggNOG les asigna un KO, se conserva en las columnas como dato informativo: son 31 (17 de NBRC y 14 de DSM).
2. **Asociación con una ruta.** Se toman los mapas `map…` que eggNOG asigna a cada proteína a partir de su KO, y se clasifican con br08901:
   - **ruta metabólica:** nivel A = Metabolism, excluidos los mapas globales;
   - **ruta no metabólica:** transportadores ABC, sistemas de dos componentes, quorum sensing, quimiotaxis…;
   - **mapa global:** «Metabolic pathways», «Biosynthesis of secondary metabolites»… `map01130` no figura en la versión local de br08901 y se trata como mapa global.
3. **Estado por proteína** (`estado_asociacion_KEGG`), por orden de prioridad:
   - `hipotetica_no_asociada`;
   - `ruta_metabolica`;
   - `solo_ruta_no_metabolica`;
   - `solo_mapa_global`;
   - `KO_sin_ruta`;
   - `sin_KO`.
4. **¿Está el KO en la otra cepa?** Para cada proteína se registra si sus KO aparecen en **cualquier** proteína del proteoma completo de la otra cepa anotado por eggNOG (`KO_en_proteoma_otra_cepa`). Coincide con el cálculo del 2026-11-07.
5. **Locus (información complementaria).** Un bloque es un conjunto de candidatas contiguas en el orden de las CDS de su replicón (`bloque_candidatas_contiguas`). Los resúmenes cuentan proteínas y bloques.

## 2. Resultados por cepa [O]

`tables/association_status_summary.tsv`

| Estado | NBRC cromosoma (455) | NBRC plásmidos (278) | DSM 319 (362) |
|---|---:|---:|---:|
| Asociada a ruta metabólica | 24 (5,3 %) | 12 (4,3 %) | 21 (5,8 %) |
| Solo ruta no metabólica | 8 (1,8 %) | 7 (2,5 %) | 9 (2,5 %) |
| KO sin ruta | 41 (9,0 %) | 35 (12,6 %) | 35 (9,7 %) |
| Sin KO | 165 (36,3 %) | 116 (41,7 %) | 47 (13,0 %) |
| Hipotética (no asociada) | 217 (47,7 %) | 108 (38,8 %) | 250 (69,1 %) |

- **Ruta metabólica cuyo KO no está en el proteoma de la otra cepa:** NBRC cromosoma 17, plásmidos 6, DSM 9. En las demás (7, 6 y 12), la misma función (KO) existe en la otra cepa en otro gen.
- **Clase de presencia-ausencia de las 57 con ruta metabólica:**
  - clase 2: 16 del cromosoma de NBRC y 18 de DSM;
  - clase 0: las 12 plasmídicas;
  - clases 1, 3 o 4: 8 de NBRC y 3 de DSM.

**Por subsistema metabólico** (nivel B; proteínas / bloques; una proteína puede estar en varios). Fuente: `tables/metabolism_levelB_summary.tsv`.

| Nivel B | NBRC cromosoma | NBRC plásmidos | DSM 319 |
|---|---|---|---|
| Carbohydrate metabolism | 14 / 9 | 2 / 2 | 10 / 9 |
| Amino acid metabolism | 5 / 5 | 8 / 7 | 2 / 2 |
| Glycan biosynthesis and metabolism | 6 / 3 | 0 | 1 / 1 |
| Nucleotide metabolism | 3 / 2 | 2 / 2 | 1 / 1 |
| Energy metabolism | 2 / 2 | 1 / 1 | 5 / 4 |
| Metabolism of other amino acids | 1 / 1 | 1 / 1 | 4 / 3 |
| Metabolism of cofactors and vitamins | 1 / 1 | 2 / 2 | 2 / 2 |
| Lipid metabolism | 2 / 2 | 0 | 1 / 1 |
| Xenobiotics biodegradation | 2 / 2 | 1 / 1 | 2 / 2 |
| Other secondary metabolites / terpenoids | 1 / 1 | 1 / 1 | 1 / 1 |

**Bloques con más de una proteína asociada** (`tables/blocks_with_metabolic_pathways.tsv`):

- **NBRC cromosoma:**
  - EQG57_16905–16925: PTS de galactitol, 4 proteínas en «Galactose metabolism»;
  - EQG57_05750–05825: azúcares-nucleótido y superficie, 5 proteínas en «Fructose and mannose» y «Amino sugar and nucleotide sugar metabolism»;
  - EQG57_23145–23150: ribonucleótido reductasa, purinas y pirimidinas.
- **DSM 319:**
  - BMD_3229–3231: fosfonatos;
  - BMD_3505–3507: enzimas PEP/piruvato;
  - BMD_3657–3664: bloque de etanolamina, 2 proteínas con KO asociado a rutas.

  Los genes del cluster de inositol (BMD_3460–3469) aparecen como bloques separados porque hay genes no candidatos entre ellos.
- **Plásmidos de NBRC:** cada asociación está en un bloque distinto. La única excepción es EQG57_29055–29065, con 2 proteínas en el mismo bloque.

## 3. Cómo leer estos resultados [I] [L]

- **Cobertura baja.** Solo el 5–6 % de cada grupo se asocia a una ruta metabólica. El resto es hipotético, no tiene KO o tiene un KO sin ruta. Es coherente con la naturaleza del conjunto: proteínas sin correspondencia, a menudo cortas, accesorias o de elementos móviles.
- **Diferencia en «sin KO».** La diferencia en «sin KO» (NBRC 36 %, DSM 13 %) **no es biológica**: refleja que en DSM la mayoría de las proteínas sin KO ya están clasificadas como hipotéticas, por su anotación más antigua.
- **Una proteína no hace una ruta.** Un KO aislado no indica que la ruta esté presente o completa. No se evaluó la completitud de rutas ni de módulos.
- **Un KO aparece en muchos mapas.** Ejemplos:
  - catalasa → «Tryptophan metabolism» y «Glyoxylate…»;
  - fosfotransacetilasa del bloque de etanolamina → «Taurine…», «Pyruvate…» y otros.

  Una asociación indica a qué mapas pertenece el KO, no en qué ruta participa la proteína en la célula.
- **Los KO proceden de eggNOG.** Son predicciones por ortología, no validaciones. La auditoría de la Parte 2 señaló casos en los que eggNOG es más específico que NCBI, por ejemplo EQG57_19890: «histidine phosphatase family» frente a «phosphoglycerate mutase».
- **Proteínas sin función en la Parte 2 con ruta asignada.** Dos de las asociadas proceden de textos NCBI sin función:
  - EQG57_05815, «cupin domain-containing protein»;
  - EQG57_12945, «PRK06696 family protein».

  La ruta la aporta el KO de eggNOG. Se conservan, porque no son «hipotéticas» según el criterio acordado, pero conviene leerlas con cautela.
- **KO presente en la otra cepa.** Que el KO esté en el proteoma de la otra cepa indica que esa función anotada existe allí en otro gen. Que no esté no demuestra ausencia: la otra cepa puede tener proteínas sin anotar o con otro KO.
- **Plásmidos de NBRC.** No son comparables con DSM 319, cuyo ensamblaje no tiene plásmidos.
- **Nombres no disponibles.** Los de los módulos y los KO no están en el repositorio (`module_summary.tsv` solo da los identificadores M…).

## 4. Archivos

| Archivo | Contenido |
|---|---|
| `tables/protein_kegg_association.tsv` | Una fila por proteína (1095). Incluye identificadores, locus y bloque, clase de presencia-ausencia, anotación NCBI, campos eggNOG, KO, rutas metabólicas, no metabólicas y globales con nombre, módulos, reacciones, KO en la otra cepa, estado de asociación y categoría de la Parte 2 |
| `tables/association_status_summary.tsv` | Estados por grupo, con recuento y % |
| `tables/metabolic_pathway_summary.tsv` | Por ruta metabólica: proteínas, bloques, KO ausentes en la otra cepa y lista de *locus tags* por grupo |
| `tables/nonmetabolic_pathway_summary.tsv` | Lo mismo para las rutas no metabólicas |
| `tables/metabolism_levelB_summary.tsv` | Por subsistema metabólico (nivel B) |
| `tables/module_summary.tsv` | Módulos KEGG (solo identificadores) |
| `tables/blocks_with_metabolic_pathways.tsv` | Bloques de candidatas con alguna ruta metabólica |
| `tables/consistency_checks.tsv` | 15 controles, todos OK |
| `reports/input_md5.tsv`, `commands_and_versions.log`, `git_status_*.txt` | Reproducibilidad |
