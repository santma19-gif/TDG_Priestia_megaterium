# Comparación funcional descriptiva: NBRC 15308 y DSM 319

- **Fecha:** 2026-11-24
- **Base:** `tables/protein_functional_categories.tsv`. La metodología está en `classification_methodology.md`.
- **Naturaleza:** descriptiva.
  - Los recuentos describen **anotaciones**, no capacidades metabólicas.
  - **No hay prueba estadística**: «más» o «menos» se refiere a recuentos y porcentajes, no a sobrerrepresentación.

Marcas: **[O]** observado en las tablas · **[I]** interpretación prudente · **[L]** limitación.

---

## 1. Cómo leer la comparación

- **Tres grupos, no dos.** Se separan el cromosoma de NBRC (455), los plásmidos de NBRC (278) y DSM 319 (362, solo cromosoma).
  - Los plásmidos de NBRC son todos de clase 0: el ensamblaje de DSM 319 no tiene plásmidos.
  - La comparación más equilibrada es **cromosoma de NBRC frente a DSM**. El total de NBRC está en `category_summary.tsv`.
- **Tamaños distintos.** Los porcentajes se calculan sobre el total de cada grupo. Las figuras muestran porcentajes con el recuento junto a cada barra.
- **Cantidad, porcentaje y disponibilidad son medidas distintas.**
  - Cantidad: `*_n_principal`.
  - Porcentaje: `*_pct_principal`.
  - Disponibilidad de anotación: `assignment_summary.tsv` (`disp_*`, `especificidad_*`).
- **Asimetría de anotación.**
  - NBRC está anotada con PGAP (con `inference`).
  - En DSM no consta la canalización.
  - El 69 % de los productos NCBI de DSM son «hypothetical protein» o «conserved hypothetical protein», frente al 44 % en NBRC.
  - eggNOG tiene fila para el 68 % de las proteínas de DSM y el 82 % de las de NBRC.

  Las diferencias pueden reflejar tanto la anotación como la biología.
- **Presencia-ausencia.** Ninguna categoría implica ausencia en la otra cepa. Las clases 1 y 3 tienen señal genómica en la otra cepa (`category_by_pa_class.tsv`).

## 2. Resultados por categoría [O]

Categoría principal; recuento y porcentaje del grupo.

| Categoría | NBRC cromosoma (455) | NBRC plásmidos (278) | DSM 319 (362) |
|---|---:|---:|---:|
| Transporte de carbohidratos (TR_CARB) | 7 (1,5 %) | 0 | 0 |
| Transporte de otros nutrientes, iones y metabolitos (TR_SOLUT) | 7 (1,5 %) | 2 (0,7 %) | 12 (3,3 %) |
| Transporte sin sustrato especificado y secreción (TR_GEN) | 13 (2,9 %) | 5 (1,8 %) | 10 (2,8 %) |
| Metabolismo de carbohidratos (MET_CARB) | 10 (2,2 %) | 0 | 12 (3,3 %) |
| Lípidos y ácidos grasos (MET_LIP) | 4 (0,9 %) | 1 (0,4 %) | 0 |
| Aminoácidos y compuestos nitrogenados (MET_AA) | 6 (1,3 %) | 7 (2,5 %) | 12 (3,3 %) |
| Nucleótidos (MET_NUC) | 3 (0,7 %) | 3 (1,1 %) | 2 (0,6 %) |
| Energético y transferencia de electrones (MET_ENER) | 1 (0,2 %) | 3 (1,1 %) | 2 (0,6 %) |
| Cofactores y vitaminas (MET_COF) | 1 (0,2 %) | 1 (0,4 %) | 4 (1,1 %) |
| Inorgánicos, P y S (MET_INORG) | 1 (0,2 %) | 0 | 6 (1,7 %) |
| Envoltura celular (ENVOLT) | 17 (3,7 %) | 2 (0,7 %) | 8 (2,2 %) |
| Regulación de la expresión génica (REG_TRANS) | 23 (5,1 %) | 31 (11,2 %) | 12 (3,3 %) |
| Señalización (SENAL) | 5 (1,1 %) | 3 (1,1 %) | 6 (1,7 %) |
| Replicación, reparación y recombinación (ADN) | 4 (0,9 %) | 10 (3,6 %) | 2 (0,6 %) |
| Transcripción y traducción (TRANSC_TRAD) | 1 (0,2 %) | 1 (0,4 %) | 2 (0,6 %) |
| Proteínas: plegamiento y degradación (PROT) | 12 (2,6 %) | 6 (2,2 %) | 3 (0,8 %) |
| Estrés, defensa y antagonismo (ESTRES) | 13 (2,9 %) | 14 (5,0 %) | 8 (2,2 %) |
| Motilidad y quimiotaxis (MOTIL) | 4 (0,9 %) | 1 (0,4 %) | 3 (0,8 %) |
| Esporulación y germinación (ESPOR) | 15 (3,3 %) | 7 (2,5 %) | 7 (1,9 %) |
| Elementos genéticos móviles (MOVIL) | 39 (8,6 %) | 41 (14,7 %) | 3 (0,8 %) |
| Funciones celulares diversas (DIVERSAS) | 2 (0,4 %) | 3 (1,1 %) | 2 (0,6 %) |
| Actividad molecular general (FUNC_GEN) | 39 (8,6 %) | 24 (8,6 %) | 16 (4,4 %) |
| Función no determinada (NO_DET) | 226 (49,7 %) | 111 (39,9 %) | 226 (62,4 %) |
| No concluyente (NO_CONCL) | 2 (0,4 %) | 2 (0,7 %) | 4 (1,1 %) |

`category_summary.tsv` incluye además el total de NBRC, las asignaciones directas y el recuento «principal o secundaria».

## 3. Tipo de asignación y disponibilidad [O]

| Medida | NBRC cromosoma | NBRC plásmidos | DSM 319 |
|---|---:|---:|---:|
| Función sugerida directamente | 123 (27,0 %) | 93 (33,5 %) | 83 (22,9 %) |
| Asociación general | 104 (22,9 %) | 72 (25,9 %) | 49 (13,5 %) |
| No concluyente | 2 (0,4 %) | 2 (0,7 %) | 4 (1,1 %) |
| Función no determinada | 226 (49,7 %) | 111 (39,9 %) | 226 (62,4 %) |
| **Sin función asignable** (NO_DET + NO_CONCL) | 228 (50,1 %) | 113 (40,6 %) | 230 (63,5 %) |
| Asignación que depende solo de eggNOG (NCBI sin función) | 50 | 20 | 40 |
| Con indicador de incertidumbre | 23 | 11 | 37 |
| **Con discrepancia entre fuentes** (categorías distintas o diferencias de gen/EC) | 8 | 16 | 18 |
| Fila en eggNOG | 368 (80,9 %) | 235 (84,5 %) | 245 (67,7 %) |
| NCBI «hypothetical» o «conserved hypothetical» | 217 (47,7 %) | 108 (38,8 %) | 250 (69,1 %) |

## 4. Principales diferencias descriptivas

1. **Función no determinada [O].** Es mayor en DSM: 62,4 % frente a 49,7 % en el cromosoma de NBRC.
   - 128 de las 226 NO_DET de DSM son de **clase 1b**: proteínas, casi siempre cortas, con correspondencia en una región no anotada de NBRC.
   - **[I]** La diferencia se concentra, por tanto, en ORF pequeños hipotéticos de DSM, compatibles con diferencias de anotación entre canalizaciones. No indica funciones exclusivas.
2. **Elementos móviles [O].** 39 en el cromosoma de NBRC (8,6 %) y 41 en sus plásmidos (14,7 %), frente a 3 en DSM (0,8 %).
   - En el cromosoma de NBRC están en las clases 2 (20) y 4 (16).
   - **[I]** Es compatible con las regiones de fago e islas descritas en la sintenia. No se interpreta su origen.
3. **Regulación transcripcional [O].** Es más frecuente en los plásmidos de NBRC (11,2 %) que en el cromosoma de NBRC (5,1 %) y en DSM (3,3 %). La mayoría son reguladores de una familia sin diana nombrada (asociación general).
4. **Categorías metabólicas y de transporte [O].** Todas tienen recuentos pequeños (≤ 12 por grupo):
   - **solo en NBRC (cromosoma):** transporte de carbohidratos (7: seis componentes PTS, de galactitol, manosa, β-glucósido y azúcar no especificado, y una «sugar translocase»; 6 de clase 2) y lípidos (4);
   - **más en DSM:** compuestos inorgánicos, P y S (6, entre ellos fosfonatos, taurina, arseniato y TQO, frente a 1 en NBRC), transporte de solutos nombrados (12 frente a 7), aminoácidos y compuestos nitrogenados (12, sobre todo el bloque de etanolamina, frente a 6) y cofactores (4 frente a 1);
   - **similar en porcentaje:** metabolismo de carbohidratos (DSM 12, 3,3 %; cromosoma de NBRC 10, 2,2 %). En las dos cepas son casi todas de clase 2.
5. **Envoltura, proteasas y esporulación [O].** Hay más recuentos en el cromosoma de NBRC: ENVOLT 17 frente a 8; PROT 12 frente a 3; ESPOR 15 frente a 7.
   - 8 de las 15 ESPOR de NBRC son de clase 1b, es decir, con correspondencia genómica en DSM.

**[L] Estas diferencias no permiten concluir** que una cepa tenga mayor capacidad metabólica. Hay cinco motivos:
- los recuentos son pequeños;
- no hay prueba estadística;
- la anotación es asimétrica;
- la clasificación no comprueba que la función falte en la otra cepa: la clasificación del 2026-11-07 registra que algunos KO de estas proteínas sí están en el proteoma de la otra cepa;
- las clases 1, 3 y 4 no son ausencias.

## 5. Casos ambiguos y discrepancias para revisar

Todos están en `tables/protein_functional_categories.tsv` (columnas `marcas_clasificacion` y `observaciones`) o en `tables/unclassified_proteins.tsv`.

**a) Discrepancias no resueltas (NO_CONCL, 8 proteínas).**

| Proteína | NCBI | eggNOG |
|---|---|---|
| QCY24089.1 | polysaccharide biosynthesis tyrosine autokinase (ENVOLT) | COG0489 ATPases involved in chromosome partitioning (DIVERSAS) |
| QCY24676.1 | PLP-dependent aminotransferase family (MET_AA) | COG1167 regulador con HTH y dominio aminotransferasa (REG_TRANS) |
| QCY28680.1 | molybdopterin-guanine dinucleotide biosynthesis protein MobA (MET_COF) | MobA/MobL family, movilización (MOVIL): **colisión del nombre «MobA»** |
| QCY28688.1 | MarR family transcriptional regulator (REG_TRANS) | Replication protein (ADN) |
| ADF38684.1 | putative glutamine amidotransferase (MET_AA) | Peptidase C26 (PROT) |
| ADF39514.1 | bacillus transposase family protein (MOVIL) | LXG domain of WXG superfamily, toxina (ESTRES) |
| ADF40270.1 | ABC transporter, ATP-binding protein (TR_GEN) | ATPases associated with a variety of cellular activities (FUNC_GEN) |
| ADF40387.1 | LD-carboxypeptidase family (ENVOLT) | homólogo de microcin C7 resistance MccF (ESTRES) |

En ADF40270.1, FUNC_GEN y TR_GEN son las dos genéricas, así que no se aplica el refinamiento.

**b) Discrepancias resueltas por el nivel de evidencia (19).** Las más relevantes:
- ADF37974.1: «glycosyl hydrolase, family 5» frente a eggNOG «Hydrolyzes cAMP to 5'-AMP» → MET_CARB.
- ADF40493.1: «ethanolamine utilization protein» frente a eggNOG PduL (propanodiol) → MET_CARB.
- QCY28504.1: MarR regulator frente a «Negative regulator of protease production and sporulation» → ESPOR, aunque las dos describen un regulador.
- QCY28572.1: isoprenylcysteine carboxylmethyltransferase frente a «Phospholipid methyltransferase» → MET_LIP.

**c) Decisiones de criterio que cambian los recuentos** (propuestas; requieren tu revisión):
1. Las glicosiltransferasas sin sustrato van a FUNC_GEN y no a ENVOLT (19 proteínas que en 2026-11-07 estaban en PARED).
2. Los dominios SMI1/KNR4 van a NO_DET y no a ESTRES/DEFENSA (13 proteínas, casi todas de NBRC).
3. «replication protein» sin mención de plásmido va a ADN y no a MOVIL. Afecta a los plásmidos de NBRC.
4. No se usan COG, KO ni PFAM para asignar (119 proteínas sin función asignable tienen KO o PFAM).
5. Cuando NCBI es hipotética, la función de eggNOG se acepta, marcada (110 proteínas).
6. Convención NCBI como principal en los 5 empates complementarios.

## 6. Limitaciones [L]

- Clasificación por texto de anotaciones **automáticas**. Sin validación por dominios, estructura ni experimentos.
- Asimetría de anotación NCBI y de cobertura eggNOG (§1). Influye sobre todo en NO_DET.
- Sin plásmidos de DSM 319. Los 278 plasmídicos de NBRC no tienen grupo comparable.
- Recuentos por proteína: las copias idénticas cuentan varias veces (53 `duplicado_en_origen`).
- Las categorías con menos de 5 proteínas por grupo no admiten comparación porcentual robusta. Los porcentajes se muestran solo como descripción.
- El 46–64 % de cada grupo no tiene función asignable. Las comparaciones por categoría se apoyan en una minoría de las proteínas.
- **Siguiente paso posible** (no realizado; requiere autorización): una anotación por dominios (InterProScan) o por KO (KofamKOALA) de las proteínas NO_DET, o su revisión manual.

## 7. Figuras

| Archivo | Contenido |
|---|---|
| `figures/fig1_categorias_por_grupo_pct.png/.svg` | Porcentaje por categoría principal en los tres grupos, con el recuento junto a cada barra. Excluye NO_DET y NO_CONCL, que están en la figura 2 |
| `figures/fig2_tipo_asignacion_por_grupo.png/.svg` | Proporción de asignaciones directas, generales, no concluyentes y no determinadas, por grupo |

Los datos de las figuras están en `tables/category_summary.tsv` y `tables/assignment_summary.tsv`.
