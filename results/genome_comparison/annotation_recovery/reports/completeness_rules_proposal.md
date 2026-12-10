# Propuesta de reglas descriptivas de completitud de la anotación

- **Fecha:** 2026-11-24
- **Estado:** **propuesta pendiente de revisión.** Las reglas no se han aplicado y no hay conteos basados en ellas.
- **Insumo:** `tables/product_inventory.tsv`. Contiene los valores literales distintos de `/product` (NCBI) y de `Description` (eggNOG), por cepa, con su número de proteínas y los `protein_id`.
  - La columna `marcadores_lexicos` solo indica qué términos de una lista fija aparecen en el texto: hypothetical, uncharacterized, unknown function, putative, probable, predicted, possible, conserved, -like, DUF, domain-containing, domain protein, family, superfamily, repeat, related y homolog.
  - **No es una etiqueta.**

Estas etiquetas describirían **cuánta información da el texto de la anotación**. No son categorías funcionales ni dicen nada sobre la función real de la proteína.

---

## 1. Qué se etiqueta

**Propuesta:** aplicar las reglas al `/product` del GBFF, que existe en las 1095 proteínas y es idéntico en el GFF y en el FAA salvo diferencias de formato. La `Description` de eggNOG se etiquetaría por separado con las mismas reglas, sin combinarla con la de NCBI.

- **Hay 250 productos distintos en NBRC y 92 en DSM.** Son pocos, así que todas las asignaciones pueden revisarse a mano en la lista.

## 2. Reglas propuestas (en orden; gana la primera que se cumple)

| Etiqueta | Regla (sobre el texto literal, sin distinguir mayúsculas) | Ejemplos del conjunto |
|---|---|---|
| `sin_producto` | `/product` ausente o vacío | No hay casos en este conjunto |
| `hipotetica` | Texto igual a «hypothetical protein» o «conserved hypothetical protein» | «hypothetical protein» (las dos cepas); «conserved hypothetical protein» (solo DSM) |
| `no_caracterizada` | Contiene «uncharacterized», «uncharacterised» o «unknown function» | No hay casos en `/product`. Sí podría haberlos en `Description` de eggNOG |
| `dominio_funcion_desconocida` | Contiene `DUF\d+` | «DUF3888 domain-containing protein»; «DUF600 family protein» |
| `familia_sin_descriptor` | El único descriptor es una familia nombrada por un identificador o un símbolo sin actividad: `TIGR\d+ family`, `PRK\d+ family`, `Y[a-z]{2,3}[A-Z]?(-like)? family` | «TIGR04255 family protein»; «PRK06696 family protein»; «YqzL family protein»; «YjcZ family sporulation protein» (caso ambiguo) |
| `general` | El texto nombra una clase amplia sin sustrato ni actividad concreta. Se usaría una **lista cerrada de productos**, revisada por el usuario, no una expresión regular | «transposase»; «transcriptional regulator»; «ABC transporter permease»; «MFS transporter»; «glycosyltransferase»; «acyltransferase»; «alpha/beta hydrolase»; «peptidase»; «methyltransferase»; «permease»; «ATP-binding protein»; «DNA-binding protein»; «helix-turn-helix domain-containing protein»; «zinc ribbon domain-containing protein»; «putative membrane protein»; «putative lipoprotein» |
| `especifica` | Ninguna de las anteriores: el texto nombra una actividad o un sustrato concretos, o un producto génico identificado | «4-hydroxythreonine-4-phosphate dehydrogenase PdxA»; «catalase»; «ethanolamine utilization protein EutH»; «PTS galactitol transporter subunit IIC»; «50S ribosomal protein L36» |

**Modificadores de incertidumbre.** «putative», «probable», «possible», «predicted» y «-like» se registrarían **como una marca aparte** (`modificador_incertidumbre`), sin cambiar la etiqueta. Ejemplos:
- «putative asparagine synthetase» → `especifica` + modificador;
- «putative membrane protein» → `general` + modificador.

Así no se trata una anotación «putative» como función demostrada, y tampoco se pierde el sustrato que nombra.

## 3. Casos ambiguos que conviene decidir

1. **«conserved hypothetical protein».** Solo aparece en DSM y es probablemente una convención de su canalización antigua. ¿Debe ir como `hipotetica` o como subetiqueta propia?
2. **Familia con nombre funcional y regulador sin diana.** Por ejemplo, «XRE family transcriptional regulator», «MarR family transcriptional regulator» o «transcriptional regulator, TetR family». ¿La familia los hace `especifica`, o son `general` porque no indican qué regulan?
3. **Familias de transposasas e IS.** «ISL3 family transposase», «IS3 family transposase» frente a «transposase». ¿Uno es `especifica` y el otro `general`?
4. **«domain-containing protein» con un dominio de función conocida.** Por ejemplo, «HAMP domain-containing histidine kinase», «LysM peptidoglycan-binding domain-containing protein», «EAL domain-containing protein» o «cupin domain-containing protein». ¿El dominio basta para `especifica`, o es `general`?
5. **Familias con nombre de actividad.** Por ejemplo, «GNAT family N-acetyltransferase», «SDR family oxidoreductase», «isochorismatase family protein» o «carboxymuconolactone decarboxylase family protein».
6. **Familias nombradas por un símbolo génico.** Por ejemplo, «SMI1/KNR4 family protein», «DinB family protein», «YolD-like family protein» o «YjcZ family sporulation protein». ¿Van a `familia_sin_descriptor` o a `general`?
7. **Proceso sin papel concreto.** Por ejemplo, «ethanolamine utilization protein», «spore germination protein», «polysaccharide biosynthesis protein», «stress protein», «replication protein» o «group-specific protein».
8. **Nombres breves de actividad.** «catalase», «holin» o «pirin»: nombran una proteína concreta, aunque el texto sea corto.
9. **Errores tipográficos de la fuente.** Por ejemplo, «spore gernimation protein» (QCY…, NBRC). Se conservan literalmente y la regla los trataría como cualquier otro texto.
10. **Diferencia de formato en el GFF** (ADF40343.1). No afecta, porque las reglas se aplican al `/product` del GBFF.

## 4. Próximo paso propuesto

1. El usuario revisa estas reglas y decide los casos ambiguos.
2. Se genera una tabla `product → etiqueta + regla aplicada` para los 342 productos distintos y se revisa antes de calcular conteos.
3. Solo entonces se calculan los conteos por cepa, en archivos nuevos y sin modificar las tablas de esta fase.
