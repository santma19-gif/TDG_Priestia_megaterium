# comparison_figures: figuras descriptivas (KEGG y categorías funcionales)

- **Fecha:** 2026-11-25
- **Entradas (solo lectura):**
  - `../kegg_association/tables/protein_kegg_association.tsv`;
  - `../kegg_association/tables/metabolic_pathway_summary.tsv`;
  - `../functional_classification/tables/protein_functional_categories.tsv`.

  Los md5 están en `reports/input_md5.tsv`.
- **Grupos:** NBRC 15308 cromosoma (455), NBRC 15308 plásmidos (278) y DSM 319 (362), en los mismos paneles.
- **Formato:** PNG (200 dpi) y SVG con texto editable, para LaTeX. Cada figura tiene su tabla de datos en `tables/data_*.tsv`.

## Ejecución

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
    results/genome_comparison/comparison_figures/scripts/make_figures.py
```

- **Dependencias:** matplotlib 3.11.2, del entorno `sintenia`.
- **No sobrescribe:** el script se detiene si las carpetas de salida tienen contenido. La variable `CF_OUT` solo se usó para pruebas fuera del repositorio.

## Figuras

| Figura | Qué muestra | Cómo leerla |
|---|---|---|
| **A1** `A1_estado_asociacion_KEGG` | % de proteínas por estado de asociación KEGG: ruta metabólica, ruta no metabólica, KO sin ruta, sin KO, hipotética | Solo el 4–6 % de cada grupo se asocia a una ruta metabólica. La diferencia en «sin KO» refleja la anotación de DSM (69 % de hipotéticas), no la biología |
| **A2** `A2_subsistemas_metabolicos_KEGG` | Proteínas por subsistema metabólico (nivel B de KEGG), con el número de loci entre paréntesis | Son recuentos absolutos y pequeños. Una proteína puede estar en varios subsistemas |
| **A3** `A3_rutas_metabolicas_KEGG_mapa_calor` | Las rutas metabólicas por grupo (proteínas; loci entre paréntesis) | `*` = al menos una proteína tiene su KO también en el proteoma de la otra cepa, es decir, la función anotada existe allí en otro gen. Un KO aislado no indica una ruta completa |
| **B1** `B1_categorias_por_clase_presencia_ausencia` | Categoría funcional principal por grupo, coloreada por clase de presencia-ausencia, con proteínas (loci) | Las clases 1 y 3 tienen señal genómica en la otra cepa. † = categoría con menos de 5 proteínas en todos los grupos, que no admite comparación. Excluye NO_DET, NO_CONCL y FUNC_GEN, que están en B2 |
| **B2** `B2_nivel_informacion` | % con categoría funcional, actividad general, no concluyente y función no determinada | Describe cuánta información aporta la anotación, no la función |
| **B3** `B3_funcion_asignada_por_clase` | % de proteínas con categoría funcional por clase y subtipo de presencia-ausencia (etiqueta: con función / total) | El exceso de función no determinada en DSM se concentra en la clase 1b (3/131). En la clase 2, DSM tiene una proporción con función mayor que el cromosoma de NBRC. «Con categoría funcional» excluye FUNC_GEN, así que las cifras son algo menores que las de la auditoría, que la incluía |

## Limitaciones (también indicadas en cada figura)

- Recuentos descriptivos, sin prueba estadística.
- DSM 319 sin plásmidos ensamblados.
- Anotación asimétrica entre las dos cepas.
- Los KO son predicciones de eggNOG.
- Las figuras B usan la clasificación de la Parte 2 **sin** los ajustes recomendados por la auditoría (`../functional_classification/reports/audit_methodology.md`). Por ejemplo, 2 de las 7 proteínas de transporte de carbohidratos son dudosas.
- No se incluye la distinción directa/general, porque la auditoría mostró que no mide la especificidad.
