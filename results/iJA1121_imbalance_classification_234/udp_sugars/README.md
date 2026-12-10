# Contraste de las 48 reacciones de UDP-azúcares de iJA1121

- **Fecha:** 2026-11-09.
- **Grupo:** reacciones con firma `+UDPG[c]|-UDP[c]` (38) o `+UDPNAG[c]|-UDP[c]` (10) en `../tables/reaction_classification_234.tsv`.
- **Estado:** contraste estequiométrico. No valida la función metabólica de ninguna reacción y no corrige el modelo.

## Reproducción

Desde la raíz del repositorio:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/udp_sugars/code/analyze_udp_sugars.py
```

El análisis usa únicamente el SBML y las respuestas archivadas; no consulta la red. Dos ejecuciones produjeron archivos idénticos.

Para repetir las consultas externas, indicar una carpeta nueva:

```bash
python3 -I -B results/iJA1121_imbalance_classification_234/udp_sugars/code/fetch_external.py --raw <carpeta_nueva>
python3 -I -B results/iJA1121_imbalance_classification_234/udp_sugars/code/fetch_supplement.py --raw <carpeta_nueva_2>
```

Las bases de datos pueden cambiar. Las respuestas usadas el 2026-11-09 están en `raw/` y `raw_supplement/`. Cada `manifest.tsv` registra fuente, identificador, URL, fecha, estado HTTP, SHA-256 y archivo.

## Archivos en `tables/`

| Archivo | Contenido |
|---|---|
| `metabolite_contrast.tsv` | SBML frente a ChEBI, KEGG y BiGG; electrones y estructura SMILES de ChEBI |
| `reaction_generalization_48.tsv` | Una fila por reacción: subgrupo, unidades, residuo, recálculos, equivalente externo y estado |
| `external_reaction_balance.tsv` | Balance de las reacciones de Rhea, recalculado con fórmulas y cargas de ChEBI |
| `udp_control_reactions.tsv` | Reacciones con UDP, UDPG o UDPNAG fuera de las 48, usadas como control |
| `analysis_log.txt` | Recuentos |

## Estados de `reaction_generalization_48.tsv`

| Estado | Criterio |
|---|---|
| `E1_equivalente_Rhea` | Residuo esperado; cierra con n H⁺ tras usar los valores de ChEBI; existe una reacción equivalente en Rhea |
| `E1_equivalente_Rhea_con_formula_adicional` | Igual, tras sustituir además la fórmula de un sustrato por la de ChEBI |
| `E2_equivalente_BiGG` | Igual, con equivalente solo en BiGG |
| `E3_sin_reaccion_externa_exacta` | Cumple la aritmética, pero no se halló una reacción externa exacta |
| `PENDIENTE_criterio_no_cumplido` | No cumple alguno de los criterios |

## Limitaciones

- Los recálculos son aritméticos y no modifican el modelo.
- Los enlaces directos a las páginas de Rhea rechazan clientes automáticos; los datos proceden de su servicio TSV.
- MetaCyc no se consultó en este bloque.
- Las fórmulas de los lípidos y polímeros del modelo no tienen una entrada específica en ChEBI; se comprobó la diferencia entre aceptor y producto.
- Una ecuación balanceada no valida la existencia de la reacción en DSM 319.
