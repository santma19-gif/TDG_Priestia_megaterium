# G9. Purinas y nucleótidos: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 5 reacciones de G9 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 5 reacciones son citosólicas, tienen GPR y coinciden con la asignación aprobada. Todas son `solo_H_igual_carga`. `bm00804` y `bm00868` son irreversibles; las demás, reversibles.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 PurK y PurE | `bm00804`, `bm00803` | AIR + HCO3 + ATP → N5-CAIR; N5-CAIR ⇌ CAIR |
| SG2 Degradación de ureidos | `bm00868` | Ureidoglicina + glioxilato → glicina + oxalureato |
| SG3 3'-nucleotidasas | `bm00857`, `bm00858` | 3'-UMP y 3'-CMP → nucleósido + fosfato |

- **[O] Genes:** el GPR de las 3'-nucleotidasas es `BMD_2688` (*yfkN*, 2',3'-fosfodiesterasa de nucleótidos cíclicos en el GFF). Se registra como observación de anotación.
- **[O] Especies:** 17 metabolitos. Solo `ATP` y `ADP` tienen paridad impar, y ninguno contiene R.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+2, carga +2 | `bm00804` |
| H−3, carga −3 | `bm00803` |
| H+1, carga +1 | `bm00868` |
| H−1, carga −1 | `bm00857` |
| H−2, carga −2 | `bm00858` |

**[O]** Las 5 reacciones son evaluables, no faltan fórmulas ni cargas, y todas tienen ΔH = Δcarga.

## 4. Patrones y relaciones

- **[O]** La especie con identificador KEGG de cada reacción tiene carga 0 (`C15667`, `C00802`, `C01368`, `C05822`), y el resto son iónicas.
- **[A] Ejercicio de protonación:**
  - Desprotonar `C15667` (N5-CAIR) 2 veces cerraría `bm00804`, y 3 veces `bm00803`.
  - Desprotonar `C00802` cerraría `bm00868`.

  Ninguno de estos cambios abre reacciones balanceadas.
- **[A] PurK y PurE:** `bm00804` → `bm00803` se conectan por `C15667` y suman H−1, carga −1. El modelo no tiene un equivalente agregado.
- **[A] Descomposición frente a gemelas:** las 5'-nucleotidasas `bm00918` (UMP) y `bm00915` (CMP) están balanceadas en masa, con carga −1. Los 3'-nucleótidos tienen 2 H más y carga 0 que UMP y CMP. Esa diferencia, el H[c] producto de `bm00857` y la carga de las gemelas suman exactamente los vectores observados.
- **[O]** `C01368` y `C05822` se producen en reacciones balanceadas a partir de los nucleótidos cíclicos (`bm00822`, `bm00821`). Protonarlos abriría esas reacciones.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Evaluación MEMOTE:** el Índice de preguntas recoge por qué `CAIR[c]` no se reconstruyó como creación neta. Esa pregunta trata de la reconstrucción de metabolitos, no del balance de `bm00803`, y no se investiga aquí.
- **Bloques UDP y CDP:** `URI[c]` y `CYTD[c]` eran allí controles, y no aportan explicación.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm00804`, `bm00803` | **[H]** N5-CAIR está en forma neutra entre especies aniónicas, y la pareja deja además un protón sin compensar |
| H2 | `bm00868` | **[H]** El oxalureato está en forma ácida |
| H3 | `bm00857`, `bm00858` | **[H]** Los 3'-nucleótidos están en forma neutra, mientras UMP y CMP son aniones |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm00803` | Isomerización que aísla N5-CAIR frente a CAIR |
| 1 | `bm00857` | Descomposición exacta frente a su gemela |
| 2 | `bm00868` | Caso aislado |

No se seleccionan `bm00804` ni `bm00858`: las preguntas Q01 y Q03 las cubren.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Forma de N5-CAIR y reacciones curadas de PurK y PurE |
| Q03 | 1 | Formas de 3'-UMP y 3'-CMP |
| Q02 | 2 | Carga del oxalureato |

## 9. Limitaciones

- Los ejercicios de protonación y las descomposiciones son aritméticos.
- Las gemelas de las 3'-nucleotidasas solo están balanceadas en masa.
- La pregunta de MEMOTE sobre `CAIR[c]` queda fuera de esta caracterización.

## 10. Conclusiones de la caracterización interna

1. Las 5 reacciones de G9 difieren en protones, y en cada una interviene una especie KEGG con carga 0.
2. N5-CAIR concentra el residuo de PurK y PurE, pero la pareja deja un protón sin compensar.
3. En las 3'-nucleotidasas, la descomposición frente a las 5'-nucleotidasas es exacta.
