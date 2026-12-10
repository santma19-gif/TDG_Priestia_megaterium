# G10. Isoprenoides: caracterización interna

- **Fecha:** 2026-11-13.
- **Fase:** 1, caracterización interna. Sin consultas externas y sin niveles de evidencia.
- **Fuentes:** SBML `models/iJA1121/41598_2019_55041_MOESM2_ESM.xml`, `tables/reaction_classification_234.tsv`, `tables/h_offset_candidates.tsv`, GFF de DSM 319 y, como antecedentes, las tablas de los bloques anteriores.
- **Convención:** desbalance = productos − reactivos.
- **Etiquetas:** **[O]** observación directa; **[A]** cálculo aritmético; **[I]** inferencia; **[H]** hipótesis pendiente de contrastación.
- **Criterio de registro:** `docs/metodologia/criterio_clasificacion_desbalances.md`. No se asignan niveles.

## 1. Objetivo y alcance

Caracterizar las 3 reacciones de G10 para preparar una posible investigación externa, sin corregir el modelo.

## 2. Inventario

**[O]** Las 3 reacciones son citosólicas e irreversibles, tienen GPR y coinciden con la asignación aprobada. Todas son `solo_H_otra_relacion`.

| Subgrupo | Reacciones | Transformación |
|---|---|---|
| SG1 Fitoeno sintasa en dos pasos | `bm01201`, `bm01202` | 2 GGPP → prefitoeno difosfato + PPI → fitoeno + PPI |
| SG2 Elongación a pentaprenil difosfato | `bm01629` | IPP + GGPP → pentaprenil difosfato + PPI |

- **[O] Anotación de `bm01629`:** se llama «Butyryl-[acyl-carrier protein]:malonyl-CoA C-acyltransferase», no tiene EC y su GPR es *menH* (metiltransferasa de menaquinona en el GFF). Ninguna de esas anotaciones corresponde a la ecuación.
- **[O] Especies:** 6 metabolitos. Solo `PPI` tiene paridad impar.

## 3. Caracterización estequiométrica

| Vector | Reacciones |
|---|---|
| H+3, carga +4 | `bm01201`, `bm01629` |
| H−3, carga −2 | `bm01202` |

**[O]** Las 3 reacciones son evaluables, y no faltan fórmulas ni cargas.

## 4. Patrones y relaciones

- **[O]** Los productos con identificador KEGG (`C03427`, prefitoeno difosfato; `C04217`, pentaprenil difosfato) tienen carga 0, mientras `GERGDP` e `IPP` son −3.
- **[A] Ejercicio de H:** restar 3 H a `C03427` cerraría la masa de `bm01201` y `bm01202` sin abrir reacciones balanceadas.
- **[A] Fitoeno sintasa:** `bm01201` → `bm01202` se conectan por `C03427` y suman masa 0 y carga +2. Es la misma diferencia que dejan 2 PPI (−2) frente a los difosfatos de 2 GERGDP (−3).
- **[A] Comparadores:**
  - Las elongaciones `bm01131` (FRDP + IPP → GERGDP) y `bm01622` (IPP + C04217 → C01230) están balanceadas en masa, con carga +1 (`model_comparators.tsv`).
  - Frente a `bm01131`, `bm01629` difiere en el producto neutro (+3 H, +3 de carga), lo que, sumado a la carga +1 de PPI, da el vector observado.
  - En `bm01622`, `C04217` se combina con otra especie neutra (`C01230`) y la masa cierra.

## 5. Comparación con antecedentes

Detalle en `selection/antecedent_comparison.tsv`.

- **Bloques ATP → AMP + PPI y CDP:** `PPI[c]` (HO7P2, −2) tiene paridad impar, y su origen sigue abierto. La carga +1 de las elongaciones balanceadas en masa muestra que es una convención extendida del modelo. No se reinterpreta aquí.

## 6. Hipótesis internas

Detalle en `selection/hypotheses.tsv`.

| Hipótesis | Reacciones | Planteamiento |
|---|---|---|
| H1 | `bm01201`, `bm01202` | **[H]** El prefitoeno difosfato está en forma neutra, y la carga residual de la pareja procede de la representación de PPI |
| H2 | `bm01629` | **[H]** El pentaprenil difosfato está en forma neutra al combinarse con GGPP aniónico |

Todas las reacciones tienen alguna hipótesis.

## 7. Reacciones representativas

| Prioridad | Reacción | Motivo |
|---|---|---|
| 1 | `bm01202` | Aísla `C03427` en un solo paso |
| 1 | `bm01629` | Sus comparadores separan el producto neutro de la carga de PPI |

No se selecciona `bm01201`: la pregunta Q01 la cubre.

## 8. Preguntas abiertas

| Pregunta | Prioridad | Tema |
|---|---:|---|
| Q01 | 1 | Forma del prefitoeno difosfato y del pentaprenil difosfato |
| Q02 | 2 | Reacción y gen de `bm01629`, cuyas anotaciones describen otras actividades |

## 9. Limitaciones

- Los ejercicios de H y las comparaciones son aritméticos.
- La carga de PPI pertenece a una pregunta abierta de otros bloques y no se reinterpreta.
- Las anotaciones de `bm01629` no se contrastaron.

## 10. Conclusiones de la caracterización interna

1. Las 3 reacciones de G10 producen un difosfato de prenilo con carga 0, a partir de difosfatos aniónicos.
2. La masa de la fitoeno sintasa se compensa entre sus dos pasos; la carga residual coincide con la convención de PPI.
3. `bm01629` tiene un nombre, un EC y un GPR que no corresponden a su ecuación.
