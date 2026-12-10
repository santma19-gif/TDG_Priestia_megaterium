# Criterio de clasificación de las explicaciones de desbalances estequiométricos

- **Versión:** 1.0, provisional.
- **Fecha de aprobación:** 2026-11-13, por el usuario.
- **Ámbito:** evaluación de la consistencia estequiométrica de iJA1121 (`results/iJA1121_imbalance_classification_234/`).
- **Aplicado hasta ahora a:** G2 (13 reacciones) y bloque Acil-CoA/ACP (24), mediante una simulación retrospectiva archivada en `results/iJA1121_imbalance_classification_234/criterion_2026-11-13/`.
- **Pendiente de aplicar:** UDP, CDP, ATP → AMP + PPI y G1, que no se han reevaluado. Los grupos G3 a G11 se clasificarán con este criterio.

Es un criterio operativo para esta evaluación. **No es un criterio universal ni una validación experimental.** Clasificar una explicación como Respaldada no significa que el modelo sea correcto, y clasificarla como Probable no significa que sea incorrecta.

## 1. Objetivo

Clasificar de forma uniforme, reproducible y trazable el respaldo de las explicaciones propuestas para los desbalances de masa y carga de las reacciones del modelo.

El criterio surgió de una inconsistencia entre bloques. `bm01188` (G2) y `bm01506` (Acil-CoA/ACP) tienen el mismo vector (H+4, carga +3) y la misma dependencia de la carga de `COA[c]`, pero habían recibido clasificaciones distintas (Probable y Respaldada).

**El cierre aritmético de una ecuación no demuestra, por sí solo, que las fórmulas y cargas usadas sean correctas.**

## 2. Tres dimensiones independientes

| Dimensión | Qué evalúa | Escala |
|---|---|---|
| Explicación del desbalance | Si la evidencia explica las diferencias de masa y carga de la ecuación concreta del modelo | Respaldada, Probable, No resuelta |
| Respaldo bioquímico | Si la reacción, la transformación o la actividad enzimática están descritas | Respaldado, Parcial, Sin respaldo |
| Respaldo funcional | Si hay evidencia de esa función en los genes de la cepa | Validado, Indirecto por homología, Sin respaldo |

Este documento regula solo la primera dimensión. **Cambiar la explicación no modifica las otras dos**, y una no sustituye a otra. La identidad bioquímica general de una reacción pertenece al respaldo bioquímico.

## 3. Estados de la evidencia sobre una representación

Para cada especie material se registran por separado su identidad, fórmula, carga, estado de protonación y procedencia.

| Estado | Cuándo se asigna |
|---|---|
| **Documentada** | Una fuente pertinente registra la misma fórmula **emparejada** con la misma carga |
| **Incompleta** | Hay datos, pero no permiten asignar fórmula y carga de forma inequívoca (§4.2) |
| **No documentada** | No se encontró ninguna fuente que registre la representación |
| **Contradictoria** | La representación contradice la información química disponible, por ejemplo por paridad impar (§4.3) |
| **Inferida** | Se deduce por analogía, por mecanismo o por una identidad asignada por nombre (§5) |

«Documentada» significa que la forma existe en una fuente. **No significa que el modelo la haya tomado de esa fuente**: la coincidencia con una base de datos no demuestra procedencia. La ausencia de información se registra como tal y no prueba que una representación sea incorrecta.

## 4. Masa y carga

### 4.1. Evaluación por separado

Cada reacción tiene un **componente de masa** y un **componente de carga**, y cada componente recibe su propio nivel.

### 4.2. Carga emparejada con la misma fórmula

La carga del SBML se compara con la carga que las fuentes registran **para la misma fórmula del SBML**, no con cualquier forma de referencia del metabolito. La contribución de la especie *i* es:

Δq_i = ν_i · (q_i,modelo − q_i,documentada para esa fórmula)

donde ν_i es el coeficiente estequiométrico con signo.

- Si una fuente lista varias fórmulas y varias cargas sin emparejarlas (por ejemplo, las listas `formulae` y `charges` de BiGG), la evidencia es **incompleta**. Una carga listada no se asigna automáticamente a la fórmula evaluada.
- **Ajuste A.** Una especie que solo tiene fórmula de KEGG, sin carga registrada, es evidencia **incompleta** para la carga. No se infiere su carga a partir de la fórmula ni de otras especies sin una justificación independiente.

### 4.3. Paridad impar

Una combinación fórmula-carga con un número impar de electrones, sin justificación radicalaria, es evidencia **contradictoria**, no simple ausencia de documentación.

La paridad impar demuestra que el par fórmula-carga es incoherente, pero **no qué parte es errónea**. Si la fórmula coincide con una forma documentada, situar el defecto en la carga es una inferencia.

### 4.4. Dar cuenta del vector observado

La explicación debe reproducir el vector observado de masa y de carga. Si el valor observado solo se obtiene aceptando una representación incompleta, no documentada, contradictoria o inferida, esa representación es **material**, aunque la carga neta sea cero.

Una incertidumbre solo se considera irrelevante si se demuestra, por ejemplo mediante la prueba de cancelación de §6.

## 5. Identidad química

- Una identidad asignada solo por el nombre del SBML, sin anotación química inequívoca, es **provisional**. Sirve como hipótesis de trabajo.
- Con corroboración independiente, como una fórmula idéntica a la entidad nombrada y la coherencia de los átomos distintos de H con la transformación, pasa a **inferida**, nunca a documentada.
- Un componente que depende de una identidad inferida es **Probable**.
- **Ajuste B.** Un identificador de base de datos usado como identificador del SBML (por ejemplo, `cpd114xx` o `cpd156xx` de ModelSEED) **no es una identidad asignada por nombre**. Se registran por separado la procedencia del identificador y el grado de respaldo de la identidad química.

## 6. Cancelaciones

Una cancelación entre especies solo se acepta si **una relación química entre ellas predice la diferencia de fórmula y carga que usa el modelo**. Esa relación puede ser un mismo portador, el mecanismo o la transformación representada.

- Si la prueba se cumple, la incertidumbre sobre la carga absoluta de esas especies no es material.
- **No basta con que dos contribuciones sumen cero.**

Ejemplos (simulación del 2026-11-13):
- **Se cumple:** ACP y acil-ACP en `bm01506`. La diferencia es exactamente el grupo acilo y la acilación de un tiol no cambia la carga. También se cumplen LPA con PA, y `ACCOA`, `PMTCOA` y `SUCCOA` con `COA[c]`.
- **No se cumple:** `COA[c]` con TDCOA. La relación predice TDCOA con H58 y carga −4, y el modelo tiene H62 y carga 0.

## 7. Desviaciones frente a reacciones curadas

Una desviación de la ecuación del modelo respecto a una reacción curada (Rhea, BiGG o KEGG) se clasifica en dos niveles:

- **Identificada:** al eliminarla, la ecuación cierra con las referencias.
- **Justificada:** existe una base química para que la ecuación del modelo la incluya.

Solo una desviación justificada permite un componente Respaldado. **Una desviación identificada pero no justificada da Probable.** Que la reacción general esté reconocida no justifica la desviación.

## 8. Niveles

| Nivel | Cuándo se asigna a un componente |
|---|---|
| **Respaldado** | Todas las representaciones materiales están documentadas y toda desviación está justificada |
| **Probable** | El origen está identificado, pero alguna representación material es incompleta, no documentada, contradictoria o inferida, o hay una desviación identificada sin justificar |
| **No resuelto** | No se puede localizar el origen del desbalance o no se puede discriminar entre explicaciones alternativas, incluido el caso en que una contradicción impide localizar el defecto |

- **Regla global:** la clasificación de la reacción es la del componente material menos respaldado.
- No se usa No resuelta solo porque una fuente no respondió, si otras evidencias bastan para una explicación probable.
- Una evidencia contradictoria y material impide la clasificación Respaldada.

## 9. Registro por reacción (ajuste C)

Cada clasificación conserva:

1. El nivel del componente de masa.
2. El nivel del componente de carga.
3. La clasificación global.
4. La especie, representación o desviación decisiva.
5. La evidencia archivada que respalda cada decisión.

El nivel global no debe ocultar las diferencias entre reacciones. Por ejemplo, tras la simulación las 24 reacciones de Acil-CoA/ACP son Probables, pero sus componentes y su elemento decisivo distinguen una convención de carga extendida en el modelo (`COA[c]`) de un metabolito mal identificado (`bm01621`).

## 10. Procedimiento por reacción

1. Identificar el vector de desbalance de masa y carga.
2. Identificar las especies que intervienen en la explicación.
3. Registrar fórmulas, cargas y protonación del modelo y de las referencias.
4. Asignar a cada representación su estado de evidencia (§3).
5. Calcular sus contribuciones con los coeficientes (§4.2) y aplicar la prueba de cancelación (§6).
6. Identificar las desviaciones frente a las reacciones curadas (§7).
7. Asignar el nivel de masa, el de carga y el global (§8).
8. Registrar la reacción según §9, y las dimensiones bioquímica y funcional por separado.

No se transfieren niveles de una reacción a otra por compartir metabolitos, enzimas o grupos funcionales.

## 11. Ejemplos de aplicación

| Aspecto | `bm01188` (G2) | `bm01506` (Acil-CoA/ACP) |
|---|---|---|
| Ecuación | NAD + COA + C00322 → NADH + H⁺ + CO2 + C00527 | COA + C140ACP ⇌ ACP + TDCOA |
| Vector | H+4, carga +3 | H+4, carga +3 |
| `COA[c]` | C21H32N7O16P3S, −3. ChEBI empareja esa fórmula con −4 (CHEBI:57287); paridad impar: **contradictoria** | Igual |
| Masa | Formas neutras documentadas de C00322 y C00527, más un H⁺ producto que RHEA:30795 no incluye: desviación identificada, no justificada → **Probable** | TDCOA en forma neutra documentada, pero con identidad asignada por nombre y corroborada por la fórmula (inferida) → **Probable**. El par ACP se cancela (§6) |
| Carga | Con las cargas documentadas sería +4; el +3 requiere el −3 de `COA[c]` → **Probable** | Igual → **Probable** |
| Global | **Probable** (antes Probable) | **Probable** (antes Respaldada) |

Las dos reacciones llegan al mismo nivel por razones distintas en la masa e iguales en la carga.

## 12. Limitaciones pendientes

Estas cuestiones no se cierran en la versión 1.0:

- **Excepción radicalaria:** no se ha probado en ningún caso.
- **Umbral de «justificada» (§7):** no está fijado. Por ejemplo, no se ha decidido si un precedente de modelado, como BiGG `PDHam1hi` para `bm01186`, basta para justificar una desviación.
- **Identidad inferida con varias evidencias independientes:** no se ha decidido si podría alcanzar el nivel Respaldado.
- **Bloques anteriores:** UDP, CDP, ATP y G1 no se han reevaluado. La definición de niveles de `results/iJA1121_imbalance_classification_234/cdp/README.md` es anterior a este criterio.

## 13. Historial de versiones

| Versión | Fecha | Cambio |
|---|---|---|
| 1.0 | 2026-11-13 | Primera versión aprobada: diez reglas, ajustes A a C y simulación retrospectiva sobre G2 y Acil-CoA/ACP (19 reacciones de Acil pasan de Respaldada a Probable) |
