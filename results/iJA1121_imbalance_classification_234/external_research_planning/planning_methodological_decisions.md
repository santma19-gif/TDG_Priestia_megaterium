# Decisiones metodológicas de la planificación (G3 a G11)

- **Fecha:** 2026-11-13.
- **Origen:** revisión final de la matriz maestra, con las decisiones acordadas por el usuario.
- **Alcance:** son **reglas operativas de esta planificación** y de la investigación externa que se apruebe a partir de ella. **No modifican de forma retroactiva el criterio formal** (`docs/metodologia/criterio_clasificacion_desbalances.md`, versión 1.0), ni ninguna clasificación anterior.
- **Aplicación actual:** ninguna. No se asigna ningún nivel a las preguntas actuales.

## D1. Mezcla de formas químicas documentadas

1. Que la fórmula y la carga de cada metabolito estén documentadas por separado **no demuestra** que su combinación represente correctamente la reacción.
2. Si existe una ecuación curada, la combinación de formas del modelo se compara con ella.
3. Una diferencia de protones o de carga puede considerarse explicada si existe una justificación química documentada.
4. Si las formas individuales están identificadas, pero la combinación no coincide con la ecuación curada y no hay justificación, la desviación queda **identificada, pero no justificada** (criterio, §7).
5. La mera documentación de los componentes no basta para alcanzar el nivel Respaldada.

Esta regla afecta sobre todo a TX01, TX02 y TS05: obtener la forma de cada especie en ChEBI no cierra la evaluación de la reacción.

## D2. Correspondencia KEGG → ChEBI

| Estado | Cuándo se asigna |
|---|---|
| **Documentada** | La referencia cruzada está corroborada por una estructura química y una estereoquímica compatibles |
| **Inferida** | Hay información independiente que respalda la equivalencia, pero sin corroboración estructural completa |
| **Provisional** | La coincidencia se basa en un identificador, un nombre o una fórmula, todavía sin corroborar |
| **No establecida** | La información no basta para proponer una equivalencia |

Para cada especie se registran por separado cinco aspectos:
- La **identidad química**.
- La **fórmula molecular**.
- La **carga formal**.
- El **estado de protonación**.
- La **correspondencia con la especie del SBML**.

Una referencia cruzada de KEGG no demuestra por sí sola la identidad química con una entrada de ChEBI. Dos formas con distinto estado de protonación no se consideran equivalentes sin conservar esa diferencia.

**Estado actual en la planificación:** todas las especies de TX01 y TX02 figuran como *provisionales* en `cross_group_questions.tsv` (columna `identity_status_D2`). Las de TX01 tienen una anotación KEGG en el SBML. C20258 (HTPA) no la tiene: solo tiene un identificador con estilo KEGG.

## D3. Hallazgos que afectan a bloques cerrados

1. Se investiga la pregunta nueva.
2. Se documenta qué conclusión anterior utiliza o podría afectar.
3. El hallazgo se registra como adenda o dependencia externa.
4. La clasificación anterior se mantiene intacta.
5. Si el hallazgo exige modificar una clasificación previa, queda como **propuesta pendiente de autorización**.

Los bloques UDP, CDP, ATP y Acil-CoA y ACP no se reabren automáticamente. En `research_dependencies.tsv`, las cuatro dependencias científicas llevan este procedimiento en la columna `pending_proposal`:
- G3-Q05 con el bloque Acil-CoA y ACP: su pregunta Q10 y `bm01621`.
- G4-Q02 con el bloque CDP: las 9 reacciones de LTA.
- G5-Q03 con el bloque UDP.
- G10-Q01 con la carga de PPI de los bloques ATP y CDP.

## D4. Temas secundarios y especies especiales

**Temas.** Una pregunta tiene un tema principal, puede tener uno o varios temas secundarios y puede relacionarse con otras preguntas. No se duplica ni cambia de identificador. Los temas secundarios están en la columna `secondary_themes` de la matriz y en `secondary_questions` de `research_themes.tsv`.

| Pregunta | Tema principal | Tema secundario | Parte que cubre |
|---|---|---|---|
| G3-Q02 | TX01 | TS07 | Ecuaciones curadas de las ligasas |
| G6-Q03 | TX01 | TS05 | Amoníaco o amonio en QueE y QueC |
| G7-Q03 | TX01 | TS07 | Representación del PTS |
| G7-Q07 | TX01 | TS05 | H⁺ en la ecuación de EC 1.1.1.83 |
| G9-Q01 | TX01 | TS05 | H⁺ de PurK y PurE |
| G7-Q01 | TX02 | TS03 | Identidad del anómero |
| G8-Q01 | TX02 | TS07 | Arquitectura de DapA y DapB |
| G4-Q02 | TB01 | TS06 | Forma química de CDP-glicerol |

**Especies especiales:**
- **R:** si representa una proteína o un polímero genérico (`C04261`, `C00615`, las especies poliméricas de G5), no se fuerza su equivalencia con una molécula pequeña de ChEBI.
- **Mo y Se** (`C18237`, `C21485`, `C19871`, `C05172`): se pueden investigar su identidad y su representación. La paridad de sus fórmulas no se interpreta como validación de la carga ni de la reacción.
- **PPI:** su carga es una cuestión independiente, vinculada a sus antecedentes en los bloques ATP y CDP (G10-Q01).
