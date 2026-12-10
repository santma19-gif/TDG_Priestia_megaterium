# TX01: informe de la revisión estructural

- **Fecha:** 2026-11-13.
- **Herramienta:** RDKit 2024.9.6, con InChI estándar, en el entorno aislado `.venv/` (`README.md`).
- **Etiquetas:** **[O]** observado en un registro; **[A]** cálculo o comparación estructural; **[I]** interpretación; **[P]** propuesta pendiente, no aplicada.
- No se asignan niveles a las reacciones. Según la regla D1, que una forma esté documentada no demuestra que su combinación represente la reacción.

## 1. Resultados generales

| Elemento | Resultado |
|---|---|
| Especies comparadas | 35 |
| Comparaciones | 86 (55 candidatos y 31 formas relacionadas) |
| Coincidencia completa | 32 |
| Constitución y estereoquímica idénticas, con distinta protonación | 28 |
| Constitución distinta | 5 |
| No evaluable | 21 (mol con R o entrada sin estructura) |
| Coincidencia parcial | 0 |
| Incompatibilidad estereoquímica | 0 |

**Especies con estereoquímica evaluable.** **[A]** El mol de KEGG especifica estereoquímica en 18 especies. En 15 de ellas la comparación fue posible, y en las 15 el bloque de estereoquímica coincide con el del candidato. En las otras 3 no fue posible:

- C18237: la entrada de ChEBI es de clase y no tiene estructura.
- C21485 y C19871: la constitución ya difiere.

De las 17 especies restantes, 15 no tienen estereoquímica y 2 (C04261 y C00615) contienen R.

## 2. Estados D2: antes y después

| Estado | TX01 | Después de la revisión |
|---|---|---|
| Documentada | 12 | **25** |
| Inferida | 18 | **5** |
| Provisional | 3 | 3 |
| No establecida | 2 | 2 |

### Especies que pasan de Inferida a Documentada (13)

C16241, C05924, C04349, C00497, C04462, C01028, C15667, C01368, C05822, C03427, C04217, C00296 y C05770.

**Motivo común [A].** Las 13 cumplen los cinco requisitos:

- El candidato está enlazado desde KEGG.
- ChEBI enlaza de vuelta a KEGG.
- El InChIKey calculado desde el mol de KEGG es idéntico al de ChEBI, incluido el bloque de estereoquímica.
- La entrada de ChEBI tiene el mismo par fórmula-carga que el SBML.

C04217 tiene geometría de dobles enlaces; las demás tienen estereocentros. Los InChIKey de cada especie están en `d2_changes.tsv`.

### Especies reevaluadas que siguen en Inferida (2)

- **C19848 → CHEBI:62728.** **[A]** El InChIKey coincide por completo. **[O]** El candidato procede de una búsqueda, y no hay referencia cruzada en ninguna dirección. Falta un requisito documental, no estructural.
- **C16737 → CHEBI:50923.** **[A]** El InChIKey coincide por completo con el ácido. **[O]** El par del SBML, C6H10O6 con carga −1, no corresponde a ninguna forma registrada en ChEBI.
  - **[I]** La identidad del compuesto está corroborada; lo que no está registrado es la representación que usa el modelo.
  - Véase la propuesta P4.

### Especies en Inferida que no se reevaluaron (3)

C20239, C20247 y C20248. TX01 las dejó en Inferida por proceder de búsquedas, no por la estereoquímica, así que esta revisión no las cubre. C20248 se trata en la sección 4.

Las especies en Provisional (C18237, C04261 y C00615) y en No establecida (C21485 y C19871) no cambian.

## 3. Tautomería: C01028, C03557 y C05172

| Especie | Par del SBML | Tautómeros en ChEBI | ¿Mismo InChIKey? | Relación en ChEBI | Tautómero que dibuja KEGG |
|---|---|---|---|---|---|
| C01028 | C6H14N2O3, 0 | 16570, forma neutra; 57820, zwitterión | Sí | «is tautomer of» | 16570 |
| C03557 | C2H8NO3P, 0 | 15573, ácido; 57418, zwitterión | Sí | «is tautomer of» | 15573 |
| C05172 | H3PO3Se, 0 | 29269, `OP(O)(O)=[Se]`; 64331, `O=P(O)(O)[SeH]` | Sí | Ninguna registrada | 64331 |

- **[A]** En los tres casos, las dos formas tienen el mismo InChIKey y el mismo par fórmula-carga. Los SMILES canónicos con cargas sí las distinguen.
- **[O]** El mol de KEGG coincide con uno de los dos tautómeros en cada caso.
- **[I]** Que KEGG dibuje una forma describe la representación de KEGG. No indica qué tautómero quiso representar el modelo, porque el SBML solo tiene el identificador KEGG, la fórmula y la carga.

**Conclusión.** Las tres quedan como **correspondencia no discriminada**: el SBML es compatible con los dos tautómeros y no se elige ninguno.

- **C01028** pasa a Documentada respecto de CHEBI:16570, porque es la correspondencia KEGG→ChEBI. Esa correspondencia no resuelve el tautómero: con respecto al SBML, 16570 y 57820 siguen sin discriminarse.
- **C03557 y C05172** ya estaban en Documentada en TX01 y no se reevaluaron.

La tautomería no se confundió con la protonación: los pares conjugados ácido–base, que tienen distinta carga, están en `structural_comparison.tsv`, no en `tautomer_review.tsv`.

## 4. Otros hallazgos

- **C20248.** **[A]** El mejor candidato que eligió TX01, CHEBI:179152 (2 estrellas), tiene otro bloque de constitución: `WUOUUTDOPPNBHW` frente a `XIUIRSLBMMTDSK` en KEGG. El grafo de átomos pesados de TX01 los había considerado iguales. La forma relacionada CHEBI:61125, que está curada y es el ácido conjugado de 61036, coincide por completo.
  - **[I]** El candidato adecuado parece ser 61125, no 179152.
  - Véase la propuesta P1.
- **C21485 y C19871.** **[A]** Se confirma que la constitución es distinta, con un O más en las formas Mo(VI) de ChEBI.
- **C18237, C04261 y C00615:** no evaluables. Sus limitaciones de D4 se mantienen.

## 5. Limitaciones

1. Una especie con R o sin estructura en ChEBI no se puede evaluar con un conversor.
2. El InChI estándar no distingue tautómeros, y el SBML tampoco. La ambigüedad de las tres especies de la sección 3 no se puede resolver con estas fuentes. Haría falta saber qué forma usa la reacción curada, lo que corresponde a Rhea, que no se consultó.
3. Las comparaciones dependen de los mol de KEGG y de los InChIKey de ChEBI archivados el 2026-11-13. No se volvió a consultar ninguna fuente.
4. Que la identidad química esté documentada no informa sobre las ecuaciones (D1). No se asignan niveles a las reacciones.
5. Las especies con Mo y Se conservan sus limitaciones de D4.

## 6. Propuestas pendientes (no aplicadas)

- **P1. C20248.** Sustituir CHEBI:179152 por CHEBI:61125 como mejor candidato en una revisión de TX01. Su estado seguiría en Inferida por el origen en una búsqueda, salvo que se confirme el enlace con KEGG.
- **P2. C05172.** TX01 la registra como Documentada con «29269 / 64331». A nivel de tautómero, el mol de KEGG solo coincide con 64331. Habría que decidir si el registro debe señalarlo.
- **P3.** La línea 116 de `../tx01_chebi_report.md` es inexacta: la matriz nunca contuvo la cifra de 41. No se modificó porque es un resultado de TX01 (`../../CHANGELOG_2026-11-13_inventario_35.md`).
- **P4. C16737.** Decidir si D2 se refiere solo a la identidad KEGG→ChEBI, en cuyo caso pasaría a Documentada, o si también exige que el par del SBML esté registrado, en cuyo caso seguiría en Inferida.
- **P5.** Excluir `.venv/` (174 MB) del control de versiones.

## 7. Conclusiones

1. **[A]** El conversor permitió comparar la estereoquímica de 15 especies. Coincidió en las 15, sin ninguna incompatibilidad.
2. **[A]** 13 especies pasan de Inferida a Documentada. Las 2 reevaluadas que siguen en Inferida tienen la estructura confirmada, pero les falta un requisito documental.
3. **[I]** La ambigüedad tautomérica de C01028, C03557 y C05172 no se puede resolver con el SBML. Queda como correspondencia no discriminada.
4. **[A]** Apareció un hallazgo nuevo: la constitución de CHEBI:179152 no coincide con la de C20248 (P1).
5. Se terminó esta fase. No se inició Rhea ni TX02.
