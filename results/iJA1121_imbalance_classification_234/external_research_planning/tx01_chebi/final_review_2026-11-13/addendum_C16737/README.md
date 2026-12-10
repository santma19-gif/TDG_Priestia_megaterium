# Adenda: aclaración de D2 y reclasificación de C16737 (2026-11-13)

- **Autorización del usuario (2026-11-13), texto literal:** «autorizar a Claude a actualizar únicamente la clasificación y documentación de C16737, registrar esta aclaración interpretativa y verificar que no se alteren las otras 34 especies.»
- **Pregunta pendiente (P4 de `../final_review_report.md`):** ¿el requisito de que la entrada de ChEBI tenga el mismo par fórmula-carga que el SBML forma parte de la condición de Documentada de D2?
- **Lectura de la autorización:** la autorización responde a esa pregunta. Se entiende que el requisito **no forma parte** de D2, porque es la única lectura con la que «actualizar la clasificación» de C16737 implica un cambio. Si la intención del usuario era otra, esta adenda debe revertirse; las copias previas están en `previous_versions/`.
- **Alcance:**
  - Solo C16737.
  - No se modificaron `planning_methodological_decisions.md`, el criterio 1.0, las tablas de TX01, `../../structural_review/` ni los registros archivados.
  - No se asignan niveles a las reacciones.
  - No se inició Rhea ni TX02.

## Aclaración interpretativa de D2

1. **Documentada** se refiere a la correspondencia de identidad KEGG→ChEBI. Según el texto de D2, «la referencia cruzada está corroborada por una estructura química y una estereoquímica compatibles».
2. La **correspondencia con la especie del SBML** (fórmula, carga y estado de protonación) es uno de los cinco aspectos que D2 manda registrar por separado. No es una condición del estado.
3. El requisito número 5 de `../../structural_review/README.md` (método, punto 6), «la entrada de ChEBI tiene el mismo par fórmula-carga que el SBML», fue una regla operativa de esa revisión. Desde esta adenda se interpreta como un aspecto registrado aparte. Ese README no se modificó, porque es el registro de lo que se aplicó en su fase.
4. La aclaración no cambia el estado de ninguna otra especie:
   - Las 25 Documentadas ya tenían el par del SBML registrado.
   - Las otras 4 Inferidas lo son porque les falta la referencia cruzada (C19848, C20239, C20247 y C20248), no por el par.
   - Las Provisionales y No establecidas lo son por motivos estructurales.

## C16737 (5-desoxi-D-glucuronato)

| Aspecto (D2) | Resultado | Fuente |
|---|---|---|
| Referencia cruzada | Recíproca: KEGG enlaza ChEBI 50923, y 50923 tiene `MANUAL_X_REF` a C16737 | `../../raw/kegg_compound__C16737.txt`, `../../raw/chebi__50923.json` |
| Estructura y estereoquímica | InChIKey idéntico: `HPITTXOWHLWIEK-IWGUZYHVSA-N` | `../../structural_review/d2_changes.tsv` |
| Identidad química | Corroborada | — |
| Fórmula y carga del SBML | C6H10O6, −1: la fórmula del ácido con la carga del anión | SBML, vía `../../species_chebi_mapping.tsv` |
| Formas registradas en ChEBI | Ácido C6H10O6/0 (50923) y anión C6H9O6/−1 (58852) | `../../species_forms.tsv` |
| Correspondencia con la especie del SBML | **No documentada en ChEBI.** Es una limitación de la representación del modelo, no de la identidad | — |
| **Estado D2** | **Inferida → Documentada (correspondencia KEGG→ChEBI)** | — |

## Archivos

| Archivo | Contenido |
|---|---|
| `d2_species_final.tsv` | Las 35 especies con sus estados D2 en cada fase (TX01, revisión estructural, revisión final y estado actual), el candidato preferido y si el par del SBML está registrado en ChEBI |
| `CHANGELOG.md` | Cambios, con los hashes de antes y después |
| `previous_versions/` | Copias de `final_review_report.md` y `decision_log.tsv` antes de esta adenda |
| `code/build_d2_final.py` | Genera `d2_species_final.tsv` a partir de las tablas archivadas |
| `code/verify_c16737.py`, `verification_log.txt` | Verificación |

## Reproducción

Desde la raíz del repositorio:

```bash
A=results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/final_review_2026-11-13/addendum_C16737
python3 -I -B $A/code/build_d2_final.py --out <archivo.tsv>
python3 -I -B $A/code/verify_c16737.py --baseline <sha256 previos> --git-before <git status previo> --obsidian-before <sha256 del vault>
```
