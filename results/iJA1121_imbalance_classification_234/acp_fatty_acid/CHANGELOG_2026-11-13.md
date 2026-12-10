# Registro de cambios de G1: corrección del 2026-11-13

- **Motivo:** revisión de consistencia de las conclusiones del informe externo, aprobada por el usuario.
- **Alcance:** redacción del informe, tres frases de dos tablas y el verificador. **Las cifras no cambian.** No se repitieron consultas externas ni análisis internos, y no se modificaron el SBML, los informes MEMOTE ni la clasificación original.
- **Versión anterior:** se conserva sin cambios en `superseded_2026-11-13/`. Contiene el informe, las tablas de `external/tables/`, `verification_log.txt`, `run_log.txt`, `manifest_sha256.tsv` y los dos scripts modificados, con los hashes previos en `hashes_before.txt`.

## Archivos modificados

| Archivo | SHA-256 anterior | SHA-256 nuevo | Cambio |
|---|---|---|---|
| `external_research_report.md` | `90e4b3ae…74ca7` | `e2009522…85a68` | Nota de corrección; «siguen a/sigue» → «coinciden con» en §2 (Q04) y §3 (`bm01535`); limitación nueva sobre BiGG; conclusiones de §7 reescritas; clasificación con las tres dimensiones separadas |
| `external/code/analyze_external.py` | `e541ce89…c6eb` | `500a00ee…37e5` | Textos de H1, Q04 y Q08 |
| `external/code/verify_external.py` | `7b01089b…4bc3` | `4b38d990…854c` | Siete comprobaciones nuevas de la corrección |
| `external/tables/hypothesis_evaluation.tsv` | `2e0e19a4…deec` | `681676ef…14dd` | H1: «expandidas = BiGG» limitado a las 8 de cadena recta consultadas; residuo de masa 0 en 17, con carga −1 en 2 |
| `external/tables/question_results.tsv` | `02416905…c6eb` | `ca4edfee…a5ca5` | Q04 y Q08: «siguen a» → «coinciden con»; se indica que la coincidencia no demuestra procedencia |

Las otras siete tablas de `external/tables/` se regeneraron y son idénticas byte a byte a la versión anterior. `verification_log.txt`, `run_log.txt` y `manifest_sha256.tsv` de `external/` se regeneran tras la corrección.

## Conclusiones: antes y después

| Antes | Después |
|---|---|
| 17 desbalances proceden de mezclar representaciones de ACP; KEGG y BiGG usan cada una de forma coherente | Las 20 contienen el fragmento. En 17 explica todo el desbalance **de masa**; en 15 también la carga (en `bm00688` y `bm00689` queda −1). La coincidencia con KEGG y BiGG está verificada en las 15 rectas y no demuestra procedencia; en biotina, las expandidas no se contrastaron con BiGG |
| Las reacciones KEGG equivalentes están balanceadas | 19 de 20 tienen equivalente KEGG y las 19 cierran con fórmulas KEGG |
| La condensación de biotina sigue la estequiometría de KEGG sin H⁺ | Coincide con KEGG R10115 y R10119, sin H⁺; su residuo se explica solo de forma probable |
| Las variantes NADH y NADPH corresponden a dos enzimas posibles, pero el GPR asigna ambas a *fabI* | Sin cambio de fondo; se precisa que ambas cepas tienen ortólogos de FabI y FabL |
| La lipoil sintasa del modelo actúa sobre otro sustrato | Se añade que el fragmento explica C, N, O y P en `bm00696`, pero no el residuo H+4 y carga +7, que sigue no resuelto |

## Cifras sin cambio

- Residuo de masa completamente explicado: 17.
- Explicación del desbalance: 15 Respaldada, 4 Probable, 1 No resuelto.
- Respaldo bioquímico: 19 Respaldado, 1 Parcial.
- Respaldo funcional: 20 Indirecto por homología, 0 validadas.
