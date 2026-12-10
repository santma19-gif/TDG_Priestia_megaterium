# Registro de cambios: adenda de C16737, 2026-11-13

Este registro recoge la reclasificación de C16737 que autorizó el usuario (véase `README.md`).

## Archivos modificados

| Archivo | SHA-256 antes | SHA-256 después | Cambio |
|---|---|---|---|
| `../final_review_report.md` | `450484166e7e57be1afd411094c2a281ea35791d3dc57bb10a7fd2c62aaf8e73` | `da98e01cb54ec1671de7289417b64d723a1dbdfbc9c31b41f41e2f04fbc8b083` | Cuatro cambios, explicados abajo. El texto anterior se conserva |
| `../decision_log.tsv` | `1d172d61ab6216237547e16c602d15168cb50825b6936172e8964cf34c7e3216` | `1aacdd859c691ada71ca98965189e51770c566584eaf7f56147ffe1527876c86` | Se añadió la fila `P4-actualización-2026-11-13`. Las 6 filas anteriores no cambian |

Los cuatro cambios de `final_review_report.md` son:

1. **Línea 15:** se añadió el nuevo estado de C16737 a la fila P4 de la tabla resumen.
2. **Líneas 20 y 21:** nota fechada con los totales actuales.
3. **Línea 97:** nota fechada en la sección P4.
4. **Línea 109:** se tacha la limitación 2 y se marca como resuelta.

Las copias anteriores de los dos archivos están en `previous_versions/`.

## Archivos creados

- `README.md`
- `CHANGELOG.md`
- `d2_species_final.tsv` (SHA-256 `f308eaae57f24e777d4294178cfc312c41e42e8fecf9276222b22f6176708d6a`)
- `code/build_d2_final.py`
- `code/verify_c16737.py`
- `verification_log.txt`
- `previous_versions/final_review_report.md`
- `previous_versions/decision_log.tsv`

## Cambio de estado

| Especie | Antes | Después | Motivo |
|---|---|---|---|
| C16737 | Inferida | Documentada (correspondencia KEGG→ChEBI) | Aclaración autorizada: D2 se refiere a la identidad KEGG→ChEBI, y el par del SBML se registra aparte |

**Totales D2:** antes, 25 Documentada, 5 Inferida, 3 Provisional y 2 No establecida. Después, 26 Documentada, 4 Inferida, 3 Provisional y 2 No establecida.

## Archivos que no se modificaron

- Ninguna tabla de TX01 ni ningún registro de `raw/`.
- La revisión estructural, incluidos `d2_changes.tsv` y su `README.md`, que conservan la regla tal como se aplicó.
- `tx01_chebi_report.md`: su fila de C16737 registra el estado de TX01, que es histórico.
- La planificación, D1–D4 y el criterio 1.0.
