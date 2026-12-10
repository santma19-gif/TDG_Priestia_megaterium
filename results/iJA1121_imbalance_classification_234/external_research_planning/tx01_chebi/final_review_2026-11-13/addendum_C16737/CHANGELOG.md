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

## Incidente y verificación retrospectiva (2026-11-13)

### Secuencia

1. **Verificación original de la revisión estructural.**
   - `structural_review/code/verify_structural.py` dio 17 OK y 0 fallos contra `baseline_structural_original.txt`.
   - El registro (`structural_review/verification_log.txt`, SHA-256 `04ea7eb2…f44ca`) quedó anotado en las líneas base de la sesión anteriores a la revisión final y a esta adenda.
2. **Cambios autorizados posteriores:**
   - **Revisión final:** corrigió `tx01_chebi_report.md` en las líneas 38, 59, 88, 89 y 116. Su hash pasó de `0ce2b4b3…dfe9` a `a4dd2ec6…6f7e` (`../CHANGELOG.md`).
   - **Esta adenda:** cambió `../final_review_report.md` y `../decision_log.tsv`, archivos que no existían en la línea base estructural.
3. **Ejecución con 2 fallos de comparación.**
   - Después de los cambios de C16737 volví a ejecutar el verificador estructural, sin cambiarlo, contra la línea base original, para comprobar que las fases anteriores seguían intactas.
   - Dio 15 OK y 2 fallos: `09_registros_y_resultados_de_TX01_intactos` y `10_sin_cambios_fuera_del_alcance`, los dos por `tx01_chebi_report.md`. La línea base era anterior a la corrección autorizada del informe.
   - La ejecución **sobrescribió** `structural_review/verification_log.txt`, porque la ruta del registro es fija. No estaba previsto.
   - A continuación, `code/verify_c16737.py` dio 14 OK y 2 fallos (07 y 12), por ese registro sobrescrito. Su `verification_log.txt` conserva ese resultado.
   - Un intento de reconstruir a mano el registro original fue bloqueado y no se completó. No se reconstruyó nada.
4. **Conservación (indicación del usuario, punto 1).** Antes de ejecutar nada más, el registro con los 2 fallos se copió a `structural_verification_evidence/verification_log_post_C16737_2_fallos.txt` (SHA-256 `20433ee7…85ed9`).
5. **Búsqueda del original (punto 2).** Se buscó un archivo con el SHA-256 `04ea7eb2…` en el directorio temporal de la sesión y en el repositorio. También se revisó el historial de Git, que no tiene commits de esta carpeta, y las instantáneas locales y Time Machine (`tmutil`, sin instantáneas y con el destino no disponible). **No existe una copia auténtica.** El original no se reconstruyó ni se da por recuperado.
6. **Línea base ajustada (punto 3).** `baseline_structural_adjusted.txt` cambia solo el hash de `tx01_chebi_report.md` al valor posterior a la revisión final. No se modificó ningún archivo de la fase estructural.
7. **Verificación retrospectiva (punto 4).**
   - El mismo verificador, sin cambios (SHA-256 del script igual al de la línea base), dio **17 OK y 0 fallos** contra la línea base ajustada.
   - Su registro se copió a `structural_verification_evidence/verification_log_retrospective_adjusted_baseline.txt`.
   - El SHA-256 del registro coincide con el del original, porque la salida es determinista y no lleva fecha (`structural_verification_evidence/README.md`). Es una ejecución nueva, no una recuperación.
8. **Comprobación del alcance (punto 7).** Se hizo con `code/verify_scope_retro.py`, cuyo resultado está en `structural_verification_evidence/scope_check_log.txt`.

### Tres resultados que deben distinguirse

| Resultado | Valor | Naturaleza |
|---|---|---|
| **TX01 final** (estado D2 actual) | 26 Documentada, 4 Inferida, 3 Provisional, 2 No establecida | Estado vigente después de la adenda de C16737 (`d2_species_final.tsv`) |
| **Revisión estructural original** | 17 OK, 0 fallos; estados D2 de 25 Documentada, 5 Inferida, 3 Provisional y 2 No establecida | Resultado histórico de esa fase. No se reinterpreta |
| **Verificación retrospectiva** | 17 OK, 0 fallos con la línea base ajustada | Confirma tres cosas. Aparte de las correcciones autorizadas de `tx01_chebi_report.md`, no cambió ninguno de los archivos que el verificador compara: TX01, la planificación y el resto del repositorio fuera de `structural_review/`. Las tablas estructurales se reproducen byte a byte. El estado de Git es el mismo |

### Archivos de este registro

- **Archivos de evidencia:** nuevos, en `structural_verification_evidence/`.
- **Script de comprobación del alcance:** nuevo, `code/verify_scope_retro.py`.
- **Este changelog:** se le añadió esta sección. La copia anterior está en `previous_versions/CHANGELOG_antes_incidente.md`.
- **`structural_review/verification_log.txt`:** se sobrescribió dos veces, primero en la ejecución 3 de la secuencia y después en la ejecución 7. Hoy contiene la salida de la verificación retrospectiva.
- **Planificación, D1–D4 y criterio 1.0:** sin cambios. Formalizar en D2 la aclaración de C16737 sigue siendo una decisión aparte.
