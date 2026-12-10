# Evidencia: verificaciones del verificador estructural (2026-11-13)

Esta carpeta conserva los registros y las líneas base de las ejecuciones de `structural_review/code/verify_structural.py`. Ninguno de estos archivos se modificó después de crearse. La secuencia completa está en `../CHANGELOG.md`, sección «Incidente y verificación retrospectiva».

## Las tres verificaciones

| # | Ejecución | Línea base | Resultado | Registro |
|---|---|---|---|---|
| 1 | **Original**, al cerrar la revisión estructural | `baseline_structural_original.txt` | 17 OK, 0 fallos | **El archivo auténtico no se conserva**: la ejecución 2 lo sobrescribió. Solo sobrevive su SHA-256, `04ea7eb248e6ff2afff3faac97df13cc5bd9a63854a50ba9bd581f1eee8f44ca`, registrado en las líneas base de la sesión tomadas antes de la revisión final y antes de la adenda de C16737 |
| 2 | **Posterior a los cambios de C16737**, sobre la línea base original | `baseline_structural_original.txt` | 15 OK, 2 fallos de comparación | `verification_log_post_C16737_2_fallos.txt` (SHA-256 `20433ee7…85ed9`) |
| 3 | **Retrospectiva, con la línea base ajustada** | `baseline_structural_adjusted.txt` | 17 OK, 0 fallos | `verification_log_retrospective_adjusted_baseline.txt` (SHA-256 `04ea7eb2…f44ca`) |

## Los dos fallos de la ejecución 2

- `09_registros_y_resultados_de_TX01_intactos`
- `10_sin_cambios_fuera_del_alcance`, sobre `tx01_chebi/tx01_chebi_report.md`

Los dos tienen la misma causa: la revisión final, autorizada, corrigió las líneas 38, 59, 88, 89 y 116 de ese informe después de que se tomara la línea base de la revisión estructural. El hash del informe pasó de `0ce2b4b3…dfe9` a `a4dd2ec6…6f7e`. Son fallos de comparación con una línea base anterior a esos cambios. No revelan ningún cambio no autorizado.

## La línea base ajustada

`baseline_structural_adjusted.txt` es idéntica a `baseline_structural_original.txt` salvo en una línea (la 1881): el hash de `tx01_chebi_report.md` pasa de `0ce2b4b3…` a `a4dd2ec6…`. Ese es el hash posterior a la revisión final, registrado en `../../CHANGELOG.md`. No se ajustó ningún otro archivo.

La comprobación del estado de Git usa `git_status_before_structural.txt`, que es la copia de la sesión tomada antes de la revisión estructural.

## Sobre la coincidencia de hash

El registro de la ejecución 3 tiene exactamente el mismo SHA-256 que el original. El verificador es determinista y su registro no lleva fecha, así que si todas las comprobaciones dan OK con los mismos detalles, produce los mismos bytes.

**Esto no significa que se haya recuperado el archivo original.** Es una ejecución nueva cuya salida coincide con el hash registrado. El archivo `structural_review/verification_log.txt` contiene ahora la salida de la ejecución 3.

## Archivos

| Archivo | SHA-256 |
|---|---|
| `baseline_structural_original.txt` | `30cd6fa974ebc8bdb25d9146aa86937463b357136e0d5550a9ede61b1b6c604b` |
| `baseline_structural_adjusted.txt` | `300af541c6aefe116ae29f3d3736c37cf5a8c98da879ceb71b3de3896e1c0b38` |
| `git_status_before_structural.txt` | `32b8ef3c36b0e936e7ea00b32e21f3d49dbdc509fcfc56cbfb512ecba07ce51a` |
| `verification_log_post_C16737_2_fallos.txt` | `20433ee74ae1fed01a10d2eb8a7ff059598d0a4f57e44fb2926687cbf9585ed9` |
| `verification_log_retrospective_adjusted_baseline.txt` | `04ea7eb248e6ff2afff3faac97df13cc5bd9a63854a50ba9bd581f1eee8f44ca` |
| `scope_check_log.txt` | Salida de `../code/verify_scope_retro.py`, la comprobación final del alcance |
