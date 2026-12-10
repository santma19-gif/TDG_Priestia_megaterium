# kegg_association: asociación con rutas KEGG (información existente)

- **Fecha:** 2026-11-25
- **Conjunto:** las 1095 proteínas `sin_correspondencia_detectable`.
- **Fuentes:** NCBI (Parte 1), eggNOG-mapper 2.1.13 (KO, rutas y módulos) y `eggnog/kegg_br08901.json`, todas locales.
- **Criterios:** las hipotéticas NCBI no se asocian a ninguna ruta; el locus (bloque de candidatas contiguas) es información complementaria. El informe completo está en `reports/kegg_association_report.md`.

## Ejecución

```bash
cd /Volumes/TDG_SSD/TDG_Priestia_megaterium
/Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
    results/genome_comparison/kegg_association/scripts/kegg_association.py
```

- **Dependencias:** solo la biblioteca estándar de Python 3.11.
- **No sobrescribe:** el script se detiene si `tables/` o `reports/` tienen contenido.
- **Pruebas:** la variable `KA_OUT` desvía la salida a otra carpeta y solo se usó para pruebas fuera del repositorio.

La tabla de archivos está en el §4 del informe.
