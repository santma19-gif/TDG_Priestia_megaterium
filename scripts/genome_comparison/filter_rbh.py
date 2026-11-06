"""Filtra los RBH NBRC 15308 – DSM 319 con el criterio A-forward.

Implementación posterior de reproducibilidad (2026-11-05). El filtrado histórico
se ejecutó de forma interactiva y está documentado en
docs/genome_comparison/2026-11-05_procedimientos_RBH_A_B.md.

Criterio A-forward: los umbrales se aplican DESPUÉS de identificar los RBH y
solo con las métricas del alineamiento NBRC → DSM:

    pident_forward             >= 30   identidad (%)
    NBRC_coverage_forward_pct  >= 80   cobertura de la consulta (NBRC)
    DSM_coverage_forward_pct   >= 80   cobertura del objetivo (DSM)

Equivalencia con los nombres de columna de la primera versión de RBH.tsv:
pident_NBRC_to_DSM, qcov_pct_NBRC_to_DSM y tcov_pct_NBRC_to_DSM.

No usa las métricas *_reverse (eso sería A-ambas) ni filtra antes de
seleccionar los mejores hits (eso sería B).

Entrada:  results/genome_comparison/mmseqs/RBH.tsv  (generado por analyze_rbh.py)
Salida:   results/genome_comparison/mmseqs/RBH_A_forward.tsv

No requiere FASTA ni volver a ejecutar MMseqs2.
"""

from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MM = ROOT / "results/genome_comparison/mmseqs"
RBH_FILE = MM / "RBH.tsv"
OUT_FILE = MM / "RBH_A_forward.tsv"

# Umbrales A-forward (porcentajes, comparación inclusiva).
MIN_IDENTITY = 30
MIN_COVERAGE = 80

# Tamaño documentado del conjunto de referencia A-forward.
EXPECTED_PAIRS = 4500

FILTER_COLUMNS = [
    "pident_forward",
    "NBRC_coverage_forward_pct",
    "DSM_coverage_forward_pct",
]
PAIR = ["NBRC_protein", "DSM_protein"]


def main():
    # Se lee todo como texto para que las filas seleccionadas se escriban
    # exactamente como están en RBH.tsv (sin redondeos al releer decimales).
    rbh = pd.read_csv(RBH_FILE, sep="\t", dtype=str, keep_default_na=False)

    missing = [c for c in PAIR + FILTER_COLUMNS if c not in rbh.columns]
    if missing:
        sys.exit(f"ERROR: faltan columnas en {RBH_FILE.name}: {missing}")
    if (rbh[FILTER_COLUMNS] == "").any().any():
        sys.exit("ERROR: hay valores faltantes en las columnas del filtro.")
    if rbh.duplicated(PAIR).any():
        sys.exit("ERROR: RBH.tsv contiene pares duplicados.")

    # Solo las columnas del filtro se convierten a número.
    metrics = rbh[FILTER_COLUMNS].astype(float)

    # Los tres criterios deben cumplirse simultáneamente (dirección NBRC → DSM).
    keep = (
        (metrics["pident_forward"] >= MIN_IDENTITY)
        & (metrics["NBRC_coverage_forward_pct"] >= MIN_COVERAGE)
        & (metrics["DSM_coverage_forward_pct"] >= MIN_COVERAGE)
    )
    selected = rbh[keep]  # conserva todas las columnas, su orden y sus valores

    n_in, n_sel = len(rbh), len(selected)
    print(f"RBH de entrada:       {n_in}")
    print(f"Pares seleccionados:  {n_sel}")
    print(f"Pares descartados:    {n_in - n_sel}")

    # Comprobaciones antes de escribir la salida.
    if selected.duplicated(PAIR).any():
        sys.exit("ERROR: el resultado contiene pares duplicados.")
    if selected["NBRC_protein"].duplicated().any() or selected["DSM_protein"].duplicated().any():
        sys.exit("ERROR: una proteína aparece en más de un par.")
    if n_sel != EXPECTED_PAIRS:
        sys.exit(f"ERROR: se esperaban {EXPECTED_PAIRS} pares y se obtuvieron {n_sel}.")

    selected.to_csv(OUT_FILE, sep="\t", index=False)
    print(f"Comprobaciones superadas. Salida: {OUT_FILE.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
