#!/usr/bin/env python3
"""
Lee comparacion_busco.csv (generado por compare_atcc14581_assemblies.py)
y grafica la comparacion de BUSCO entre los ensamblajes evaluados.

Uso:
    MPLBACKEND=Agg python3 grafico_desde_csv.py
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt

CSV_PATH = Path.home() / "comparacion_ATCC14581" / "comparacion_busco.csv"
OUT_PATH = Path.home() / "comparacion_ATCC14581" / "comparacion_grafico.png"

# Accession que se documento como elegida para reemplazar a LVN01.
# Cambia esto (o dejalo en None) segun lo que decidas.
ELEGIDO = "GCA_006094495.1"


def cargar_datos(csv_path: Path):
    filas = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row.get("error"):
                print(f"  (omitida {row['accession']}: {row['error']})")
                continue
            try:
                filas.append({
                    "accession": row["accession"],
                    "label": row["label"],
                    "S": float(row["S"]),
                    "D": float(row["D"]),
                    "F": float(row["F"]),
                    "M": float(row["M"]),
                    "n_contigs": row["n_contigs"],
                })
            except (KeyError, ValueError):
                print(f"  (fila con datos incompletos, omitida: {row})")
    return filas


def main():
    datos = cargar_datos(CSV_PATH)
    if not datos:
        raise SystemExit(f"No se encontraron filas validas en {CSV_PATH}")

    # Ordenar de mayor a menor completitud (S+D) para que se lea mejor
    datos.sort(key=lambda d: d["S"] + d["D"], reverse=True)

    etiquetas = []
    for d in datos:
        marca = "  *elegido*" if d["accession"] == ELEGIDO else ""
        etiquetas.append(f"{d['accession']}\n{d['label']}{marca}")

    S = [d["S"] for d in datos]
    D = [d["D"] for d in datos]
    F = [d["F"] for d in datos]
    M = [d["M"] for d in datos]

    capas = [
        ("Completos, una copia (S)", S, "#56B4E9"),
        ("Completos, duplicados (D)", D, "#3492C7"),
        ("Fragmentados (F)", F, "#F0E442"),
        ("Ausentes (M)", M, "#F04442"),
    ]

    fig, ax = plt.subplots(figsize=(9, 0.55 * len(datos) + 1.5))
    izq = [0] * len(datos)
    for nombre, vals, color in capas:
        ax.barh(etiquetas, vals, left=izq, label=nombre, color=color)
        izq = [l + v for l, v in zip(izq, vals)]

    for y, d in enumerate(datos):
        c_total = d["S"] + d["D"]
        ax.text(101, y, f"C: {c_total:.1f}%  |  {d['n_contigs']} contigs",
                va="center", fontsize=8.5)

    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("% de BUSCOs (bacillaceae_odb12)")
    ax.set_title("Comparación de ensamblajes: Priestia megaterium ATCC 14581 / NBRC 15308")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=4, frameon=False, fontsize=9)
    plt.tight_layout()

    OUT_PATH.parent.mkdir(exist_ok=True)
    plt.savefig(OUT_PATH, dpi=200, bbox_inches="tight")
    print(f"\nGrafica guardada en: {OUT_PATH}")


if __name__ == "__main__":
    main()
