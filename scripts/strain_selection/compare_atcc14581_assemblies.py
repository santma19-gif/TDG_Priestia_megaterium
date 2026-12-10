#!/usr/bin/env python3
"""
Compara los distintos ensamblajes depositados en el NCBI para
Priestia megaterium ATCC 14581 / NBRC 15308, descargando cada uno
y evaluando su completitud genica con BUSCO (linaje bacillaceae_odb12).

Requisitos (deben estar en el PATH del entorno activo):
    - datasets   (NCBI Datasets CLI)
    - busco      (v6.x)

Uso:
    python3 compare_atcc14581_assemblies.py

Salida:
    ~/comparacion_ATCC14581/comparacion_busco.csv
    (una carpeta por accesion, con su descarga y su corrida de BUSCO)
"""

import csv
import os
import re
import subprocess
import zipfile
from pathlib import Path

# ---------------------------------------------------------------------
# Configuracion
# ---------------------------------------------------------------------

ASSEMBLIES = {
    "GCA_000832985.1": "ASM83298v1_LosAlamos_complete",
    "GCA_017086525.1": "ASM1708652v1_complete",
    "GCA_006094495.1": "ASM609449v1_referencia_ANI",
    "GCA_001591525.1": "ASM159152v1_draft",
    "GCA_000764085.1": "Bm14581_Illumina_draft",
    "GCA_900113355.1": "IMG_scaffold",
    "GCA_010671665.1": "ASM1067166v1",
    "GCA_031316695.1": "ASM3131669v1",
}

LINEAGE = "bacillaceae_odb12"
# Dataset ya descargado manualmente para LVN01; si no existe, BUSCO
# intentara descargarlo solo (y podria toparse con el mismo error de MD5).
LINEAGE_PATH = Path.home() / "busco_manual" / "bacillaceae_odb12"

WORKDIR = Path.home() / "comparacion_ATCC14581"
THREADS = "4"

# Rutas absolutas a los binarios de cada entorno conda, para no tener que
# fusionar los entornos "ncbi-datasets" y "busco" en uno solo.
# Ajusta estas dos lineas si tu instalacion de conda vive en otra ruta
# (por ejemplo ~/anaconda3/envs/... o ~/opt/miniconda3/envs/...).
CONDA_BASE = Path.home() / "miniconda3" / "envs"
DATASETS_ENV_DIR = CONDA_BASE / "ncbi-datasets"
BUSCO_ENV_DIR = CONDA_BASE / "busco"
DATASETS_BIN = DATASETS_ENV_DIR / "bin" / "datasets"
BUSCO_BIN = BUSCO_ENV_DIR / "bin" / "busco"


def env_for(conda_env_dir: Path) -> dict:
    """Copia el entorno de variables actual y antepone el PATH del entorno
    conda indicado, simulando 'conda activate' solo para este subproceso.
    Esto es necesario porque BUSCO (y otros paquetes con dependencias
    externas como hmmsearch o prodigal) buscan esos binarios en el PATH,
    no solo el propio interprete de Python."""
    env = os.environ.copy()
    env["PATH"] = f"{conda_env_dir / 'bin'}:{env.get('PATH', '')}"
    env["CONDA_PREFIX"] = str(conda_env_dir)
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    return env


def check_binaries():
    """Verifica que los binarios existan antes de arrancar, con un mensaje
    claro si las rutas no coinciden con la instalacion real."""
    missing = [p for p in (DATASETS_BIN, BUSCO_BIN) if not p.exists()]
    if missing:
        print("No se encontraron estos binarios en las rutas configuradas:")
        for p in missing:
            print(f"  - {p}")
        print(
            "\nBusca la ruta correcta con, por ejemplo:\n"
            "  conda env list\n"
            "  find ~/miniconda3/envs -maxdepth 3 -name datasets\n"
            "  find ~/miniconda3/envs -maxdepth 3 -name busco\n"
            "y ajusta CONDA_BASE, DATASETS_BIN y/o BUSCO_BIN al inicio del script."
        )
        raise SystemExit(1)


# ---------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------

def run(cmd, cwd=None, env=None):
    print(f"$ {' '.join(cmd)}")
    subprocess.run(cmd, check=True, cwd=cwd, env=env)


def download_genome(accession: str, dest_dir: Path) -> Path:
    """Descarga y descomprime el genoma; devuelve la ruta al FASTA."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    zip_path = dest_dir / f"{accession}.zip"

    if not zip_path.exists():
        run([
            str(DATASETS_BIN), "download", "genome", "accession", accession,
            "--include", "genome", "--filename", str(zip_path),
        ], env=env_for(DATASETS_ENV_DIR))

    extract_marker = dest_dir / "ncbi_dataset"
    if not extract_marker.exists():
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(dest_dir)

    fasta_dir = dest_dir / "ncbi_dataset" / "data" / accession
    fastas = list(fasta_dir.glob("*.fna"))
    if not fastas:
        raise FileNotFoundError(f"No se encontro FASTA para {accession} en {fasta_dir}")
    return fastas[0]


def run_busco(fasta: Path, out_name: str, out_dir: Path):
    """Corre BUSCO sobre un FASTA. Usa el dataset local si existe."""
    cmd = [
        str(BUSCO_BIN),
        "-i", str(fasta),
        "-m", "genome",
        "-o", out_name,
        "-c", THREADS,
        "-f",
    ]
    if LINEAGE_PATH.exists():
        cmd += ["-l", str(LINEAGE_PATH), "--offline"]
    else:
        cmd += ["-l", LINEAGE]

    run(cmd, cwd=out_dir, env=env_for(BUSCO_ENV_DIR))


def find_summary(out_dir: Path) -> Path:
    matches = list(out_dir.rglob("short_summary*.txt"))
    if not matches:
        raise FileNotFoundError(f"No se encontro short_summary en {out_dir}")
    return matches[0]


def parse_summary(summary_path: Path) -> dict:
    """Extrae C/S/D/F/M/n de la linea de resultados y contiguidad del bloque
    'Assembly Statistics' del short_summary.txt de BUSCO."""
    text = summary_path.read_text()
    result = {}

    m = re.search(
        r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)",
        text,
    )
    if m:
        result.update({
            "C": float(m.group(1)), "S": float(m.group(2)), "D": float(m.group(3)),
            "F": float(m.group(4)), "M": float(m.group(5)), "n": int(m.group(6)),
        })

    # El bloque de estadisticas usa lineas separadas por tab: "valor\tetiqueta"
    for raw_line in text.splitlines():
        parts = raw_line.strip().split("\t")
        if len(parts) < 2:
            continue
        value, label = parts[0].strip(), parts[-1].strip()
        if label == "Number of contigs":
            result["n_contigs"] = value
        elif label == "Contigs N50":
            result["n50"] = value
        elif label == "Total length":
            result["total_length"] = value

    return result


# ---------------------------------------------------------------------
# Flujo principal
# ---------------------------------------------------------------------

def main():
    check_binaries()
    WORKDIR.mkdir(exist_ok=True)
    results = []

    for accession, label in ASSEMBLIES.items():
        print(f"\n=== {accession} ({label}) ===")
        acc_dir = WORKDIR / accession
        row = {"accession": accession, "label": label}

        try:
            fasta = download_genome(accession, acc_dir)
            out_name = f"BUSCO_{accession}"
            run_busco(fasta, out_name, acc_dir)
            summary = find_summary(acc_dir / out_name)
            row.update(parse_summary(summary))
        except subprocess.CalledProcessError as e:
            print(f"  [ERROR] Fallo el proceso para {accession}: {e}")
            row["error"] = "fallo de comando (descarga o BUSCO)"
        except FileNotFoundError as e:
            print(f"  [ERROR] {e}")
            row["error"] = str(e)

        results.append(row)

    out_csv = WORKDIR / "comparacion_busco.csv"
    fieldnames = [
        "accession", "label", "n", "C", "S", "D", "F", "M",
        "n_contigs", "n50", "total_length", "error",
    ]
    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for r in results:
            writer.writerow(r)

    print(f"\nTabla comparativa guardada en: {out_csv}\n")
    print(f"{'accession':<18}{'label':<28}{'C%':>6}{'S%':>6}{'D%':>6}{'F%':>6}{'M%':>6}  n_contigs")
    for r in sorted(results, key=lambda r: r.get("C", -1), reverse=True):
        if "C" in r:
            print(
                f"{r['accession']:<18}{r['label']:<28}"
                f"{r['C']:>6}{r['S']:>6}{r['D']:>6}{r['F']:>6}{r['M']:>6}  "
                f"{r.get('n_contigs', '?')}"
            )
        else:
            print(f"{r['accession']:<18}{r['label']:<28}  [ERROR: {r.get('error')}]")


if __name__ == "__main__":
    main()
