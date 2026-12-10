"""Utilidades comunes de la comparación gapseq DSM 319 vs iJA1121.

Ningún script de esta carpeta modifica los archivos de entrada: los modelos
se leen desde ``models/`` y todas las salidas se escriben en
``results/model_comparison_DSM319/{tables,reports}``.
"""
import csv
import hashlib
import platform
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import cobra
import optlang

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
TABLES = OUT / "tables"
REPORTS = OUT / "reports"

GAPSEQ_SBML = ROOT / "models/gapseq/DSM_319_gapseq.xml"
GAPSEQ_DRAFT = ROOT / "results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic-draft.xml"
GAPSEQ_MEDIUM_CSV = ROOT / "results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic-medium.csv"
PYRODIGAL_GFF = ROOT / "results/gapseq/DSM_319/GCA_000025805.1_ASM2580v1_genomic.gff"
IJA_SBML = ROOT / "models/iJA1121/41598_2019_55041_MOESM2_ESM.xml"
NCBI_GFF = ROOT / "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"

GROWTH_TOL = 1e-6  # crecimiento por debajo de este valor se considera nulo


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Logger:
    """Imprime y guarda el registro de ejecución en reports/<name>_log.txt."""

    def __init__(self, name, inputs):
        self.path = REPORTS / f"{name}_log.txt"
        self.lines = []
        self(f"script: {name}")
        self(f"inicio (UTC): {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
        self(f"python {platform.python_version()} | cobra {cobra.__version__} | optlang {optlang.__version__}")
        for p in inputs:
            shown = p.relative_to(ROOT) if p.is_relative_to(ROOT) else p  # rutas externas en absoluto
            self(f"entrada: {shown} | sha256 {sha256(p)}")
        self("")

    def __call__(self, *args):
        line = " ".join(str(a) for a in args)
        print(line)
        self.lines.append(line)

    def save(self):
        self(f"fin (UTC): {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
        self.path.write_text("\n".join(self.lines) + "\n", encoding="utf-8")


def write_tsv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def load(path):
    return cobra.io.read_sbml_model(str(path))


def load_models():
    return load(GAPSEQ_SBML), load(IJA_SBML)


def reaction_category(model, rxn):
    """Categoría estructural con la misma definición para ambos modelos."""
    if rxn in model.exchanges:
        return "intercambio"
    if rxn in model.demands:
        return "demanda"
    if rxn in model.sinks:
        return "sumidero"
    if rxn.objective_coefficient != 0 or rxn.id in ("bio1", "biomass"):
        return "biomasa"
    if len({m.compartment for m in rxn.metabolites}) > 1:
        return "transporte"
    return "interna"


def base_metabolite_id(met_id):
    """Quita el sufijo de compartimento: 'cpd00027_e0' -> 'cpd00027', 'GLC[e]' -> 'GLC'."""
    return re.sub(r"(\[\w+\]|_[a-z]\d)$", "", met_id)


VALID_IJA_GENE = re.compile(r"^BMD_\d{4}$")
