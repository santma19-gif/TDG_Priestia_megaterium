#!/usr/bin/env python3
"""Análisis completo de presencia/ausencia: preparación de entradas (1095 candidatas).

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I -B \
        results/genome_comparison/presence_absence_full/scripts/01_prepare_inputs.py

- Conjunto: todas las proteínas con categoria == sin_correspondencia_detectable en
  results/genome_comparison/mmseqs/gene_categories_v3.tsv (NBRC 733: 455 cromosómicas + 278 plasmídicas; DSM 362).
  Se comprueba que coinciden exactamente con results/genome_comparison/unique_genes/unique_*.faa.
- Grupos: cand_NBRC_cromosoma (CP035094.1), cand_NBRC_plasmido (CP035095.1-CP035100.1), cand_DSM (CP001982.1).
- Ruido individual: 10 permutaciones por proteína con la MISMA semilla que la verificación
  (random.Random(f"{SEED}:verif_null:{cepa}:{protein_id}:{k}")), de modo que las proteínas comunes con la
  verificación tienen permutaciones idénticas. Identificador: <protein_id>__permKK.

No sobrescribe: aborta si algún archivo de salida ya existe.
"""
import csv
import random
import sys
from pathlib import Path

from Bio import SeqIO

SEED = 20261107
NPERM = 10
F = Path("results/genome_comparison/presence_absence_full")
OUT = F / "inputs"
FAA = {"NBRC": Path("data/genomes/NBRC_15308/protein.faa"),
       "DSM": Path("data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa")}
UNIQUE = {"NBRC": Path("results/genome_comparison/unique_genes/unique_NBRC_15308.faa"),
          "DSM": Path("results/genome_comparison/unique_genes/unique_DSM_319.faa")}
V3 = Path("results/genome_comparison/mmseqs/gene_categories_v3.tsv")
CHROM = {"NBRC": "CP035094.1", "DSM": "CP001982.1"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
EXPECTED = {"cand_NBRC_cromosoma": 455, "cand_NBRC_plasmido": 278, "cand_DSM": 362}
OUTPUTS = {"set": OUT / "full_set.tsv",
           "q_NBRC": OUT / "queries_NBRC_to_DSM.faa", "q_DSM": OUT / "queries_DSM_to_NBRC.faa",
           "p_NBRC": OUT / "perm_NBRC_to_DSM.faa", "p_DSM": OUT / "perm_DSM_to_NBRC.faa"}
COLS = ["protein_id", "cepa_origen", "genoma_destino", "replicon", "tipo_replicon", "longitud_aa", "clase_longitud",
        "grupo", "conjunto", "categoria_v3", "locus_tag", "product", "socio_RBH_A_forward"]


def length_class(n):
    return "corta" if n < 100 else ("intermedia" if n < 300 else "larga")


def main():
    for f in OUTPUTS.values():
        if f.exists():
            sys.exit(f"ERROR: {f} ya existe; no se sobrescribe.")
    seqs = {s: {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(FAA[s], "fasta")} for s in FAA}
    uniq = {s: {r.id for r in SeqIO.parse(UNIQUE[s], "fasta")} for s in UNIQUE}
    rows = []
    with open(V3) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["categoria"] != "sin_correspondencia_detectable":
                continue
            s, pid = r["cepa"], r["protein_id"]
            if pid not in seqs[s]:
                sys.exit(f"ERROR: {pid} no está en {FAA[s]}")
            chrom = r["replicon"] == CHROM[s]
            grupo = "cand_DSM" if s == "DSM" else ("cand_NBRC_cromosoma" if chrom else "cand_NBRC_plasmido")
            L = len(seqs[s][pid])
            rows.append({"protein_id": pid, "cepa_origen": s, "genoma_destino": OTHER[s], "replicon": r["replicon"],
                         "tipo_replicon": "cromosoma" if chrom else "plasmido", "longitud_aa": L,
                         "clase_longitud": length_class(L), "grupo": grupo, "conjunto": "completo",
                         "categoria_v3": r["categoria"], "locus_tag": r["locus_tag"], "product": r["product"],
                         "socio_RBH_A_forward": r["socio_RBH_A_forward"]})
    for s in ("NBRC", "DSM"):
        ids = {r["protein_id"] for r in rows if r["cepa_origen"] == s}
        if ids != uniq[s]:
            sys.exit(f"ERROR: {s}: el conjunto v3 no coincide con {UNIQUE[s]} "
                     f"(solo v3: {len(ids - uniq[s])}; solo FASTA: {len(uniq[s] - ids)})")
    got = {g: sum(r["grupo"] == g for r in rows) for g in EXPECTED}
    if got != EXPECTED:
        sys.exit(f"ERROR: recuentos por grupo {got} distintos de {EXPECTED}")
    if len({r["protein_id"] for r in rows}) != len(rows):
        sys.exit("ERROR: identificadores repetidos")

    with open(OUTPUTS["set"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for s in ("NBRC", "DSM"):
        sub = [r["protein_id"] for r in rows if r["cepa_origen"] == s]
        with open(OUTPUTS[f"q_{s}"], "w") as fh:
            for pid in sub:
                fh.write(f">{pid}\n{seqs[s][pid]}\n")
        with open(OUTPUTS[f"p_{s}"], "w") as fh:
            for pid in sub:
                for j in range(NPERM):
                    res = list(seqs[s][pid])
                    random.Random(f"{SEED}:verif_null:{s}:{pid}:{j}").shuffle(res)
                    fh.write(f">{pid}__perm{j:02d}\n{''.join(res)}\n")
        print(s, "consultas", len(sub), "permutaciones", len(sub) * NPERM)
    print("total", len(rows), got)


if __name__ == "__main__":
    main()
