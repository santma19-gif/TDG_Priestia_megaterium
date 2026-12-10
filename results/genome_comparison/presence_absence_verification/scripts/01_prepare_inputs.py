#!/usr/bin/env python3
"""Fase de verificación del protocolo de presencia/ausencia: preparación de entradas.

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I -B \
        results/genome_comparison/presence_absence_verification/scripts/01_prepare_inputs.py

Conjunto de verificación
------------------------
1. Las 110 proteínas del piloto (pilot_presence_absence/inputs/pilot_set.tsv), con su grupo original.
2. Controles RBH nuevos: 100 pares de RBH_A_forward.tsv con ambos miembros cromosómicos
   (NBRC CP035094.1, DSM CP001982.1), excluidos los pares del piloto, estratificados por la longitud
   de la proteína NBRC (corta < 100 aa: 34; intermedia 100-299: 33; larga >= 300: 33). Cada estrato
   se ordena por NBRC_protein y se muestrea con random.Random(f"{SEED}:verif_RBH:{estrato}").
   Cada par aporta dos consultas (NBRC -> genoma DSM y DSM -> genoma NBRC). Grupo: control_RBH_verif.
3. Ruido individual: 10 permutaciones de todos los residuos de cada consulta (composición idéntica),
   random.Random(f"{SEED}:verif_null:{cepa}:{protein_id}:{k}"). Identificador: <protein_id>__permKK.

No sobrescribe: aborta si algún archivo de salida ya existe.
"""
import csv
import random
import sys
from pathlib import Path

from Bio import SeqIO

SEED = 20261107
NPERM = 10
N_RBH = {"corta": 34, "intermedia": 33, "larga": 33}
V = Path("results/genome_comparison/presence_absence_verification")
OUT = V / "inputs"
PILOT_SET = Path("results/genome_comparison/pilot_presence_absence/inputs/pilot_set.tsv")
FAA = {"NBRC": Path("data/genomes/NBRC_15308/protein.faa"),
       "DSM": Path("data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa")}
V3 = Path("results/genome_comparison/mmseqs/gene_categories_v3.tsv")
RBH = Path("results/genome_comparison/mmseqs/RBH_A_forward.tsv")
CHROM = {"NBRC": "CP035094.1", "DSM": "CP001982.1"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
OUTPUTS = {"set": OUT / "verification_set.tsv",
           "q_NBRC": OUT / "queries_NBRC_to_DSM.faa", "q_DSM": OUT / "queries_DSM_to_NBRC.faa",
           "p_NBRC": OUT / "perm_NBRC_to_DSM.faa", "p_DSM": OUT / "perm_DSM_to_NBRC.faa"}
COLS = ["protein_id", "cepa_origen", "genoma_destino", "replicon", "tipo_replicon", "longitud_aa", "clase_longitud",
        "grupo", "conjunto", "categoria_v3", "locus_tag", "product", "socio_RBH_A_forward", "par_RBH_id", "criterio_seleccion"]


def length_class(n):
    return "corta" if n < 100 else ("intermedia" if n < 300 else "larga")


def main():
    for f in OUTPUTS.values():
        if f.exists():
            sys.exit(f"ERROR: {f} ya existe; no se sobrescribe.")
    seqs = {s: {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(FAA[s], "fasta")} for s in FAA}
    v3 = {}
    with open(V3) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            v3[(r["cepa"], r["protein_id"])] = r

    rows = []
    with open(PILOT_SET) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append({"protein_id": r["protein_id"], "cepa_origen": r["cepa_origen"], "genoma_destino": r["genoma_destino"],
                         "replicon": r["replicon"], "tipo_replicon": r["tipo_replicon"], "longitud_aa": r["longitud_aa"],
                         "clase_longitud": r["clase_longitud"], "grupo": r["grupo"], "conjunto": "piloto",
                         "categoria_v3": r["categoria_v3"], "locus_tag": r["locus_tag"], "product": r["product"],
                         "socio_RBH_A_forward": r["socio_RBH_A_forward"], "par_RBH_id": r["par_RBH_id"],
                         "criterio_seleccion": "conjunto piloto (110)"})
    pilot_ids = {r["protein_id"] for r in rows}

    pool = {k: [] for k in N_RBH}
    with open(RBH) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b = r["NBRC_protein"], r["DSM_protein"]
            va, vb = v3.get(("NBRC", a)), v3.get(("DSM", b))
            if not va or not vb:
                sys.exit(f"ERROR: par RBH {a}-{b} sin fila en gene_categories_v3.tsv")
            if va["replicon"] != CHROM["NBRC"] or vb["replicon"] != CHROM["DSM"]:
                continue
            if a in pilot_ids or b in pilot_ids:
                continue
            if va["socio_RBH_A_forward"] != b or vb["socio_RBH_A_forward"] != a:
                sys.exit(f"ERROR: par RBH {a}-{b} no coincide con socio_RBH_A_forward de v3")
            pool[length_class(len(seqs["NBRC"][a]))].append((a, b))
    k = 0
    for st, n in N_RBH.items():
        cand = sorted(pool[st])
        if len(cand) < n:
            sys.exit(f"ERROR: estrato {st} con {len(cand)} pares (< {n})")
        for a, b in random.Random(f"{SEED}:verif_RBH:{st}").sample(cand, n):
            k += 1
            pair = f"VRBH{k:03d}"
            for s, pid, partner in (("NBRC", a, b), ("DSM", b, a)):
                m = v3[(s, pid)]
                L = len(seqs[s][pid])
                rows.append({"protein_id": pid, "cepa_origen": s, "genoma_destino": OTHER[s], "replicon": m["replicon"],
                             "tipo_replicon": "cromosoma", "longitud_aa": L, "clase_longitud": length_class(L),
                             "grupo": "control_RBH_verif", "conjunto": "control_RBH_nuevo", "categoria_v3": m["categoria"],
                             "locus_tag": m["locus_tag"], "product": m["product"], "socio_RBH_A_forward": partner,
                             "par_RBH_id": pair, "criterio_seleccion": f"RBH cromosómico, estrato NBRC {st}, semilla {SEED}:verif_RBH:{st}"})

    ids = [r["protein_id"] for r in rows]
    if len(ids) != len(set(ids)):
        sys.exit("ERROR: identificadores repetidos en el conjunto de verificación")
    for r in rows:
        if r["protein_id"] not in seqs[r["cepa_origen"]]:
            sys.exit(f"ERROR: {r['protein_id']} no está en {FAA[r['cepa_origen']]}")
        if int(r["longitud_aa"]) != len(seqs[r["cepa_origen"]][r["protein_id"]]):
            sys.exit(f"ERROR: longitud de {r['protein_id']} no coincide con el FASTA")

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
    print("total", len(rows), "| por grupo:", {g: sum(r["grupo"] == g for r in rows) for g in sorted({r["grupo"] for r in rows})})


if __name__ == "__main__":
    main()
