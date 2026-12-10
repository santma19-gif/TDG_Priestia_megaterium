#!/usr/bin/env python3
"""Selección determinista del conjunto piloto de presencia/ausencia genómica.

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I \
        results/genome_comparison/pilot_presence_absence/scripts/01_select_pilot.py

Procedimiento
-------------
- Universo y categorías: results/genome_comparison/mmseqs/gene_categories_v3.tsv
  (columna `categoria`). Pares RBH: results/genome_comparison/mmseqs/RBH_A_forward.tsv
  (columnas NBRC_protein, DSM_protein).
- Longitudes: FASTA de proteínas originales (protein.faa de cada cepa).
- Clases de longitud (solo para estratificar y para el análisis descriptivo):
  corta < 100 aa; intermedia 100-299 aa; larga >= 300 aa.
- Cada estrato se ordena por protein_id y se muestrea con
  random.Random(f"{SEED}:{grupo}:{estrato}").sample(...). La semilla en texto
  hace que la selección sea reproducible entre ejecuciones y equipos.
- Los controles barajados son permutaciones de todos los residuos de proteínas
  RBH del propio piloto (se conserva exactamente la composición de aminoácidos).
  Se buscan contra el mismo genoma que su proteína original, en archivos aparte.

No sobrescribe: aborta si algún archivo de salida ya existe.
"""
import csv
import random
import sys
from collections import Counter
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

SEED = 20261107
PILOT = Path("results/genome_comparison/pilot_presence_absence")
OUT = PILOT / "inputs"
FAA = {
    "NBRC": Path("data/genomes/NBRC_15308/protein.faa"),
    "DSM": Path("data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa"),
}
V3 = Path("results/genome_comparison/mmseqs/gene_categories_v3.tsv")
RBH = Path("results/genome_comparison/mmseqs/RBH_A_forward.tsv")
CHROM = {"NBRC": "CP035094.1", "DSM": "CP001982.1"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}

OUTPUTS = {
    "set": OUT / "pilot_set.tsv",
    "q_NBRC": OUT / "queries_NBRC_to_DSM.faa",
    "q_DSM": OUT / "queries_DSM_to_NBRC.faa",
    "s_NBRC": OUT / "controls_shuffled_NBRC_to_DSM.faa",
    "s_DSM": OUT / "controls_shuffled_DSM_to_NBRC.faa",
    "s_tab": OUT / "controls_shuffled.tsv",
}


def length_class(n):
    if n < 100:
        return "corta"
    if n < 300:
        return "intermedia"
    return "larga"


def sample(items, k, group, stratum, note):
    items = sorted(items)
    if len(items) < k:
        sys.exit(f"ERROR: estrato {group}/{stratum} tiene {len(items)} < {k} elementos")
    rng = random.Random(f"{SEED}:{group}:{stratum}")
    return [(x, f"{note}; estrato={stratum}; n_estrato={len(items)}") for x in rng.sample(items, k)]


def main():
    for p in OUTPUTS.values():
        if p.exists():
            sys.exit(f"ERROR: {p} ya existe; no se sobrescribe.")

    seqs = {s: {r.id: r for r in SeqIO.parse(str(f), "fasta")} for s, f in FAA.items()}
    v3 = {}
    with open(V3) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            v3[(r["cepa"], r["protein_id"])] = r
    for (s, pid) in v3:
        if pid not in seqs[s]:
            sys.exit(f"ERROR: {s} {pid} de v3 no está en {FAA[s]}")

    def L(s, pid):
        return len(seqs[s][pid].seq)

    def ids(s, cat, chrom=None, replicon=None, lclass=None):
        out = []
        for (cs, pid), r in v3.items():
            if cs != s or r["categoria"] != cat:
                continue
            if chrom is True and r["replicon"] != CHROM[s]:
                continue
            if chrom is False and r["replicon"] == CHROM[s]:
                continue
            if replicon and r["replicon"] != replicon:
                continue
            if lclass and length_class(L(s, pid)) != lclass:
                continue
            out.append(pid)
        return out

    selected = []  # (cepa, pid, grupo, criterio, par_id, socio)

    # 1. Pares RBH (A-forward): 18 con NBRC cromosómica (6/6/6 por longitud NBRC) + 2 con NBRC plasmídica
    pairs = {}
    with open(RBH) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pairs[r["NBRC_protein"]] = r["DSM_protein"]
    for n, d in pairs.items():
        if v3[("NBRC", n)]["categoria"] != "RBH_compartido" or v3[("DSM", d)]["categoria"] != "RBH_compartido":
            sys.exit(f"ERROR: par RBH {n}-{d} no figura como RBH_compartido en v3")
    rbh_sel = []
    for lc in ("corta", "intermedia", "larga"):
        pool = [n for n in pairs if v3[("NBRC", n)]["replicon"] == CHROM["NBRC"] and length_class(L("NBRC", n)) == lc]
        rbh_sel += sample(pool, 6, "RBH", f"NBRC_cromosoma_{lc}", "par RBH_A_forward, NBRC cromosómica")
    pool = [n for n in pairs if v3[("NBRC", n)]["replicon"] != CHROM["NBRC"]]
    rbh_sel += sample(pool, 2, "RBH", "NBRC_plasmido", "par RBH_A_forward, NBRC plasmídica")
    for i, (n, crit) in enumerate(rbh_sel, 1):
        pid = f"RBH{i:02d}"
        selected.append(("NBRC", n, "control_RBH", crit, pid, pairs[n]))
        selected.append(("DSM", pairs[n], "control_RBH", crit, pid, n))

    # 2. Candidatos cromosómicos NBRC: 7/7/6
    cand = "sin_correspondencia_detectable"
    for lc, k in (("corta", 7), ("intermedia", 7), ("larga", 6)):
        for pid, crit in sample(ids("NBRC", cand, chrom=True, lclass=lc), k, "cand_NBRC_crom", lc, "candidata cromosómica NBRC"):
            selected.append(("NBRC", pid, "cand_NBRC_cromosoma", crit, "", ""))
    # 3. Candidatos DSM: 7/7/6
    for lc, k in (("corta", 7), ("intermedia", 7), ("larga", 6)):
        for pid, crit in sample(ids("DSM", cand, lclass=lc), k, "cand_DSM", lc, "candidata DSM (cromosoma)"):
            selected.append(("DSM", pid, "cand_DSM", crit, "", ""))
    # 4. Candidatos plasmídicos NBRC: 5 de CP035095 (2/2/1) + 1 de cada uno de los otros cinco plásmidos
    for lc, k in (("corta", 2), ("intermedia", 2), ("larga", 1)):
        for pid, crit in sample(ids("NBRC", cand, replicon="CP035095.1", lclass=lc), k, "cand_NBRC_plas", f"CP035095.1_{lc}", "candidata plasmídica NBRC"):
            selected.append(("NBRC", pid, "cand_NBRC_plasmido", crit, "", ""))
    for rep in ("CP035096.1", "CP035097.1", "CP035098.1", "CP035099.1", "CP035100.1"):
        for pid, crit in sample(ids("NBRC", cand, replicon=rep), 1, "cand_NBRC_plas", rep, "candidata plasmídica NBRC, 1 por plásmido"):
            selected.append(("NBRC", pid, "cand_NBRC_plasmido", crit, "", ""))
    # 5. correspondencia_parcial: NBRC 8 cromosómicas (3/3/2) + 2 plasmídicas; DSM 4/4/2
    par = "correspondencia_parcial"
    for lc, k in (("corta", 3), ("intermedia", 3), ("larga", 2)):
        for pid, crit in sample(ids("NBRC", par, chrom=True, lclass=lc), k, "parcial_NBRC", f"cromosoma_{lc}", "correspondencia_parcial NBRC"):
            selected.append(("NBRC", pid, "parcial_NBRC", crit, "", ""))
    for pid, crit in sample(ids("NBRC", par, chrom=False), 2, "parcial_NBRC", "plasmido", "correspondencia_parcial NBRC plasmídica"):
        selected.append(("NBRC", pid, "parcial_NBRC", crit, "", ""))
    for lc, k in (("corta", 4), ("intermedia", 4), ("larga", 2)):
        for pid, crit in sample(ids("DSM", par, lclass=lc), k, "parcial_DSM", lc, "correspondencia_parcial DSM"):
            selected.append(("DSM", pid, "parcial_DSM", crit, "", ""))

    keys = [(s, p) for s, p, *_ in selected]
    if len(keys) != len(set(keys)):
        sys.exit("ERROR: proteína seleccionada dos veces")

    with open(OUTPUTS["set"], "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protein_id", "cepa_origen", "genoma_destino", "replicon", "tipo_replicon", "longitud_aa",
                    "clase_longitud", "grupo", "categoria_v3", "locus_tag", "product", "par_RBH_id",
                    "socio_RBH_A_forward", "criterio_seleccion", "semilla"])
        for s, pid, g, crit, pair_id, partner in selected:
            r = v3[(s, pid)]
            w.writerow([pid, s, OTHER[s], r["replicon"], "cromosoma" if r["replicon"] == CHROM[s] else "plasmido",
                        L(s, pid), length_class(L(s, pid)), g, r["categoria"], r["locus_tag"], r["product"],
                        pair_id, partner, crit, SEED])
    for s in ("NBRC", "DSM"):
        recs = [seqs[s][pid] for cs, pid, *_ in selected if cs == s]
        SeqIO.write(recs, str(OUTPUTS[f"q_{s}"]), "fasta")

    # Controles barajados: 2 por clase de longitud y cepa, tomados de proteínas RBH del piloto
    # (NBRC: lado NBRC de pares impares; DSM: lado DSM de pares pares, para no barajar ambos miembros de un par)
    shuf_rows = []
    for s, parity in (("NBRC", 1), ("DSM", 0)):
        pool = [(pid, pair_id) for cs, pid, g, _, pair_id, _ in selected
                if g == "control_RBH" and cs == s and int(pair_id[3:]) % 2 == parity]
        recs = []
        for lc in ("corta", "intermedia", "larga"):
            sub = sorted(p for p in pool if length_class(L(s, p[0])) == lc)
            pick = random.Random(f"{SEED}:shuffle_pick:{s}:{lc}").sample(sub, min(2, len(sub)))
            for pid, pair_id in pick:
                res = list(str(seqs[s][pid].seq))
                random.Random(f"{SEED}:shuffle:{s}:{pid}").shuffle(res)
                sid = f"SHUF_{pid}"
                assert Counter(res) == Counter(str(seqs[s][pid].seq))
                recs.append(SeqRecord(Seq("".join(res)), id=sid, description=f"permutacion de {pid} ({s}) semilla {SEED}:shuffle:{s}:{pid}"))
                shuf_rows.append([sid, pid, s, OTHER[s], len(res), lc, pair_id, f"{SEED}:shuffle:{s}:{pid}"])
        SeqIO.write(recs, str(OUTPUTS[f"s_{s}"]), "fasta")
    with open(OUTPUTS["s_tab"], "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["control_id", "proteina_original", "cepa_origen", "genoma_destino", "longitud_aa",
                    "clase_longitud", "par_RBH_id", "semilla_permutacion"])
        w.writerows(shuf_rows)

    c = Counter((s, g) for s, _, g, *_ in selected)
    for k in sorted(c):
        print(*k, c[k], sep="\t")
    print("controles barajados:", len(shuf_rows))


if __name__ == "__main__":
    main()
