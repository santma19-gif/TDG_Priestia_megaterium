"""
Sintenia a nivel de gen: posición de cada par ortólogo (compartido) en ambos cromosomas.

Cada punto es un par RBH compartido:
  eje x = posición del gen en DSM 319, eje y = posición del ortólogo en NBRC 15308.
  - Si el orden de los genes se conserva, los puntos forman una diagonal.
  - Un punto fuera de la diagonal es un gen en otra posición.
  - El color indica si los dos genes están en la misma hebra o en hebras opuestas
    (cambio de dirección).

Entradas:
  results/genome_comparison/mmseqs/gene_categories_v2.tsv
  results/genome_comparison/mmseqs/RBH.tsv
  data/genomes/gbff_synteny/{DSM_319,NBRC_15308}.gbff

Salidas (results/genome_comparison/synteny/):
  pares_ortologos_posicion.tsv     todos los pares con posición y hebra en cada cepa
  pares_hebra_opuesta.tsv          solo los pares en hebras opuestas
  sintenia_genes_dotplot.png/.svg  figura

Uso:
  python synteny_genes_dotplot.py
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from Bio import SeqIO

CHROM = {"DSM": "CP001982.1", "NBRC": "CP035094.1"}
MIN_ID, MIN_COV = 30, 80          # mismo criterio de "compartido" que classify_genes.py
COLOR_SAME = "#8c8c8c"
COLOR_OPP = "#7b3294"             # mismo morado que las bandas invertidas de synteny_v4


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    return p.parse_args()


def cds_positions(gbff, cepa):
    rows = []
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "protein_id" in f.qualifiers:
                rows.append({"protein_id": f.qualifiers["protein_id"][0],
                             f"{cepa}_replicon": rec.id,
                             f"{cepa}_locus_tag": f.qualifiers.get("locus_tag", [""])[0],
                             f"{cepa}_start": int(f.location.start) + 1,
                             f"{cepa}_end": int(f.location.end),
                             f"{cepa}_strand": "+" if f.location.strand == 1 else "-",
                             f"{cepa}_product": f.qualifiers.get("product", [""])[0]})
    return pd.DataFrame(rows)


def main():
    args = parse_args()
    base = Path(args.base)
    mm = base / "results/genome_comparison/mmseqs"
    gb = base / "data/genomes/gbff_synteny"
    out = base / "results/genome_comparison/synteny"
    out.mkdir(parents=True, exist_ok=True)

    rbh = pd.read_csv(mm / "RBH.tsv", sep="\t")
    rbh = rbh[(rbh.pident_forward >= MIN_ID)
              & (rbh.NBRC_coverage_forward_pct >= MIN_COV)
              & (rbh.DSM_coverage_forward_pct >= MIN_COV)]
    pairs = rbh[["DSM_protein", "NBRC_protein", "pident_forward"]].rename(
        columns={"pident_forward": "identidad_pct"})

    dsm = cds_positions(gb / "DSM_319.gbff", "DSM").rename(columns={"protein_id": "DSM_protein"})
    nbrc = cds_positions(gb / "NBRC_15308.gbff", "NBRC").rename(
        columns={"protein_id": "NBRC_protein"})
    pairs = pairs.merge(dsm, on="DSM_protein", how="left").merge(nbrc, on="NBRC_protein",
                                                                 how="left")
    pairs["misma_hebra"] = pairs.DSM_strand == pairs.NBRC_strand

    n_total = len(pairs)
    chrom = pairs[(pairs.DSM_replicon == CHROM["DSM"]) & (pairs.NBRC_replicon == CHROM["NBRC"])]
    n_out = n_total - len(chrom)
    opp = chrom[~chrom.misma_hebra]

    cols = ["DSM_locus_tag", "DSM_protein", "DSM_start", "DSM_end", "DSM_strand",
            "NBRC_locus_tag", "NBRC_protein", "NBRC_replicon", "NBRC_start", "NBRC_end",
            "NBRC_strand", "misma_hebra", "identidad_pct", "DSM_product", "NBRC_product"]
    pairs.sort_values("DSM_start")[cols].to_csv(out / "pares_ortologos_posicion.tsv",
                                                sep="\t", index=False)
    opp.sort_values("DSM_start")[cols].to_csv(out / "pares_hebra_opuesta.tsv",
                                              sep="\t", index=False)

    # --- Figura ---------------------------------------------------------------
    same = chrom[chrom.misma_hebra]
    fig, ax = plt.subplots(figsize=(7.5, 7.5))
    ax.scatter(same.DSM_start / 1e6, same.NBRC_start / 1e6, s=3, c=COLOR_SAME,
               linewidths=0, label=f"Misma hebra (n = {len(same):,})".replace(",", "."))
    ax.scatter(opp.DSM_start / 1e6, opp.NBRC_start / 1e6, s=14, c=COLOR_OPP,
               edgecolors="white", linewidths=0.4,
               label=f"Hebra opuesta (n = {len(opp):,})".replace(",", "."))
    ax.set_xlabel(f"Posición en DSM 319, {CHROM['DSM']} (Mb)")
    ax.set_ylabel(f"Posición en NBRC 15308, {CHROM['NBRC']} (Mb)")
    ax.set_title("Posición de los genes ortólogos (pares RBH compartidos)", fontsize=11)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(color="#ececec", linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="upper left", markerscale=2)
    fig.text(0.01, 0.005,
             "Cada punto es un par de ortólogos. Diagonal: orden conservado; punto fuera de "
             "la diagonal: gen en otra posición.\nPares fuera de los cromosomas "
             f"(plásmidos de NBRC) no graficados: {n_out}.",
             fontsize=7.5, color="#555555")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("png", "svg"):
        f = out / f"sintenia_genes_dotplot.{ext}"
        fig.savefig(f, dpi=300, bbox_inches="tight")
        print(f"Guardado: {f}")

    print(f"\nPares compartidos: {n_total} (cromosoma–cromosoma: {len(chrom)}; "
          f"con un gen en plásmido: {n_out})")
    print(f"Misma hebra: {len(same)}  |  Hebra opuesta: {len(opp)}")
    print(f"Tablas: {out / 'pares_ortologos_posicion.tsv'}\n        "
          f"{out / 'pares_hebra_opuesta.tsv'}")


if __name__ == "__main__":
    main()
