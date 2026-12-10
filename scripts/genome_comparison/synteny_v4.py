"""
Sintenia lineal DSM 319 vs NBRC 15308 (versión 4).

Cambios respecto a synteny_v3.py:
  - Por defecto solo cromosoma contra cromosoma (--plasmidos para incluirlos).
  - Etiqueta de cada pista con cepa, replicón y tamaño.
  - Genes dibujados por hebra: mitad superior de la pista = hebra +, inferior = hebra −.
  - Bandas en dos colores: misma orientación (gris) e invertidas (morado),
    cada una con su escala de identidad.
  - Escala en Mb.
  - El BLAST se guarda en results/ y se reutiliza (ya no en /tmp).

Uso:
  python synteny_v4.py
  python synteny_v4.py --plasmidos
  python synteny_v4.py --min-len 5000
"""

import argparse
import shutil
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import pandas as pd
from pygenomeviz import GenomeViz
from pygenomeviz.parser import Genbank

CHROM = {"DSM": "CP001982.1", "NBRC": "CP035094.1"}
STRAIN = {"DSM": "P. megaterium DSM 319", "NBRC": "P. megaterium NBRC 15308"}

MIN_IDENT = 80
COLORS = {
    "compartido": "#b0b0b0",
    "ortologo_parcial": "#ff9f1c",
    "similar_sin_RBH": "#6a9fd8",
    "unico": "#d62728",
}
LABELS = {"compartido": "Compartido (RBH)", "ortologo_parcial": "Ortólogo parcial",
          "similar_sin_RBH": "Similar sin RBH", "unico": "Único"}
LINK_DIRECT = "#5a5a5a"     # misma orientación
LINK_INVERTED = "#7b3294"   # orientación invertida


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    p.add_argument("--plasmidos", action="store_true",
                   help="Incluir los plásmidos de NBRC")
    p.add_argument("--min-len", type=int, default=10000,
                   help="Longitud mínima (pb) de un alineamiento para dibujarlo")
    return p.parse_args()


def track_label(key, seqid2size):
    total = sum(seqid2size.values())
    reps = ", ".join(seqid2size)
    return f"{STRAIN[key]}\n{reps}  ·  {total / 1e6:.2f} Mb"


def main():
    args = parse_args()
    base = Path(args.base)
    gb_dir = base / "data/genomes/gbff_synteny"
    mm = base / "results/genome_comparison/mmseqs"
    outdir = base / "results/genome_comparison/synteny"
    outdir.mkdir(parents=True, exist_ok=True)

    gbk = {"DSM": Genbank(gb_dir / "DSM_319.gbff"),
           "NBRC": Genbank(gb_dir / "NBRC_15308.gbff")}

    cat = pd.read_csv(mm / "gene_categories_v2.tsv", sep="\t")
    cat_map = {k: dict(zip(cat[cat.cepa == k].protein_id, cat[cat.cepa == k].categoria_v2))
               for k in ("DSM", "NBRC")}

    sizes = {}
    for k in ("DSM", "NBRC"):
        s = gbk[k].get_seqid2size()
        sizes[k] = s if (args.plasmidos and k == "NBRC") else {CHROM[k]: s[CHROM[k]]}

    gv = GenomeViz(fig_width=16, fig_track_height=1.1, feature_track_ratio=0.45,
                   link_track_ratio=2.0, track_align_type="left")
    names = {}
    for k in ("DSM", "NBRC"):
        names[k] = track_label(k, sizes[k])
        track = gv.add_feature_track(names[k], sizes[k], labelsize=11, space=0.01,
                                     label_kws=dict(fontweight="bold"))
        for seqid, feats in gbk[k].get_seqid2features("CDS").items():
            if seqid not in sizes[k]:
                continue
            seg = track.get_segment(seqid)
            for c in COLORS:   # una llamada por categoría (más rápido)
                fs = [f for f in feats
                      if cat_map[k].get(f.qualifiers.get("protein_id", [""])[0], "unico") == c]
                if fs:
                    # "box": hebra + en la mitad superior, hebra − en la inferior
                    seg.add_features(fs, plotstyle="box", fc=COLORS[c], lw=0)

    # --- BLAST de ADN (DSM = query, NBRC = subject), guardado en results/ ----
    blast_tsv = outdir / "DSM_vs_NBRC_blastn.tsv"
    if not blast_tsv.exists():
        if shutil.which("blastn") is None:
            raise SystemExit("blastn no está instalado y no existe " + str(blast_tsv))
        fa = {k: outdir / f"{k}.fna" for k in gbk}
        for k in gbk:
            gbk[k].write_genome_fasta(fa[k])
        subprocess.run([
            "blastn", "-task", "megablast", "-query", str(fa["DSM"]),
            "-subject", str(fa["NBRC"]),
            "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length evalue bitscore",
            "-perc_identity", str(MIN_IDENT), "-evalue", "1e-10", "-out", str(blast_tsv),
        ], check=True)
        print(f"BLAST guardado: {blast_tsv}")
    else:
        print(f"Usando BLAST existente: {blast_tsv}")

    bl = pd.read_csv(blast_tsv, sep="\t", header=None,
                     names=["q", "qs", "qe", "s", "ss", "se", "pid", "len", "ev", "bits"])
    bl = bl[(bl.len >= args.min_len) & bl.q.isin(sizes["DSM"]) & bl.s.isin(sizes["NBRC"])]
    bl["invertido"] = (bl.qe - bl.qs) * (bl.se - bl.ss) < 0
    for _, h in bl.iterrows():
        # pyGenomeViz detecta la inversión por el orden de las coordenadas y usa
        # inverted_color en esos casos
        gv.add_link((names["DSM"], h.q, int(h.qs), int(h.qe)),
                    (names["NBRC"], h.s, int(h.ss), int(h.se)),
                    color=LINK_DIRECT, inverted_color=LINK_INVERTED,
                    v=float(h.pid), vmin=MIN_IDENT, vmax=100, curve=True)
    n_inv = int(bl.invertido.sum())
    print(f"Enlaces dibujados: {len(bl)} (misma orientación: {len(bl) - n_inv}, "
          f"invertidos: {n_inv}); MIN_LEN = {args.min_len} pb")

    gv.set_scale_xticks(labelsize=10, unit="Mb")
    gv.set_colorbar([LINK_DIRECT, LINK_INVERTED], vmin=MIN_IDENT, bar_height=0.35,
                    bar_label="Identidad (%)", bar_labelsize=10, tick_labelsize=8)
    fig = gv.plotfig()

    handles = [mpatches.Patch(color=COLORS[c], label=LABELS[c]) for c in COLORS]
    handles += [
        mlines.Line2D([], [], color=LINK_DIRECT, lw=6, alpha=0.7,
                      label="Alineamiento en la misma orientación"),
        mlines.Line2D([], [], color=LINK_INVERTED, lw=6, alpha=0.7,
                      label="Alineamiento invertido"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.22),
               ncol=3, frameon=False, fontsize=10)
    min_len_txt = f"{args.min_len:,}".replace(",", ".")
    fig.text(0.5, -0.44,
             "En cada pista, los genes de la hebra + están en la mitad superior y los de "
             f"la hebra − en la inferior. Alineamientos megablast ≥ {MIN_IDENT} % de "
             f"identidad y ≥ {min_len_txt} pb.",
             ha="center", fontsize=9, color="#444444")

    suffix = "_con_plasmidos" if args.plasmidos else ""
    for ext in ("png", "svg"):
        f = outdir / f"sintenia_v4{suffix}.{ext}"
        fig.savefig(f, dpi=300, bbox_inches="tight")
        print(f"Guardado: {f}")


if __name__ == "__main__":
    main()
