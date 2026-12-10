"""
Mapa circular del genoma de NBRC 15308 frente a DSM 319 (pyCirclize).

Anillos, de afuera hacia adentro:
  1. Escala en Mb.
  2. CDS de la hebra +  (coloreados por categoría de gene_categories_v2.tsv)
  3. CDS de la hebra -  (ídem)
  4. Bloques de genes no compartidos (gene_blocks.tsv)
  5. Regiones de NBRC con alineamiento de ADN en DSM (megablast), color = identidad
  6. Contenido de GC (desviación respecto a la media)
  7. GC skew (positivo / negativo)

Uso:
  python scripts/genome_comparison/circular_nbrc.py
  python scripts/genome_comparison/circular_nbrc.py --plasmids       # incluye plásmidos
  python scripts/genome_comparison/circular_nbrc.py --base /otra/ruta
"""

import argparse
import shutil
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from pycirclize import Circos
from pycirclize.parser import Genbank

# ----------------------------------------------------------------------------
# Parámetros
# ----------------------------------------------------------------------------
CHROMOSOME = "CP035094.1"   # cromosoma de NBRC 15308

COLORS = {
    "compartido": "#b0b0b0",
    "ortologo_parcial": "#ff9f1c",
    "similar_sin_RBH": "#6a9fd8",
    "unico": "#d62728",
}
LABELS = {
    "compartido": "Compartido (RBH)",
    "ortologo_parcial": "Ortólogo parcial",
    "similar_sin_RBH": "Similar sin RBH",
    "unico": "Único",
}

BLAST_MIN_IDENT = 80     # identidad mínima del megablast (%)
BLAST_MIN_LEN = 500      # longitud mínima para dibujar un alineamiento (pb)
                         # (aquí las repeticiones no estorban: solo marcan presencia)
GC_WINDOW = 5000         # ventana para GC y GC skew (pb)
TICK_INTERVAL = 500_000  # marcas de la escala (pb)

# Radios de los anillos (0-100)
R_CDS_PLUS = (88, 94)
R_CDS_MINUS = (81, 87)
R_BLOCKS = (76, 79)
R_BLAST = (68, 74)
R_GC = (52, 66)
R_SKEW = (36, 50)


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium",
                   help="Carpeta raíz del proyecto")
    p.add_argument("--plasmids", action="store_true",
                   help="Dibujar también los plásmidos de NBRC")
    return p.parse_args()


def run_blast(gbk_nbrc, gbk_dsm, outdir, tsv):
    """Megablast NBRC (query) contra DSM (subject). Se guarda en results/."""
    if tsv.exists():
        print(f"Usando BLAST existente: {tsv}")
        return True
    if shutil.which("blastn") is None:
        print("AVISO: blastn no está instalado; se omite el anillo de BLAST.")
        return False
    fa_nbrc, fa_dsm = outdir / "NBRC_15308.fna", outdir / "DSM_319.fna"
    gbk_nbrc.write_genome_fasta(fa_nbrc)
    gbk_dsm.write_genome_fasta(fa_dsm)
    subprocess.run([
        "blastn", "-task", "megablast", "-query", str(fa_nbrc), "-subject", str(fa_dsm),
        "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length evalue bitscore",
        "-perc_identity", str(BLAST_MIN_IDENT), "-evalue", "1e-10", "-out", str(tsv),
    ], check=True)
    print(f"BLAST guardado en: {tsv}")
    return True


def main():
    args = parse_args()
    base = Path(args.base)
    gb_dir = base / "data/genomes/gbff_synteny"
    mm = base / "results/genome_comparison/mmseqs"
    outdir = base / "results/genome_comparison/synteny"
    outdir.mkdir(parents=True, exist_ok=True)

    gbk_nbrc = Genbank(gb_dir / "NBRC_15308.gbff")
    gbk_dsm = Genbank(gb_dir / "DSM_319.gbff")

    # --- Categorías por proteína (solo NBRC) --------------------------------
    cat = pd.read_csv(mm / "gene_categories_v2.tsv", sep="\t")
    cat = cat[cat.cepa == "NBRC"]
    cat_map = dict(zip(cat.protein_id, cat.categoria_v2))

    # --- Bloques de genes no compartidos (NBRC) -----------------------------
    blocks_file = mm / "gene_blocks.tsv"
    blocks = pd.read_csv(blocks_file, sep="\t") if blocks_file.exists() else pd.DataFrame()
    if not blocks.empty:
        blocks = blocks[blocks.cepa == "NBRC"]

    # --- BLAST de ADN --------------------------------------------------------
    blast_tsv = outdir / "NBRC_vs_DSM_blastn.tsv"
    has_blast = run_blast(gbk_nbrc, gbk_dsm, outdir, blast_tsv)
    if has_blast:
        blast = pd.read_csv(blast_tsv, sep="\t", header=None,
                            names=["qseqid", "qstart", "qend", "sseqid", "sstart",
                                   "send", "pident", "length", "evalue", "bitscore"])
        blast = blast[blast.length >= BLAST_MIN_LEN]
        # Los de mayor identidad se dibujan al final (quedan encima)
        blast = blast.sort_values("pident")

    # --- Sectores ------------------------------------------------------------
    seqid2size = gbk_nbrc.get_seqid2size()
    if not args.plasmids:
        seqid2size = {CHROMOSOME: seqid2size[CHROMOSOME]}
    seqid2features = gbk_nbrc.get_seqid2features("CDS")
    seqid2seq = gbk_nbrc.get_seqid2seq()

    space = 2 if len(seqid2size) > 1 else 0
    circos = Circos(seqid2size, space=space)
    cmap = plt.get_cmap("viridis")

    for sector in circos.sectors:
        sid = sector.name
        size = sector.size
        feats = seqid2features.get(sid, [])

        # 1. Escala
        ruler = sector.add_track((95, 96))
        ruler.axis(fc="black")
        if size > TICK_INTERVAL:
            ruler.xticks_by_interval(
                TICK_INTERVAL, outer=True, label_size=8,
                label_formatter=lambda v: f"{v / 1e6:.1f} Mb")
        else:
            sector.text(sid.split(".")[0], r=104, size=7)

        # 2-3. CDS por hebra, agrupados por categoría
        t_plus = sector.add_track(R_CDS_PLUS)
        t_minus = sector.add_track(R_CDS_MINUS)
        for c, color in COLORS.items():
            fp = [f for f in feats if f.location.strand == 1 and
                  cat_map.get(f.qualifiers.get("protein_id", [""])[0], "unico") == c]
            fm = [f for f in feats if f.location.strand == -1 and
                  cat_map.get(f.qualifiers.get("protein_id", [""])[0], "unico") == c]
            if fp:
                t_plus.genomic_features(fp, plotstyle="box", fc=color, lw=0)
            if fm:
                t_minus.genomic_features(fm, plotstyle="box", fc=color, lw=0)

        def clip(a, b):
            """Recorta coordenadas (1-based) al rango del sector (0 - size)."""
            lo, hi = sorted((int(a), int(b)))
            return max(lo - 1, 0), min(hi, size)

        # 4. Bloques
        t_blocks = sector.add_track(R_BLOCKS)
        if not blocks.empty:
            for _, b in blocks[blocks.replicon == sid].iterrows():
                t_blocks.rect(*clip(b.start, b.end), fc="black", lw=0)

        # 5. Alineamientos de ADN con DSM
        t_blast = sector.add_track(R_BLAST)
        t_blast.axis(fc="#f2f2f2", lw=0)
        if has_blast:
            for _, h in blast[blast.qseqid == sid].iterrows():
                v = (h.pident - BLAST_MIN_IDENT) / (100 - BLAST_MIN_IDENT)
                t_blast.rect(*clip(h.qstart, h.qend), fc=cmap(v), lw=0)

        # 6-7. GC y GC skew
        seq = seqid2seq[sid]
        win = min(GC_WINDOW, max(size // 20, 100))
        if size >= 2 * win:
            pos, gc = gbk_nbrc.calc_gc_content(window_size=win, step_size=win, seq=seq)
            gc = gc - gc.mean()
            t_gc = sector.add_track(R_GC)
            vmax = np.abs(gc).max()
            t_gc.fill_between(pos, np.where(gc > 0, gc, 0), 0, vmin=-vmax, vmax=vmax,
                              color="black", lw=0)
            t_gc.fill_between(pos, np.where(gc < 0, gc, 0), 0, vmin=-vmax, vmax=vmax,
                              color="grey", lw=0)

            pos, skew = gbk_nbrc.calc_gc_skew(window_size=win, step_size=win, seq=seq)
            t_sk = sector.add_track(R_SKEW)
            vmax = np.abs(skew).max()
            t_sk.fill_between(pos, np.where(skew > 0, skew, 0), 0, vmin=-vmax, vmax=vmax,
                              color="#2a9d8f", lw=0)
            t_sk.fill_between(pos, np.where(skew < 0, skew, 0), 0, vmin=-vmax, vmax=vmax,
                              color="#e76f51", lw=0)

    circos.text("P. megaterium\nNBRC 15308\nvs DSM 319", size=12, style="italic")
    if has_blast:
        circos.colorbar(bounds=(0.40, 0.42, 0.20, 0.02), vmin=BLAST_MIN_IDENT, vmax=100,
                        cmap="viridis", orientation="horizontal",
                        label="Identidad con DSM 319 (%)",
                        label_kws=dict(size=8), tick_kws=dict(labelsize=7))

    fig = circos.plotfig()

    handles = [Patch(color=COLORS[k], label=LABELS[k]) for k in COLORS]
    handles += [
        Patch(color="black", label="Bloque no compartido"),
        Patch(color="black", alpha=0.0, label=""),
        Patch(color="black", label="GC > media"),
        Patch(color="grey", label="GC < media"),
        Patch(color="#2a9d8f", label="GC skew +"),
        Patch(color="#e76f51", label="GC skew −"),
    ]
    circos.ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0),
                     fontsize=8, frameon=False)

    suffix = "_con_plasmidos" if args.plasmids else ""
    for ext in ("png", "svg"):
        out = outdir / f"circular_NBRC{suffix}.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Guardado: {out}")


if __name__ == "__main__":
    main()
