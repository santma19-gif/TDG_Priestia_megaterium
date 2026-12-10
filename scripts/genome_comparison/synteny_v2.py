import matplotlib
matplotlib.use("Agg")

from pathlib import Path
import subprocess
import pandas as pd
from pygenomeviz import GenomeViz
from pygenomeviz.parser import Genbank

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
GB = BASE / "data/genomes/gbff_synteny"
MM = BASE / "results/genome_comparison/mmseqs"
OUTDIR = BASE / "results/genome_comparison/synteny"
OUTDIR.mkdir(parents=True, exist_ok=True)

DSM_FILE, NBRC_FILE = GB / "DSM_319.gbff", GB / "NBRC_15308.gbff"
NAMES = ["P. megaterium DSM 319", "P. megaterium NBRC 15308"]

MIN_IDENT = 80
MIN_LEN = 3000          # sube de 1000 para quitar repeticiones cortas (rRNA, etc.)

# Categorías por proteína (de reclassify_partial.py)
cat = pd.read_csv(MM / "gene_categories_v2.tsv", sep="\t")
COLORS = {
    "compartido": "#b0b0b0",
    "ortologo_parcial": "#ff9f1c",
    "similar_sin_RBH": "#6a9fd8",
    "unico": "#d62728",
}
cat_map = {
    "DSM": dict(zip(cat[cat.cepa == "DSM"].protein_id, cat[cat.cepa == "DSM"].categoria_v2)),
    "NBRC": dict(zip(cat[cat.cepa == "NBRC"].protein_id, cat[cat.cepa == "NBRC"].categoria_v2)),
}

gbks = [Genbank(DSM_FILE), Genbank(NBRC_FILE)]
gv = GenomeViz(fig_width=16, fig_track_height=1.0, feature_track_ratio=0.3)

for gbk, name, key in zip(gbks, NAMES, ["DSM", "NBRC"]):
    track = gv.add_feature_track(name, gbk.get_seqid2size(), labelsize=12)
    for seqid, feats in gbk.get_seqid2features("CDS").items():
        seg = track.get_segment(seqid)
        for f in feats:
            pid = f.qualifiers.get("protein_id", [""])[0]
            c = cat_map[key].get(pid, "unico")
            seg.add_features(f, plotstyle="bigarrow", fc=COLORS[c], lw=0)

# BLAST genoma contra genoma
fa1, fa2, out = "/tmp/dsm.fna", "/tmp/nbrc.fna", "/tmp/dsm_vs_nbrc.tsv"
gbks[0].write_genome_fasta(fa1)
gbks[1].write_genome_fasta(fa2)
subprocess.run([
    "blastn", "-task", "megablast", "-query", fa1, "-subject", fa2,
    "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length",
    "-perc_identity", str(MIN_IDENT), "-out", out,
], check=True)

ids1, ids2 = set(gbks[0].get_seqid2size()), set(gbks[1].get_seqid2size())
n = 0
with open(out) as fh:
    for line in fh:
        q, qs, qe, s, ss, se, pid, ln = line.split()
        if int(ln) < MIN_LEN:
            continue
        if q not in ids1 or s not in ids2:
            raise SystemExit(f"ID no coincide: {q} / {s}")
        gv.add_link((NAMES[0], q, int(qs), int(qe)),
                    (NAMES[1], s, int(ss), int(se)),
                    v=float(pid), vmin=MIN_IDENT, vmax=100, curve=True)
        n += 1
print(f"{n} enlaces (MIN_LEN={MIN_LEN})")

fig = gv.plotfig()

# Leyenda manual
import matplotlib.patches as mpatches
handles = [mpatches.Patch(color=v, label=k) for k, v in COLORS.items()]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=10)

fig.savefig(OUTDIR / "sintenia_v2.png", dpi=300, bbox_inches="tight")
fig.savefig(OUTDIR / "sintenia_v2.svg", bbox_inches="tight")
print("Guardado sintenia_v2.png / .svg")
