from pathlib import Path
import subprocess
import matplotlib
matplotlib.use("Agg")
import pandas as pd
from pygenomeviz import GenomeViz
from pygenomeviz.parser import Genbank

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
GB = BASE / "data/genomes/gbff_synteny"
OUTDIR = BASE / "results/genome_comparison/synteny"
OUTDIR.mkdir(parents=True, exist_ok=True)

DSM_FILE, NBRC_FILE = GB / "DSM_319.gbff", GB / "NBRC_15308.gbff"
NAMES = ["P. megaterium DSM 319", "P. megaterium NBRC 15308"]

MIN_IDENT, MIN_LEN = 80, 1000

RBH_FILE = BASE / "results/genome_comparison/mmseqs/RBH.tsv"

rbh = pd.read_csv(RBH_FILE, sep="\t")

# Criterio acordado: identidad >= 30 % y cobertura >= 80 % en ambas proteínas
rbh_ok = rbh[
    (rbh.pident_forward >= 30)
    & (rbh.NBRC_coverage_forward_pct >= 80)
    & (rbh.DSM_coverage_forward_pct >= 80)
]
print(f"RBH totales: {len(rbh)} | RBH que pasan el filtro: {len(rbh_ok)}")

shared_nbrc = set(rbh_ok["NBRC_protein"])
shared_dsm = set(rbh_ok["DSM_protein"])

gbks = [Genbank(DSM_FILE), Genbank(NBRC_FILE)]
gv = GenomeViz(fig_width=16, fig_track_height=1.0, feature_track_ratio=0.3)

tracks = []
for gbk, name, shared in zip(gbks, NAMES, [shared_dsm, shared_nbrc]):
    track = gv.add_feature_track(name, gbk.get_seqid2size(), labelsize=12)
    for seqid, feats in gbk.get_seqid2features("CDS").items():
        seg = track.get_segment(seqid)
        for f in feats:
            pid = f.qualifiers.get("protein_id", [""])[0]
            fc = "#b0b0b0" if pid in shared else "#d62728"   # rojo = sin RBH
            seg.add_features(f, plotstyle="bigarrow", fc=fc, lw=0)
    tracks.append(track)

# BLAST genoma contra genoma (megablast, para cepas de la misma especie)
fa1, fa2, out = "/tmp/dsm.fna", "/tmp/nbrc.fna", "/tmp/dsm_vs_nbrc.tsv"
gbks[0].write_genome_fasta(fa1)
gbks[1].write_genome_fasta(fa2)
subprocess.run([
    "blastn", "-task", "megablast", "-query", fa1, "-subject", fa2,
    "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length",
    "-perc_identity", str(MIN_IDENT), "-out", out,
], check=True)

# Comprobación de IDs: los del BLAST deben existir en los tracks
ids1 = set(gbks[0].get_seqid2size()); ids2 = set(gbks[1].get_seqid2size())
n = 0
with open(out) as fh:
    for line in fh:
        q, qs, qe, s, ss, se, pid, ln = line.split()
        if int(ln) < MIN_LEN:
            continue
        if q not in ids1 or s not in ids2:
            raise SystemExit(f"ID no coincide: {q} / {s}. IDs GBFF: {ids1} / {ids2}")
        gv.add_link((NAMES[0], q, int(qs), int(qe)),
                    (NAMES[1], s, int(ss), int(se)),
                    v=float(pid), vmin=MIN_IDENT, vmax=100, curve=True)
        n += 1
print(f"{n} enlaces")

fig = gv.plotfig()
fig.savefig(OUTDIR / "sintenia.png", dpi=300, bbox_inches="tight")
fig.savefig(OUTDIR / "sintenia.svg", bbox_inches="tight")