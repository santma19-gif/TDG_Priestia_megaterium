from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
MM = BASE / "results/genome_comparison/mmseqs"
FAA = {
    "NBRC": BASE / "data/genomes/NBRC_15308/protein.faa",
    "DSM": BASE / "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa",
}
cols = ["query", "target", "pident", "alnlen", "qstart", "qend",
        "tstart", "tend", "evalue", "bits"]

L = {k: {r.id: len(r.seq) for r in SeqIO.parse(v, "fasta")} for k, v in FAA.items()}
hits = {
    "NBRC": pd.read_csv(MM / "NBRC_vs_DSM.tsv", sep="\t", header=None, names=cols),
    "DSM": pd.read_csv(MM / "DSM_vs_NBRC.tsv", sep="\t", header=None, names=cols),
}
other = {"NBRC": "DSM", "DSM": "NBRC"}

m = pd.read_csv(MM / "unique_enzyme_like.tsv", sep="\t")
rows = []
for _, r in m.iterrows():
    c, pid = r["cepa"], r["protein_id"]
    h = hits[c][hits[c]["query"] == pid].sort_values("bits", ascending=False)
    if h.empty:
        rows.append((c, r["locus_tag"], r["product"], "sin hit", None, None, None, 0))
        continue
    b = h.iloc[0]
    qcov = (b.qend - b.qstart + 1) / L[c][pid] * 100
    tcov = (b.tend - b.tstart + 1) / L[other[c]][b.target] * 100
    rows.append((c, r["locus_tag"], r["product"], b.target,
                 b.pident, round(qcov, 1), round(tcov, 1), len(h)))

out = pd.DataFrame(rows, columns=["cepa", "locus_tag", "product", "mejor_hit",
                                  "pident", "qcov", "tcov", "n_hits"])
out.to_csv(MM / "unique_enzyme_like_besthits.tsv", sep="\t", index=False)
print(out.groupby("cepa")["mejor_hit"].apply(lambda s: (s == "sin hit").sum()).rename("sin_hit"))
print(out.to_string())
