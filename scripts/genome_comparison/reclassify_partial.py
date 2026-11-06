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

MIN_ID_PARTIAL = 70   # identidad alta
MIN_COV_ONE = 80      # basta que UNA proteína quede cubierta al 80 %

def partial_sets(tsv, qk, tk):
    df = pd.read_csv(tsv, sep="\t", header=None, names=cols)
    df["qcov"] = (df.qend - df.qstart + 1) / df["query"].map(L[qk]) * 100
    df["tcov"] = (df.tend - df.tstart + 1) / df["target"].map(L[tk]) * 100
    ok = df[(df.pident >= MIN_ID_PARTIAL) &
            ((df.qcov >= MIN_COV_ONE) | (df.tcov >= MIN_COV_ONE))]
    return set(ok["query"]), set(ok["target"])

nq, nt = partial_sets(MM / "NBRC_vs_DSM.tsv", "NBRC", "DSM")
dq, dt = partial_sets(MM / "DSM_vs_NBRC.tsv", "DSM", "NBRC")
partial = {"NBRC": nq | dt, "DSM": dq | nt}

d = pd.read_csv(MM / "gene_categories.tsv", sep="\t")
d["categoria_v2"] = d["categoria"]
mask = (d.categoria == "unico") & d.apply(
    lambda r: r.protein_id in partial[r.cepa], axis=1)
d.loc[mask, "categoria_v2"] = "ortologo_parcial"

print(d.groupby(["cepa", "categoria_v2"]).size().unstack(fill_value=0))
print()
print(d.groupby(["cepa", "replicon", "categoria_v2"]).size().unstack(fill_value=0))
d.to_csv(MM / "gene_categories_v2.tsv", sep="\t", index=False)

