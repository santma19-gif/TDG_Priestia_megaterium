from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
MM = BASE / "results/genome_comparison/mmseqs"
GB = BASE / "data/genomes/gbff_synteny"
FAA_NBRC = BASE / "data/genomes/NBRC_15308/protein.faa"
FAA_DSM = BASE / "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa"

MIN_ID, MIN_COV = 30, 80
cols = ["query", "target", "pident", "alnlen", "qstart", "qend",
        "tstart", "tend", "evalue", "bits"]

def lengths(faa):
    return {r.id: len(r.seq) for r in SeqIO.parse(faa, "fasta")}

len_nbrc, len_dsm = lengths(FAA_NBRC), lengths(FAA_DSM)

def filtered_hits(tsv, qlen, tlen):
    df = pd.read_csv(tsv, sep="\t", header=None, names=cols)
    df["qcov"] = (df.qend - df.qstart + 1) / df["query"].map(qlen) * 100
    df["tcov"] = (df.tend - df.tstart + 1) / df["target"].map(tlen) * 100
    return df[(df.pident >= MIN_ID) & (df.qcov >= MIN_COV) & (df.tcov >= MIN_COV)]

# hits que pasan los filtros, en cada dirección
f_nd = filtered_hits(MM / "NBRC_vs_DSM.tsv", len_nbrc, len_dsm)   # query=NBRC
f_dn = filtered_hits(MM / "DSM_vs_NBRC.tsv", len_dsm, len_nbrc)   # query=DSM

# proteínas con al menos un hit válido (como query o como target)
sim_nbrc = set(f_nd["query"]) | set(f_dn["target"])
sim_dsm = set(f_dn["query"]) | set(f_nd["target"])

# RBH (mismo criterio que antes)
rbh = pd.read_csv(MM / "RBH.tsv", sep="\t")
ok = rbh[(rbh.pident_forward >= 30)
         & (rbh.NBRC_coverage_forward_pct >= 80)
         & (rbh.DSM_coverage_forward_pct >= 80)]
shared_nbrc, shared_dsm = set(ok["NBRC_protein"]), set(ok["DSM_protein"])

def table(gbff, shared, similar, strain):
    rows = []
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "protein_id" in f.qualifiers:
                pid = f.qualifiers["protein_id"][0]
                cat = ("compartido" if pid in shared else
                       "similar_sin_RBH" if pid in similar else "unico")
                rows.append((strain, rec.id, f.qualifiers.get("locus_tag", [""])[0],
                             pid, f.qualifiers.get("product", [""])[0], cat))
    return pd.DataFrame(rows, columns=["cepa", "replicon", "locus_tag",
                                       "protein_id", "product", "categoria"])

nbrc = table(GB / "NBRC_15308.gbff", shared_nbrc, sim_nbrc, "NBRC")
dsm = table(GB / "DSM_319.gbff", shared_dsm, sim_dsm, "DSM")

for df in (nbrc, dsm):
    print(df.cepa.iloc[0], "total:", len(df))
    print(df.groupby(["replicon", "categoria"]).size().unstack(fill_value=0))
    print(df.categoria.value_counts(), "\n")

out = pd.concat([nbrc, dsm])
out.to_csv(MM / "gene_categories.tsv", sep="\t", index=False)
print("Guardado:", MM / "gene_categories.tsv")