from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
GB = BASE / "data/genomes/gbff_synteny"
RBH_FILE = BASE / "results/genome_comparison/mmseqs/RBH.tsv"

# RBH filtrado (mismo criterio que en la sintenia)
rbh = pd.read_csv(RBH_FILE, sep="\t")
rbh_ok = rbh[
    (rbh.pident_forward >= 30)
    & (rbh.NBRC_coverage_forward_pct >= 80)
    & (rbh.DSM_coverage_forward_pct >= 80)
]
shared_nbrc = set(rbh_ok["NBRC_protein"])
shared_dsm = set(rbh_ok["DSM_protein"])

def prot_ids(gbff):
    rows = []
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "protein_id" in f.qualifiers:
                rows.append((rec.id, f.qualifiers["protein_id"][0]))
    return pd.DataFrame(rows, columns=["replicon", "protein_id"])

nbrc = prot_ids(GB / "NBRC_15308.gbff")
dsm = prot_ids(GB / "DSM_319.gbff")
nbrc["shared"] = nbrc.protein_id.isin(shared_nbrc)
dsm["shared"] = dsm.protein_id.isin(shared_dsm)

print("NBRC (sum = compartidos, count = total)")
print(nbrc.groupby("replicon").shared.agg(["sum", "count"]))
print("\nDSM")
print(dsm.groupby("replicon").shared.agg(["sum", "count"]))