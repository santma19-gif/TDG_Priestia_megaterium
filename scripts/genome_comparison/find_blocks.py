from pathlib import Path
import re
import pandas as pd
from Bio import SeqIO

BASE = Path("/Volumes/TDG_SSD/TDG_Priestia_megaterium")
GB = BASE / "data/genomes/gbff_synteny"
MM = BASE / "results/genome_comparison/mmseqs"

MIN_GENES = 5    # mínimo de genes no compartidos para llamarlo bloque
MAX_GAP = 2      # genes compartidos tolerados dentro de un bloque

MOBILE = re.compile(
    r"phage|transposase|integrase|recombinase|capsid|portal|terminase|"
    r"holin|lysin|tail|\bIS\d|conjugat|plasmid|resolvase", re.I)

cat = pd.read_csv(MM / "gene_categories_v2.tsv", sep="\t")

def load_cds(gbff, cepa):
    cmap = dict(zip(cat[cat.cepa == cepa].protein_id,
                    cat[cat.cepa == cepa].categoria_v2))
    rows = []
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "protein_id" in f.qualifiers:
                pid = f.qualifiers["protein_id"][0]
                rows.append((rec.id, int(f.location.start) + 1, int(f.location.end),
                             f.qualifiers.get("locus_tag", [""])[0], pid,
                             f.qualifiers.get("product", [""])[0],
                             cmap.get(pid, "unico")))
    df = pd.DataFrame(rows, columns=["replicon", "start", "end", "locus_tag",
                                     "protein_id", "product", "cat"])
    return df.sort_values(["replicon", "start"]).reset_index(drop=True)

def find_blocks(df, cepa):
    out = []
    for rep, g in df.groupby("replicon", sort=False):
        g = g.reset_index(drop=True)
        idx = list(g.index[g.cat != "compartido"])
        if not idx:
            continue
        groups, cur = [], [idx[0]]
        for i in idx[1:]:
            if i - cur[-1] - 1 <= MAX_GAP:
                cur.append(i)
            else:
                groups.append(cur)
                cur = [i]
        groups.append(cur)
        for grp in groups:
            if len(grp) < MIN_GENES:
                continue
            blk = g.loc[grp[0]:grp[-1]]
            prods = blk["product"]
            hyp = prods.str.contains("hypothetical", case=False).mean()
            mob = prods.str.contains(MOBILE).sum()
            top = "; ".join(prods[~prods.str.contains("hypothetical", case=False)]
                            .value_counts().head(4).index)
            out.append(dict(
                cepa=cepa, replicon=rep, start=blk.start.min(), end=blk.end.max(),
                size_kb=round((blk.end.max() - blk.start.min()) / 1000, 1),
                n_genes=len(blk), n_unico=int((blk.cat == "unico").sum()),
                n_no_compartidos=len(grp), pct_hipoteticas=round(hyp * 100),
                n_mobiles=int(mob), primer_locus=blk.locus_tag.iloc[0],
                ultimo_locus=blk.locus_tag.iloc[-1], productos_top=top))
    return pd.DataFrame(out)

res = pd.concat([
    find_blocks(load_cds(GB / "DSM_319.gbff", "DSM"), "DSM"),
    find_blocks(load_cds(GB / "NBRC_15308.gbff", "NBRC"), "NBRC"),
]).sort_values(["cepa", "replicon", "start"])

res.to_csv(MM / "gene_blocks.tsv", sep="\t", index=False)
print(res.groupby(["cepa", "replicon"]).agg(
    bloques=("start", "size"), genes=("n_genes", "sum"), kb=("size_kb", "sum")))
print()
print(res.sort_values("n_genes", ascending=False).head(15)
      [["cepa", "replicon", "start", "end", "size_kb", "n_genes",
        "pct_hipoteticas", "n_mobiles", "productos_top"]].to_string())
