"""
Extrae la lista de genes "únicos" (y, opcionalmente, otras categorías) de cada cepa,
con su posición, hebra y el bloque de genes no compartidos al que pertenecen.

Entradas:
  results/genome_comparison/mmseqs/gene_categories_v2.tsv
  results/genome_comparison/mmseqs/gene_blocks.tsv
  data/genomes/gbff_synteny/{NBRC_15308,DSM_319}.gbff

Salidas (en results/genome_comparison/unique_genes/):
  unique_genes.tsv          tabla con todos los genes únicos de ambas cepas
  unique_NBRC_15308.faa     proteínas únicas de NBRC (para anotar o revisar)
  unique_DSM_319.faa        proteínas únicas de DSM
  resumen_unicos.tsv        conteos por cepa, tipo de replicón y bloque

Uso:
  python scripts/genome_comparison/extract_unique.py
  python scripts/genome_comparison/extract_unique.py --categorias unico ortologo_parcial
"""

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO

CHROMOSOMES = {"NBRC": "CP035094.1", "DSM": "CP001982.1"}
GBFF = {"NBRC": "NBRC_15308.gbff", "DSM": "DSM_319.gbff"}
FAA_NAME = {"NBRC": "unique_NBRC_15308.faa", "DSM": "unique_DSM_319.faa"}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    p.add_argument("--categorias", nargs="+", default=["unico"],
                   help="Categorías de gene_categories_v2.tsv a extraer (por defecto: unico)")
    return p.parse_args()


def read_cds(gbff):
    """Posición, hebra y secuencia proteica de cada CDS con protein_id."""
    rows, seqs = [], {}
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type != "CDS" or "protein_id" not in f.qualifiers:
                continue
            pid = f.qualifiers["protein_id"][0]
            rows.append(dict(
                replicon=rec.id, protein_id=pid,
                start=int(f.location.start) + 1, end=int(f.location.end),
                strand="+" if f.location.strand == 1 else "-",
                length_aa=len(f.qualifiers.get("translation", [""])[0]),
            ))
            if "translation" in f.qualifiers:
                seqs[pid] = f.qualifiers["translation"][0]
    return pd.DataFrame(rows), seqs


def assign_blocks(genes, blocks, cepa):
    """Asigna a cada gen el bloque (gene_blocks.tsv) que lo contiene, si existe."""
    genes["bloque_id"] = ""
    if blocks.empty:
        return genes
    b = blocks[blocks.cepa == cepa].reset_index(drop=True)
    for i, blk in b.iterrows():
        bid = f"{cepa}_B{i + 1:02d}_{blk.replicon.split('.')[0]}:{blk.start}-{blk.end}"
        inside = ((genes.replicon == blk.replicon)
                  & (genes.start >= blk.start) & (genes.end <= blk.end))
        genes.loc[inside, "bloque_id"] = bid
    return genes


def main():
    args = parse_args()
    base = Path(args.base)
    mm = base / "results/genome_comparison/mmseqs"
    gb = base / "data/genomes/gbff_synteny"
    out = base / "results/genome_comparison/unique_genes"
    out.mkdir(parents=True, exist_ok=True)

    cat = pd.read_csv(mm / "gene_categories_v2.tsv", sep="\t")
    blocks_file = mm / "gene_blocks.tsv"
    blocks = pd.read_csv(blocks_file, sep="\t") if blocks_file.exists() else pd.DataFrame()

    tables = []
    for cepa in ("NBRC", "DSM"):
        cds, seqs = read_cds(gb / GBFF[cepa])
        sub = cat[(cat.cepa == cepa) & (cat.categoria_v2.isin(args.categorias))]
        genes = sub.merge(cds, on=["replicon", "protein_id"], how="left",
                          validate="one_to_one")
        if genes.start.isna().any():
            raise ValueError(f"{cepa}: hay protein_id sin coordenadas en el GBFF")
        genes["start"] = genes.start.astype(int)
        genes["end"] = genes.end.astype(int)
        genes["tipo_replicon"] = (genes.replicon == CHROMOSOMES[cepa]).map(
            {True: "cromosoma", False: "plasmido"})
        genes["hipotetica"] = genes["product"].fillna("").str.contains(
            "hypothetical", case=False)
        genes = assign_blocks(genes, blocks, cepa)
        genes["en_bloque"] = genes.bloque_id != ""
        tables.append(genes.sort_values(["replicon", "start"]))

        with open(out / FAA_NAME[cepa], "w") as fh:
            for pid, prod in zip(genes.protein_id, genes["product"].fillna("")):
                fh.write(f">{pid} {prod}\n{seqs[pid]}\n")

    res = pd.concat(tables)
    cols = ["cepa", "replicon", "tipo_replicon", "locus_tag", "protein_id", "product",
            "categoria_v2", "start", "end", "strand", "length_aa", "hipotetica",
            "en_bloque", "bloque_id"]
    res[cols].to_csv(out / "unique_genes.tsv", sep="\t", index=False)

    resumen = (res.groupby(["cepa", "tipo_replicon"])
               .agg(genes=("protein_id", "size"),
                    en_bloque=("en_bloque", "sum"),
                    hipoteticas=("hipotetica", "sum"))
               .reset_index())
    resumen["pct_en_bloque"] = (100 * resumen.en_bloque / resumen.genes).round(1)
    resumen["pct_hipoteticas"] = (100 * resumen.hipoteticas / resumen.genes).round(1)
    resumen.to_csv(out / "resumen_unicos.tsv", sep="\t", index=False)

    # Excel para compartir: una hoja de resumen y una hoja por cepa
    xlsx = out / "genes_unicos_NBRC15308_DSM319.xlsx"
    try:
        with pd.ExcelWriter(xlsx) as xw:
            resumen.to_excel(xw, sheet_name="Resumen", index=False)
            for cepa, sheet in (("NBRC", "NBRC_15308"), ("DSM", "DSM_319")):
                res.loc[res.cepa == cepa, cols].to_excel(xw, sheet_name=sheet, index=False)
        print(f"Excel: {xlsx}")
    except ImportError:
        print("AVISO: instala openpyxl (pip install openpyxl) para generar el Excel.")

    print(f"Categorías extraídas: {', '.join(args.categorias)}")
    print(resumen.to_string(index=False))
    print(f"\nGuardado en: {out}")


if __name__ == "__main__":
    main()
