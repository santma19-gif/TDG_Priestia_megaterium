"""
Excel de resumen de la comparación de genomas NBRC 15308 vs DSM 319.

Recalcula cada pestaña desde los archivos base del análisis (no depende de con qué
opciones se corrieron antes los otros scripts), separando cromosomas y plásmidos.
La pestaña de antiSMASH queda pendiente (no se incluye).

Requiere unique_metabolism.py en la misma carpeta (reutiliza sus funciones).

Uso (desde scripts/genome_comparison, entorno "sintenia"):
  python build_summary_excel.py
"""

import argparse
import datetime as dt
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from unique_metabolism import (COG, METABOLIC_COG, keep_pathway, kegg_hierarchy,  # noqa: E402
                               pathway_ids, read_emapper, split_list)

CHROM = {"NBRC": "CP035094.1", "DSM": "CP001982.1"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
GROUPS = [("DSM", "cromosoma"), ("NBRC", "cromosoma"), ("NBRC", "plasmido")]
GROUP_LABEL = {("DSM", "cromosoma"): "DSM 319 cromosoma",
               ("NBRC", "cromosoma"): "NBRC 15308 cromosoma",
               ("NBRC", "plasmido"): "NBRC 15308 plásmidos"}
CATS = ["compartido", "ortologo_parcial", "similar_sin_RBH", "unico"]
MM_COLS = ["query", "target", "pident", "alnlen", "qstart", "qend", "tstart", "tend",
           "evalue", "bits"]
MIN_ID, MIN_COV = 30, 80
OUT_NAME = "resumen_comparacion_genomas.xlsx"


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    return p.parse_args()


# ----------------------------------------------------------------------------
# Utilidades
# ----------------------------------------------------------------------------
def tipo(cepa, replicon):
    return "cromosoma" if replicon == CHROM[cepa] else "plasmido"


def count_fasta(path):
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def gbff_info(path, cepa):
    """CDS por replicón (con y sin protein_id) y tamaño de cada replicón."""
    rows = []
    for rec in SeqIO.parse(path, "genbank"):
        cds = [f for f in rec.features if f.type == "CDS"]
        with_pid = sum("protein_id" in f.qualifiers for f in cds)
        rows.append(dict(cepa=cepa, replicon=rec.id, tipo=tipo(cepa, rec.id),
                         tamano_pb=len(rec.seq), CDS=len(cds), CDS_con_proteina=with_pid,
                         CDS_sin_proteina=len(cds) - with_pid))
    return pd.DataFrame(rows)


def by_group(df, value_fn):
    """Aplica value_fn a cada grupo (cepa, tipo) y devuelve {etiqueta: valor}."""
    return {GROUP_LABEL[g]: value_fn(df[(df.cepa == g[0]) & (df.tipo == g[1])])
            for g in GROUPS}


# ----------------------------------------------------------------------------
# Pestañas
# ----------------------------------------------------------------------------
def sheet_embudo(cat, gb, fwd, rev, rbh, faa_counts):
    pid2rep = cat.set_index(["cepa", "protein_id"]).tipo
    hits = pd.concat([
        pd.DataFrame(dict(cepa="NBRC", protein_id=fwd["query"].unique())),
        pd.DataFrame(dict(cepa="DSM", protein_id=rev["query"].unique()))])
    hits["tipo"] = [pid2rep.get((c, p)) for c, p in zip(hits.cepa, hits.protein_id)]
    in_rbh = pd.concat([
        pd.DataFrame(dict(cepa="NBRC", protein_id=rbh.NBRC_protein)),
        pd.DataFrame(dict(cepa="DSM", protein_id=rbh.DSM_protein))])
    in_rbh["tipo"] = [pid2rep.get((c, p)) for c, p in zip(in_rbh.cepa, in_rbh.protein_id)]

    rows = [
        ("Tamaño de los replicones (pb)", by_group(gb, lambda d: int(d.tamano_pb.sum()))),
        ("Número de replicones", by_group(gb, len)),
        ("CDS en el GBFF", by_group(gb, lambda d: int(d.CDS.sum()))),
        ("CDS sin proteína (pseudogenes)", by_group(gb, lambda d: int(d.CDS_sin_proteina.sum()))),
        ("Proteínas analizadas", by_group(cat, len)),
        ("Proteínas con ≥ 1 hit en MMseqs2 (e ≤ 1e-5)", by_group(hits, len)),
        ("Proteínas en pares RBH", by_group(in_rbh, len)),
        (f"Compartidas (RBH, identidad ≥ {MIN_ID} %, cobertura ≥ {MIN_COV} % en ambas)",
         by_group(cat, lambda d: int((d.categoria_v2 == "compartido").sum()))),
    ]
    df = pd.DataFrame([{"Indicador": k, **v} for k, v in rows])
    check = pd.DataFrame([
        dict(Indicador="Proteínas en protein.faa (control)", Cepa="NBRC 15308",
             Valor=faa_counts["NBRC"]),
        dict(Indicador="Proteínas en protein.faa (control)", Cepa="DSM 319",
             Valor=faa_counts["DSM"]),
        dict(Indicador="Pares RBH totales (sin filtro)", Cepa="ambas", Valor=len(rbh)),
    ])
    return [df, check]


def sheet_umbrales(rbh):
    rows = []
    for ident in (30, 50, 70, 90):
        fwd = ((rbh.pident_forward >= ident) & (rbh.NBRC_coverage_forward_pct >= MIN_COV)
               & (rbh.DSM_coverage_forward_pct >= MIN_COV))
        both = fwd & ((rbh.pident_reverse >= ident)
                      & (rbh.DSM_coverage_reverse_pct >= MIN_COV)
                      & (rbh.NBRC_coverage_reverse_pct >= MIN_COV))
        rows.append({"Identidad mínima (%)": ident,
                     "Cobertura mínima en ambas proteínas (%)": MIN_COV,
                     "Pares (métricas NBRC→DSM)": int(fwd.sum()),
                     "% de los RBH": round(100 * fwd.mean(), 2),
                     "Pares (ambas direcciones)": int(both.sum()),
                     "% de los RBH (ambas)": round(100 * both.mean(), 2)})
    return [pd.DataFrame(rows)]


def sheet_categorias(cat):
    summ = (cat.assign(grupo=[GROUP_LABEL[(c, t)] for c, t in zip(cat.cepa, cat.tipo)])
            .pivot_table(index="grupo", columns="categoria_v2", values="protein_id",
                         aggfunc="count", fill_value=0)
            .reindex(index=[GROUP_LABEL[g] for g in GROUPS], columns=CATS, fill_value=0))
    summ["total"] = summ.sum(axis=1)
    pct = summ[CATS].div(summ.total, axis=0).mul(100).round(1).add_prefix("%_")
    summ = pd.concat([summ, pct], axis=1).reset_index().rename(columns={"grupo": "Grupo"})

    det = (cat.pivot_table(index=["cepa", "tipo", "replicon"], columns="categoria_v2",
                           values="protein_id", aggfunc="count", fill_value=0)
           .reindex(columns=CATS, fill_value=0))
    det["total"] = det.sum(axis=1)
    return [summ, det.reset_index()]


def sheet_resumen_unicos(uniq):
    rows = []
    for g in GROUPS:
        d = uniq[(uniq.cepa == g[0]) & (uniq.tipo == g[1])]
        n = len(d)
        rows.append({"Grupo": GROUP_LABEL[g], "Genes únicos": n,
                     "En bloques": int(d.en_bloque.sum()),
                     "% en bloques": round(100 * d.en_bloque.mean(), 1) if n else 0,
                     "Hipotéticas": int(d.hipotetica.sum()),
                     "% hipotéticas": round(100 * d.hipotetica.mean(), 1) if n else 0})
    return [pd.DataFrame(rows)]


def annotate_unique(uniq, em, kegg):
    keep = ["protein_id", "Preferred_name", "Description", "COG_category", "EC",
            "KEGG_ko", "KEGG_Pathway", "KEGG_Module", "BiGG_Reaction"]
    df = uniq.merge(em[[c for c in keep if c in em.columns]], on="protein_id", how="left")
    df["anotado_eggnog"] = df.Description.notna() | df.COG_category.notna()

    def rutas(cell):
        out = []
        for pid in pathway_ids(cell):
            if keep_pathway(pid, kegg):
                k = kegg.get(pid)
                out.append(f"{pid} {k['ruta']}" if k else pid)
        return "; ".join(out)
    df["rutas_KEGG"] = df.KEGG_Pathway.apply(rutas)
    df["metabolico"] = (df.EC.notna() | df.BiGG_Reaction.notna()
                        | df.COG_category.fillna("").apply(
                            lambda s: any(ch in METABOLIC_COG for ch in s)))

    df["funcion_en_otra_cepa"] = ""
    for cepa in ("NBRC", "DSM"):
        o = em[em.cepa == OTHER[cepa]]
        o_ko = set().union(*o.KEGG_ko.apply(split_list, prefix="ko:"))
        o_ec = set().union(*o.EC.apply(split_list))

        def check(r):
            ko, ec = split_list(r.KEGG_ko, "ko:"), split_list(r.EC)
            if not ko and not ec:
                return "sin KO/EC"
            return "sí" if (ko & o_ko) or (ec & o_ec) else "no"
        m = df.cepa == cepa
        df.loc[m, "funcion_en_otra_cepa"] = df[m].apply(check, axis=1)
    return df


UNIQ_COLS = ["cepa", "replicon", "locus_tag", "protein_id", "product", "start", "end",
             "strand", "length_aa", "hipotetica", "bloque_id", "anotado_eggnog",
             "Preferred_name", "Description", "COG_category", "EC", "KEGG_ko",
             "rutas_KEGG", "KEGG_Module", "BiGG_Reaction", "metabolico",
             "funcion_en_otra_cepa"]


def sheet_bloques(blocks, cepa_tipo):
    sel = blocks[[(c, t) in cepa_tipo for c, t in zip(blocks.cepa, blocks.tipo)]]
    agg = {"bloques": ("start", "size")}
    for col, name in (("n_genes", "genes"), ("n_no_compartidos", "genes_no_compartidos"),
                      ("n_unico", "genes_unicos"), ("size_kb", "kb")):
        if col in sel.columns:
            agg[name] = (col, "sum")
    summ = sel.groupby(["cepa", "replicon"]).agg(**agg).reset_index()
    return [summ, sel.drop(columns="tipo")]


def sheet_anotacion(ann):
    rows = []
    for g in GROUPS:
        d = ann[(ann.cepa == g[0]) & (ann.tipo == g[1])]
        n = len(d)

        def r(x):
            return f"{int(x)} ({100 * x / n:.1f} %)" if n else "0"
        rows.append({
            "Grupo": GROUP_LABEL[g], "Genes únicos": n,
            "Anotados por eggNOG": r(d.anotado_eggnog.sum()),
            "Con KO": r(d.KEGG_ko.notna().sum()),
            "Con EC": r(d.EC.notna().sum()),
            "Con ruta KEGG": r((d.rutas_KEGG != "").sum()),
            "Con reacción BiGG": r(d.BiGG_Reaction.notna().sum()),
            "Metabólicos (EC, BiGG o COG metabólica)": r(d.metabolico.sum()),
            "KO/EC ausente en la otra cepa": r((d.funcion_en_otra_cepa == "no").sum()),
        })
    return [pd.DataFrame(rows)]


def sheet_cog(ann):
    rows = []
    for letter, desc in list(COG.items()) + [("-", "Sin categoría COG")]:
        row = {"COG": letter, "Descripción": desc,
               "Categoría metabólica": "sí" if letter in METABOLIC_COG else "no"}
        for g in GROUPS:
            d = ann[(ann.cepa == g[0]) & (ann.tipo == g[1])]
            cats = d.COG_category.fillna("")
            n = int((cats == "").sum() if letter == "-"
                    else cats.str.contains(letter, regex=False).sum())
            row[f"{GROUP_LABEL[g]} (n)"] = n
            row[f"{GROUP_LABEL[g]} (%)"] = round(100 * n / len(d), 1) if len(d) else 0
        rows.append(row)
    df = pd.DataFrame(rows)
    counts = df[[c for c in df.columns if c.endswith("(n)")]]
    return [df[counts.sum(axis=1) > 0]]


def sheet_rutas(ann, kegg, cepa_tipo):
    rows = []
    for _, r in ann.iterrows():
        if (r.cepa, r.tipo) not in cepa_tipo:
            continue
        for pid in pathway_ids(r.KEGG_Pathway):
            if not keep_pathway(pid, kegg):
                continue
            k = kegg.get(pid, dict(ruta="", nivel_A="", nivel_B=""))
            rows.append(dict(cepa=r.cepa, nivel_A=k["nivel_A"], nivel_B=k["nivel_B"],
                             ruta_id=pid, ruta=k["ruta"], locus_tag=r.locus_tag,
                             gen=r.Preferred_name if pd.notna(r.Preferred_name) else ""))
    p = pd.DataFrame(rows, columns=["cepa", "nivel_A", "nivel_B", "ruta_id", "ruta",
                                    "locus_tag", "gen"])
    if p.empty:
        return [p]
    res = (p.groupby(["cepa", "nivel_A", "nivel_B", "ruta_id", "ruta"])
           .agg(genes_unicos=("locus_tag", "nunique"),
                locus_tags=("locus_tag", lambda s: ", ".join(sorted(set(s)))),
                nombres=("gen", lambda s: ", ".join(sorted({x for x in s if x}))))
           .reset_index().sort_values(["cepa", "genes_unicos"], ascending=[True, False]))
    return [res]


def sheet_parametros(base, gb, em_counts, faa_counts, kegg_file):
    reps = lambda c: ", ".join(f"{r} ({s:,} pb)" for r, s in
                               zip(gb[gb.cepa == c].replicon, gb[gb.cepa == c].tamano_pb))
    kegg_date = (dt.datetime.fromtimestamp(kegg_file.stat().st_mtime).date().isoformat()
                 if kegg_file.exists() else "no descargado")
    P = [
        ("Datos", "NBRC 15308: ensamblaje", "COMPLETAR (accesión GCF_/GCA_)", "NCBI"),
        ("Datos", "NBRC 15308: replicones", reps("NBRC"), "genomic.gbff"),
        ("Datos", "NBRC 15308: proteínas", faa_counts["NBRC"], "protein.faa"),
        ("Datos", "DSM 319: ensamblaje", "GCA_000025805.1 (solo cromosoma)", "NCBI"),
        ("Datos", "DSM 319: replicones", reps("DSM"), "genomic.gbff"),
        ("Datos", "DSM 319: proteínas", faa_counts["DSM"], "protein.faa"),
        ("Búsqueda", "Herramienta", "MMseqs2 (versión: COMPLETAR)", "mmseqs search"),
        ("Búsqueda", "Direcciones", "NBRC→DSM y DSM→NBRC", ""),
        ("Búsqueda", "Sensibilidad (-s)", 7.5, ""),
        ("Búsqueda", "E-value máximo (-e)", "1e-5", ""),
        ("Búsqueda", "Filtros de identidad/cobertura en la búsqueda", "ninguno", ""),
        ("RBH", "Mejor hit por consulta", "mayor bit score; desempates: e-value, identidad, "
         "longitud alineada", "analyze_rbh.py"),
        ("RBH", "Cobertura", "(fin − inicio + 1) / longitud de la proteína × 100", ""),
        ("Clasificación", "compartido", f"RBH con identidad ≥ {MIN_ID} % y cobertura ≥ "
         f"{MIN_COV} % en ambas proteínas (métricas NBRC→DSM)", "classify_genes.py"),
        ("Clasificación", "similar_sin_RBH", "no es RBH válido, pero tiene algún hit con "
         "los mismos umbrales en cualquier dirección", "classify_genes.py"),
        ("Clasificación", "ortologo_parcial", "era 'unico' y tiene un hit con identidad "
         "≥ 70 % y cobertura ≥ 80 % en al menos una proteína", "reclassify_partial.py"),
        ("Clasificación", "unico", "ninguna de las anteriores", ""),
        ("Bloques", "MIN_GENES", 5, "find_blocks.py"),
        ("Bloques", "MAX_GAP", 2, "find_blocks.py"),
        ("Bloques", "Genes móviles", "expresión regular sobre el producto (el patrón "
         "'lysin' también coincide con 'lysine')", "find_blocks.py"),
        ("Sintenia", "Herramienta", "BLAST+ 2.17.0 (megablast), pyGenomeViz / pyCirclize",
         "synteny_v3.py, circular_nbrc.py"),
        ("Sintenia", "Identidad mínima", "80 %", ""),
        ("Sintenia", "Longitud mínima dibujada", "10.000 pb (lineal); 500 pb (circular)", ""),
        ("Anotación", "Herramienta", "eggNOG-mapper v2.1.14 (servidor web), DIAMOND, "
         "parámetros por defecto, eggNOG 5.0", ""),
        ("Anotación", "Proteínas anotadas NBRC 15308",
         f"{em_counts['NBRC']} de {faa_counts['NBRC']} "
         f"({100 * em_counts['NBRC'] / faa_counts['NBRC']:.1f} %)", ""),
        ("Anotación", "Proteínas anotadas DSM 319",
         f"{em_counts['DSM']} de {faa_counts['DSM']} "
         f"({100 * em_counts['DSM'] / faa_counts['DSM']:.1f} %)", ""),
        ("Anotación", "Clasificación de rutas", f"KEGG BRITE br08901 (descargado {kegg_date})",
         "rest.kegg.jp"),
        ("Anotación", "Rutas excluidas", "mapas globales (011xx, 012xx), rutas retiradas "
         "de KEGG y categorías Human Diseases, Organismal Systems y Drug Development", ""),
        ("Anotación", "Gen 'metabólico'", "tiene EC, reacción BiGG o categoría COG C, G, "
         "E, F, H, I, P o Q", "unique_metabolism.py"),
        ("Anotación", "funcion_en_otra_cepa = 'no'", "ningún KO ni EC del gen único "
         "aparece en algún gen de la otra cepa anotado por eggNOG", ""),
        ("General", "Generado", dt.date.today().isoformat(), "build_summary_excel.py"),
    ]
    return [pd.DataFrame(P, columns=["Sección", "Parámetro", "Valor", "Fuente"])]


INDEX = [
    # pestaña, contenido, origen, en el documento
    ("1_Parametros", "Datos, versiones y umbrales del análisis", "varios", "Metodología"),
    ("2_Embudo_RBH", "De las proteínas a los genes compartidos, por grupo",
     "GBFF, protein.faa, MMseqs2 TSV, RBH.tsv, gene_categories_v2.tsv", "Tabla 1"),
    ("3_Umbrales", "Pares RBH que cumplen distintos umbrales de identidad",
     "RBH.tsv", "Suplementaria"),
    ("4_Categorias", "Genes por categoría (resumen por grupo y detalle por replicón)",
     "gene_categories_v2.tsv", "Tabla 2"),
    ("5_Resumen_unicos", "Genes únicos: % en bloques y % hipotéticas",
     "unique_genes.tsv", "Tabla 3"),
    ("6_Unicos_DSM_crom", "Lista de genes únicos con anotación eggNOG",
     "unique_genes.tsv + eggNOG", "Suplementaria"),
    ("7_Unicos_NBRC_crom", "Lista de genes únicos con anotación eggNOG",
     "unique_genes.tsv + eggNOG", "Suplementaria"),
    ("8_Unicos_NBRC_plasm", "Lista de genes únicos con anotación eggNOG",
     "unique_genes.tsv + eggNOG", "Suplementaria"),
    ("9_Bloques_crom", "Bloques de genes no compartidos (resumen y lista)",
     "gene_blocks.tsv", "Tabla 4 / Figuras de sintenia"),
    ("10_Bloques_plasm", "Bloques de genes no compartidos (resumen y lista)",
     "gene_blocks.tsv", "Suplementaria"),
    ("11_Anotacion_resumen", "Embudo de la anotación funcional de los únicos",
     "eggNOG + KEGG", "Tabla 5"),
    ("12_COG", "Genes únicos por categoría COG (columnas por grupo)",
     "eggNOG", "Figura o suplementaria"),
    ("13_Rutas_KEGG_crom", "Genes únicos por ruta KEGG", "eggNOG + KEGG",
     "Relacionada con la figura KEGG"),
    ("14_Rutas_KEGG_plasm", "Genes únicos por ruta KEGG", "eggNOG + KEGG", "Suplementaria"),
    ("15_Funcion_ausente_crom", "Únicos cuyo KO/EC no está en la otra cepa",
     "eggNOG", "Tabla 6"),
    ("16_Funcion_ausente_plasm", "Únicos cuyo KO/EC no está en la otra cepa",
     "eggNOG", "Suplementaria"),
    ("(figura)", "Sintenia lineal", "synteny/sintenia_v3.png", "Figura"),
    ("(figura)", "Mapa circular de NBRC 15308", "synteny/circular_NBRC.png", "Figura"),
    ("(figura)", "Genes únicos por tipo de metabolismo",
     "unique_genes/unicos_metabolismo_KEGG.png", "Figura"),
    ("(pendiente)", "antiSMASH vs ortología", "antismash_vs_orthology.py",
     "En espera de revisión"),
]


# ----------------------------------------------------------------------------
# Escritura con formato
# ----------------------------------------------------------------------------
HEADER_FILL = PatternFill("solid", fgColor="DDE3EA")


def write_sheet(xw, name, tables, title):
    row = 2
    for t in tables:
        t.to_excel(xw, sheet_name=name, index=False, startrow=row)
        ws = xw.sheets[name]
        for j in range(1, len(t.columns) + 1):
            c = ws.cell(row=row + 1, column=j)
            c.font = Font(bold=True)
            c.fill = HEADER_FILL
            c.alignment = Alignment(wrap_text=True, vertical="top")
        row += len(t) + 3
    ws = xw.sheets[name]
    ws.cell(row=1, column=1, value=title).font = Font(bold=True, size=12)
    widths = {}
    for t in tables:
        for j, col in enumerate(t.columns, start=1):
            vals = [str(col)] + [str(v) for v in t[col].head(200)]
            widths[j] = max(widths.get(j, 0), min(max(len(v) for v in vals) + 2, 60))
    for j, w in widths.items():
        ws.column_dimensions[get_column_letter(j)].width = max(w, 10)
    if len(tables) == 1 and len(tables[0]) > 15:
        ws.freeze_panes = "A4"
        ws.auto_filter.ref = (f"A3:{get_column_letter(len(tables[0].columns))}"
                              f"{3 + len(tables[0])}")


def main():
    args = parse_args()
    base = Path(args.base)
    gc = base / "results/genome_comparison"
    mm, ug, eg = gc / "mmseqs", gc / "unique_genes", gc / "eggnog"
    gbdir = base / "data/genomes/gbff_synteny"
    faa = {"NBRC": base / "data/genomes/NBRC_15308/protein.faa",
           "DSM": base / "data/genomes/DSM_319/download/ncbi_dataset/data/"
                         "GCA_000025805.1/protein.faa"}

    print("Leyendo archivos...")
    cat = pd.read_csv(mm / "gene_categories_v2.tsv", sep="\t")
    cat["tipo"] = [tipo(c, r) for c, r in zip(cat.cepa, cat.replicon)]
    gb = pd.concat([gbff_info(gbdir / "NBRC_15308.gbff", "NBRC"),
                    gbff_info(gbdir / "DSM_319.gbff", "DSM")])
    fwd = pd.read_csv(mm / "NBRC_vs_DSM.tsv", sep="\t", names=MM_COLS, usecols=[0, 1])
    rev = pd.read_csv(mm / "DSM_vs_NBRC.tsv", sep="\t", names=MM_COLS, usecols=[0, 1])
    rbh = pd.read_csv(mm / "RBH.tsv", sep="\t")
    faa_counts = {k: count_fasta(v) for k, v in faa.items()}

    uniq = pd.read_csv(ug / "unique_genes.tsv", sep="\t")
    uniq["tipo"] = [tipo(c, r) for c, r in zip(uniq.cepa, uniq.replicon)]
    blocks = pd.read_csv(mm / "gene_blocks.tsv", sep="\t")
    blocks["tipo"] = [tipo(c, r) for c, r in zip(blocks.cepa, blocks.replicon)]

    em = read_emapper(eg)
    em_counts = em.cepa.value_counts().to_dict()
    kegg_file = eg / "kegg_br08901.json"
    kegg = kegg_hierarchy(kegg_file)
    ann = annotate_unique(uniq, em, kegg)

    # Controles de consistencia
    n_shared = (cat.categoria_v2 == "compartido").groupby(cat.cepa).sum().to_dict()
    if n_shared.get("NBRC") != n_shared.get("DSM"):
        print(f"AVISO: compartidos distintos entre cepas: {n_shared}")
    for c in ("NBRC", "DSM"):
        if (cat.cepa == c).sum() != faa_counts[c]:
            print(f"AVISO: {c}: proteínas en gene_categories_v2 "
                  f"({(cat.cepa == c).sum()}) ≠ protein.faa ({faa_counts[c]})")

    crom = {("DSM", "cromosoma"), ("NBRC", "cromosoma")}
    plasm = {("NBRC", "plasmido")}

    def sel(df, keys):
        return df[[(c, t) in keys for c, t in zip(df.cepa, df.tipo)]]

    def uniq_list(keys):
        return [sel(ann, keys)[[c for c in UNIQ_COLS if c in ann.columns]]]

    def absent(keys):
        d = sel(ann, keys)
        return [d[d.funcion_en_otra_cepa == "no"][[c for c in UNIQ_COLS if c in d.columns]]]

    sheets = [
        ("1_Parametros", sheet_parametros(base, gb, em_counts, faa_counts, kegg_file),
         "Parámetros, datos y criterios"),
        ("2_Embudo_RBH", sheet_embudo(cat, gb, fwd, rev, rbh, faa_counts),
         "De las proteínas a los genes compartidos"),
        ("3_Umbrales", sheet_umbrales(rbh), "Robustez de los RBH a los umbrales"),
        ("4_Categorias", sheet_categorias(cat),
         "Genes por categoría (arriba: por grupo; abajo: por replicón)"),
        ("5_Resumen_unicos", sheet_resumen_unicos(uniq), "Características de los genes únicos"),
        ("6_Unicos_DSM_crom", uniq_list({("DSM", "cromosoma")}),
         "Genes únicos – DSM 319, cromosoma"),
        ("7_Unicos_NBRC_crom", uniq_list({("NBRC", "cromosoma")}),
         "Genes únicos – NBRC 15308, cromosoma"),
        ("8_Unicos_NBRC_plasm", uniq_list(plasm), "Genes únicos – NBRC 15308, plásmidos"),
        ("9_Bloques_crom", sheet_bloques(blocks, crom),
         "Bloques de genes no compartidos – cromosomas (arriba: resumen; abajo: lista)"),
        ("10_Bloques_plasm", sheet_bloques(blocks, plasm),
         "Bloques de genes no compartidos – plásmidos de NBRC (arriba: resumen; abajo: lista)"),
        ("11_Anotacion_resumen", sheet_anotacion(ann),
         "Anotación funcional de los genes únicos (eggNOG-mapper)"),
        ("12_COG", sheet_cog(ann),
         "Genes únicos por categoría COG (un gen puede tener varias letras)"),
        ("13_Rutas_KEGG_crom", sheet_rutas(ann, kegg, crom),
         "Genes únicos por ruta KEGG – cromosomas"),
        ("14_Rutas_KEGG_plasm", sheet_rutas(ann, kegg, plasm),
         "Genes únicos por ruta KEGG – plásmidos de NBRC"),
        ("15_Funcion_ausente_crom", absent(crom),
         "Genes únicos cuyo KO/EC no está en la otra cepa – cromosomas"),
        ("16_Funcion_ausente_plasm", absent(plasm),
         "Genes únicos cuyo KO/EC no está en DSM 319 – plásmidos de NBRC"),
    ]

    out = gc / OUT_NAME
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        idx = pd.DataFrame(INDEX, columns=["Pestaña", "Contenido", "Origen",
                                           "En el documento"])
        write_sheet(xw, "0_Indice", [idx],
                    "Resumen de la comparación de genomas: P. megaterium NBRC 15308 vs DSM 319")
        for name, tables, title in sheets:
            write_sheet(xw, name, tables, title)
            print(f"  {name}")
    print(f"\nGuardado: {out}")


if __name__ == "__main__":
    main()
