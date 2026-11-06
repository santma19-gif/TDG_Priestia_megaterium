"""Recategorización de las proteínas NBRC 15308 – DSM 319 (propuesta del 2026-11-06).

Asigna a cada proteína una de cuatro categorías con nombres que no implican
ortología. Los criterios son exactamente los de la clasificación histórica
(classify_genes.py → gene_categories.tsv y reclassify_partial.py →
gene_categories_v2.tsv); solo cambian los nombres y se añaden columnas de
trazabilidad.

    RBH_compartido                 (antes compartido)
        Proteína de un par RBH del conjunto A-forward (RBH_A_forward.tsv):
        identidad >= 30 %, cobertura NBRC >= 80 % y cobertura DSM >= 80 %,
        con las métricas de la dirección NBRC -> DSM (ver filter_rbh.py).

    similitud_alineada_no_RBH      (antes similar_sin_RBH)
        No es RBH_compartido y tiene al menos un alineamiento, en cualquier
        dirección y como query o target, con identidad >= 30 %, cobertura de
        la query >= 80 % y cobertura del target >= 80 % en el mismo
        alineamiento. No exige reciprocidad.

    correspondencia_parcial        (antes ortologo_parcial)
        Solo para las proteínas que no cumplen ninguna de las dos categorías
        anteriores (las "unico" de la primera clasificación). Tiene al menos
        un alineamiento, en cualquier dirección, con identidad >= 70 % y
        cobertura >= 80 % de la query O del target. Si un alineamiento cumple,
        cuentan las dos proteínas (query y target), aunque solo una alcance
        el 80 %. No exige reciprocidad.

    sin_correspondencia_detectable (antes unico)
        No cumple ninguno de los criterios anteriores con estos parámetros y
        datos. No implica ausencia de homología ni exclusividad del gen.

Cobertura = (fin - inicio + 1) / longitud de la proteína x 100, con las
longitudes de los FASTA de proteínas (igual que los scripts históricos).
La sintenia y el alineamiento nucleotídico NO intervienen en la clasificación.

Entradas (rutas relativas a la raíz del repositorio; configurables):
    results/genome_comparison/mmseqs/NBRC_vs_DSM.tsv      MMseqs2, sin encabezado
    results/genome_comparison/mmseqs/DSM_vs_NBRC.tsv      MMseqs2, sin encabezado
    results/genome_comparison/mmseqs/RBH.tsv              generado por analyze_rbh.py
    results/genome_comparison/mmseqs/RBH_A_forward.tsv    generado por filter_rbh.py
    results/genome_comparison/mmseqs/gene_categories_v2.tsv
        universo de proteínas (CDS con protein_id de los GBFF), locus, producto
        y categorías históricas v1/v2; se usa solo para trazabilidad y validación
    data/genomes/NBRC_15308/protein.faa
    data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa

Salida:
    results/genome_comparison/mmseqs/gene_categories_v3.tsv
    Una fila por proteína (cepa + protein_id), con las columnas:
      cepa, replicon, locus_tag, protein_id, product   de la tabla histórica
      categoria               categoría propuesta (una por proteína)
      categoria_v1, categoria_v2   categorías históricas, sin modificar
      socio_RBH_A_forward     socio en RBH_A_forward.tsv (vacío si no es RBH_compartido)
      socio_RBH_original      socio en RBH.tsv (4.595 pares), aunque no pase A-forward
      n_socios_similitud, socios_similitud
          socios distintos con algún alineamiento que cumple el criterio de
          similitud alineada (identidad >= 30 % y ambas coberturas >= 80 %)
      n_socios_parcial, socios_parcial, cov_propia_max_parcial
          socios distintos con algún alineamiento que cumple el criterio de
          correspondencia parcial, y la cobertura máxima de la propia proteína
          en esos alineamientos
    Las columnas de socios se calculan para todas las proteínas, sea cual sea
    su categoría. Son trazabilidad de los alineamientos, no atributos
    biológicos ni relaciones uno-a-uno.

Uso (desde cualquier directorio; requiere pandas):
    python scripts/genome_comparison/reclassify_categories.py
    python scripts/genome_comparison/reclassify_categories.py --help

El script no escribe la salida si alguna validación falla.
"""

import argparse
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MM = Path("results/genome_comparison/mmseqs")

# Umbrales históricos (porcentajes, comparación inclusiva).
MIN_ID_SIMILAR = 30
MIN_COV_SIMILAR = 80
MIN_ID_PARTIAL = 70
MIN_COV_PARTIAL = 80

STRAINS = ("NBRC", "DSM")
HIT_COLS = ["query", "target", "pident", "alnlen", "qstart", "qend",
            "tstart", "tend", "evalue", "bits"]

# Equivalencia entre nombres históricos y propuestos.
NEW_NAME = {
    "compartido": "RBH_compartido",
    "similar_sin_RBH": "similitud_alineada_no_RBH",
    "ortologo_parcial": "correspondencia_parcial",
    "unico": "sin_correspondencia_detectable",
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=ROOT,
                   help="raíz del repositorio (por defecto, la del script)")
    p.add_argument("--nbrc-faa", type=Path,
                   default=Path("data/genomes/NBRC_15308/protein.faa"))
    p.add_argument("--dsm-faa", type=Path,
                   default=Path("data/genomes/DSM_319/download/ncbi_dataset/data/"
                                "GCA_000025805.1/protein.faa"))
    p.add_argument("--hits-nbrc-dsm", type=Path, default=MM / "NBRC_vs_DSM.tsv")
    p.add_argument("--hits-dsm-nbrc", type=Path, default=MM / "DSM_vs_NBRC.tsv")
    p.add_argument("--rbh", type=Path, default=MM / "RBH.tsv")
    p.add_argument("--rbh-a-forward", type=Path, default=MM / "RBH_A_forward.tsv")
    p.add_argument("--historic", type=Path, default=MM / "gene_categories_v2.tsv")
    p.add_argument("--out", type=Path, default=MM / "gene_categories_v3.tsv")
    return p.parse_args()


def fail(msg):
    sys.exit(f"ERROR: {msg}")


def fasta_lengths(path):
    """Longitud de cada proteína; el identificador es la primera palabra del encabezado."""
    lengths, pid, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if pid is not None:
                    lengths[pid] = n
                pid, n = line[1:].split()[0], 0
                if pid in lengths:
                    fail(f"identificador duplicado en {path}: {pid}")
            elif line:
                n += len(line)
    if pid is not None:
        lengths[pid] = n
    return lengths


def load_hits(path, q_strain, t_strain, lengths):
    """Alineamientos de una dirección, con coberturas y columnas por cepa."""
    d = pd.read_csv(path, sep="\t", header=None, names=HIT_COLS)
    for col, strain in (("query", q_strain), ("target", t_strain)):
        unknown = set(d[col]) - set(lengths[strain])
        if unknown:
            fail(f"{path.name}: {len(unknown)} identificadores de {col} sin longitud")
    d["qcov"] = (d.qend - d.qstart + 1) / d["query"].map(lengths[q_strain]) * 100
    d["tcov"] = (d.tend - d.tstart + 1) / d["target"].map(lengths[t_strain]) * 100
    d["q_strain"], d["t_strain"] = q_strain, t_strain
    return d


def proteins_in(rows):
    """Conjunto de (cepa, proteína) que aparecen como query o target en las filas."""
    return (set(zip(rows.q_strain, rows["query"]))
            | set(zip(rows.t_strain, rows["target"])))


def partners(rows):
    """Por (cepa, proteína): socios distintos y cobertura propia máxima en esas filas."""
    a = rows[["q_strain", "query", "target", "qcov"]].set_axis(
        ["strain", "protein", "partner", "own_cov"], axis=1)
    b = rows[["t_strain", "target", "query", "tcov"]].set_axis(
        ["strain", "protein", "partner", "own_cov"], axis=1)
    both = pd.concat([a, b], ignore_index=True)
    g = both.groupby(["strain", "protein"])
    return pd.DataFrame({
        "socios": g["partner"].agg(lambda s: ";".join(sorted(set(s)))),
        "n_socios": g["partner"].nunique(),
        "cov_propia_max": g["own_cov"].max(),
    })


def main():
    args = parse_args()
    root = args.root.resolve()
    path = lambda p: p if p.is_absolute() else root / p

    # --- Entradas -----------------------------------------------------------
    lengths = {"NBRC": fasta_lengths(path(args.nbrc_faa)),
               "DSM": fasta_lengths(path(args.dsm_faa))}
    hits = pd.concat([
        load_hits(path(args.hits_nbrc_dsm), "NBRC", "DSM", lengths),
        load_hits(path(args.hits_dsm_nbrc), "DSM", "NBRC", lengths),
    ], ignore_index=True)

    rbh = pd.read_csv(path(args.rbh), sep="\t")
    rbh_a = pd.read_csv(path(args.rbh_a_forward), sep="\t")
    hist = pd.read_csv(path(args.historic), sep="\t", keep_default_na=False)

    for name, df, cols in (
        ("RBH", rbh, ["NBRC_protein", "DSM_protein"]),
        ("RBH_A_forward", rbh_a, ["NBRC_protein", "DSM_protein"]),
        ("tabla histórica", hist, ["cepa", "replicon", "locus_tag", "protein_id",
                                   "product", "categoria", "categoria_v2"]),
    ):
        missing = [c for c in cols if c not in df.columns]
        if missing:
            fail(f"faltan columnas en {name}: {missing}")
    for df, name in ((rbh, "RBH"), (rbh_a, "RBH_A_forward")):
        if df.NBRC_protein.duplicated().any() or df.DSM_protein.duplicated().any():
            fail(f"{name}: una proteína aparece en más de un par")
    if not set(zip(rbh_a.NBRC_protein, rbh_a.DSM_protein)) <= set(zip(rbh.NBRC_protein, rbh.DSM_protein)):
        fail("RBH_A_forward contiene pares que no están en RBH.tsv")
    if hist.duplicated(["cepa", "protein_id"]).any():
        fail("la tabla histórica tiene identificadores duplicados")
    for strain in STRAINS:
        ids = set(hist.loc[hist.cepa == strain, "protein_id"])
        if ids != set(lengths[strain]):
            fail(f"{strain}: el universo de la tabla histórica no coincide con el FASTA")

    # --- Criterios ------------------------------------------------------------
    shared = ({("NBRC", p) for p in rbh_a.NBRC_protein}
              | {("DSM", p) for p in rbh_a.DSM_protein})

    sim_rows = hits[(hits.pident >= MIN_ID_SIMILAR)
                    & (hits.qcov >= MIN_COV_SIMILAR)
                    & (hits.tcov >= MIN_COV_SIMILAR)]
    similar = proteins_in(sim_rows)

    par_rows = hits[(hits.pident >= MIN_ID_PARTIAL)
                    & ((hits.qcov >= MIN_COV_PARTIAL) | (hits.tcov >= MIN_COV_PARTIAL))]
    partial = proteins_in(par_rows)

    def classify(strain, pid):
        key = (strain, pid)
        if key in shared:
            return "RBH_compartido"
        if key in similar:
            return "similitud_alineada_no_RBH"
        if key in partial:  # equivale a: era "unico" en la primera clasificación
            return "correspondencia_parcial"
        return "sin_correspondencia_detectable"

    out = hist[["cepa", "replicon", "locus_tag", "protein_id", "product"]].copy()
    out["categoria"] = [classify(s, p) for s, p in zip(out.cepa, out.protein_id)]
    out["categoria_v1"] = hist["categoria"].values
    out["categoria_v2"] = hist["categoria_v2"].values

    # --- Trazabilidad ---------------------------------------------------------
    a_fwd = {**{("NBRC", n): d for n, d in zip(rbh_a.NBRC_protein, rbh_a.DSM_protein)},
             **{("DSM", d): n for n, d in zip(rbh_a.NBRC_protein, rbh_a.DSM_protein)}}
    rbh_any = {**{("NBRC", n): d for n, d in zip(rbh.NBRC_protein, rbh.DSM_protein)},
               **{("DSM", d): n for n, d in zip(rbh.NBRC_protein, rbh.DSM_protein)}}
    keys = list(zip(out.cepa, out.protein_id))
    out["socio_RBH_A_forward"] = [a_fwd.get(k, "") for k in keys]
    out["socio_RBH_original"] = [rbh_any.get(k, "") for k in keys]

    ps, pp = partners(sim_rows), partners(par_rows)
    for prefix, tab in (("similitud", ps), ("parcial", pp)):
        t = tab.reindex(pd.MultiIndex.from_tuples(keys))
        out[f"n_socios_{prefix}"] = t["n_socios"].fillna(0).astype(int).values
        out[f"socios_{prefix}"] = t["socios"].fillna("").values
        if prefix == "parcial":
            out["cov_propia_max_parcial"] = t["cov_propia_max"].round(2).values

    # --- Validaciones ---------------------------------------------------------
    if out.duplicated(["cepa", "protein_id"]).any():
        fail("identificadores duplicados en la tabla final")
    if out["categoria"].isna().any() or not out["categoria"].isin(NEW_NAME.values()).all():
        fail("hay proteínas sin una categoría válida")
    if len(out) != len(hist):
        fail("se perdieron o añadieron proteínas respecto a la tabla histórica")

    v1_recomputed = out["categoria"].replace({"correspondencia_parcial":
                                              "sin_correspondencia_detectable"})
    v1_expected = out["categoria_v1"].map(NEW_NAME)
    v2_expected = out["categoria_v2"].map(NEW_NAME)
    if v1_expected.isna().any() or v2_expected.isna().any():
        fail("la tabla histórica contiene categorías desconocidas")
    n_v1 = int((v1_recomputed != v1_expected).sum())
    n_v2 = int((out["categoria"] != v2_expected).sum())
    if n_v1 or n_v2:
        fail(f"discrepancias con las tablas históricas: v1={n_v1}, v2={n_v2}")

    n_pairs = len(rbh_a)
    for strain in STRAINS:
        n_shared = int(((out.cepa == strain) & (out.categoria == "RBH_compartido")).sum())
        if n_shared != n_pairs:
            fail(f"{strain}: {n_shared} proteínas RBH_compartido para {n_pairs} pares")
    if (out.loc[out.categoria == "RBH_compartido", "socio_RBH_A_forward"] == "").any():
        fail("hay proteínas RBH_compartido sin socio A-forward")

    # --- Salida ---------------------------------------------------------------
    counts = (out.groupby(["cepa", "categoria"]).size().unstack(fill_value=0)
              .reindex(index=list(STRAINS), columns=list(NEW_NAME.values()), fill_value=0))
    print(f"Pares RBH A-forward: {n_pairs}")
    print(counts.to_string())
    print(f"Coincidencia con v1 y v2 históricas: {len(out)} de {len(out)} proteínas")

    out_path = path(args.out)
    out.to_csv(out_path, sep="\t", index=False)
    print(f"Validaciones superadas. Salida: {out_path.relative_to(root) if out_path.is_relative_to(root) else out_path}")


if __name__ == "__main__":
    main()
