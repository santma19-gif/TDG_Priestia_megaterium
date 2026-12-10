"""
¿Con qué funciones metabólicas se relacionan los genes únicos de cada cepa?

Toma la lista de genes únicos (extract_unique.py) y la anotación de eggNOG-mapper,
y resume los genes por categoría COG y por ruta metabólica de KEGG.

Entradas:
  results/genome_comparison/unique_genes/unique_genes.tsv        (de extract_unique.py)
  results/genome_comparison/eggnog/*.emapper.annotations          (eggNOG-mapper)
      Pueden ser:
        a) solo los únicos (unique_NBRC_15308.faa y unique_DSM_319.faa), o
        b) los proteomas completos (recomendado): además permite revisar si la
           función (KO / EC) del gen único SÍ está en la otra cepa con otro gen.

Salidas (en results/genome_comparison/unique_genes/):
  unique_genes_funcion.tsv          cada gen único con su anotación y rutas KEGG
  resumen_COG.tsv                   genes únicos por categoría COG y cepa
  resumen_rutas_KEGG.tsv            genes únicos por ruta metabólica KEGG y cepa
  unicos_metabolismo_KEGG.png/.svg  figura: genes únicos por tipo de metabolismo
  funciones_genes_unicos.xlsx       todo lo anterior en un Excel

Uso:
  python scripts/genome_comparison/unique_metabolism.py
  python scripts/genome_comparison/unique_metabolism.py --solo-cromosoma
"""

import argparse
import io
import json
import re
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

KEGG_BRITE_URL = "https://rest.kegg.jp/get/br:br08901/json"
STRAIN_NAME = {"NBRC": "NBRC 15308", "DSM": "DSM 319"}
STRAIN_COLOR = {"NBRC": "#3a6fb0", "DSM": "#d9822b"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
PREFIX = {"NBRC": "QCY", "DSM": "ADF"}   # para asignar cepa a cada proteína anotada

COG = {
    "J": "Traducción y ribosomas", "A": "Procesamiento de ARN",
    "K": "Transcripción", "L": "Replicación, recombinación y reparación",
    "B": "Cromatina", "D": "Ciclo celular y división", "Y": "Estructura nuclear",
    "V": "Mecanismos de defensa", "T": "Transducción de señales",
    "M": "Pared, membrana y envoltura", "N": "Motilidad", "Z": "Citoesqueleto",
    "W": "Estructuras extracelulares", "U": "Tráfico intracelular y secreción",
    "O": "Modificación postraduccional y chaperonas",
    "X": "Mobiloma: profagos y transposones",
    "C": "Producción y conversión de energía",
    "G": "Transporte y metabolismo de carbohidratos",
    "E": "Transporte y metabolismo de aminoácidos",
    "F": "Transporte y metabolismo de nucleótidos",
    "H": "Transporte y metabolismo de coenzimas",
    "I": "Transporte y metabolismo de lípidos",
    "P": "Transporte y metabolismo de iones inorgánicos",
    "Q": "Metabolitos secundarios",
    "R": "Solo predicción de función general", "S": "Función desconocida",
}
METABOLIC_COG = set("CGEFHIPQ")

# Rutas KEGG que no se cuentan (mapas globales que agrupan casi todo)
SKIP_KEGG_B = {"Global and overview maps"}
# Solo se conservan las categorías KEGG (nivel A) con sentido en bacterias;
# se excluyen "Human Diseases", "Organismal Systems" y "Drug Development".
KEEP_KEGG_A = {"Metabolism", "Genetic Information Processing",
               "Environmental Information Processing", "Cellular Processes"}


def keep_pathway(pid, kegg):
    """True si la ruta se cuenta: no es mapa global (011xx/012xx) y su nivel A aplica."""
    if pid.startswith(("011", "012")):
        return False
    if not kegg:            # sin jerarquía KEGG descargada: no se puede filtrar más
        return True
    k = kegg.get(pid)
    if k is None:           # ruta retirada de KEGG (p. ej. 01130)
        return False
    return k["nivel_A"] in KEEP_KEGG_A and k["nivel_B"] not in SKIP_KEGG_B


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    p.add_argument("--solo-cromosoma", action="store_true",
                   help="Excluir los genes de plásmidos de NBRC")
    return p.parse_args()


# ----------------------------------------------------------------------------
# Lectura de datos
# ----------------------------------------------------------------------------
def read_emapper(folder):
    """Une todos los *.emapper.annotations de la carpeta."""
    files = sorted(folder.glob("*.emapper.annotations"))
    if not files:
        raise SystemExit(f"No hay archivos *.emapper.annotations en {folder}")
    dfs = []
    for f in files:
        with open(f) as fh:
            lines = [l for l in fh if not l.startswith("##")]
        dfs.append(pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str))
        print(f"Leído: {f.name} ({len(dfs[-1])} proteínas)")
    em = pd.concat(dfs).rename(columns={"#query": "protein_id"})
    em = em.drop_duplicates("protein_id")
    em = em.replace({"-": np.nan, "": np.nan})
    em["cepa"] = np.select([em.protein_id.str.startswith(PREFIX["NBRC"]),
                            em.protein_id.str.startswith(PREFIX["DSM"])],
                           ["NBRC", "DSM"], default="")
    return em


def kegg_hierarchy(cache):
    """Nombre y categoría (A/B) de cada ruta KEGG, desde br08901 (con caché local)."""
    if not cache.exists():
        try:
            print("Descargando clasificación de rutas KEGG (br08901)...")
            with urllib.request.urlopen(KEGG_BRITE_URL, timeout=30) as r:
                cache.write_bytes(r.read())
        except Exception as e:
            print(f"AVISO: no se pudo descargar KEGG ({e}). "
                  "Las rutas quedarán solo con su código.")
            return {}
    tree = json.loads(cache.read_text())
    info = {}
    for a in tree.get("children", []):
        for b in a.get("children", []):
            for c in b.get("children", []):
                m = re.match(r"^(\d{5})\s+(.*)$", c["name"])
                if m:
                    info[m.group(1)] = dict(ruta=m.group(2), nivel_A=a["name"],
                                            nivel_B=b["name"])
    return info


def pathway_ids(cell):
    """'ko00010,ko00020,map00010,map00020' -> ['00010', '00020']"""
    if pd.isna(cell):
        return []
    return sorted({m for m in re.findall(r"map(\d{5})", cell)})


def split_list(cell, prefix=""):
    if pd.isna(cell):
        return set()
    return {x.strip().replace(prefix, "") for x in cell.split(",") if x.strip()}


# ----------------------------------------------------------------------------
def main():
    args = parse_args()
    base = Path(args.base)
    ug = base / "results/genome_comparison/unique_genes"
    eg = base / "results/genome_comparison/eggnog"

    uniq = pd.read_csv(ug / "unique_genes.tsv", sep="\t")
    if args.solo_cromosoma:
        uniq = uniq[uniq.tipo_replicon == "cromosoma"]
    em = read_emapper(eg)
    kegg = kegg_hierarchy(eg / "kegg_br08901.json")

    keep = ["protein_id", "Preferred_name", "Description", "COG_category", "EC",
            "KEGG_ko", "KEGG_Pathway", "KEGG_Module", "BiGG_Reaction", "PFAMs"]
    df = uniq.merge(em[[c for c in keep if c in em.columns]], on="protein_id",
                    how="left")
    df["anotado_eggnog"] = df.Description.notna() | df.COG_category.notna()

    # Rutas KEGG con nombre (sin mapas globales)
    def rutas(cell):
        out = []
        for pid in pathway_ids(cell):
            if not keep_pathway(pid, kegg):
                continue
            k = kegg.get(pid)
            out.append(f"{pid} {k['ruta']}" if k else pid)
        return "; ".join(out)
    df["rutas_KEGG"] = df.KEGG_Pathway.apply(rutas)
    df["metabolico"] = (df.EC.notna() | df.BiGG_Reaction.notna()
                        | df.COG_category.fillna("").apply(
                            lambda s: any(ch in METABOLIC_COG for ch in s)))

    # ¿Está la misma función (KO o EC) en la otra cepa? Solo si se anotó el proteoma completo
    full = {c: (em.cepa == c).sum() > (uniq.cepa == c).sum() * 1.5 for c in ("NBRC", "DSM")}
    df["funcion_en_otra_cepa"] = "no evaluado"
    for cepa in ("NBRC", "DSM"):
        other = OTHER[cepa]
        if not full[other]:
            continue
        other_em = em[em.cepa == other]
        other_ko = set().union(*other_em.KEGG_ko.apply(split_list, prefix="ko:"))
        other_ec = set().union(*other_em.EC.apply(split_list))
        m = df.cepa == cepa
        def check(r):
            ko, ec = split_list(r.KEGG_ko, "ko:"), split_list(r.EC)
            if not ko and not ec:
                return "sin KO/EC"
            return "sí" if (ko & other_ko) or (ec & other_ec) else "no"
        df.loc[m, "funcion_en_otra_cepa"] = df[m].apply(check, axis=1)

    # ------------------------------------------------------------------------
    # Resúmenes
    # ------------------------------------------------------------------------
    cog_rows = []
    for cepa, g in df.groupby("cepa"):
        cats = g.COG_category.fillna("")
        for letter, desc in COG.items():
            n = cats.str.contains(letter, regex=False).sum()
            if n:
                cog_rows.append(dict(cepa=cepa, COG=letter, descripcion=desc, genes=n,
                                     pct=round(100 * n / len(g), 1),
                                     metabolica=letter in METABOLIC_COG))
        n0 = (cats == "").sum()
        cog_rows.append(dict(cepa=cepa, COG="-", descripcion="Sin categoría COG",
                             genes=n0, pct=round(100 * n0 / len(g), 1), metabolica=False))
    cog = pd.DataFrame(cog_rows).sort_values(["cepa", "genes"], ascending=[True, False])

    path_rows = []
    for _, r in df.iterrows():
        for pid in pathway_ids(r.KEGG_Pathway):
            if not keep_pathway(pid, kegg):
                continue
            k = kegg.get(pid, dict(ruta="", nivel_A="", nivel_B=""))
            path_rows.append(dict(cepa=r.cepa, ruta_id=pid, ruta=k["ruta"],
                                  nivel_A=k["nivel_A"], nivel_B=k["nivel_B"],
                                  locus_tag=r.locus_tag,
                                  gen=r.Preferred_name if pd.notna(r.Preferred_name) else ""))
    paths = pd.DataFrame(path_rows, columns=["cepa", "ruta_id", "ruta", "nivel_A",
                                             "nivel_B", "locus_tag", "gen"])
    rutas_res = (paths.groupby(["cepa", "nivel_A", "nivel_B", "ruta_id", "ruta"])
                 .agg(genes=("locus_tag", "nunique"),
                      locus_tags=("locus_tag", lambda s: ", ".join(sorted(set(s)))),
                      nombres=("gen", lambda s: ", ".join(sorted({x for x in s if x}))))
                 .reset_index().sort_values(["cepa", "genes"], ascending=[True, False]))

    resumen = df.groupby("cepa").agg(
        genes_unicos=("protein_id", "size"),
        anotados_eggnog=("anotado_eggnog", "sum"),
        con_EC=("EC", lambda s: s.notna().sum()),
        con_KO=("KEGG_ko", lambda s: s.notna().sum()),
        con_ruta_KEGG=("rutas_KEGG", lambda s: (s != "").sum()),
        con_reaccion_BiGG=("BiGG_Reaction", lambda s: s.notna().sum()),
        metabolicos=("metabolico", "sum"),
    ).reset_index()
    if (df.funcion_en_otra_cepa != "no evaluado").any():
        aus = df[df.funcion_en_otra_cepa == "no"].groupby("cepa").size()
        resumen["KO_EC_ausente_en_otra_cepa"] = resumen.cepa.map(aus).fillna(0).astype(int)

    # ------------------------------------------------------------------------
    # Guardar
    # ------------------------------------------------------------------------
    cols = ["cepa", "replicon", "tipo_replicon", "locus_tag", "protein_id", "product",
            "start", "end", "strand", "bloque_id", "anotado_eggnog", "Preferred_name",
            "Description", "COG_category", "EC", "KEGG_ko", "rutas_KEGG", "KEGG_Module",
            "BiGG_Reaction", "metabolico", "funcion_en_otra_cepa"]
    cols = [c for c in cols if c in df.columns]
    df[cols].to_csv(ug / "unique_genes_funcion.tsv", sep="\t", index=False)
    cog.to_csv(ug / "resumen_COG.tsv", sep="\t", index=False)
    rutas_res.to_csv(ug / "resumen_rutas_KEGG.tsv", sep="\t", index=False)

    xlsx = ug / "funciones_genes_unicos.xlsx"
    try:
        with pd.ExcelWriter(xlsx) as xw:
            resumen.to_excel(xw, sheet_name="Resumen", index=False)
            for cepa, name in (("NBRC", "NBRC_15308"), ("DSM", "DSM_319")):
                df.loc[df.cepa == cepa, cols].to_excel(xw, sheet_name=f"Genes_{name}",
                                                       index=False)
                rutas_res[rutas_res.cepa == cepa].to_excel(
                    xw, sheet_name=f"Rutas_{name}", index=False)
            cog.to_excel(xw, sheet_name="COG", index=False)
            df.loc[df.metabolico, cols].to_excel(xw, sheet_name="Solo_metabolicos",
                                                 index=False)
        print(f"Excel: {xlsx}")
    except ImportError:
        print("AVISO: instala openpyxl para generar el Excel.")

    plot_metabolism(paths, ug)

    print("\n" + resumen.to_string(index=False))
    for cepa in ("NBRC", "DSM"):
        top = rutas_res[rutas_res.cepa == cepa].head(10)
        print(f"\nRutas KEGG con más genes únicos en {STRAIN_NAME[cepa]}:")
        print(top[["ruta_id", "ruta", "genes"]].to_string(index=False))


def plot_metabolism(paths, outdir):
    """Genes únicos por tipo de metabolismo (nivel B de KEGG, solo 'Metabolism')."""
    met = paths[paths.nivel_A.str.contains("Metabolism", na=False)]
    if met.empty:
        print("AVISO: no hay rutas metabólicas KEGG para graficar.")
        return
    counts = (met.groupby(["nivel_B", "cepa"]).locus_tag.nunique()
              .unstack(fill_value=0).reindex(columns=["NBRC", "DSM"], fill_value=0))
    counts = counts.loc[counts.sum(axis=1).sort_values().index]

    fig, ax = plt.subplots(figsize=(8, 0.45 * len(counts) + 1.5))
    y = np.arange(len(counts))
    h = 0.38
    for i, cepa in enumerate(["NBRC", "DSM"]):
        vals = counts[cepa].values
        pos = y + (h / 2 if i == 0 else -h / 2)
        ax.barh(pos, vals, height=h, color=STRAIN_COLOR[cepa],
                label=STRAIN_NAME[cepa], edgecolor="white", linewidth=1)
        for p, v in zip(pos, vals):
            if v:
                ax.text(v + 0.2, p, str(v), va="center", fontsize=8, color="#333333")
    ax.set_yticks(y, counts.index, fontsize=9)
    ax.set_xlabel("Número de genes únicos")
    ax.set_title("Genes únicos por tipo de metabolismo (KEGG)", fontsize=11)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    fig.text(0.01, 0.005, "Un gen puede participar en varias rutas de una misma categoría; "
             "se cuenta una vez por categoría.", fontsize=7, color="#555555")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    for ext in ("png", "svg"):
        f = outdir / f"unicos_metabolismo_KEGG.{ext}"
        fig.savefig(f, dpi=300, bbox_inches="tight")
        print(f"Guardado: {f}")


if __name__ == "__main__":
    main()
