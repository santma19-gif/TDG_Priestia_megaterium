"""Integración descriptiva: anotación funcional (eggNOG-mapper) × presencia-ausencia.

Cruza las 1095 proteínas candidatas (categoria_v2 = unico ≡ categoria_v3 =
sin_correspondencia_detectable) con su clase de presencia-ausencia del análisis
completo del 2026-11-07. Es solo descriptivo: no hay pruebas de enriquecimiento ni
categorías funcionales nuevas. No ejecuta eggNOG-mapper ni el pipeline de
presencia-ausencia; solo lee sus salidas.

Entradas (solo lectura, rutas relativas a la raíz del repositorio):
  results/genome_comparison/presence_absence_full/tables/proteins.tsv
  results/genome_comparison/presence_absence_full/tables/review_queue.tsv
  results/genome_comparison/unique_genes/unique_genes_funcion.tsv   (2026-10-20)
  results/genome_comparison/unique_genes/unique_genes.tsv           (2026-10-20)
  results/genome_comparison/eggnog/{NBRC_15308,DSM_319}.emapper.annotations
  results/genome_comparison/eggnog/kegg_br08901.json

Salidas: results/genome_comparison/functional_presence_absence/{tables,reports}/

Uso:
  python -I results/genome_comparison/functional_presence_absence/scripts/integrate_function_presence_absence.py
"""

import argparse
import hashlib
import io
import json
import platform
import re
from pathlib import Path

import pandas as pd

CLASS_ORDER = ["0", "1a", "1b", "1c", "1_indeterminado", "2", "3", "4"]
GROUP_ORDER = ["cand_NBRC_cromosoma", "cand_NBRC_plasmido", "cand_DSM"]
EMAPPER = {"NBRC": "NBRC_15308.emapper.annotations", "DSM": "DSM_319.emapper.annotations"}
PREFIX = {"NBRC": "QCY", "DSM": "ADF"}

# Recuentos brutos del informe presence_absence_full/reports/full_analysis_report.md (§2)
EXPECTED = {
    ("cand_NBRC_cromosoma", "1a"): 8, ("cand_NBRC_cromosoma", "1b"): 66,
    ("cand_NBRC_cromosoma", "1c"): 24, ("cand_NBRC_cromosoma", "1_indeterminado"): 0,
    ("cand_NBRC_cromosoma", "2"): 257, ("cand_NBRC_cromosoma", "3"): 9,
    ("cand_NBRC_cromosoma", "4"): 91,
    ("cand_DSM", "1a"): 10, ("cand_DSM", "1b"): 131, ("cand_DSM", "1c"): 58,
    ("cand_DSM", "1_indeterminado"): 5, ("cand_DSM", "2"): 121, ("cand_DSM", "3"): 6,
    ("cand_DSM", "4"): 31,
    ("cand_NBRC_plasmido", "0"): 278,
}

COG = {
    "J": "Traducción y ribosomas", "A": "Procesamiento de ARN", "K": "Transcripción",
    "L": "Replicación, recombinación y reparación", "B": "Cromatina",
    "D": "Ciclo celular y división", "Y": "Estructura nuclear", "V": "Mecanismos de defensa",
    "T": "Transducción de señales", "M": "Pared, membrana y envoltura", "N": "Motilidad",
    "Z": "Citoesqueleto", "W": "Estructuras extracelulares",
    "U": "Tráfico intracelular y secreción",
    "O": "Modificación postraduccional y chaperonas", "X": "Mobiloma: profagos y transposones",
    "C": "Producción y conversión de energía", "G": "Transporte y metabolismo de carbohidratos",
    "E": "Transporte y metabolismo de aminoácidos", "F": "Transporte y metabolismo de nucleótidos",
    "H": "Transporte y metabolismo de coenzimas", "I": "Transporte y metabolismo de lípidos",
    "P": "Transporte y metabolismo de iones inorgánicos", "Q": "Metabolitos secundarios",
    "R": "Solo predicción de función general", "S": "Función desconocida",
}

FUNC_FIELDS = ["COG_category", "Description", "Preferred_name", "GOs", "EC", "KEGG_ko",
               "KEGG_Pathway", "KEGG_Module", "KEGG_Reaction", "KEGG_rclass", "BRITE",
               "KEGG_TC", "CAZy", "BiGG_Reaction", "PFAMs"]


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def split(cell, prefix=""):
    if pd.isna(cell) or cell in ("", "-"):
        return []
    return sorted({x.strip().replace(prefix, "") for x in str(cell).split(",") if x.strip()})


def read_emapper(path):
    lines = [l for l in open(path) if not l.startswith("##")]
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str)
    return df.rename(columns={"#query": "protein_id"})


def kegg_hierarchy(path):
    tree = json.loads(Path(path).read_text())
    info = {}
    for a in tree.get("children", []):
        for b in a.get("children", []):
            for c in b.get("children", []):
                m = re.match(r"^(\d{5})\s+(.*)$", c["name"])
                if m:
                    info[m.group(1)] = (m.group(2), a["name"], b["name"])
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    base = Path(ap.parse_args().base)
    gc = base / "results/genome_comparison"
    out = gc / "functional_presence_absence"
    tdir, rdir = out / "tables", out / "reports"
    tdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)

    inputs = {
        "proteins": gc / "presence_absence_full/tables/proteins.tsv",
        "review_queue": gc / "presence_absence_full/tables/review_queue.tsv",
        "funcion": gc / "unique_genes/unique_genes_funcion.tsv",
        "unique_genes": gc / "unique_genes/unique_genes.tsv",
        "em_NBRC": gc / "eggnog" / EMAPPER["NBRC"],
        "em_DSM": gc / "eggnog" / EMAPPER["DSM"],
        "kegg": gc / "eggnog/kegg_br08901.json",
    }
    md5_before = {k: md5(v) for k, v in inputs.items()}

    pa = pd.read_csv(inputs["proteins"], sep="\t", dtype=str)
    rq = pd.read_csv(inputs["review_queue"], sep="\t", dtype=str)
    fu = pd.read_csv(inputs["funcion"], sep="\t", dtype=str)
    ug = pd.read_csv(inputs["unique_genes"], sep="\t", dtype=str)
    em = pd.concat([read_emapper(inputs["em_NBRC"]), read_emapper(inputs["em_DSM"])])
    kegg = kegg_hierarchy(inputs["kegg"])

    checks = []

    def check(name, ok, detail):
        checks.append(dict(control=name, resultado="OK" if ok else "DISCREPANCIA",
                           detalle=detail))

    # ------------------------------------------------------------------ claves
    for nm, d in (("proteins.tsv", pa), ("unique_genes_funcion.tsv", fu),
                  ("unique_genes.tsv", ug)):
        check(f"{nm}: 1095 filas", len(d) == 1095, f"{len(d)} filas")
        check(f"{nm}: protein_id sin duplicados", not d.protein_id.duplicated().any(),
              f"{d.protein_id.duplicated().sum()} duplicados")
    check("emapper: protein_id sin duplicados", not em.protein_id.duplicated().any(),
          f"{em.protein_id.duplicated().sum()} duplicados en {len(em)} filas")
    s_pa, s_fu, s_ug = set(pa.protein_id), set(fu.protein_id), set(ug.protein_id)
    check("Mismo conjunto de protein_id (proteins vs funcion vs unique_genes)",
          s_pa == s_fu == s_ug,
          f"solo proteins: {len(s_pa - s_fu)}; solo funcion: {len(s_fu - s_pa)}; "
          f"solo unique_genes: {len(s_ug - s_pa)}")
    check("unique_genes.tsv: todas categoria_v2 = unico",
          (ug.categoria_v2 == "unico").all(), str(ug.categoria_v2.value_counts().to_dict()))
    check("proteins.tsv: todas categoria_v3 = sin_correspondencia_detectable",
          (pa.categoria_v3 == "sin_correspondencia_detectable").all(),
          str(pa.categoria_v3.value_counts().to_dict()))
    check("proteins.tsv: conjunto = completo", (pa.conjunto == "completo").all(),
          str(pa.conjunto.value_counts().to_dict()))
    bad_pref = pa[~pa.apply(lambda r: r.protein_id.startswith(PREFIX[r.cepa_origen]), axis=1)]
    check("Prefijo de protein_id coherente con cepa_origen", bad_pref.empty,
          f"{len(bad_pref)} incoherentes")

    # ------------------------------------------------------ concordancia de metadatos
    m = pa.merge(fu, on="protein_id", suffixes=("", "_fu"), validate="one_to_one")
    for a, b in (("cepa_origen", "cepa"), ("replicon", "replicon_fu"),
                 ("tipo_replicon", "tipo_replicon_fu"), ("locus_tag", "locus_tag_fu"),
                 ("product", "product_fu")):
        n = (m[a].fillna("") != m[b].fillna("")).sum()
        check(f"Concordancia {a} (proteins) vs {b.replace('_fu', '')} (funcion)", n == 0,
              f"{n} diferencias")

    # ------------------------------------------------------------- clase detallada
    pa["clase_pa"] = pa.apply(lambda r: r.subtipo if r.clase == "1" else r.clase, axis=1)
    check("Clase 1 siempre con subtipo",
          not pa[(pa.clase == "1")].subtipo.isna().any(),
          f"{pa[(pa.clase == '1')].subtipo.isna().sum()} clase 1 sin subtipo")
    check("Subtipo vacío fuera de la clase 1",
          pa[pa.clase != "1"].subtipo.isna().all(),
          f"{pa[pa.clase != '1'].subtipo.notna().sum()} con subtipo")
    obs = pa.groupby(["grupo", "clase_pa"]).size()
    diffs = []
    for k, v in EXPECTED.items():
        o = int(obs.get(k, 0))
        if o != v:
            diffs.append(f"{k}: informe {v}, tabla {o}")
    extra = [k for k in obs.index if k not in EXPECTED]
    check("Recuentos grupo × clase = informe full_analysis_report.md §2",
          not diffs and not extra, "; ".join(diffs + [f"no esperado: {e}" for e in extra])
          or "15 celdas coinciden; total 1095")

    # ------------------------------------------------------------- cola de revisión
    rq_ids = set(rq.protein_id)
    mot_ids = set(pa[pa.motivo_revision.notna() & (pa.motivo_revision != "")].protein_id)
    check("review_queue.tsv = proteínas con motivo_revision en proteins.tsv",
          rq_ids == mot_ids, f"cola {len(rq_ids)}; con motivo {len(mot_ids)}; "
          f"diferencia {len(rq_ids ^ mot_ids)}")
    rqm = rq.merge(pa[["protein_id", "clase_pa"]], on="protein_id")
    n = (rqm.clase != rqm.clase_pa).sum()
    check("review_queue.tsv: clase coincide con clase_pa", n == 0, f"{n} diferencias")
    pa["en_cola_revision"] = pa.protein_id.isin(rq_ids)

    # ------------------------------------------------------------- anotación eggNOG
    em_c = em.set_index("protein_id")
    has_row = pa.protein_id.isin(em_c.index)
    ann = em_c.reindex(pa.protein_id)[["seed_ortholog", "evalue", "score", "max_annot_lvl",
                                       "eggNOG_OGs"] + FUNC_FIELDS].reset_index()
    ann = ann.replace({"-": pd.NA, "": pd.NA})

    # Concordancia con la tabla del 2026-10-20 (que usó los mismos archivos)
    fm = fu.set_index("protein_id").reindex(pa.protein_id)
    am = ann.set_index("protein_id")
    for c in ("COG_category", "Description", "Preferred_name", "EC", "KEGG_ko",
              "KEGG_Module", "BiGG_Reaction"):
        n = (fm[c].fillna("") != am[c].fillna("")).sum()
        check(f"Concordancia {c}: emapper vs unique_genes_funcion.tsv", n == 0,
              f"{n} diferencias")
    ann_flag = (am.Description.notna() | am.COG_category.notna())
    n = (fm.anotado_eggnog.map({"True": True, "False": False}).values != ann_flag.values).sum()
    check("anotado_eggnog (2026-10-20) = Description o COG presentes", n == 0,
          f"{n} diferencias")

    # rutas_KEGG (filtro 2026-10-20) ⊂ mapas de KEGG_Pathway
    viol = 0
    for pid, rk, kp in zip(pa.protein_id, fm.rutas_KEGG, am.KEGG_Pathway):
        ids = set(re.findall(r"(?:^|; )(\d{5})", rk)) if pd.notna(rk) else set()
        raw = set(re.findall(r"map(\d{5})", kp)) if pd.notna(kp) else set()
        viol += len(ids - raw)
    check("rutas_KEGG (filtradas) ⊂ KEGG_Pathway original", viol == 0,
          f"{viol} rutas filtradas sin mapa original")

    def status(row_present, r):
        if not row_present:
            return "sin_fila_eggnog"
        func = [f for f in FUNC_FIELDS if pd.notna(r[f])]
        if not func:
            return "fila_solo_ortologo"
        if func == ["PFAMs"]:
            return "fila_solo_PFAM"
        return "fila_con_anotacion"
    ann["estado_eggnog"] = [status(h, r) for h, (_, r) in zip(has_row, ann.iterrows())]

    # ------------------------------------------------------------- tabla integrada
    keep_pa = ["protein_id", "cepa_origen", "grupo", "replicon", "tipo_replicon", "locus_tag",
               "product", "longitud_aa", "clase_longitud", "categoria_v3", "clase", "subtipo",
               "clase_pa", "motivo_clase", "estado_contexto", "principal_senales_1c",
               "n_loci_sobre_ruido_fuera_del_locus", "marcas", "motivo_revision",
               "en_cola_revision", "id_grupo_duplicado", "duplicados"]
    integ = pa[keep_pa].merge(ann, on="protein_id", how="left", validate="one_to_one")
    integ["hipotetica_product"] = integ["product"].fillna("").str.contains(
        "hypothetical", case=False)
    integ["rutas_KEGG_filtradas_20oct"] = fm.rutas_KEGG.values
    integ["metabolico_20oct"] = fm.metabolico.values
    integ["funcion_en_otra_cepa_20oct"] = fm.funcion_en_otra_cepa.values

    # KO / EC en el proteoma completo de cada cepa (lectura de las anotaciones existentes)
    em["cepa"] = em.protein_id.str[:3].map({v: k for k, v in PREFIX.items()})
    prot_ko = {c: set().union(*em[em.cepa == c].KEGG_ko.apply(split, prefix="ko:"))
               for c in ("NBRC", "DSM")}
    prot_ec = {c: set().union(*em[em.cepa == c].EC.apply(split)) for c in ("NBRC", "DSM")}

    integ["clase_pa"] = pd.Categorical(integ.clase_pa, CLASS_ORDER, ordered=True)
    integ["grupo"] = pd.Categorical(integ.grupo, GROUP_ORDER, ordered=True)
    integ = integ.sort_values(["grupo", "clase_pa", "replicon", "locus_tag"])
    integ.to_csv(tdir / "integrated_proteins.tsv", sep="\t", index=False)

    gkeys = ["grupo", "clase_pa"]

    # ------------------------------------------------------------- resumen cepa × clase
    s = (integ.groupby(gkeys, observed=True).size().rename("n_proteinas").reset_index())
    s["n_secuencias_unicas"] = (integ.assign(seq=integ.id_grupo_duplicado.fillna(integ.protein_id))
                                .groupby(gkeys, observed=True).seq.nunique().values)
    s["en_cola_revision"] = integ.groupby(gkeys, observed=True).en_cola_revision.sum().values
    s["esperado_informe"] = [EXPECTED.get((g, c), 0) for g, c in zip(s.grupo, s.clase_pa)]
    s.to_csv(tdir / "summary_group_class.tsv", sep="\t", index=False)
    wide = (integ.groupby(gkeys, observed=False).size().unstack(fill_value=0))
    wide["total"] = wide.sum(axis=1)
    wide.loc["total"] = wide.sum()
    wide.to_csv(tdir / "summary_group_class_wide.tsv", sep="\t")

    # ------------------------------------------------------------- cobertura por clase
    def coverage(g):
        kos = set().union(*g.KEGG_ko.apply(split, prefix="ko:"))
        ecs = set().union(*g.EC.apply(split))
        return pd.Series(dict(
            n_proteinas=len(g),
            hipotetica_product=int(g.hipotetica_product.sum()),
            sin_fila_eggnog=int((g.estado_eggnog == "sin_fila_eggnog").sum()),
            fila_solo_ortologo=int((g.estado_eggnog == "fila_solo_ortologo").sum()),
            fila_solo_PFAM=int((g.estado_eggnog == "fila_solo_PFAM").sum()),
            fila_con_anotacion=int((g.estado_eggnog == "fila_con_anotacion").sum()),
            con_Description=int(g.Description.notna().sum()),
            con_COG=int(g.COG_category.notna().sum()),
            COG_solo_S=int((g.COG_category == "S").sum()),
            con_KO=int(g.KEGG_ko.notna().sum()), KO_distintos=len(kos),
            con_EC=int(g.EC.notna().sum()), EC_distintos=len(ecs),
            con_KEGG_Pathway_original=int(g.KEGG_Pathway.notna().sum()),
            con_ruta_KEGG_filtrada=int(g.rutas_KEGG_filtradas_20oct.notna().sum()),
            con_KEGG_Module=int(g.KEGG_Module.notna().sum()),
            con_BiGG=int(g.BiGG_Reaction.notna().sum()),
            con_PFAM=int(g.PFAMs.notna().sum()),
            con_BRITE=int(g.BRITE.notna().sum()),
        ))
    cov = integ.groupby(gkeys, observed=True).apply(coverage, include_groups=False).reset_index()
    cov_cls = integ.groupby("clase_pa", observed=True).apply(
        coverage, include_groups=False).reset_index()
    cov_cls.insert(0, "grupo", "todas")
    pd.concat([cov, cov_cls]).to_csv(tdir / "annotation_coverage_by_class.tsv", sep="\t",
                                     index=False)

    # ------------------------------------------------------------- COG por clase
    rows = []
    for (g, c), d in integ.groupby(gkeys, observed=True):
        cats = d.COG_category.fillna("")
        for letter, desc in COG.items():
            n = int(cats.str.contains(letter, regex=False).sum())
            if n:
                rows.append(dict(grupo=g, clase_pa=c, COG=letter, descripcion=desc,
                                 n_proteinas=n, n_proteinas_clase=len(d),
                                 pct_de_la_clase=round(100 * n / len(d), 1)))
        n0 = int((cats == "").sum())
        rows.append(dict(grupo=g, clase_pa=c, COG="-", descripcion="Sin categoría COG",
                         n_proteinas=n0, n_proteinas_clase=len(d),
                         pct_de_la_clase=round(100 * n0 / len(d), 1)))
    cog = pd.DataFrame(rows)
    cog.to_csv(tdir / "cog_by_class.tsv", sep="\t", index=False)
    cw = cog.pivot_table(index=["COG", "descripcion"], columns=["grupo", "clase_pa"],
                         values="n_proteinas", aggfunc="sum", fill_value=0, observed=True)
    cw.columns = [f"{g}|{c}" for g, c in cw.columns]
    cw.to_csv(tdir / "cog_by_class_wide.tsv", sep="\t")

    # ------------------------------------------------------------- KO y EC por clase
    def feature_table(col, prefix, proteome_sets, label):
        rec = []
        for _, r in integ.iterrows():
            for x in split(r[col], prefix):
                rec.append(dict(id=x, cepa=r.cepa_origen, grupo=r.grupo, clase_pa=r.clase_pa,
                                protein_id=r.protein_id,
                                nombre=r.Preferred_name if pd.notna(r.Preferred_name) else "",
                                desc=r.Description if pd.notna(r.Description) else ""))
        long = pd.DataFrame(rec)
        long.rename(columns={"id": label}).to_csv(tdir / f"{label}_protein_long.tsv",
                                                  sep="\t", index=False)
        out = []
        for x, d in long.groupby("id"):
            row = {label: x,
                   "nombres_eggnog": "; ".join(sorted({n for n in d.nombre if n})),
                   "descripcion_ejemplo": next((t for t in d.desc if t), "")[:120]}
            for cepa in ("NBRC", "DSM"):
                dc = d[d.cepa == cepa]
                row[f"n_prot_{cepa}"] = dc.protein_id.nunique()
                row[f"clases_{cepa}"] = "; ".join(
                    f"{c}:{n}" for c, n in dc.groupby("clase_pa", observed=True)
                    .protein_id.nunique().items() if n)
                row[f"proteinas_{cepa}"] = ", ".join(sorted(set(dc.protein_id)))
            row["en_candidatas"] = ("ambas" if row["n_prot_NBRC"] and row["n_prot_DSM"]
                                    else "solo_NBRC" if row["n_prot_NBRC"] else "solo_DSM")
            row["en_proteoma_NBRC"] = x in proteome_sets["NBRC"]
            row["en_proteoma_DSM"] = x in proteome_sets["DSM"]
            out.append(row)
        tab = pd.DataFrame(out).sort_values(["en_candidatas", label])
        tab.to_csv(tdir / f"{label}_by_class.tsv", sep="\t", index=False)
        return long, tab

    ko_long, ko_tab = feature_table("KEGG_ko", "ko:", prot_ko, "KO")
    ec_long, ec_tab = feature_table("EC", "", prot_ec, "EC")

    # Resumen KO/EC: candidatas vs proteoma, por grupo y clase (proteínas, sin duplicar)
    def otra(r, col, prefix, sets):
        ids = split(r[col], prefix)
        if not ids:
            return "sin_" + col
        other = "DSM" if r.cepa_origen == "NBRC" else "NBRC"
        return "alguno_en_proteoma_otra_cepa" if set(ids) & sets[other] \
            else "ninguno_en_proteoma_otra_cepa"
    integ["KO_en_otra_cepa"] = integ.apply(otra, axis=1, args=("KEGG_ko", "ko:", prot_ko))
    integ["EC_en_otra_cepa"] = integ.apply(otra, axis=1, args=("EC", "", prot_ec))
    ko_ec = []
    for col in ("KO_en_otra_cepa", "EC_en_otra_cepa"):
        t = integ.groupby(gkeys + [col], observed=True).size().rename("n_proteinas") \
            .reset_index().rename(columns={col: "estado"})
        t.insert(2, "anotacion", col.split("_")[0])
        ko_ec.append(t)
    pd.concat(ko_ec).to_csv(tdir / "ko_ec_other_strain_by_class.tsv", sep="\t", index=False)
    integ.to_csv(tdir / "integrated_proteins.tsv", sep="\t", index=False)  # con columnas KO/EC

    # ------------------------------------------------------------- rutas KEGG por clase
    rec = []
    for _, r in integ.iterrows():
        rk = r.rutas_KEGG_filtradas_20oct
        if pd.isna(rk):
            continue
        for item in str(rk).split("; "):
            pid = item.split(" ")[0]
            name, la, lb = kegg.get(pid, ("", "", ""))
            rec.append(dict(grupo=r.grupo, clase_pa=r.clase_pa, ruta_id=pid, ruta=name,
                            nivel_A=la, nivel_B=lb, protein_id=r.protein_id,
                            nombre=r.Preferred_name if pd.notna(r.Preferred_name) else ""))
    pl = pd.DataFrame(rec)
    pt = (pl.groupby(["grupo", "clase_pa", "nivel_A", "nivel_B", "ruta_id", "ruta"],
                     observed=True)
          .agg(n_proteinas=("protein_id", "nunique"),
               proteinas=("protein_id", lambda s: ", ".join(sorted(set(s)))),
               nombres=("nombre", lambda s: ", ".join(sorted({x for x in s if x}))))
          .reset_index().sort_values(["grupo", "clase_pa", "n_proteinas"],
                                     ascending=[True, True, False]))
    pt.to_csv(tdir / "kegg_pathways_by_class.tsv", sep="\t", index=False)
    pb = (pl.groupby(["grupo", "clase_pa", "nivel_A", "nivel_B"], observed=True)
          .protein_id.nunique().rename("n_proteinas").reset_index())
    pb.to_csv(tdir / "kegg_levelB_by_class.tsv", sep="\t", index=False)

    # ------------------------------------------------------------- integridad y log
    md5_after = {k: md5(v) for k, v in inputs.items()}
    for k in inputs:
        check(f"md5 sin cambios: {inputs[k].relative_to(base)}",
              md5_before[k] == md5_after[k], md5_after[k])
    ck = pd.DataFrame(checks)
    ck.to_csv(tdir / "consistency_checks.tsv", sep="\t", index=False)

    with open(rdir / "run_log.txt", "w") as fh:
        fh.write(f"python {platform.python_version()}; pandas {pd.__version__}\n")
        for k, v in inputs.items():
            fh.write(f"input {v.relative_to(base)} md5={md5_before[k]}\n")
        fh.write("\n" + ck.to_string(index=False) + "\n")

    print(ck.to_string(index=False))
    print("\n", wide.to_string())
    print("\n", cov.to_string(index=False))


if __name__ == "__main__":
    main()
