"""P3: esencialidad de genes en iJA1121 y gapseq DSM 319, comparada sobre los genes compartidos.

Autorización del usuario: «Sí, añade la línea fechada y sigamos con P3» (2026-12-10). Decisiones por defecto,
informadas al usuario:
  - Eliminación de un gen a la vez (cobra.flux_analysis.single_gene_deletion) en el medio de la comparación:
    iJA1121 en A2 y gapseq en B2 (tables/p1_media.tsv, glucosa con consumo máximo 5).
  - Gen esencial: crecimiento <= 1e-6 (umbral principal) o < 1 % del crecimiento sin eliminar (variante). Es el
    mismo criterio que el usuario aprobó para V2 el 2026-12-09.
  - Genes comparados por locus tag: los de gapseq se traducen con tables/p01_gene_mapping.tsv (P0.1); de iJA1121
    solo cuentan los identificadores válidos (BMD_NNNN).
  - Causa de cada discrepancia en un gen compartido (esencial en el modelo A y no en el B), usando las reacciones
    que el gen inactiva en cada modelo (las que dejan de ser funcionales al eliminarlo) y las parejas de P6
    (capas 1, 2, 3, 4, 4s e intercambio):
      sin_pareja               ninguna reacción inactivada en A tiene pareja en B;
      isoenzima_o_GPR_en_B     hay parejas en B, pero ninguna queda inactivada al eliminar el gen en B
                               (B tiene otro gen para esa reacción o la regla GPR es distinta);
      ruta_alternativa_en_B    al menos una pareja también queda inactivada en B, y B crece de todos modos;
      sin_reacciones_inactivadas  en A, eliminar el gen no inactiva ninguna reacción (caso raro).
No hay datos experimentales de esencialidad para P. megaterium en el proyecto, así que P3 compara modelo con
modelo y no mide exactitud.

No modifica los modelos (el medio se aplica dentro de `with model:`).

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/p3_gene_essentiality.py
"""
import csv
from collections import Counter, defaultdict

from cobra.flux_analysis import single_gene_deletion

from common import GAPSEQ_SBML, GROWTH_TOL, IJA_SBML, TABLES, VALID_IJA_GENE, Logger, load_models, write_tsv
from validation_common import MEDIA, scenario_medium

GENE_MAP = TABLES / "p01_gene_mapping.tsv"
P6_PAIRS = TABLES / "p6_reaction_pairs.tsv"
P6_CLASS = TABLES / "p6_reaction_classification.tsv"
REL = 0.01
P6NAME = {"iJA1121": "iJA1121", "gapseq_DSM319": "gapseq"}
LINK_LAYERS = {"1", "2", "3", "4", "4s", "intercambio"}


def main():
    log = Logger("p3_gene_essentiality", [GAPSEQ_SBML, IJA_SBML, MEDIA, GENE_MAP, P6_PAIRS, P6_CLASS])
    g, i = load_models()
    models = {"iJA1121": i, "gapseq_DSM319": g}
    tr = {r["gen_gapseq"]: r["locus_tag"] for r in csv.DictReader(open(GENE_MAP, encoding="utf-8"), delimiter="\t") if r["locus_tag"]}
    to_locus = {"iJA1121": lambda gid: gid if VALID_IJA_GENE.match(gid) else None, "gapseq_DSM319": lambda gid: tr.get(gid)}

    partners = defaultdict(set)  # (modelo, rxn) -> reacciones pareja en el otro modelo
    for p in csv.DictReader(open(P6_PAIRS, encoding="utf-8"), delimiter="\t"):
        if p["capa"] in LINK_LAYERS:
            partners[("iJA1121", p["iJA1121"])].add(p["gapseq"])
            partners[("gapseq_DSM319", p["gapseq"])].add(p["iJA1121"])
    p6cls = {(r["modelo"], r["reaccion"]): r["clase"] for r in csv.DictReader(open(P6_CLASS, encoding="utf-8"), delimiter="\t")}

    res = {}  # (modelo, locus) -> dict
    wt = {}
    for name, m in models.items():
        with m:
            m.medium = scenario_medium(name)
            wt[name] = m.slim_optimize()
            df = single_gene_deletion(m, processes=1)
            # reacciones inactivadas por cada gen
            inact = {}
            for gene in m.genes:
                with m:
                    gene.knock_out()
                    inact[gene.id] = sorted(r.id for r in gene.reactions if not r.functional)
        log(f"{name}: crecimiento sin eliminar {wt[name]:.6f}; genes {len(m.genes)}")
        for _, row in df.iterrows():
            gid = list(row["ids"])[0]
            mu = row["growth"] if row["status"] == "optimal" else 0.0
            mu = 0.0 if mu != mu else float(mu)  # NaN -> 0
            loc = to_locus[name](gid)
            key = (name, loc if loc else f"sin_locus:{gid}")
            res[key] = {"gen": gid, "crecimiento": round(mu, 6), "estado": row["status"],
                        "esencial_abs": mu <= GROWTH_TOL, "esencial_rel": mu < REL * wt[name],
                        "inactivadas": inact[gid]}
        n_abs = sum(1 for k, v in res.items() if k[0] == name and v["esencial_abs"])
        n_rel = sum(1 for k, v in res.items() if k[0] == name and v["esencial_rel"])
        log(f"   esenciales: {n_abs} (umbral absoluto), {n_rel} (umbral relativo 1 %)")

    loci = sorted({k[1] for k in res if not k[1].startswith("sin_locus:")})
    rows = []
    for loc in loci:
        a, b = res.get(("iJA1121", loc)), res.get(("gapseq_DSM319", loc))
        row = {"locus_tag": loc, "en_iJA1121": "si" if a else "no", "en_gapseq": "si" if b else "no",
               "gen_gapseq": b["gen"] if b else ""}
        for lab, v in (("iJA1121", a), ("gapseq", b)):
            row[f"crecimiento_{lab}"] = v["crecimiento"] if v else ""
            row[f"esencial_abs_{lab}"] = ("si" if v["esencial_abs"] else "no") if v else ""
            row[f"esencial_rel_{lab}"] = ("si" if v["esencial_rel"] else "no") if v else ""
            row[f"reacciones_inactivadas_{lab}"] = ";".join(v["inactivadas"]) if v else ""
        row["causa_discrepancia_abs"] = ""
        if a and b and a["esencial_abs"] != b["esencial_abs"]:
            ess, oth = (("iJA1121", a), ("gapseq_DSM319", b)) if a["esencial_abs"] else (("gapseq_DSM319", b), ("iJA1121", a))
            linked = set().union(*[partners[(ess[0], r)] for r in ess[1]["inactivadas"]]) if ess[1]["inactivadas"] else set()
            if not ess[1]["inactivadas"]:
                cause = "sin_reacciones_inactivadas"
            elif not linked:
                cause = "sin_pareja"
            elif not (linked & set(oth[1]["inactivadas"])):
                cause = "isoenzima_o_GPR_en_otro"
            else:
                cause = "ruta_alternativa_en_otro"
            row["causa_discrepancia_abs"] = f"esencial solo en {P6NAME[ess[0]]}: {cause}"
            row["clases_P6_inactivadas"] = ";".join(sorted({p6cls.get((P6NAME[ess[0]], r), "?") for r in ess[1]["inactivadas"]}))
        rows.append(row)
    sinloc = [k for k in res if k[1].startswith("sin_locus:")]
    log(f"genes sin locus tag válido (no comparados): {Counter(k[0] for k in sinloc)}; "
        f"esenciales entre ellos: {[(k[0], res[k]['gen']) for k in sinloc if res[k]['esencial_abs']]}")

    summary = []
    for thr in ("abs", "rel"):
        shared = [r for r in rows if r["en_iJA1121"] == "si" and r["en_gapseq"] == "si"]
        c = Counter((r[f"esencial_{thr}_iJA1121"], r[f"esencial_{thr}_gapseq"]) for r in shared)
        tp, tn = c[("si", "si")], c[("no", "no")]
        oi, og = c[("si", "no")], c[("no", "si")]
        jac = tp / (tp + oi + og) if tp + oi + og else 0
        summary.append({"umbral": thr, "grupo": "compartidos", "n": len(shared), "esencial_ambos": tp,
                        "esencial_solo_iJA1121": oi, "esencial_solo_gapseq": og, "no_esencial_ambos": tn,
                        "concordancia": round((tp + tn) / len(shared), 3), "jaccard_esenciales": round(jac, 3)})
        for lab, col_in, col_ess in (("solo_iJA1121", "en_gapseq", "esencial_{}_iJA1121"), ("solo_gapseq", "en_iJA1121", "esencial_{}_gapseq")):
            sel = [r for r in rows if r[col_in] == "no"]
            summary.append({"umbral": thr, "grupo": f"genes_{lab}", "n": len(sel),
                            "esencial_ambos": "", "esencial_solo_iJA1121": sum(1 for r in sel if r[col_ess.format(thr)] == "si") if lab == "solo_iJA1121" else "",
                            "esencial_solo_gapseq": sum(1 for r in sel if r[col_ess.format(thr)] == "si") if lab == "solo_gapseq" else "",
                            "no_esencial_ambos": "", "concordancia": "", "jaccard_esenciales": ""})
    for s in summary:
        log(" | ".join(f"{k}={v}" for k, v in s.items()))
    causes = Counter(r["causa_discrepancia_abs"] for r in rows if r["causa_discrepancia_abs"])
    for k, v in sorted(causes.items()):
        log(f"   {k}: {v}")
        summary.append({"umbral": "abs", "grupo": "causa", "n": v, "esencial_ambos": k, "esencial_solo_iJA1121": "",
                        "esencial_solo_gapseq": "", "no_esencial_ambos": "", "concordancia": "", "jaccard_esenciales": ""})

    fields = list(rows[0].keys())
    if "clases_P6_inactivadas" not in fields:
        fields.append("clases_P6_inactivadas")
    write_tsv(TABLES / "p3_gene_essentiality.tsv", rows, fields)
    write_tsv(TABLES / "p3_summary.tsv", summary, list(summary[0].keys()))
    write_tsv(TABLES / "p3_discordant.tsv", [r for r in rows if r["causa_discrepancia_abs"]], fields)
    log.save()


if __name__ == "__main__":
    main()
