"""P4: reacciones bloqueadas en iJA1121 y gapseq DSM 319, cruzadas con el emparejamiento de P6.

Autorización del usuario: «Sí, sigamos con P4» (2026-12-10). Decisiones por defecto, informadas al usuario:
  - Bloqueada: flujo mínimo y máximo iguales a 0 en un FVA sin exigir crecimiento
    (cobra.flux_analysis.find_blocked_reactions, tolerancia por defecto de COBRApy = model.tolerance).
  - Dos condiciones:
      medio      iJA1121 en A2 y gapseq en B2 (medios de tables/p1_media.tsv, glucosa con consumo máximo 5);
      abierto    todos los intercambios abiertos en ambos sentidos (open_exchanges=True): bloqueo estructural,
                 independiente del medio.
  - Cruce con P6 (tables/p6_reaction_classification.tsv): fracción bloqueada por clase, y reacciones
    compartidas (capas 1 y 2) bloqueadas en un modelo y no en el otro.
Las reacciones de biomasa se incluyen en la tabla por reacción, pero no en el cruce con P6, que las excluye.

No modifica los modelos (los medios se aplican dentro de `with model:`).

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/p4_blocked_reactions.py
"""
import csv
from collections import Counter, defaultdict

from cobra.flux_analysis import find_blocked_reactions

from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, load_models, reaction_category, write_tsv
from validation_common import MEDIA, scenario_medium

P6_CLASS = TABLES / "p6_reaction_classification.tsv"
P6_PAIRS = TABLES / "p6_reaction_pairs.tsv"
P6NAME = {"iJA1121": "iJA1121", "gapseq_DSM319": "gapseq"}


def main():
    log = Logger("p4_blocked_reactions", [GAPSEQ_SBML, IJA_SBML, MEDIA, P6_CLASS, P6_PAIRS])
    g, i = load_models()
    models = {"iJA1121": i, "gapseq_DSM319": g}
    p6 = {(r["modelo"], r["reaccion"]): r for r in csv.DictReader(open(P6_CLASS, encoding="utf-8"), delimiter="\t")}

    blocked = {}
    for name, m in models.items():
        log(f"{name}: tolerancia {m.tolerance}")
        with m:
            m.medium = scenario_medium(name)
            mu = m.slim_optimize()
            blocked[(name, "medio")] = set(find_blocked_reactions(m, processes=1))
        log(f"   medio ({'A2' if name == 'iJA1121' else 'B2'}): crecimiento {mu:.6f}; bloqueadas {len(blocked[(name, 'medio')])} de {len(m.reactions)}")
        with m:
            blocked[(name, "abierto")] = set(find_blocked_reactions(m, open_exchanges=True, processes=1))
        log(f"   abierto: bloqueadas {len(blocked[(name, 'abierto')])} de {len(m.reactions)}")

    rows = []
    for name, m in models.items():
        for r in m.reactions:
            c = p6.get((P6NAME[name], r.id), {})
            rows.append({"modelo": name, "reaccion": r.id, "nombre": r.name, "categoria": reaction_category(m, r),
                         "bloqueada_medio": "si" if r.id in blocked[(name, "medio")] else "no",
                         "bloqueada_abierto": "si" if r.id in blocked[(name, "abierto")] else "no",
                         "clase_P6": c.get("clase", "(biomasa)"), "parejas_P6": c.get("parejas", ""),
                         "subsistema": r.subsystem, "gapfill": c.get("gapfill", ""), "n_genes": len(r.genes)})

    summary = []

    def add(model, grupo, valor, sel):
        n = len(sel)
        bm = sum(1 for r in sel if r["bloqueada_medio"] == "si")
        ba = sum(1 for r in sel if r["bloqueada_abierto"] == "si")
        summary.append({"modelo": model, "grupo": grupo, "valor": valor, "n": n, "bloqueadas_medio": bm,
                        "pct_medio": round(100 * bm / n, 1) if n else "", "bloqueadas_abierto": ba,
                        "pct_abierto": round(100 * ba / n, 1) if n else ""})

    for name in models:
        sel = [r for r in rows if r["modelo"] == name]
        add(name, "total", "todas", sel)
        for k in sorted({r["categoria"] for r in sel}):
            add(name, "categoria", k, [r for r in sel if r["categoria"] == k])
        for k in sorted({r["clase_P6"] for r in sel}):
            add(name, "clase_P6", k, [r for r in sel if r["clase_P6"] == k])
        if name == "gapseq_DSM319":
            for k in ("si", "no"):
                add(name, "gapfill", k, [r for r in sel if r["gapfill"] == k])
        add(name, "genes", "sin_genes", [r for r in sel if r["n_genes"] == 0 and r["categoria"] in ("interna", "transporte")])
        add(name, "genes", "con_genes", [r for r in sel if r["n_genes"] > 0 and r["categoria"] in ("interna", "transporte")])
    for s in summary:
        log(f"{s['modelo']:14s} {s['grupo']:9s} {s['valor']:26s} n={s['n']:5d} | medio {s['bloqueadas_medio']:5d} ({s['pct_medio']}%) "
            f"| abierto {s['bloqueadas_abierto']:5d} ({s['pct_abierto']}%)")

    # subsistemas de iJA1121 (subsistema del autor)
    sub_rows = []
    for name in models:
        sel = [r for r in rows if r["modelo"] == name]
        bysub = defaultdict(list)
        for r in sel:
            bysub[r["subsistema"] or "(sin subsistema)"].append(r)
        for sub, rs in sorted(bysub.items()):
            sub_rows.append({"modelo": name, "subsistema": sub, "n": len(rs),
                             "bloqueadas_medio": sum(1 for r in rs if r["bloqueada_medio"] == "si"),
                             "bloqueadas_abierto": sum(1 for r in rs if r["bloqueada_abierto"] == "si")})

    # parejas compartidas (capas 1, 2 e intercambio) con bloqueo discordante
    disc = []
    for p in csv.DictReader(open(P6_PAIRS, encoding="utf-8"), delimiter="\t"):
        if p["capa"] not in ("1", "2", "intercambio"):
            continue
        disc.append(p)
    idx = {(r["modelo"], r["reaccion"]): r for r in rows}
    out = []
    for p in disc:
        a, b = idx[("iJA1121", p["iJA1121"])], idx[("gapseq_DSM319", p["gapseq"])]
        for cond in ("medio", "abierto"):
            if a[f"bloqueada_{cond}"] != b[f"bloqueada_{cond}"]:
                out.append({"condicion": cond, "capa": p["capa"], "iJA1121": p["iJA1121"], "gapseq": p["gapseq"],
                            "bloqueada_en": "iJA1121" if a[f"bloqueada_{cond}"] == "si" else "gapseq",
                            "categoria": p["categoria"], "central": p["central"], "subsistema_iJA1121": p["subsistema_iJA1121"],
                            "ecuacion_iJA1121": p["ecuacion_iJA1121"], "ecuacion_gapseq": p["ecuacion_gapseq"]})
    pairs_n = {cond: Counter() for cond in ("medio", "abierto")}
    for p in disc:
        a, b = idx[("iJA1121", p["iJA1121"])], idx[("gapseq_DSM319", p["gapseq"])]
        for cond in ("medio", "abierto"):
            pairs_n[cond][(a[f"bloqueada_{cond}"], b[f"bloqueada_{cond}"])] += 1
    for cond in ("medio", "abierto"):
        c = pairs_n[cond]
        log(f"parejas compartidas (capas 1, 2 e intercambio), condición {cond}: ninguna bloqueada {c[('no', 'no')]}, "
            f"ambas {c[('si', 'si')]}, solo iJA1121 {c[('si', 'no')]}, solo gapseq {c[('no', 'si')]}")
        for k, v in c.items():
            summary.append({"modelo": "parejas_compartidas", "grupo": cond, "valor": f"iJA_{k[0]}|gapseq_{k[1]}", "n": v,
                            "bloqueadas_medio": "", "pct_medio": "", "bloqueadas_abierto": "", "pct_abierto": ""})

    write_tsv(TABLES / "p4_blocked_reactions.tsv", rows, list(rows[0].keys()))
    write_tsv(TABLES / "p4_summary.tsv", summary, list(summary[0].keys()))
    write_tsv(TABLES / "p4_by_subsystem.tsv", sub_rows, list(sub_rows[0].keys()))
    write_tsv(TABLES / "p4_shared_discordant.tsv", out,
              ["condicion", "capa", "iJA1121", "gapseq", "bloqueada_en", "categoria", "central", "subsistema_iJA1121",
               "ecuacion_iJA1121", "ecuacion_gapseq"])
    log.save()


if __name__ == "__main__":
    main()
