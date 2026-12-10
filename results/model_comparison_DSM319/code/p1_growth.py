"""P1 Crecimiento (FBA) de gapseq DSM 319 e iJA1121 en condiciones comunes.

Escenarios:
  C   medio propio de cada modelo (control).
  A   medio publicado de iJA1121 (15 entradas). En gapseq se aplican las 13
      entradas con equivalente (tables/p02_medium_mapping.tsv); formamida y
      shikimato-3-fosfato no existen como intercambio en gapseq.
  A1  medio común estricto: las mismas 13 entradas en ambos modelos (en
      iJA1121 se cierran formamida y shikimato-3-fosfato). Para gapseq, A y A1
      son idénticos.
  A2  A1 sin metanol en ambos modelos. Se añadió tras observar (2026-12-09)
      que gapseq usa como fuente de carbono el metanol que el medio de iJA1121
      deja abierto a 1000, mientras que iJA1121 no lo consume (FVA [0, 0],
      tables/p02_ija1121_special_exchanges.tsv).
  B1  solo gapseq: A1 más el conjunto mínimo de compuestos de su medio propio
      sin los cuales no crece (eliminación uno a uno desde A1 + todos ellos).
  B2  igual que B1, pero partiendo de A2.

Límites: los de iJA1121 (glucosa 5, resto 1000 mmol/gDW/h), también para los
compuestos añadidos en B. Si gapseq no crece en A1, se evalúa qué componentes
de su biomasa no puede producir (reacción de demanda por componente).

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/p1_growth.py
"""
import csv

from common import (GAPSEQ_SBML, GROWTH_TOL, IJA_SBML, TABLES, Logger, load_models,
                    write_tsv)

MAPPING = TABLES / "p02_medium_mapping.tsv"
GAPSEQ_ONLY = TABLES / "p02_gapseq_only_medium.tsv"
UNLIMITED = 1000.0
METHANOL_IJA = "Re_bm01675"
METHANOL_GAPSEQ = "cpd00116_e0"


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def growth(model, medium):
    with model:
        model.medium = medium
        sol = model.optimize()
        mu = sol.objective_value if sol.status == "optimal" else 0.0
        return (mu if mu > GROWTH_TOL else 0.0), sol.status


def biomass_precursors(model, medium, biomass_id="bio1"):
    """Comprueba, uno por uno, si cada sustrato de la biomasa se puede producir."""
    rows = []
    bio = model.reactions.get_by_id(biomass_id)
    for met, coef in bio.metabolites.items():
        if coef >= 0:
            continue
        with model:
            model.medium = medium
            dm = model.add_boundary(met, type="demand", reaction_id=f"DMtest_{met.id}")
            model.objective = dm
            v = model.slim_optimize(error_value=0.0)
        rows.append({"metabolito": met.id, "nombre": met.name, "coeficiente": coef,
                     "produccion_max": v, "producible": "si" if v > GROWTH_TOL else "no"})
    return rows


def main():
    log = Logger("p1_growth", [GAPSEQ_SBML, IJA_SBML, MAPPING, GAPSEQ_ONLY])
    g, i = load_models()
    mapping = read_tsv(MAPPING)
    g_ex_of = {list(r.metabolites)[0].id: r.id for r in g.exchanges}

    ija_own = dict(i.medium)
    g_own = dict(g.medium)
    # A: medio publicado de iJA1121 y su traducción a gapseq
    ija_A = dict(ija_own)
    g_A = {row["intercambio_gapseq"]: float(row["toma_max_iJA1121"]) for row in mapping if row["estado"] == "mapeado"}
    # A1: solo las entradas con equivalente en ambos modelos
    ija_A1 = {row["intercambio_iJA1121"]: float(row["toma_max_iJA1121"]) for row in mapping if row["estado"] == "mapeado"}
    g_A1 = dict(g_A)
    excluded = [row["met_iJA1121"] for row in mapping if row["estado"] != "mapeado"]

    results = []
    media_rows = []

    def run(scen, name, model, medium, note=""):
        mu, st = growth(model, medium)
        results.append({"escenario": scen, "modelo": name, "n_entradas": len(medium), "crecimiento": mu,
                        "estado_solver": st, "nota": note})
        for ex, v in sorted(medium.items()):
            met = list(model.reactions.get_by_id(ex).metabolites)[0]
            media_rows.append({"escenario": scen, "modelo": name, "intercambio": ex, "metabolito": met.id,
                               "nombre": met.name, "toma_max": v})
        log(f"   {scen:3s} {name:14s} entradas {len(medium):3d} | crecimiento {mu:.6f} ({st}) {note}")
        return mu

    log("== escenarios")
    run("C", "iJA1121", i, ija_own, "medio propio publicado")
    run("C", "gapseq_DSM319", g, g_own, "medio propio de gapseq (gap-filling)")
    run("A", "iJA1121", i, ija_A, "idéntico a C")
    mu_gA = run("A", "gapseq_DSM319", g, g_A, f"sin equivalente: {', '.join(excluded)}")
    run("A1", "iJA1121", i, ija_A1, f"cerradas: {', '.join(excluded)}")
    run("A1", "gapseq_DSM319", g, g_A1, "idéntico a A")

    if mu_gA <= GROWTH_TOL:
        log("\n== gapseq no crece en A1: componentes de biomasa no producibles")
        prec = biomass_precursors(g, g_A1)
        write_tsv(TABLES / "p1_gapseq_biomass_precursors_A.tsv", prec,
                  ["metabolito", "nombre", "coeficiente", "produccion_max", "producible"])
        bad = [p for p in prec if p["producible"] == "no"]
        log(f"   {len(prec)} componentes evaluados | no producibles {len(bad)}")
        for p in bad:
            log(f"      {p['metabolito']:14s} {p['nombre']}")
    else:
        log("\n== gapseq crece en A1: no se evalúan precursores")

    # A2: A1 sin metanol en ambos modelos (ver docstring)
    meoh_g = g_ex_of[METHANOL_GAPSEQ]
    ija_A2 = {k: v for k, v in ija_A1.items() if k != METHANOL_IJA}
    g_A2 = {k: v for k, v in g_A1.items() if k != meoh_g}
    run("A2", "iJA1121", i, ija_A2, "A1 sin metanol")
    run("A2", "gapseq_DSM319", g, g_A2, "A1 sin metanol")

    # B1 y B2: conjunto mínimo de compuestos del medio propio de gapseq
    cands = {g_ex_of[row["met_gapseq"]]: row["nombre"] for row in read_tsv(GAPSEQ_ONLY)}
    loo = []
    for scen, base in [("B1", g_A1), ("B2", g_A2)]:
        log(f"\n== escenario {scen} (gapseq): eliminación uno a uno desde {'A1' if scen == 'B1' else 'A2'} + candidatos")
        full = dict(base)
        full.update({ex: UNLIMITED for ex in cands})
        mu_full, st = growth(g, full)
        log(f"   base + los {len(cands)} compuestos: crecimiento {mu_full:.6f} ({st})")
        required = []
        for ex, name in cands.items():
            med = {k: v for k, v in full.items() if k != ex}
            mu, st = growth(g, med)
            req = mu <= GROWTH_TOL
            if req:
                required.append(ex)
            loo.append({"escenario": scen, "intercambio": ex, "nombre": name, "crecimiento_sin_el": mu,
                        "estado_solver": st, "requerido": "si" if req else "no"})
            log(f"   sin {name:10s} ({ex}): crecimiento {mu:.6f} | requerido: {'si' if req else 'no'}")
        med_B = dict(base)
        med_B.update({ex: UNLIMITED for ex in required})
        mu_B = run(scen, "gapseq_DSM319", g, med_B,
                   f"{'A1' if scen == 'B1' else 'A2'} + {', '.join(cands[e] for e in required) or 'nada'}")
        if mu_B <= GROWTH_TOL and mu_full > GROWTH_TOL:
            log("   ATENCIÓN: no crece; hay compuestos redundantes y la eliminación uno a uno no basta.")
    write_tsv(TABLES / "p1_scenario_B_leave_one_out.tsv", loo,
              ["escenario", "intercambio", "nombre", "crecimiento_sin_el", "estado_solver", "requerido"])

    write_tsv(TABLES / "p1_growth.tsv", results,
              ["escenario", "modelo", "n_entradas", "crecimiento", "estado_solver", "nota"])
    write_tsv(TABLES / "p1_media.tsv", media_rows,
              ["escenario", "modelo", "intercambio", "metabolito", "nombre", "toma_max"])
    log.save()


if __name__ == "__main__":
    main()
