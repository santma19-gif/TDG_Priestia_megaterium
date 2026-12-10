"""V3: crecimiento en quimiostato (Tabla 2 de Aminian-Dehkordi et al. 2019) frente a
iJA1121 (A2) y gapseq DSM 319 (B2).

Para cada condición se fija el consumo de glucosa medido (límites inferior y superior
iguales) y se maximiza el crecimiento. Los mutantes se simulan como la cepa silvestre,
igual que en el artículo. La columna de acetato de la Tabla 2 ("Acetate uptake rate") no
se usa como restricción porque su sentido es ambiguo.

Métricas: crecimiento predicho frente a medido (cociente y error relativo) y rendimiento
(crecimiento / consumo de glucosa, gDW/mmol). Esta prueba evalúa sobre todo la biomasa y
el mantenimiento de cada modelo, no la red.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/v3_chemostat.py
"""
from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, load_models, write_tsv
from validation_common import EXPDIR, MEDIA, read_tsv, set_conditions

DATA = EXPDIR / "table2_chemostat.tsv"


def main():
    log = Logger("v3_chemostat", [GAPSEQ_SBML, IJA_SBML, MEDIA, DATA])
    g, i = load_models()
    cond = read_tsv(DATA)
    rows = []
    for name, m in [("iJA1121", i), ("gapseq_DSM319", g)]:
        log(f"== {name}")
        # mantenimiento declarado en cada modelo (referencia para interpretar)
        for r in m.reactions:
            if r.lower_bound > 0 and len(r.metabolites) <= 5 and any(x.id.lower().startswith(("atp", "cpd00002")) for x in r.metabolites):
                log(f"   reacción con flujo mínimo obligatorio (posible mantenimiento): {r.id} {r.bounds} {r.build_reaction_string()}")
        for c in cond:
            glc = float(c["consumo_glucosa_mmol_gBM-1_h-1"])
            mu_exp = float(c["tasa_crecimiento_h-1"])
            with m:
                set_conditions(m, name, glc, fixed=True)
                sol = m.optimize()
                mu = sol.objective_value if sol.status == "optimal" else float("nan")
            rows.append({"modelo": name, "cepa": c["cepa"], "condicion": c["condicion"], "glucosa": glc,
                         "mu_exp": mu_exp, "mu_pred": round(mu, 6), "cociente_pred_exp": round(mu / mu_exp, 3),
                         "error_relativo_pct": round((mu - mu_exp) / mu_exp * 100, 1),
                         "rendimiento_exp_gDW_mmol": round(mu_exp / glc, 4),
                         "rendimiento_pred_gDW_mmol": round(mu / glc, 4), "estado_solver": sol.status})
            log(f"   {c['cepa']:6s} c{c['condicion']} glucosa {glc:5.2f} | mu exp {mu_exp:.3f} | mu pred {mu:.4f} "
                f"| pred/exp {mu / mu_exp:.2f} | rendimiento exp {mu_exp / glc:.4f} pred {mu / glc:.4f}")
    write_tsv(TABLES / "v3_chemostat.tsv", rows, list(rows[0].keys()))
    log.save()


if __name__ == "__main__":
    main()
