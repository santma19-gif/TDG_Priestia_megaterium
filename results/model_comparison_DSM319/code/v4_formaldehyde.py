"""V4: formaldehído como posible fuente de carbono (prueba cualitativa).

Aminian-Dehkordi et al. (2019, Fig. 9) muestran con simulaciones que iJA1121 no aumenta su
crecimiento al aumentar la entrada de formaldehído, mientras que iMZ1055 e iBsu1103 sí. La
base experimental es la sensibilidad de Bacillus al formaldehído citada en el artículo; no
hay datos medidos. Resultado esperado: el crecimiento no aumenta con el formaldehído.

Condición: escenario A2 (iJA1121) / B2 (gapseq), glucosa fijada en 1.52 mmol/gDW/h. Se añade
en ambos modelos la misma reacción de prueba, formaldehído citosólico <=> (sin transportador),
y se evalúan dos modos por paso de entrada v (0, 0.5, 1, 2, 5, 10 mmol/gDW/h):
  permitido  la entrada puede llegar a v (límite inferior -v): ¿lo usa el modelo para crecer?
  forzado    la entrada es exactamente v: ¿puede el modelo disponer del formaldehído?
En el modo permitido se registra también la entrada usada en la solución de pFBA.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/v4_formaldehyde.py
"""
from cobra.flux_analysis import pfba

from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, load_models, write_tsv
from validation_common import MEDIA, set_conditions

GLC = 1.52
STEPS = [0, 0.5, 1, 2, 5, 10]


def formaldehyde(m):
    hits = [x for x in m.metabolites if x.compartment in ("c", "c0")
            and "C00067" in ([x.annotation["kegg.compound"]] if isinstance(x.annotation.get("kegg.compound"), str)
                             else x.annotation.get("kegg.compound", []))]
    assert len(hits) == 1, f"formaldehído citosólico ambiguo o ausente: {[h.id for h in hits]}"
    return hits[0]


def main():
    log = Logger("v4_formaldehyde", [GAPSEQ_SBML, IJA_SBML, MEDIA])
    g, i = load_models()
    rows = []
    for name, m in [("iJA1121", i), ("gapseq_DSM319", g)]:
        met = formaldehyde(m)
        log(f"== {name}: formaldehído = {met.id} ({met.name}); reacciones que lo usan: {len(met.reactions)}")
        for mode in ("permitido", "forzado"):
            for v in STEPS:
                with m:
                    set_conditions(m, name, GLC, fixed=True)
                    ex = m.add_boundary(met, type="sink", reaction_id="EXtest_formaldehyde", lb=-v, ub=1000)  # sink: entrada directa al citosol
                    if mode == "forzado":
                        ex.bounds = (-v, -v)
                    sol = m.optimize()
                    mu = sol.objective_value if sol.status == "optimal" else float("nan")
                    used = ""
                    if mode == "permitido" and sol.status == "optimal":
                        used = round(-pfba(m).fluxes[ex.id], 4)
                rows.append({"modelo": name, "modo": mode, "entrada_formaldehido": v, "crecimiento": round(mu, 6),
                             "estado_solver": sol.status, "entrada_usada_pfba": used})
                log(f"   {mode:9s} v={v:4} | crecimiento {mu:.6f} ({sol.status}) | entrada usada (pFBA) {used}")
    write_tsv(TABLES / "v4_formaldehyde.tsv", rows, list(rows[0].keys()))
    log.save()


if __name__ == "__main__":
    main()
