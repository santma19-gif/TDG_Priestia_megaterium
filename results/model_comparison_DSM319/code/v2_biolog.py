"""V2: crecimiento en 69 fuentes de carbono (Biolog GEN III, Fig. 3 de Aminian-Dehkordi et al. 2019)
frente a iJA1121 (A2) y gapseq DSM 319 (B2).

Traducción aprobada por el usuario el 2026-12-10: tables/v0_biolog_compound_mapping_candidates.tsv
(columnas intercambio_*_propuesto). Decisiones del usuario del 2026-12-09: SBML publicado como versión
principal de iJA1121; umbral absoluto (1e-6) como principal y relativo (>= 1 % del crecimiento con
glucosa) como variante.

Variante (b) de iJA1121 (SBML + transportadores hipotéticos de Table S1): no se ejecuta porque es
idéntica a (a). Los transportadores de D-glucuronato (Rt_bm01700), N-acetil-manosamina (Rt_bm01655),
β-hidroxibutirato (Rt_bm01696) y propionato (Rt_bm01665) ya están en el SBML publicado, y el metil
piruvato no existe como metabolito en iJA1121 (MPYR es mercaptopiruvato, KEGG C00957).

Condición: medio del escenario sin glucosa; la fuente se ofrece con consumo máximo de 5 mmol/gDW/h.
Una fuente sin intercambio en el modelo se predice como "no crece" (falta el transportador).

Métricas: matriz de confusión, exactitud, sensibilidad, especificidad y MCC, sobre las 69 fuentes y
sobre las 56 que no se usaron para corregir iJA1121 (Table S1). Control: comparación de las
predicciones de iJA1121 con las publicadas en la Fig. 3.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/v2_biolog.py
"""
import math

from common import GAPSEQ_SBML, GROWTH_TOL, IJA_SBML, TABLES, Logger, load_models, write_tsv
from validation_common import EXPDIR, GLUCOSE_EX, MEDIA, read_tsv, scenario_medium

UPTAKE = 5.0
MAPPING = TABLES / "v0_biolog_compound_mapping_candidates.tsv"
TABLE_S1 = EXPDIR / "tableS1_gapfilling_carbon_sources.tsv"
# Nombres de Table S1 -> nombres de la Fig. 3 (las 13 fuentes corregidas en iJA1121)
S1_TO_FIG3 = {
    "beta-Methyl-D-glucoside": "beta-Methyl-D-Glucoside", "D-salicin": "D-Salicin", "D-sorbitol": "D-Sorbitol",
    "D-glucuronate": "D-Glucuronic Acid", "N-acetyl-beta-D-mannosamine": "N-Acetyl-beta-D-Mannosamine",
    "L-pyroglutamic acid": "L-Pyroglutamic Acid", "Acetic acid": "Acetic Acid", "Formic acid": "Formic Acid",
    "Methyl pyruvate": "Methyl Pyruvate", "beta-hydroxy-D,L-butyric acid": "beta-Hydroxy-D,L-Butyric Acid",
    "Propionic acid": "Propionic Acid", "Quinic acid": "Quinic Acid", "Fructose 6-phosphate": "D-Fructose-6-PO4",
}


def metrics(pairs):
    tp = sum(1 for e, p in pairs if e and p)
    tn = sum(1 for e, p in pairs if not e and not p)
    fp = sum(1 for e, p in pairs if not e and p)
    fn = sum(1 for e, p in pairs if e and not p)
    n = len(pairs)
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"n": n, "VP": tp, "VN": tn, "FP": fp, "FN": fn,
            "exactitud": round((tp + tn) / n, 3),
            "sensibilidad": round(tp / (tp + fn), 3) if tp + fn else "",
            "especificidad": round(tn / (tn + fp), 3) if tn + fp else "",
            "MCC": round((tp * tn - fp * fn) / den, 3) if den else 0.0}


def main():
    log = Logger("v2_biolog", [GAPSEQ_SBML, IJA_SBML, MEDIA, MAPPING, TABLE_S1, EXPDIR / "fig3_biolog_69_carbon_sources.tsv"])
    g, i = load_models()
    mapping = read_tsv(MAPPING, skip_comments=False)
    s1 = {S1_TO_FIG3[r["fuente_carbono"]] for r in read_tsv(TABLE_S1)}
    assert len(s1) == 13 and s1 <= {r["fuente_carbono"] for r in mapping}
    models = {"iJA1121": (i, "intercambio_iJA1121_propuesto"), "gapseq_DSM319": (g, "intercambio_gapseq_propuesto")}

    # crecimiento de referencia con glucosa (para el umbral relativo)
    ref = {}
    for name, (m, _) in models.items():
        with m:
            med = scenario_medium(name)
            med[GLUCOSE_EX[name]] = UPTAKE
            m.medium = med
            ref[name] = m.slim_optimize()
        log(f"{name}: crecimiento con glucosa (consumo máx. {UPTAKE}) = {ref[name]:.6f}; umbral relativo = {0.01 * ref[name]:.6f}")

    rows = []
    for src in mapping:
        row = {"fuente_carbono": src["fuente_carbono"], "in_vivo": int(src["in_vivo"]),
               "iJA1121_fig3": int(src["iJA1121_fig3"]), "tabla_S1": "si" if src["fuente_carbono"] in s1 else "no",
               "estado_traduccion": src["estado_automatico"]}
        for name, (m, col) in models.items():
            mid = src[col]
            if not mid:
                mu, status = 0.0, "sin_intercambio"
            else:
                ex = next(r for r in m.exchanges if list(r.metabolites)[0].id == mid)
                with m:
                    med = {k: v for k, v in scenario_medium(name).items() if k != GLUCOSE_EX[name]}
                    med[ex.id] = UPTAKE
                    m.medium = med
                    sol = m.optimize()
                    mu, status = (sol.objective_value, "optimal") if sol.status == "optimal" else (0.0, sol.status)
            row[f"{name}_crecimiento"] = round(mu, 6)
            row[f"{name}_estado"] = status
            row[f"{name}_pred_abs"] = int(mu > GROWTH_TOL)
            row[f"{name}_pred_rel"] = int(mu >= 0.01 * ref[name])
        rows.append(row)
        log(f"   {row['fuente_carbono']:30s} in vivo {row['in_vivo']} | iJA fig3 {row['iJA1121_fig3']} "
            f"iJA {row['iJA1121_crecimiento']:.4f} | gapseq {row['gapseq_DSM319_crecimiento']:.4f}")

    summary = []
    for name in models:
        for thr in ("abs", "rel"):
            for subset, sel in [("69_fuentes", rows), ("56_no_TablaS1", [r for r in rows if r["tabla_S1"] == "no"])]:
                mt = metrics([(r["in_vivo"], r[f"{name}_pred_{thr}"]) for r in sel])
                summary.append({"modelo": name, "umbral": thr, "subconjunto": subset, **mt})
                log(f"== {name} umbral {thr} {subset}: {mt}")
    # control: iJA1121 (este análisis) frente a la Fig. 3
    diff = [r["fuente_carbono"] for r in rows if r["iJA1121_pred_abs"] != r["iJA1121_fig3"]]
    log(f"\ncontrol: iJA1121 (SBML, umbral abs) difiere de la Fig. 3 en {len(diff)} fuentes: {diff}")
    summary.append({"modelo": "iJA1121_vs_Fig3", "umbral": "abs", "subconjunto": "69_fuentes", "n": 69,
                    "VP": "", "VN": "", "FP": "", "FN": "", "exactitud": round(1 - len(diff) / 69, 3),
                    "sensibilidad": "", "especificidad": "", "MCC": ";".join(diff)})
    write_tsv(TABLES / "v2_biolog.tsv", rows, list(rows[0].keys()))
    write_tsv(TABLES / "v2_biolog_summary.tsv", summary,
              ["modelo", "umbral", "subconjunto", "n", "VP", "VN", "FP", "FN", "exactitud", "sensibilidad", "especificidad", "MCC"])
    log.save()


if __name__ == "__main__":
    main()
