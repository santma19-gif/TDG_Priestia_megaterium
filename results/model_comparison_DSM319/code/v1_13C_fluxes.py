"""V1: flujos ¹³C del metabolismo central frente a iJA1121 (A2) y gapseq DSM 319 (B2).

Datos: Fig. 10 y Tabla 3 de Aminian-Dehkordi et al. (2019), en % del consumo de glucosa
(data/experimental/iJA1121_Aminian-Dehkordi_2019/fig10_13C_fluxes_fva.tsv).
Traducción aprobada por el usuario el 2026-12-10: tables/v0_13C_reaction_mapping_proposal.tsv
(filas con decision_propuesta = incluir).

Condición (decisión del usuario, 2026-12-09): consumo de glucosa fijado en 1.52 mmol/gDW/h
(DSM319, Tabla 2), porque la Fig. 10 no indica su condición.

Para cada reacción experimental, el flujo del modelo es la conversión neta
  v = sentido_exp * sum(orientacion_i * v_i)
sobre las reacciones incluidas, expresada en % del consumo de glucosa. Se calcula:
  - FVA al 100 % del crecimiento máximo y FVA subóptimo con crecimiento >= 90 %
    (como en el artículo), minimizando y maximizando directamente la combinación lineal;
  - un valor puntual con pFBA.
Valores con |v| >= 999 mmol/gDW/h se marcan como no acotados.

Flujo 17 (añadido el 2026-12-10, autorizado: «Sí, haz los puntos 1 y 2»): rama oxidativa de las pentosas fosfato,
m6 (G6P -> P5P + CO2) = 65 % en DSM319, Tabla 4 de Fürch et al. 2007 (Bioprocess Biosyst Eng 30:47-59), la fuente
primaria de los 16 flujos de la Fig. 10. No está en la Tabla 3 de iJA1121. Se traduce como la suma de las
6-fosfogluconato deshidrogenasas descarboxilantes de cada modelo (paso que libera el CO2 de m6). Las métricas del
resumen sin sufijo siguen contando los 16 flujos originales; las de sufijo _17 incluyen el flujo 17.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/v1_13C_fluxes.py
"""
import math
from collections import defaultdict

from cobra.flux_analysis import pfba

from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, load_models, write_tsv
from validation_common import (BIOMASS, EXPDIR, MEDIA, UNBOUNDED, read_tsv,
                               set_conditions)

GLC = 1.52
MAPPING = TABLES / "v0_13C_reaction_mapping_proposal.tsv"
EXP = EXPDIR / "fig10_13C_fluxes_fva.tsv"
FRACTIONS = {"100": 0.999999, "90": 0.9}
# Flujo 17: Fürch et al. 2007, Tabla 4, DSM319 C-limitado D = 0.106 h-1, m6
M6 = {"n_tabla3": "17", "reaccion": "G6P -> P5P + CO2 (rama oxidativa de las pentosas fosfato; m6 de Fürch 2007)",
      "exp_13C_pct": "65", "FVA_pct": "", "FVA_subopt90_pct": ""}
M6_TERMS = {"iJA1121": [("bm00298", 1), ("bm01167", 1)], "gapseq_DSM319": [("rxn01115_c0", 1), ("rxn11040_c0", 1)]}  # 0.999999 evita infactibilidad numérica en el óptimo


def pct(v):
    return v / GLC * 100.0


def fmt_range(lo, hi):
    f = lambda x: ("-inf" if x < 0 else "inf") if math.isinf(x) else f"{x:.1f}"
    return f"{f(lo)} a {f(hi)}"


def conversion_range(model, terms, bio_id, mu_min):
    """Mínimo y máximo de sum(o * v) con crecimiento >= mu_min. Devuelve valores en mmol/gDW/h."""
    expr = sum(o * model.reactions.get_by_id(rid).flux_expression for rid, o in terms)
    out = []
    for direction in ("min", "max"):
        with model:
            model.reactions.get_by_id(bio_id).lower_bound = mu_min
            model.objective = model.problem.Objective(expr, direction=direction)
            v = model.slim_optimize(error_value=float("nan"))
        if not math.isnan(v) and abs(v) >= UNBOUNDED:
            v = math.copysign(math.inf, v)
        out.append(v)
    return out


def main():
    log = Logger("v1_13C_fluxes", [GAPSEQ_SBML, IJA_SBML, MEDIA, MAPPING, EXP])
    g, i = load_models()
    models = {"iJA1121": i, "gapseq_DSM319": g}
    exp = {int(r["n_tabla3"]): r for r in read_tsv(EXP)}
    terms = defaultdict(list)
    sentido = {}
    for r in read_tsv(MAPPING, skip_comments=False):
        if r["decision_propuesta"] != "incluir":
            continue
        key = (r["modelo"], int(r["n_tabla3"]))
        terms[key].append((r["reaccion"], int(r["orientacion"])))
        sentido[key] = int(r["sentido_exp"])
    exp[17] = M6
    for name, t in M6_TERMS.items():
        terms[(name, 17)] = t
        sentido[(name, 17)] = 1

    rows = []
    summary = []
    for name, m in models.items():
        bio = BIOMASS[name]
        with m:
            set_conditions(m, name, GLC, fixed=True)
            mu = m.slim_optimize()
            sol = pfba(m)
            log(f"== {name}: glucosa fijada en {GLC} | crecimiento máximo {mu:.6f} h-1")
            for n in range(1, 18):
                t = terms[(name, n)]
                s = sentido[(name, n)]
                vals = {}
                for lab, frac in FRACTIONS.items():
                    lo, hi = conversion_range(m, t, bio, mu * frac)
                    lo, hi = sorted((s * lo, s * hi))
                    vals[lab] = (pct(lo), pct(hi))
                vp = pct(s * sum(o * sol.fluxes[rid] for rid, o in t))
                e = float(exp[n]["exp_13C_pct"])
                in100 = vals["100"][0] - 0.5 <= e <= vals["100"][1] + 0.5
                in90 = vals["90"][0] - 0.5 <= e <= vals["90"][1] + 0.5
                width90 = vals["90"][1] - vals["90"][0]
                rows.append({
                    "modelo": name, "n_tabla3": n, "reaccion": exp[n]["reaccion"], "exp_13C_pct": e,
                    "fva100_min": round(vals["100"][0], 2), "fva100_max": round(vals["100"][1], 2),
                    "fva90_min": round(vals["90"][0], 2), "fva90_max": round(vals["90"][1], 2),
                    "ancho_fva90": "inf" if math.isinf(width90) else round(width90, 2),
                    "dentro_fva100": "si" if in100 else "no", "dentro_fva90": "si" if in90 else "no",
                    "pfba_pct": round(vp, 2), "error_pfba_pct": round(vp - e, 2),
                    "articulo_FVA_pct": exp[n]["FVA_pct"] if name == "iJA1121" else "",
                    "articulo_FVA90_pct": exp[n]["FVA_subopt90_pct"] if name == "iJA1121" else "",
                    "n_reacciones_modelo": len(t),
                })
                log(f"   {n:2d} exp {e:6.1f} | FVA100 {fmt_range(*vals['100']):>20s} | FVA90 {fmt_range(*vals['90']):>20s} "
                    f"| dentro90 {'si' if in90 else 'no'} | pFBA {vp:8.1f} (error {vp - e:+.1f})")
        sel17 = [r for r in rows if r["modelo"] == name]
        sel = [r for r in sel17 if r["n_tabla3"] <= 16]
        fin = [r for r in sel if r["ancho_fva90"] != "inf"]
        mae = sum(abs(r["error_pfba_pct"]) for r in sel) / len(sel)
        summary += [
            {"modelo": name, "metrica": "crecimiento_max_h-1", "valor": round(mu, 6)},
            {"modelo": name, "metrica": "dentro_FVA100", "valor": sum(r["dentro_fva100"] == "si" for r in sel)},
            {"modelo": name, "metrica": "dentro_FVA90", "valor": sum(r["dentro_fva90"] == "si" for r in sel)},
            {"modelo": name, "metrica": "intervalos_FVA90_no_acotados", "valor": len(sel) - len(fin)},
            {"modelo": name, "metrica": "dentro_FVA90_y_acotado", "valor": sum(r["dentro_fva90"] == "si" for r in fin)},
            {"modelo": name, "metrica": "error_absoluto_medio_pFBA_pct", "valor": round(mae, 2)},
        ]
        extra = [
            {"modelo": name, "metrica": "dentro_FVA100_17", "valor": sum(r["dentro_fva100"] == "si" for r in sel17)},
            {"modelo": name, "metrica": "dentro_FVA90_17", "valor": sum(r["dentro_fva90"] == "si" for r in sel17)},
            {"modelo": name, "metrica": "error_absoluto_medio_pFBA_pct_17",
             "valor": round(sum(abs(r["error_pfba_pct"]) for r in sel17) / len(sel17), 2)},
        ]
        log(f"   resumen: dentro FVA100 {summary[-5]['valor']}/16 | dentro FVA90 {summary[-4]['valor']}/16 "
            f"| FVA90 no acotados {summary[-3]['valor']} | dentro y acotado {summary[-2]['valor']} | MAE pFBA {mae:.1f} %")
        log(f"   con el flujo 17 (m6 de Fürch): dentro FVA100 {extra[0]['valor']}/17 | dentro FVA90 {extra[1]['valor']}/17 "
            f"| MAE pFBA {extra[2]['valor']} %")
        summary += extra
    write_tsv(TABLES / "v1_13C_fluxes.tsv", rows, list(rows[0].keys()))
    write_tsv(TABLES / "v1_13C_summary.tsv", summary, ["modelo", "metrica", "valor"])
    log.save()


if __name__ == "__main__":
    main()
