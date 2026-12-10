"""P2: comparación directa de flujos (pFBA) entre iJA1121 y gapseq DSM 319 sobre las reacciones compartidas.

Autorización del usuario: «Sí, añade la línea fechada y sigamos con P2» (2026-12-10). V1 comparó cada modelo con
16 flujos ¹³C; P2 compara los dos modelos entre sí sobre todas las reacciones emparejadas en P6. Decisiones por
defecto, informadas al usuario:
  - Condición: iJA1121 en A2 y gapseq en B2, con la glucosa fijada en 5 mmol/gDW/h (validation_common.set_conditions).
    pFBA al crecimiento máximo. Flujos en % del consumo de glucosa.
  - Reacciones comparadas: parejas de P6 de capas 1, 2 e intercambio (tables/p6_reaction_pairs.tsv). Si una reacción
    de iJA1121 tiene varias parejas en gapseq (estereoisómeros, duplicados), se suman sus flujos orientados.
  - Orientación de una pareja: signo relativo del coeficiente del primer metabolito común (misma clase de P6 y mismo
    compartimento, sin H+ ni H2O, con preferencia por los que no son moneda metabólica). Si no hay metabolito común,
    la pareja se marca y no entra en las métricas.
  - Metabolismo central (parejas marcadas como centrales en P6): además, FVA con el crecimiento >= 99.9999 % del
    máximo, para saber si la diferencia de pFBA está forzada o es una de varias soluciones posibles.
  - Activa: |flujo| > 1e-6. Diferencia forzada: los intervalos FVA (convertidos a %) de los dos modelos no se solapan.

No modifica los modelos.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/p2_pfba_comparison.py
"""
import csv
import math
from collections import Counter, defaultdict

from cobra.flux_analysis import flux_variability_analysis, pfba

from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, base_metabolite_id, load_models, write_tsv
from validation_common import BIOMASS, GLUCOSE_EX, MEDIA, set_conditions

GLC = 5.0
P6_PAIRS = TABLES / "p6_reaction_pairs.tsv"
P6_METS = TABLES / "p6_metabolite_mapping.tsv"
ACTIVE = 1e-6
FVA_FRAC = 0.999999
COMP = {"c": "c", "e": "e", "c0": "c", "e0": "e", "p0": "e"}
SKIP_KEGG_NAMES = {"H+", "H2O"}


def spearman(x, y):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda k: v[k])
        r = [0.0] * len(v)
        k = 0
        while k < len(order):
            j = k
            while j + 1 < len(order) and v[order[j + 1]] == v[order[k]]:
                j += 1
            for t in range(k, j + 1):
                r[order[t]] = (k + j) / 2
            k = j + 1
        return r
    return pearson(ranks(x), ranks(y))


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy) if sx and sy else float("nan")


ATP = {"iJA1121": "ATP[c]", "gapseq_DSM319": "cpd00002_c0"}
ATPS_EC = ("3.6.3.14", "7.1.2.2")


def atp_diagnostic(models, flux, add, log):
    """Diagnóstico del ATP (añadido 2026-12-10, autorizado: «Sí, añade el diagnóstico al script y documenta P2»).

    1. Balance de ATP[c] en la solución pFBA: reacciones que producen ATP, en mol de ATP por mol de glucosa. Tipo
       'fosforilación oxidativa' si la reacción usa H+ o Na+ de fuera de la célula; si no, 'nivel de sustrato u otro'.
    2. Búsqueda de ATP sintasa en iJA1121: EC 3.6.3.14/7.1.2.2 en anotaciones o notas, o reacciones con ATP[c] y H+
       extracelular.
    3. Prueba en memoria (no se guarda): añadir a iJA1121 una ATP sintasa genérica
       ADP + Pi + n H+[e] -> ATP + H2O + (n-1) H+[c], n = 3 y 4, con la entrada de H+ desde el medio abierta y cerrada.
       Se informan el crecimiento y las reacciones que más H+[e] aportan, para detectar ciclos de protones.
    """
    from cobra import Reaction

    rows = []
    for name, m in models.items():
        atp = m.metabolites.get_by_id(ATP[name])
        glc = -flux[name][GLUCOSE_EX[name]]
        prod = []
        for r in atp.reactions:
            v = flux[name][r.id] * r.metabolites[atp]
            if r.id == BIOMASS[name] or v <= ACTIVE:
                continue
            ext = any(x.compartment not in ("c", "c0") and x.formula in ("H", "Na") for x in r.metabolites)
            prod.append({"modelo": name, "reaccion": r.id, "nombre": r.name, "atp_producido": round(v, 4),
                         "atp_por_glucosa": round(v / glc, 3), "tipo": "fosforilación oxidativa" if ext else "nivel de sustrato u otro"})
        rows += sorted(prod, key=lambda r: -r["atp_producido"])
        tot = sum(r["atp_producido"] for r in prod) / glc
        ox = sum(r["atp_producido"] for r in prod if r["tipo"] == "fosforilación oxidativa") / glc
        add(f"atp_producido_por_glucosa_{name}", round(tot, 3))
        add(f"atp_fosforilacion_oxidativa_por_glucosa_{name}", round(ox, 3))
        add(f"coef_atp_biomasa_{name}", round(-m.reactions.get_by_id(BIOMASS[name]).metabolites.get(atp, 0.0), 3))

    i = models["iJA1121"]
    M = i.metabolites.get_by_id
    he, atp = M("H[e]"), M("ATP[c]")
    found = [r.id for r in i.reactions
             if any(ec in str(r.annotation) + str(r.notes) for ec in ATPS_EC) or (atp in r.metabolites and he in r.metabolites)]
    add("iJA1121_reacciones_atp_sintasa", ";".join(found) if found else "ninguna")
    h_ex = next(r for r in i.exchanges if he in r.metabolites)
    for n_h in (3, 4):
        for closed in (False, True):
            with i:
                set_conditions(i, "iJA1121", GLC, fixed=True)
                if closed:  # solo secreción de H+
                    if h_ex.metabolites[he] < 0:
                        h_ex.lower_bound = 0
                    else:
                        h_ex.upper_bound = 0
                r = Reaction("ATPS_prueba", lower_bound=0, upper_bound=1000)
                r.add_metabolites({M("ADP[c]"): -1, M("PI[c]"): -1, he: -n_h, atp: 1, M("H2O[c]"): 1, M("H[c]"): n_h - 1})
                i.add_reactions([r])
                sol = pfba(i)
                tag = f"iJA1121_con_ATPS_{n_h}H_{'sin' if closed else 'con'}_entrada_H"
                add(f"crecimiento_{tag}", round(sol.fluxes[BIOMASS["iJA1121"]], 4))
                src = sorted(((sol.fluxes[x.id] * x.metabolites[he], x) for x in he.reactions if x.id != "ATPS_prueba"),
                             key=lambda t: -t[0])[:4]
                log(f"  {tag}: ATPS {sol.fluxes['ATPS_prueba']:.1f}; principales fuentes de H+[e]: "
                    + "; ".join(f"{x.id} ({x.name[:35]}) {v:.1f}" for v, x in src if v > ACTIVE))
    return rows


# Fürch et al. (2007) Bioprocess Biosyst Eng 30:47-59, Tabla 2: DSM319, quimiostato limitado por C, D = 0.106 h-1.
FURCH = {"D": 0.106, "qglc": 1.52, "qCO2": 4.60, "qAc": 0.15, "YXS": 0.39}
FURCH_NGAM = 3.96  # me de la Ec. 14 (MS941), mmol ATP/gBM/h; GAM 56.82 = 1000/17.6 (Ymax_ATP, Tabla 6)
NGAM_RXN = {"iJA1121": "bm01114", "gapseq_DSM319": "rxn00062_c0"}
CO2_EX = {"iJA1121": "Re_bm01300", "gapseq_DSM319": "EX_cpd00011_e0"}
O2_EX = {"iJA1121": "Re_bm01302", "gapseq_DSM319": "EX_cpd00007_e0"}


def furch_chemostat(models, log):
    """Contraste con el quimiostato de DSM319 de Fürch et al. 2007 (añadido 2026-12-10, autorizado: «Sí, documenta la
    revisión de Fürch en los cuatro sitios»). Glucosa fijada en 1.52 mmol/gBM/h, FBA de crecimiento, sin NGAM (como en
    los SBML) y con NGAM = 3.96 en la reacción de mantenimiento de cada modelo. No modifica los modelos."""
    rows = [{"modelo": "experimento_Furch2007", "ngam": "", "crecimiento": FURCH["D"], "qCO2": FURCH["qCO2"], "qO2": "",
             "YXS_g_g": FURCH["YXS"]}]
    for name, m in models.items():
        for ngam in (0.0, FURCH_NGAM):
            with m:
                set_conditions(m, name, FURCH["qglc"], fixed=True)
                rx = m.reactions.get_by_id(NGAM_RXN[name])
                rx.lower_bound = max(rx.lower_bound, ngam)
                sol = m.optimize()
                mu = sol.objective_value if sol.status == "optimal" else 0.0
                row = {"modelo": name, "ngam": ngam, "crecimiento": round(mu, 4),
                       "qCO2": round(sol.fluxes[CO2_EX[name]], 3) if mu else "", "qO2": round(-sol.fluxes[O2_EX[name]], 3) if mu else "",
                       "YXS_g_g": round(mu / (FURCH["qglc"] * 0.18016), 3)}
                rows.append(row)
                log(f"Fürch quimiostato | {name} NGAM={ngam}: crecimiento {row['crecimiento']} | qCO2 {row['qCO2']} | "
                    f"qO2 {row['qO2']} | YX/S {row['YXS_g_g']} (experimento: {FURCH['D']}, {FURCH['qCO2']}, —, {FURCH['YXS']})")
    return rows


def main():
    log = Logger("p2_pfba_comparison", [GAPSEQ_SBML, IJA_SBML, MEDIA, P6_PAIRS, P6_METS])
    g, i = load_models()
    models = {"iJA1121": i, "gapseq_DSM319": g}

    # clases de metabolito de P6 (para orientar las parejas)
    mrows = list(csv.DictReader(open(P6_METS, encoding="utf-8"), delimiter="\t"))
    i_cls = {r["met_iJA1121"]: r["clase"] for r in mrows}
    g_cls = {}
    for r in mrows:
        for c in filter(None, r["candidatos_gapseq"].split(";")):
            g_cls[c] = r["clase"]

    def key(model_name, met):
        b = base_metabolite_id(met.id)
        c = i_cls.get(b, "i:" + b) if model_name == "iJA1121" else g_cls.get(b, "g:" + b)
        return (c, COMP[met.compartment])

    pairs = [p for p in csv.DictReader(open(P6_PAIRS, encoding="utf-8"), delimiter="\t") if p["capa"] in ("1", "2", "intercambio")]
    central = {p["iJA1121"] for p in pairs if p["central"] == "si"}

    # pFBA y FVA
    flux, fva, mu = {}, {}, {}
    for name, m in models.items():
        with m:
            set_conditions(m, name, GLC, fixed=True)
            sol = pfba(m)
            mu[name] = sol.fluxes[BIOMASS[name]]
            flux[name] = sol.fluxes.to_dict()
            ids = sorted({p["iJA1121"] if name == "iJA1121" else p["gapseq"] for p in pairs if p["iJA1121"] in central})
            f = flux_variability_analysis(m, reaction_list=ids, fraction_of_optimum=FVA_FRAC, processes=1)
            fva[name] = {k: (f.loc[k, "minimum"], f.loc[k, "maximum"]) for k in f.index}
            glc = -sol.fluxes[GLUCOSE_EX[name]]
        log(f"{name}: crecimiento {mu[name]:.6f} | consumo de glucosa {glc:.3f} | flujo total pFBA "
            f"{sum(abs(v) for v in flux[name].values()):.1f} | reacciones activas {sum(1 for v in flux[name].values() if abs(v) > ACTIVE)}")
    scale = 100.0 / GLC

    def orient(ri, rg):
        ci = {key("iJA1121", m): c for m, c in i.reactions.get_by_id(ri).metabolites.items()}
        cg = {key("gapseq_DSM319", m): c for m, c in g.reactions.get_by_id(rg).metabolites.items()}
        common = [k for k in ci if k in cg]
        if not common:
            return 0
        names = {k: i.metabolites.get_by_id(next(m.id for m in i.reactions.get_by_id(ri).metabolites if key("iJA1121", m) == k)).name for k in common}
        pref = [k for k in common if not any(s in names[k] for s in ("H+", "H2O"))] or common
        k = sorted(pref)[0]
        return 1 if (ci[k] > 0) == (cg[k] > 0) else -1

    by_i = defaultdict(list)
    for p in pairs:
        by_i[p["iJA1121"]].append(p)
    rows = []
    for ri, ps in sorted(by_i.items()):
        orients = [(p["gapseq"], orient(ri, p["gapseq"])) for p in ps]
        ok = [(gid, o) for gid, o in orients if o != 0]
        vi = flux["iJA1121"][ri] * scale
        vg = sum(o * flux["gapseq_DSM319"][gid] for gid, o in ok) * scale if ok else float("nan")
        row = {"iJA1121": ri, "gapseq": ";".join(gid for gid, _ in orients), "capa": ";".join(sorted({p["capa"] for p in ps})),
               "categoria": ps[0]["categoria"], "central": "si" if ri in central else "no", "orientacion_ok": "si" if ok else "no",
               "subsistema_iJA1121": ps[0]["subsistema_iJA1121"], "nombre": i.reactions.get_by_id(ri).name,
               "pfba_iJA1121_pct": round(vi, 3), "pfba_gapseq_pct": round(vg, 3) if ok else "",
               "dif_pct": round(vg - vi, 3) if ok else ""}
        act_i, act_g = abs(vi) > ACTIVE * scale, (abs(vg) > ACTIVE * scale) if ok else False
        row["activa"] = {(True, True): "ambos", (True, False): "solo_iJA1121", (False, True): "solo_gapseq", (False, False): "ninguno"}[(act_i, act_g)]
        if ri in central and ok:
            lo_i, hi_i = (x * scale for x in fva["iJA1121"][ri])
            # FVA de gapseq: con una sola pareja, el intervalo orientado; con varias, la suma de extremos (cota)
            lo_g = sum((o * fva["gapseq_DSM319"][gid][0] if o > 0 else o * fva["gapseq_DSM319"][gid][1]) for gid, o in ok) * scale
            hi_g = sum((o * fva["gapseq_DSM319"][gid][1] if o > 0 else o * fva["gapseq_DSM319"][gid][0]) for gid, o in ok) * scale
            row.update({"fva_iJA1121_pct": f"{lo_i:.1f} a {hi_i:.1f}", "fva_gapseq_pct": f"{lo_g:.1f} a {hi_g:.1f}",
                        "diferencia_forzada": "si" if (hi_i < lo_g - 1e-6 or hi_g < lo_i - 1e-6) else "no"})
        rows.append(row)

    ok_rows = [r for r in rows if r["orientacion_ok"] == "si"]
    summary = []

    def add(k, v):
        summary.append({"metrica": k, "valor": v})
        log(f"{k}: {v}")

    for name in models:
        add(f"crecimiento_{name}", round(mu[name], 6))
    add("reacciones_iJA1121_comparadas", len(rows))
    add("sin_orientacion", len(rows) - len(ok_rows))
    for k, v in sorted(Counter(r["activa"] for r in ok_rows).items()):
        add(f"activa_{k}", v)
    both = [r for r in ok_rows if r["activa"] == "ambos"]
    add("signo_opuesto_en_activas_ambos", sum(1 for r in both if (r["pfba_iJA1121_pct"] > 0) != (r["pfba_gapseq_pct"] > 0)))
    allv = [r for r in ok_rows if r["activa"] != "ninguno"]
    add("pearson_activas_algun_modelo", round(pearson([r["pfba_iJA1121_pct"] for r in allv], [r["pfba_gapseq_pct"] for r in allv]), 3))
    add("spearman_activas_algun_modelo", round(spearman([r["pfba_iJA1121_pct"] for r in allv], [r["pfba_gapseq_pct"] for r in allv]), 3))
    cen = [r for r in ok_rows if r["central"] == "si"]
    add("centrales_comparadas", len(cen))
    for k, v in sorted(Counter(r["activa"] for r in cen).items()):
        add(f"centrales_activa_{k}", v)
    add("centrales_diferencia_forzada", sum(1 for r in cen if r.get("diferencia_forzada") == "si"))
    cen_act = [r for r in cen if r["activa"] != "ninguno"]
    add("centrales_mediana_abs_dif_pct", round(sorted(abs(r["dif_pct"]) for r in cen_act)[len(cen_act) // 2], 2) if cen_act else "")

    # intercambios con flujo en cualquiera de los dos modelos (todos, no solo los emparejados)
    ex_rows = []
    for name, m in models.items():
        for r in m.exchanges:
            v = flux[name][r.id]
            if abs(v) > ACTIVE:
                met = list(r.metabolites)[0]
                ex_rows.append({"modelo": name, "intercambio": r.id, "metabolito": met.name, "flujo": round(v, 4),
                                "pct_glucosa": round(v * scale, 2), "sentido": "secreción" if v > 0 else "consumo"})
    for name in models:
        sec = sorted((r for r in ex_rows if r["modelo"] == name and r["sentido"] == "secreción"), key=lambda r: -r["pct_glucosa"])
        log(f"{name} secreta: " + "; ".join(f"{r['metabolito']} {r['pct_glucosa']}" for r in sec[:10]))

    atp_rows = atp_diagnostic(models, flux, add, log)
    furch_rows = furch_chemostat(models, log)

    fields = ["iJA1121", "gapseq", "capa", "categoria", "central", "orientacion_ok", "subsistema_iJA1121", "nombre",
              "pfba_iJA1121_pct", "pfba_gapseq_pct", "dif_pct", "activa", "fva_iJA1121_pct", "fva_gapseq_pct", "diferencia_forzada"]
    write_tsv(TABLES / "p2_pfba_shared_fluxes.tsv", rows, fields)
    write_tsv(TABLES / "p2_exchanges.tsv", ex_rows, ["modelo", "intercambio", "metabolito", "flujo", "pct_glucosa", "sentido"])
    write_tsv(TABLES / "p2_atp_balance.tsv", atp_rows, ["modelo", "reaccion", "nombre", "atp_producido", "atp_por_glucosa", "tipo"])
    write_tsv(TABLES / "p2_furch_chemostat.tsv", furch_rows, ["modelo", "ngam", "crecimiento", "qCO2", "qO2", "YXS_g_g"])
    write_tsv(TABLES / "p2_summary.tsv", summary, ["metrica", "valor"])
    log.save()


if __name__ == "__main__":
    main()
