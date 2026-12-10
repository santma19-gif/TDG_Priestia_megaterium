"""Comparación de las reacciones desbalanceadas de gapseq DSM 319 con iJA1121.

Pregunta: ¿alguna reacción desbalanceada (masa o carga) del modelo gapseq de
DSM 319 aparece entre las reacciones desbalanceadas del informe MEMOTE de
iJA1121?

Las reacciones de iJA1121 solo anotan el número EC (sin ModelSEED ni KEGG
reaction), así que el emparejamiento se hace por:
  (a) número EC compartido, o
  (b) metabolitos con el mismo identificador KEGG compound (anotación
      ``kegg.compound`` o ID de iJA1121 con forma ``Cnnnnn``), excluyendo
      metabolitos de uso general (agua, O2, H+, cofactores...).
Una reacción de iJA1121 es candidata si comparte EC o al menos un compuesto
KEGG no general; se considera equivalente si cada metabolito no general de
cada lado tiene al menos un identificador KEGG presente en la otra reacción. Ningún archivo de entrada se modifica.

Uso (desde la raíz del repositorio, entorno de MEMOTE):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/gapseq_stoichiometric_consistency/code/compare_with_ija1121.py
"""
import csv
import json
import logging
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import cobra

logging.disable(logging.WARNING)
ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
GAP_SBML = ROOT / "models/gapseq/DSM_319_gapseq.xml"
GAP_REPORT = ROOT / "results/memote/reporte_DSM_319_gapseq.html"
IJA_SBML = ROOT / "models/iJA1121/41598_2019_55041_MOESM2_ESM.xml"
IJA_REPORT = ROOT / "results/memote/reporte_iJA1121.html"
# Metabolitos de uso general: no sirven para identificar una reacción.
GENERAL_KEGG = {"C00001", "C01328", "C00007", "C00080", "C00011", "C03024", "C03161"}
TOL = 1e-9
LOG = []


def log(*a):
    line = " ".join(str(x) for x in a)
    print(line)
    LOG.append(line)


def load_tests(path):
    text = path.read_text(encoding="utf-8")
    i = text.index("{", text.index("window.data"))
    return json.JSONDecoder().raw_decode(text[i:])[0]["tests"]


def as_set(v):
    if v is None:
        return set()
    return {v} if isinstance(v, str) else set(v)


def kegg_ids(met):
    ids = as_set(met.annotation.get("kegg.compound"))
    base = met.id.split("[")[0]
    if len(base) == 6 and base[0] == "C" and base[1:].isdigit():
        ids.add(base)
    return ids


def specific_kegg(rxn):
    out = set()
    for m in rxn.metabolites:
        out |= kegg_ids(m) - GENERAL_KEGG
    return out


def met_kegg_sets(rxn):
    """Conjuntos KEGG no generales de cada metabolito de la reacción."""
    out = []
    for m in rxn.metabolites:
        k = kegg_ids(m) - GENERAL_KEGG
        if k:
            out.append(k)
    return out


def equivalent(g, r):
    """Cada metabolito específico de cada lado tiene correspondencia KEGG en el otro."""
    gs, rs = met_kegg_sets(g), met_kegg_sets(r)
    if not gs or not rs:
        return False
    g_all, r_all = set().union(*gs), set().union(*rs)
    return all(k & r_all for k in gs) and all(k & g_all for k in rs)


def delta(rxn):
    d = defaultdict(float)
    c = 0.0
    for m, k in rxn.metabolites.items():
        for e, n in (m.elements or {}).items():
            d[e] += k * n
        c += k * (m.charge or 0)
    d = {e: v for e, v in d.items() if abs(v) > TOL}
    fmt = lambda v: str(int(v)) if float(v).is_integer() else f"{v:g}"
    return ";".join(f"{e}={fmt(v)}" for e, v in sorted(d.items())), fmt(c) if abs(c) > TOL else "0"


def main():
    log("inicio:", datetime.now(timezone.utc).isoformat(timespec="seconds"), "| cobra", cobra.__version__)
    gt, it = load_tests(GAP_REPORT), load_tests(IJA_REPORT)
    g_mass, g_chg = set(gt["test_reaction_mass_balance"]["data"]), set(gt["test_reaction_charge_balance"]["data"])
    i_mass, i_chg = set(it["test_reaction_mass_balance"]["data"]), set(it["test_reaction_charge_balance"]["data"])
    log("gapseq DSM 319 desbalanceadas:", sorted(g_mass | g_chg))
    log("iJA1121 desbalanceadas (masa ∪ carga):", len(i_mass | i_chg),
        f"(masa {len(i_mass)}, carga {len(i_chg)})")
    gap = cobra.io.read_sbml_model(str(GAP_SBML))
    ija = cobra.io.read_sbml_model(str(IJA_SBML))
    keys = set()
    for r in ija.reactions:
        keys |= set(r.annotation)
    log("claves de anotación de reacciones en iJA1121:", sorted(keys))

    rows = []
    for gid in sorted(g_mass | g_chg):
        g = gap.reactions.get_by_id(gid)
        g_ec, g_kegg = as_set(g.annotation.get("ec-code")), specific_kegg(g)
        g_d, g_c = delta(g)
        log(f"\n### {gid} | {g.name} | EC {sorted(g_ec)} | KEGG rxn {sorted(as_set(g.annotation.get('kegg.reaction')))}"
            f" | compuestos KEGG específicos {sorted(g_kegg)}")
        log("    ", g.build_reaction_string(use_metabolite_names=True))
        hits = 0
        for r in ija.reactions:
            r_ec, r_kegg = as_set(r.annotation.get("ec-code")), specific_kegg(r)
            shared_ec, shared_k = g_ec & r_ec, g_kegg & r_kegg
            if not (shared_ec or shared_k):
                continue
            hits += 1
            equiv = equivalent(g, r)
            r_d, r_c = delta(r)
            row = {
                "gapseq_reaction": gid, "gapseq_mass_unbalanced": gid in g_mass,
                "gapseq_charge_unbalanced": gid in g_chg, "gapseq_elem_delta": g_d,
                "gapseq_charge_delta": g_c, "ija1121_reaction": r.id,
                "shared_ec": ";".join(sorted(shared_ec)), "shared_kegg": ";".join(sorted(shared_k)),
                "equivalent_by_kegg": equiv,
                "ija1121_mass_unbalanced": r.id in i_mass, "ija1121_charge_unbalanced": r.id in i_chg,
                "ija1121_elem_delta": r_d, "ija1121_charge_delta": r_c,
                "ija1121_bounds": f"{r.lower_bound},{r.upper_bound}",
                "ija1121_equation_names": r.build_reaction_string(use_metabolite_names=True),
                "ija1121_formulas": "; ".join(f"{m.id}={m.formula}({m.charge})" for m in r.metabolites),
            }
            rows.append(row)
            log(f"   candidata {r.id} | EC compartido {sorted(shared_ec)} | KEGG compartido {sorted(shared_k)}"
                f" | equivalente: {equiv} | desb. masa {r.id in i_mass} carga {r.id in i_chg}"
                f" | Δ {r_d or '-'} Δcarga {r_c}")
            log("      ", r.build_reaction_string(use_metabolite_names=True))
        if not hits:
            log("   sin candidatas en iJA1121")
            rows.append({"gapseq_reaction": gid, "gapseq_mass_unbalanced": gid in g_mass,
                         "gapseq_charge_unbalanced": gid in g_chg, "gapseq_elem_delta": g_d,
                         "gapseq_charge_delta": g_c, "ija1121_reaction": ""})

    # Contexto: reacciones de iJA1121 de pared celular (peptidoglicano) para rxn06302_c0
    log("\n### contexto: reacciones de iJA1121 con metabolitos de peptidoglicano")
    for r in ija.reactions:
        if any("peptidoglycan" in (m.name or "").lower() for m in r.metabolites):
            d, c = delta(r)
            log(f"   {r.id} | desb. masa {r.id in i_mass} carga {r.id in i_chg} | Δ {d or '-'} Δcarga {c}")

    fields = list(rows[0].keys()) if rows else []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(OUT / "tables/ija1121_comparison.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    log("\nfin:", datetime.now(timezone.utc).isoformat(timespec="seconds"))
    (OUT / "reports/ija1121_comparison_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
