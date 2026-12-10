"""Consistencia estequiométrica y desbalances de los modelos gapseq.

Reproduce, sin modificar ningún archivo de entrada, las pruebas de MEMOTE
``test_stoichiometric_consistency``, ``test_reaction_mass_balance`` y
``test_reaction_charge_balance`` sobre los SBML de gapseq evaluados en
``results/memote/``. Para cada reacción con desbalance describe el tipo de
fallo (elementos que no cierran, si solo es H, diferencia de carga,
metabolitos sin fórmula o sin carga). No clasifica causas.

Uso (desde la raíz del repositorio, entorno de MEMOTE):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/gapseq_stoichiometric_consistency/code/analyze_consistency.py
"""
import csv
import hashlib
import json
import platform
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import cobra
import memote
import optlang
from memote.support import consistency
from memote.support import consistency_helpers as con_helpers

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]

MODELS = {
    "NBRC_15308": {
        "sbml": ROOT / "models/gapseq/NBRC_15308_gapseq.xml",
        "report": ROOT / "results/memote/reporte_NBRC_15308_gapseq.html",
    },
    "DSM_319": {
        "sbml": ROOT / "models/gapseq/DSM_319_gapseq.xml",
        "report": ROOT / "results/memote/reporte_DSM_319_gapseq.html",
    },
}
TOL = 1e-9  # para distinguir desbalances reales de residuos de punto flotante
KNOWN_ELEMENTS = set(cobra.core.formula.elements_and_molecular_weights) | {"R", "X"}
LOG = []


def log(*args):
    line = " ".join(str(a) for a in args)
    print(line)
    LOG.append(line)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_report(path):
    text = path.read_text(encoding="utf-8")
    i = text.index("{", text.index("window.data"))
    data, _ = json.JSONDecoder().raw_decode(text[i:])
    return data


def raw_species_attrs(path):
    """Fórmula y carga tal como aparecen en el SBML (antes de que cobra las lea)."""
    ns_fbc = "http://www.sbml.org/sbml/level3/version1/fbc/version2"
    out = {}
    for el in ET.parse(path).iter():
        if el.tag.endswith("}species"):
            out[el.get("id")] = {
                "formula": el.get(f"{{{ns_fbc}}}chemicalFormula"),
                "charge": el.get(f"{{{ns_fbc}}}charge"),
            }
    return out


def fmt_num(x):
    return str(int(x)) if float(x).is_integer() else f"{x:g}"


def describe(rxn, raw):
    elem = defaultdict(float)
    charge = 0.0
    no_formula, no_charge, nonstd = [], [], []
    for met, coef in rxn.metabolites.items():
        if not met.elements:
            no_formula.append(met.id)
        else:
            for e, n in met.elements.items():
                elem[e] += coef * n
                if e not in KNOWN_ELEMENTS or e in ("R", "X"):
                    nonstd.append(f"{met.id}:{e}")
        sid = "M_" + met.id
        raw_charge = raw.get(sid, raw.get(met.id, {})).get("charge")
        if met.charge is None or raw_charge is None:
            no_charge.append(met.id)
        else:
            charge += coef * met.charge
    delta = {e: v for e, v in elem.items() if abs(v) > TOL}
    only_h = bool(delta) and set(delta) == {"H"} and not no_formula
    h_eq_charge = only_h and abs(delta["H"] - charge) < TOL
    side = "productos" if any(v > 0 for v in delta.values()) else "sustratos"
    return {
        "elem_delta": ";".join(f"{e}={fmt_num(v)}" for e, v in sorted(delta.items())),
        "charge_delta": fmt_num(charge) if abs(charge) > TOL else "0",
        "only_H": only_h,
        "H_delta_equals_charge_delta": h_eq_charge,
        "excess_side": side if delta else "",
        "mets_without_formula": ";".join(no_formula),
        "mets_without_charge_in_sbml": ";".join(no_charge),
        "nonstandard_symbols": ";".join(sorted(set(nonstd))),
    }


def main():
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    log("inicio:", started)
    log("python", platform.python_version(), "| cobra", cobra.__version__,
        "| memote", memote.__version__, "| optlang", optlang.__version__)
    rows = []
    per_model = {}
    for name, cfg in MODELS.items():
        log(f"\n===== {name}")
        log("sbml:", cfg["sbml"].relative_to(ROOT), "sha256:", sha256(cfg["sbml"]))
        log("informe:", cfg["report"].relative_to(ROOT))
        model = cobra.io.read_sbml_model(str(cfg["sbml"]))
        model.solver = "glpk"
        raw = raw_species_attrs(cfg["sbml"])
        rep = load_report(cfg["report"])["tests"]
        internal = con_helpers.get_internals(model)
        biomass = con_helpers.find_biomass_reaction(model)
        log("reacciones", len(model.reactions), "| metabolitos", len(model.metabolites),
            "| genes", len(model.genes), "| frontera", len(model.boundary),
            "| biomasa", [r.id for r in biomass], "| internas", len(internal))

        # 1. Consistencia estequiométrica (misma función que MEMOTE)
        consistent = consistency.check_stoichiometric_consistency(model)
        rep_consistent = rep["test_stoichiometric_consistency"]["data"]
        log("consistencia estequiométrica (reproducida):", consistent,
            "| informe:", rep_consistent)
        unconserved = consistency.find_unconserved_metabolites(model)
        log("metabolitos no conservados (reproducido):", len(unconserved),
            "| informe:", len(rep["test_unconserved_metabolites"]["data"]))
        log("conjuntos mínimos inconsistentes (informe):",
            len(rep["test_inconsistent_min_stoichiometry"]["data"]))

        # 2. Balances de masa y carga (mismas funciones que MEMOTE)
        mass = {r.id for r in consistency.find_mass_unbalanced_reactions(internal)}
        chg = {r.id for r in consistency.find_charge_unbalanced_reactions(internal)}
        rep_mass = set(rep["test_reaction_mass_balance"]["data"])
        rep_chg = set(rep["test_reaction_charge_balance"]["data"])
        log("desbalance de masa:", len(mass), sorted(mass),
            "| coincide con informe:", mass == rep_mass)
        log("desbalance de carga:", len(chg), sorted(chg),
            "| coincide con informe:", chg == rep_chg)
        n_nf = sum(1 for m in model.metabolites if not m.elements)
        n_nc = sum(1 for v in raw.values() if v["charge"] is None)
        log("metabolitos sin fórmula:", n_nf, "| sin carga en el SBML:", n_nc)
        # Fórmulas marcador: texto que cobra interpreta como elementos aunque
        # no es una fórmula (p. ej. "NA" -> N=1, A=1). MEMOTE no las cuenta como ausentes.
        placeholders = [m for m in model.metabolites
                        if m.formula and any(e not in KNOWN_ELEMENTS for e in m.elements)]
        log("metabolitos con símbolos que no son elementos químicos (excluidos R y X):",
            len(placeholders))
        for m in placeholders:
            rx = sorted(r.id for r in m.reactions)
            log(f"   {m.id} ({m.name}) fórmula='{m.formula}' -> {dict(m.elements)}"
                f" | reacciones: {rx}")
        n_rx = sum(1 for m in model.metabolites if m.elements and set(m.elements) & {"R", "X"})
        log("metabolitos con R o X en la fórmula:", n_rx)

        per_model[name] = {"mass": mass, "charge": chg}
        for rid in sorted(mass | chg):
            rxn = model.reactions.get_by_id(rid)
            d = describe(rxn, raw)
            rows.append({
                "model": name,
                "reaction_id": rid,
                "reaction_name": rxn.name,
                "fails_mass_balance": rid in mass,
                "fails_charge_balance": rid in chg,
                **d,
                "lower_bound": rxn.lower_bound,
                "upper_bound": rxn.upper_bound,
                "gpr": rxn.gene_reaction_rule,
                "equation_ids": rxn.build_reaction_string(),
                "equation_names": rxn.build_reaction_string(use_metabolite_names=True),
                "metabolite_formulas_charges": "; ".join(
                    f"{m.id}={m.formula}({m.charge})" for m in rxn.metabolites),
            })
            log(f"  {rid} | masa:{rid in mass} carga:{rid in chg} | Δelem: {d['elem_delta'] or '-'}"
                f" | Δcarga: {d['charge_delta']} | solo H: {d['only_H']}"
                f" | sin fórmula: {d['mets_without_formula'] or '-'}"
                f" | sin carga: {d['mets_without_charge_in_sbml'] or '-'}")
            log("     ", rxn.build_reaction_string(use_metabolite_names=True))

        # 3. Reacciones que rompen la matriz
        if consistent:
            log("matriz consistente: ninguna reacción la rompe; cualquier subconjunto "
                "de reacciones internas también es consistente.")
        else:
            log("matriz INCONSISTENTE: se requiere la búsqueda de reacciones críticas "
                "(no implementada en esta versión del script).")

    # 4. Comparación entre modelos
    a, b = per_model["NBRC_15308"], per_model["DSM_319"]
    log("\n===== comparación")
    log("masa  compartidas:", sorted(a["mass"] & b["mass"]),
        "| solo NBRC:", sorted(a["mass"] - b["mass"]), "| solo DSM:", sorted(b["mass"] - a["mass"]))
    log("carga compartidas:", sorted(a["charge"] & b["charge"]),
        "| solo NBRC:", sorted(a["charge"] - b["charge"]), "| solo DSM:", sorted(b["charge"] - a["charge"]))

    with open(OUT / "tables/unbalanced_reactions.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    log("\nfin:", datetime.now(timezone.utc).isoformat(timespec="seconds"))
    (OUT / "reports/run_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
