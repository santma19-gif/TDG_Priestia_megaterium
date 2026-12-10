"""P6b: candidatos en gapseq para los metabolitos de iJA1121 que P6 no pudo traducir.

Pedido del usuario (2026-12-10): antes de documentar P6, comprobar si los metabolitos sin traducir de iJA1121
existen en gapseq con otro nombre o sin KEGG. Si es así, sus reacciones aparecen como exclusivas de iJA1121 sin
serlo; si no, la ausencia es real.

Para cada metabolito con ruta "sin_traduccion" en tables/p6_metabolite_mapping.tsv:
  - se buscan metabolitos de gapseq con la misma fórmula sin contar H (se ignora la protonación);
  - se ordenan por la similitud del nombre normalizado (difflib, 0-1) y se guardan los 3 mejores;
  - se cuenta en cuántas reacciones exclusivas de iJA1121 participa el metabolito (prioridad de revisión) y si
    el candidato de gapseq ya es la traducción de otro metabolito de iJA1121.
Nivel propuesto, solo como ayuda para revisar (no cambia la traducción):
  probable   misma fórmula sin H y similitud de nombre >= 0.6
  posible    misma fórmula sin H y similitud < 0.6
  sin_candidato  ningún metabolito de gapseq con esa fórmula; también si el metabolito no tiene fórmula
Tipo de metabolito (para resumir los que no tienen candidato): dipéptido, acil-ACP/acil-CoA, lípido, con grupo R
y otro, según el nombre y la fórmula.

No modifica P6 ni los modelos. Salida: tables/p6b_untranslated_candidates.tsv.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/p6b_untranslated_candidates.py
"""
import csv
import re
from collections import Counter, defaultdict
from difflib import SequenceMatcher

from common import GAPSEQ_SBML, IJA_SBML, TABLES, Logger, base_metabolite_id, load_models, write_tsv

MAPPING = TABLES / "p6_metabolite_mapping.tsv"
CLASSIF = TABLES / "p6_reaction_classification.tsv"
SIM_PROBABLE = 0.6
TOP = 3


def formula_no_h(f):
    if not f:
        return None
    counts = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        if el != "H":
            counts[el] += int(n) if n else 1
    return tuple(sorted(counts.items()))


def norm(name):
    name = re.sub(r"(-[cep]0|_[ce])$", "", name or "")
    return re.sub(r"[^a-z0-9]", "", name.lower())


def kind(name, formula):
    n = (name or "").lower()
    if re.search(r"acp|acyl-carrier|acylcarrier", n):
        return "acil-ACP"
    if re.search(r"coa\b|coa$|-coa", n):
        return "acil-CoA"
    if re.search(r"glycerol|phosphatid|lipid|diacyl|cardiolipin|ethanolamine|serine.*phosph|glycero", n):
        return "lipido"
    if formula and "R" in re.findall(r"[A-Z][a-z]?", formula):
        return "grupo_R"
    if re.fullmatch(r"[a-z]+-?[a-z]*", n) and len(n) <= 12 and re.search(r"(ala|gly|leu|met|gln|his|asp|glu|thr|asn|phe|pro|ser)", n):
        return "dipeptido"
    return "otro"


def main():
    log = Logger("p6b_untranslated_candidates", [GAPSEQ_SBML, IJA_SBML, MAPPING, CLASSIF])
    g, i = load_models()
    mapping = list(csv.DictReader(open(MAPPING, encoding="utf-8"), delimiter="\t"))
    used = defaultdict(list)  # cpd de gapseq -> metabolitos de iJA1121 que ya lo usan
    for r in mapping:
        for c in filter(None, r["candidatos_gapseq"].split(";")):
            used[c].append(r["met_iJA1121"])
    solo = {r["reaccion"] for r in csv.DictReader(open(CLASSIF, encoding="utf-8"), delimiter="\t")
            if r["modelo"] == "iJA1121" and r["clase"] == "solo_iJA1121"}

    g_by_f = defaultdict(dict)
    for m in g.metabolites:
        b = base_metabolite_id(m.id)
        fh = formula_no_h(m.formula)
        if fh:
            g_by_f[fh][b] = re.sub(r"-[cep]0$", "", m.name)
    i_base = defaultdict(list)
    for m in i.metabolites:
        i_base[base_metabolite_id(m.id)].append(m)

    rows = []
    for r in mapping:
        if r["ruta"] != "sin_traduccion":
            continue
        b = r["met_iJA1121"]
        ms = i_base[b]
        rx = {x.id for m in ms for x in m.reactions}
        fh = formula_no_h(r["formula_iJA1121"])
        cands = []
        for cb, cname in (g_by_f.get(fh, {}).items() if fh else []):
            cands.append((round(SequenceMatcher(None, norm(r["nombre_iJA1121"]), norm(cname)).ratio(), 3), cb, cname))
        cands.sort(key=lambda x: (-x[0], x[1]))
        best = cands[0][0] if cands else None
        nivel = "sin_candidato" if not cands else ("probable" if best >= SIM_PROBABLE else "posible")
        row = {"met_iJA1121": b, "nombre_iJA1121": r["nombre_iJA1121"], "formula_iJA1121": r["formula_iJA1121"],
               "compartimentos": ";".join(sorted({m.compartment for m in ms})), "tipo": kind(r["nombre_iJA1121"], r["formula_iJA1121"]),
               "n_reacciones": len(rx), "n_reacciones_solo_iJA1121": len(rx & solo), "n_candidatos_formula": len(cands),
               "nivel_propuesto": nivel, "similitud_mejor": best if best is not None else ""}
        for k in range(TOP):
            if k < len(cands):
                s, cb, cname = cands[k]
                row[f"cand{k + 1}"] = cb
                row[f"cand{k + 1}_nombre"] = cname
                row[f"cand{k + 1}_similitud"] = s
                row[f"cand{k + 1}_ya_usado_por"] = ";".join(used.get(cb, []))
            else:
                row.update({f"cand{k + 1}": "", f"cand{k + 1}_nombre": "", f"cand{k + 1}_similitud": "", f"cand{k + 1}_ya_usado_por": ""})
        row["decision_usuario"] = ""
        rows.append(row)
    rows.sort(key=lambda x: ({"probable": 0, "posible": 1, "sin_candidato": 2}[x["nivel_propuesto"]], -x["n_reacciones_solo_iJA1121"], x["met_iJA1121"]))

    log(f"metabolitos sin traducir: {len(rows)}")
    log(f"   nivel propuesto: {dict(Counter(r['nivel_propuesto'] for r in rows))}")
    for nv in ("probable", "posible", "sin_candidato"):
        sel = [r for r in rows if r["nivel_propuesto"] == nv]
        log(f"   {nv}: {len(sel)} metabolitos; tipos {dict(Counter(r['tipo'] for r in sel))}")
    # reacciones exclusivas afectadas por nivel (una reacción cuenta en el nivel más favorable de sus metabolitos)
    rank = {"probable": 0, "posible": 1, "sin_candidato": 2}
    lvl_by_met = {r["met_iJA1121"]: r["nivel_propuesto"] for r in rows}
    best_lvl = {}
    for rid in solo:
        mets = {base_metabolite_id(m.id) for m in i.reactions.get_by_id(rid).metabolites}
        lv = [lvl_by_met[m] for m in mets if m in lvl_by_met]
        if lv:
            best_lvl[rid] = min(lv, key=rank.get)
    log(f"reacciones exclusivas de iJA1121 con algún metabolito sin traducir: {len(best_lvl)}; "
        f"según el mejor nivel de sus metabolitos: {dict(Counter(best_lvl.values()))}")
    write_tsv(TABLES / "p6b_untranslated_candidates.tsv", rows, list(rows[0].keys()))
    log.save()


if __name__ == "__main__":
    main()
