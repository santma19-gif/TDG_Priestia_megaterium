#!/usr/bin/env python3
"""Clasificación reproducible de las reacciones con desbalance elemental de iJA1121.

Solo lee el SBML y el informe MEMOTE; escribe únicamente en --outdir.
No modifica ni corrige el modelo. Las etiquetas describen propiedades de los datos,
no explicaciones bioquímicas.

Uso (desde la raíz del repositorio):
  python classify_ija1121_imbalances.py --outdir results/<carpeta> [--cobra-check]

Convención: desbalance = productos - reactivos, con la orientación escrita en el SBML.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import re
import sys
import xml.etree.ElementTree as ET
from fractions import Fraction as F

SBML = "models/iJA1121/41598_2019_55041_MOESM2_ESM.xml"
REPORT = "results/memote/reporte_iJA1121.html"
EXPECTED_SHA256 = "2d13f6d31b96b54fc2f220a2854305bdf0578f95adaf04b1522c169d2ab805d6"
CRITICAL = ["bm00814", "bm01146", "bm01183", "bm01216", "bm01218", "bm01219", "bm01709"]

NS = "{http://www.sbml.org/sbml/level3/version1/core}"
FBC = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"
RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
GENERIC = {"R", "X"}
HYDROGEN_SPECIES = {"H[c]", "H[e]"}
POLYMER_NAME = re.compile(r"teichoic|teichuron|poly\(|polymer|peptidoglycan|murein|glycogen|n=\d+", re.I)
POLYMER_MIN_C = 100
HIGH_COEF = 10
HUB_MIN = 5  # un metabolito es "moneda" si aparece en al menos este número de las 234 reacciones
NUCLEOTIDES = {"ATP[c]", "ADP[c]", "GTP[c]", "GDP[c]", "CTP[c]", "CDP[c]", "UTP[c]", "UDP[c]", "DTTP[c]", "PEP[c]"}
Z = dict(C=6, H=1, N=7, O=8, P=15, S=16)


def fix_id(s, prefix):
    if s.startswith(prefix):
        s = s[len(prefix):]
    return re.sub(r"__(\d+)__", lambda m: chr(int(m.group(1))), s)


def elements(formula):
    out = collections.Counter()
    for sym, n in re.findall(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)", formula or ""):
        out[sym] += F(n) if n else F(1)
    return out


def fmt_num(x, plus=True):
    v = float(x)
    txt = str(int(v)) if v == int(v) else f"{v:.6f}".rstrip("0").rstrip(".")
    return ("+" + txt) if plus and v > 0 else txt


def fmt_vector(vec):
    return ";".join(f"{e}{fmt_num(vec[e])}" for e in sorted(vec)) or "0"


def annotations(el):
    return [x.get(RDF + "resource").replace("http://identifiers.org/", "") for x in el.iter(RDF + "li")]


def gpr_string(node):
    tag = node.tag.rsplit("}", 1)[-1]
    if tag == "geneProductRef":
        return node.get(FBC + "geneProduct")[2:]
    parts = [gpr_string(c) for c in node]
    if tag in ("and", "or"):
        return "(" + f" {tag} ".join(parts) + ")"
    return " ".join(parts)


def load_model(path):
    model = ET.parse(path).getroot().find(NS + "model")
    mets = {}
    for s in model.find(NS + "listOfSpecies"):
        mid = fix_id(s.get("id"), "M_")
        q = s.get(FBC + "charge")
        mets[mid] = dict(id=mid, name=(s.get("name") or "").strip(), comp=s.get("compartment"),
                         formula=s.get(FBC + "chemicalFormula"), charge=None if q is None else int(q),
                         ann=annotations(s))
        mets[mid]["el"] = elements(mets[mid]["formula"])
    params = {p.get("id"): float(p.get("value")) for p in model.find(NS + "listOfParameters")}
    rxns = {}
    for r in model.find(NS + "listOfReactions"):
        rid = fix_id(r.get("id"), "R_")
        stoich = collections.OrderedDict()
        for lst, sign in (("listOfReactants", -1), ("listOfProducts", 1)):
            e = r.find(NS + lst)
            if e is None:
                continue
            for x in e:
                m = fix_id(x.get("species"), "M_")
                stoich[m] = stoich.get(m, F(0)) + sign * F(x.get("stoichiometry"))
        gpr = r.find(FBC + "geneProductAssociation")
        notes = r.find(NS + "notes")
        rxns[rid] = dict(id=rid, name=(r.get("name") or "").strip(), s=stoich,
                         lb=params[r.get(FBC + "lowerFluxBound")], ub=params[r.get(FBC + "upperFluxBound")],
                         ann=annotations(r), gpr=gpr_string(list(gpr)[0]) if gpr is not None and len(gpr) else "",
                         notes=" ".join("".join(notes.itertext()).split()) if notes is not None else "")
    return mets, rxns


def equation(r):
    left = " + ".join(f"{'' if -c == 1 else fmt_num(-c, False) + ' '}{m}" for m, c in r["s"].items() if c < 0)
    right = " + ".join(f"{'' if c == 1 else fmt_num(c, False) + ' '}{m}" for m, c in r["s"].items() if c > 0)
    arrow = "<=>" if r["lb"] < 0 < r["ub"] else ("-->" if r["lb"] >= 0 else "<--")
    return f"{left} {arrow} {right}"


def delta(r, mets):
    v = collections.Counter()
    for m, c in r["s"].items():
        for e, a in mets[m]["el"].items():
            v[e] += c * a
    return {e: x for e, x in v.items() if x != 0}


def delta_q(r, mets):
    return sum(c * (mets[m]["charge"] or 0) for m, c in r["s"].items())


def odd_electron(m):
    el = m["el"]
    if not el or not set(el) <= set(Z):
        return False
    return (sum(Z[e] * n for e, n in el.items()) - (m["charge"] or 0)) % 2 != 0


def no_h_formula(m):
    return tuple(sorted((e, n) for e, n in m["el"].items() if e != "H"))


def twin_keys(r, mets):
    ids = tuple(sorted((m, c) for m, c in r["s"].items() if m not in HYDROGEN_SPECIES))
    forms = tuple(sorted((no_h_formula(mets[m]), mets[m]["comp"], c) for m, c in r["s"].items()
                         if m not in HYDROGEN_SPECIES))
    neg_ids = tuple(sorted((m, -c) for m, c in ids))
    neg_forms = tuple(sorted((f, comp, -c) for f, comp, c in forms))
    return min(ids, neg_ids), min(forms, neg_forms)


def style(mid):
    if re.match(r"^C\d{5}\[", mid):
        return "KEGG_C"
    if re.match(r"^cpd\d+\[", mid):
        return "ModelSEED_cpd"
    return "otro"


def styles_any_kegg(parts):
    return any(style(m) == "KEGG_C" for m in parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--cobra-check", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    log = []

    def say(*x):
        s = " ".join(str(i) for i in x)
        log.append(s)
        print(s)

    digest = hashlib.sha256(open(SBML, "rb").read()).hexdigest()
    say("sbml", SBML)
    say("sha256", digest, "OK" if digest == EXPECTED_SHA256 else "DISTINTO")
    if digest != EXPECTED_SHA256:
        sys.exit("El SBML no coincide con el evaluado por MEMOTE.")

    mets, rxns = load_model(SBML)
    boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
    biomass = {"biomass"}
    internal = [k for k in rxns if k not in boundary and k not in biomass]
    no_formula = [k for k in internal if any(not mets[m]["el"] for m in rxns[k]["s"])]
    for k in internal:
        r = rxns[k]
        r["delta"] = delta(r, mets) if k not in no_formula else None
        r["dq"] = delta_q(r, mets)
    real = [k for k in internal if k not in no_formula and rxns[k]["delta"]]
    target = [k for k in real if k not in CRITICAL]

    html = open(REPORT, encoding="utf-8").read()
    line = next(x for x in html.split("\n") if x.strip().startswith("window.data = "))
    rep = json.loads(line.strip()[len("window.data = "):].rstrip(";"))["tests"]
    rep_mass = set(rep["test_reaction_mass_balance"]["data"])
    rep_charge = set(rep["test_reaction_charge_balance"]["data"])
    calc_charge = {k for k in internal if rxns[k]["dq"] != 0}

    say("reacciones", len(rxns), "metabolitos", len(mets))
    say("frontera", len(boundary), "biomasa", len(biomass), "internas", len(internal))
    say("sin_formula", len(no_formula), sorted(no_formula))
    say("desbalance_elemental", len(real))
    say("criticas_presentes", sum(k in real for k in CRITICAL), "de", len(CRITICAL))
    say("objetivo", len(target))
    say("masa_informe", len(rep_mass), "igual_a_real+sin_formula", rep_mass == set(real) | set(no_formula))
    say("carga_informe", len(rep_charge), "igual_a_calculo", rep_charge == calc_charge)
    say("carga_y_masa", len(rep_charge & rep_mass), "solo_carga", len(rep_charge - rep_mass))

    if a.cobra_check:
        import logging
        logging.disable(logging.CRITICAL)
        import cobra
        import memote
        from memote.support import consistency as C, consistency_helpers as H
        m = cobra.io.read_sbml_model(SBML)
        ints = H.get_internals(m)
        say("cobra", cobra.__version__, "memote", memote.__version__, "internas", len(ints))
        say("internas_iguales", {r.id for r in ints} == set(internal))
        say("masa_memote_igual", {r.id for r in C.find_mass_unbalanced_reactions(ints)} == rep_mass)
        say("carga_memote_igual", {r.id for r in C.find_charge_unbalanced_reactions(ints)} == rep_charge)

    # Índices sobre todo el modelo
    by_comp_el = collections.defaultdict(list)
    for m in mets.values():
        if m["el"]:
            by_comp_el[(m["comp"], tuple(sorted(m["el"].items())))].append(m["id"])
    kegg_groups, name_groups = collections.defaultdict(list), collections.defaultdict(list)
    for m in mets.values():
        for an in m["ann"]:
            if an.startswith("kegg.compound/"):
                kegg_groups[(an, m["comp"])].append(m["id"])
        name_groups[(re.sub(r"\s+", "", m["name"]).lower(), m["comp"])].append(m["id"])
    alias = collections.defaultdict(set)
    for grp, kind in ((kegg_groups, "KEGG"), (name_groups, "nombre")):
        for ids in grp.values():
            if len(ids) > 1:
                same = len({mets[i]["formula"] for i in ids}) == 1
                for i in ids:
                    alias[i].add((kind, "igual" if same else "distinta", tuple(sorted(set(ids) - {i}))))
    twins_id, twins_form = collections.defaultdict(list), collections.defaultdict(list)
    for k in internal:
        if k in no_formula:
            continue
        ki, kf = twin_keys(rxns[k], mets)
        rxns[k]["twin_keys"] = (ki, kf)
        twins_id[ki].append(k)
        twins_form[kf].append(k)
    vec_key = lambda k: fmt_vector(rxns[k]["delta"])
    vec_family = collections.Counter(vec_key(k) for k in real)
    full_family = collections.Counter(f"{vec_key(k)}|{fmt_num(rxns[k]['dq'])}" for k in real)

    balanced = [k for k in internal if k not in no_formula and not rxns[k]["delta"]]
    hub_count = collections.Counter(m for k in target for m in rxns[k]["s"] if m not in HYDROGEN_SPECIES | {"H2O[c]"})
    hubs = {m for m, n in hub_count.items() if n >= HUB_MIN}

    def signature(r):
        pos = sorted(("+" if c > 0 else "-") + m for m, c in r["s"].items() if m in hubs)
        neg = sorted(("-" if x[0] == "+" else "+") + x[1:] for x in pos)
        return "|".join(min(pos, neg)) if pos else "ninguna"

    def name_flags(r):
        nm = r["name"]
        txt = " ".join((m + " " + mets[m]["name"]).lower() for m in r["s"])
        ids = set(r["s"])
        out = []
        if re.search(r"acyl-carrier|\bACP\b", nm, re.I) and not re.search(r"acyl-?carrier|acp", txt):
            out.append("ACP")
        if re.search(r"\bCoA\b|-CoA\b", nm) and "coa" not in txt:
            out.append("CoA")
        if re.search(r"\bkinase\b", nm, re.I) and not ids & NUCLEOTIDES:
            out.append("quinasa_sin_nucleotido")
        if re.search(r"NADP?\+?(?![a-zA-Z])", nm) and not ids & {"NAD[c]", "NADH[c]", "NADP[c]", "NADPH[c]"}:
            out.append("NAD")
        if "tRNA" in nm and "trna" not in txt:
            out.append("tRNA")
        return out

    def analyse(k):
        r = rxns[k]
        d, dq = r["delta"], r["dq"]
        parts = list(r["s"])
        gen = [m for m in parts if set(mets[m]["el"]) & GENERIC]
        poly_f = [m for m in parts if mets[m]["el"].get("C", 0) >= POLYMER_MIN_C]
        poly_n = [m for m in parts if POLYMER_NAME.search(mets[m]["name"])]
        poly_r = bool(POLYMER_NAME.search(r["name"]))
        high = [m for m, c in r["s"].items() if abs(c) >= HIGH_COEF]
        nonint = [m for m, c in r["s"].items() if c.denominator != 1]
        h_only = set(d) == {"H"}
        non_h = sorted(set(d) - {"H"})
        rel = ""
        if h_only:
            rel = "H_igual_carga" if d["H"] == dq else ("carga_0" if dq == 0 else "otra_relacion")
        odd = [m for m in parts if odd_electron(mets[m])]
        al = [(m, sorted(alias[m])) for m in parts if m in alias]
        al_diff = [m for m, x in al if any(t[1] == "distinta" for t in x)]
        ki, kf = r["twin_keys"]
        tid = [j for j in twins_id[ki] if j != k]
        tfo = [j for j in twins_form[kf] if j != k]
        tid_b = [j for j in tid if not rxns[j]["delta"]]
        tfo_b = [j for j in tfo if not rxns[j]["delta"]]
        # Aritmética: ¿cambiar el coeficiente de un participante cerraría la reacción?
        coef = []
        if not h_only:
            for m in parts:
                el = mets[m]["el"]
                if set(el) == set(d) and m not in HYDROGEN_SPECIES:
                    e0 = next(iter(el))
                    q = d[e0] / el[e0]
                    if all(d[e] == q * el[e] for e in el):
                        coef.append(f"{m}({fmt_num(-q)})")
        # Aritmética: ¿sustituir un participante por otro metabolito del modelo cerraría la reacción?
        repl = []
        if not h_only:
            for m in parts:
                c = r["s"][m]
                t = collections.Counter(mets[m]["el"])
                for e, x in d.items():
                    t[e] -= x / c
                if any(v < 0 or v.denominator != 1 for v in t.values()):
                    continue
                t = {e: v for e, v in t.items() if v}
                if not t:
                    continue
                for y in by_comp_el.get((mets[m]["comp"], tuple(sorted(t.items()))), []):
                    if y != m:
                        repl.append(f"{m}->{y}")
        # Aritmética: ¿el vector equivale a múltiplo de un metabolito del modelo?
        mult = []
        if not h_only:
            comp = mets[parts[0]]["comp"]
            seen = set()
            for (cp, key), ids in by_comp_el.items():
                if cp != comp or {e for e, _ in key} != set(d):
                    continue
                e0 = key[0][0]
                q = d[e0] / key[0][1]
                if all(d[e] == q * n for e, n in key) and abs(q) <= 60 and key not in seen:
                    seen.add(key)
                    mult.append(f"{fmt_num(q)}x{ids[0]}")
        # Aritmética: restaurar la paridad de electrones de las especies impares (carga -1 o +1 uniforme)
        # ¿haría coincidir el desbalance de carga con el de H?
        par = []
        if h_only and rel != "H_igual_carga":
            odd_c = sum(r["s"][m] for m in odd if m != "NO[c]")
            if odd_c != 0:
                if dq - odd_c == d["H"]:
                    par.append("-1")
                if dq + odd_c == d["H"]:
                    par.append("+1")
        tdiff = []
        for j in tfo_b[:3]:
            a_only = sorted(set(parts) - set(rxns[j]["s"]) - HYDROGEN_SPECIES)
            b_only = sorted(set(rxns[j]["s"]) - set(parts) - HYDROGEN_SPECIES)
            tdiff.append(f"{j}:{','.join(a_only)}->{','.join(b_only)}")
        nflags = name_flags(r)
        one_met = []
        for j in tfo_b:
            a_only = set(parts) - set(rxns[j]["s"]) - HYDROGEN_SPECIES
            b_only = set(rxns[j]["s"]) - set(parts) - HYDROGEN_SPECIES
            if len(a_only) == 1 and len(b_only) == 1:
                one_met.append(f"{j}:{next(iter(a_only))}->{next(iter(b_only))}")
        acp = abs(d.get("C", 0)) == 11 and abs(d.get("N", 0)) == 2 and abs(d.get("O", 0)) == 7 and abs(d.get("P", 0)) == 1
        h2so3 = "H2SO3[c]" in parts and d.get("C") == -3 and d.get("H") == -7 and d.get("S") == 1
        ecs = [x.split("/", 1)[1] for x in r["ann"] if x.startswith("ec-code/")]
        pmids = [x.split("/", 1)[1] for x in r["ann"] if x.startswith("pubmed/")]
        other = [x for x in r["ann"] if not x.startswith(("ec-code/", "pubmed/"))]
        styles = collections.Counter(style(m) for m in parts if m not in HYDROGEN_SPECIES)
        tags = []
        if h_only:
            tags.append("solo_H")
            tags.append("H:" + rel)
        else:
            tags.append("otros_elementos")
            tags.append("multielemento" if len(d) >= 2 else "un_elemento_no_H")
            if "H" in d:
                tags.append("incluye_H")
        tags.append("carga_balanceada" if dq == 0 else "carga_desbalanceada")
        if gen:
            tags.append("formula_generica_RX")
        if set(d) & GENERIC:
            tags.append("desbalance_incluye_RX")
        if poly_f or poly_n or poly_r:
            tags.append("polimero_o_macromolecula")
        if high:
            tags.append("coef_alto")
        if nonint:
            tags.append("coef_no_entero")
        if odd:
            tags.append("especie_electrones_impares")
        if al_diff:
            tags.append("alias_formula_distinta")
        elif al:
            tags.append("alias_formula_igual")
        if tid_b:
            tags.append("gemela_mismos_ids_balanceada")
        elif tid:
            tags.append("gemela_mismos_ids_no_balanceada")
        if tfo_b and not tid_b:
            tags.append("gemela_formula_balanceada")
        if one_met:
            tags.append("gemela_balanceada_un_metabolito")
        if acp:
            tags.append("fragmento_ACP")
        if h2so3:
            tags.append("H2SO3_cardiolipina")
        if coef:
            tags.append("arit_coeficiente_cierra")
        if repl:
            tags.append("arit_sustitucion_cierra")
        if mult:
            tags.append("arit_multiplo_metabolito")
        if par:
            tags.append("arit_paridad_alinea_H_y_carga")
        if nflags:
            tags.append("nombre_no_congruente")
        if styles_any_kegg(parts):
            tags.append("id_KEGG_C_presente")
        if not ecs:
            tags.append("sin_EC")
        if not r["gpr"]:
            tags.append("sin_GPR")
        if acp:
            primary = "ACP_fragmento"
        elif h2so3:
            primary = "H2SO3_cardiolipina"
        elif h_only and (poly_f or poly_n or poly_r):
            primary = "solo_H_polimero"
        elif h_only:
            primary = {"H_igual_carga": "solo_H_igual_carga", "carga_0": "solo_H_carga_0",
                       "otra_relacion": "solo_H_otra_relacion"}[rel]
        elif nonint:
            primary = "otros_elementos_composicion"
        elif len(d) == 1:
            primary = "otros_elementos_uno"
        else:
            primary = "otros_elementos_multiple"
        signal = {t for t in tags if t in ("formula_generica_RX", "polimero_o_macromolecula", "coef_alto", "coef_no_entero",
                                           "especie_electrones_impares", "alias_formula_distinta", "alias_formula_igual",
                                           "gemela_mismos_ids_balanceada", "gemela_mismos_ids_no_balanceada",
                                           "gemela_formula_balanceada", "fragmento_ACP", "H2SO3_cardiolipina",
                                           "arit_coeficiente_cierra", "arit_sustitucion_cierra", "arit_multiplo_metabolito",
                                           "arit_paridad_alinea_H_y_carga", "nombre_no_congruente",
                                           "gemela_balanceada_un_metabolito")}
        return collections.OrderedDict(
            reaction_id=k, name=r["name"], equation=equation(r), lower_bound=r["lb"], upper_bound=r["ub"],
            delta_elements=fmt_vector(d), delta_H=fmt_num(d.get("H", 0)), delta_charge=fmt_num(dq),
            primary_group=primary, tags=";".join(tags), n_tags_structural=len(signal),
            vector_family_size=vec_family[fmt_vector(d)], vector_charge_family_size=full_family[f"{fmt_vector(d)}|{fmt_num(dq)}"],
            participants=" ; ".join(f"{fmt_num(r['s'][m])}|{m}|{mets[m]['name']}|{mets[m]['formula']}|{mets[m]['charge']}|{mets[m]['comp']}" for m in parts),
            n_participants=len(parts), generic_mets=";".join(gen), polymer_mets=";".join(sorted(set(poly_f + poly_n))),
            polymer_name_reaction=poly_r, high_coef_mets=";".join(high), nonint_coef_mets=";".join(nonint),
            odd_electron_mets=";".join(odd), alias_mets=" ; ".join(f"{m}:{'/'.join(f'{t[0]}_{t[1]}_{chr(44).join(t[2])}' for t in x)}" for m, x in al),
            currency_signature=signature(r), name_incongruence=";".join(nflags), parity_alignment=";".join(par), twin_difference=" ; ".join(tdiff), twin_one_metabolite=";".join(sorted(one_met)),
            twins_same_ids=";".join(tid), twins_same_ids_balanced=";".join(tid_b), twins_formula=";".join(tfo), twins_formula_balanced=";".join(tfo_b),
            arith_coefficient_closes=";".join(coef), arith_substitution_closes=";".join(repl[:15]), arith_multiple_of_model_met=";".join(mult[:15]),
            ec=";".join(ecs), gpr=r["gpr"], pubmed=";".join(pmids), other_annotations=";".join(other), notes=r["notes"],
            met_id_style=";".join(f"{a}:{b}" for a, b in sorted(styles.items())))

    rows = [analyse(k) for k in target]
    crit = [analyse(k) for k in CRITICAL]

    def write(name, data):
        with open(os.path.join(a.outdir, name), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            if data:
                w.writerow(list(data[0].keys()))
                for row in data:
                    w.writerow(list(row.values()))

    rows.sort(key=lambda x: (x["primary_group"], x["delta_elements"], x["delta_charge"], x["reaction_id"]))
    write("reaction_classification_234.tsv", rows)
    write("critical_reactions_reference_7.tsv", crit)
    nf = []
    for k in sorted(no_formula):
        r = rxns[k]
        nf.append(collections.OrderedDict(reaction_id=k, name=r["name"], equation=equation(r),
                                          metabolites_without_formula=";".join(m for m in r["s"] if not mets[m]["el"]),
                                          delta_charge_with_missing_as_0=fmt_num(r["dq"]),
                                          metabolites_without_charge=";".join(m for m in r["s"] if mets[m]["charge"] is None),
                                          ec=";".join(x.split("/", 1)[1] for x in r["ann"] if x.startswith("ec-code/")), gpr=r["gpr"]))
    write("not_evaluable_reactions_4.tsv", nf)
    only_q = [k for k in internal if k not in no_formula and not rxns[k]["delta"] and rxns[k]["dq"] != 0]
    write("charge_only_context.tsv", [collections.OrderedDict(reaction_id=k, name=rxns[k]["name"], equation=equation(rxns[k]), delta_charge=fmt_num(rxns[k]["dq"])) for k in sorted(only_q)])

    def tally(field, split=False):
        c = collections.Counter()
        for row in rows:
            for x in (row[field].split(";") if split else [row[field]]):
                c[x] += 1
        return c

    write("pattern_counts.tsv", [collections.OrderedDict(type="grupo_principal", label=k, n=v) for k, v in tally("primary_group").most_common()] +
          [collections.OrderedDict(type="etiqueta", label=k, n=v) for k, v in tally("tags", True).most_common()])
    fam = collections.defaultdict(list)
    for row in rows:
        fam[(row["delta_elements"], row["delta_charge"])].append(row["reaction_id"])
    write("imbalance_families.tsv", [collections.OrderedDict(delta_elements=a2, delta_charge=b, n=len(v), reactions=";".join(sorted(v))) for (a2, b), v in sorted(fam.items(), key=lambda x: -len(x[1]))])
    sig = collections.defaultdict(list)
    for row in rows:
        sig[row["currency_signature"]].append(row)
    write("currency_signature_families.tsv", [collections.OrderedDict(
        currency_signature=s, n=len(v),
        vectors=";".join(f"{a2}[q{b}]x{n}" for (a2, b), n in collections.Counter((x["delta_elements"], x["delta_charge"]) for x in v).most_common(6)),
        reactions=";".join(sorted(x["reaction_id"] for x in v))) for s, v in sorted(sig.items(), key=lambda x: -len(x[1]))])

    def contains(m, ks):
        return sum(1 for k in ks if m in rxns[k]["s"])

    write("metabolite_hubs.tsv", sorted([collections.OrderedDict(
        metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], id_style=style(m),
        odd_electron=odd_electron(mets[m]), n_in_234=contains(m, target), n_in_critical=contains(m, CRITICAL),
        n_in_balanced_internal=contains(m, balanced), n_in_charge_only=contains(m, only_q),
        fraction_unbalanced=round(contains(m, target + CRITICAL) / max(1, contains(m, target + CRITICAL) + contains(m, balanced)), 3))
        for m in mets if contains(m, target)], key=lambda x: -x["n_in_234"]))

    h_only_targets = [k for k in target if set(rxns[k]["delta"]) == {"H"}]
    offset = collections.defaultdict(list)
    for k in h_only_targets:
        for m, c in rxns[k]["s"].items():
            if m in HYDROGEN_SPECIES:
                continue
            q = -rxns[k]["delta"]["H"] / c
            if q.denominator == 1:
                offset[(m, q)].append(k)
    write("h_offset_candidates.tsv", sorted([collections.OrderedDict(
        metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], h_offset=fmt_num(q),
        n_reactions_closed=len(v), n_balanced_reactions_affected=contains(m, balanced),
        net=len(v) - contains(m, balanced), reactions=";".join(sorted(v)))
        for (m, q), v in offset.items() if len(v) >= 2], key=lambda x: (-x["net"], -x["n_reactions_closed"])))

    evaluable = [k for k in internal if k not in no_formula]
    def enrich(label, test):
        yes = [k for k in evaluable if test(k)]
        no = [k for k in evaluable if not test(k)]
        return collections.OrderedDict(feature=label, n_with=len(yes), unbalanced_with=sum(1 for k in yes if rxns[k]["delta"]),
                                       pct_with=round(100 * sum(1 for k in yes if rxns[k]["delta"]) / max(1, len(yes)), 1),
                                       n_without=len(no), unbalanced_without=sum(1 for k in no if rxns[k]["delta"]),
                                       pct_without=round(100 * sum(1 for k in no if rxns[k]["delta"]) / max(1, len(no)), 1))
    write("feature_enrichment.tsv", [
        enrich("metabolito_id_KEGG_C", lambda k: styles_any_kegg(rxns[k]["s"])),
        enrich("metabolito_id_cpd", lambda k: any(style(m) == "ModelSEED_cpd" for m in rxns[k]["s"])),
        enrich("especie_electrones_impares", lambda k: any(odd_electron(mets[m]) for m in rxns[k]["s"])),
        enrich("formula_generica_RX", lambda k: any(set(mets[m]["el"]) & GENERIC for m in rxns[k]["s"])),
        enrich("sin_EC", lambda k: not any(x.startswith("ec-code/") for x in rxns[k]["ann"])),
        enrich("sin_GPR", lambda k: not rxns[k]["gpr"]),
        enrich("nombre_no_congruente", lambda k: bool(name_flags(rxns[k]))),
        enrich("transporte_Rt", lambda k: k.startswith("Rt_")),
    ])
    bins = collections.defaultdict(lambda: [0, 0, 0])
    for k in evaluable:
        m = re.match(r"^(bm)(\d{5})$", k)
        lab = f"bm{int(m.group(2)) // 100 * 100:05d}" if m else re.sub(r"\d+$", "", k)
        bins[lab][0] += 1
        bins[lab][1] += 1 if rxns[k]["delta"] else 0
        bins[lab][2] += 1 if k in target else 0
    write("reaction_number_bins.tsv", [collections.OrderedDict(bin=b, evaluable=v[0], unbalanced=v[1], in_234=v[2], pct_unbalanced=round(100 * v[1] / v[0], 1)) for b, v in sorted(bins.items())])

    with open(os.path.join(a.outdir, "tabla_clasificacion_234.md"), "w", encoding="utf-8") as f:
        f.write("# Clasificación de las 234 reacciones\n\nDesbalance = productos − reactivos. Las etiquetas describen datos, no causas.\n\n")
        f.write("| Reacción | Ecuación | Desbalance elemental | Carga | Grupo principal | Etiquetas |\n|---|---|---|---:|---|---|\n")
        for row in rows:
            eq = row["equation"] if len(row["equation"]) <= 220 else row["equation"][:217] + "..."
            tg = ", ".join(t for t in row["tags"].split(";") if not t.startswith(("solo_H", "H:", "carga_", "otros_elementos")))
            f.write(f"| `{row['reaction_id']}` | {eq.replace('|', '/')} | {row['delta_elements']} | {row['delta_charge']} | {row['primary_group']} | {tg} |\n")

    multi = sum(1 for row in rows if row["n_tags_structural"] >= 2)
    none = [row["reaction_id"] for row in rows if row["n_tags_structural"] == 0 and row["vector_charge_family_size"] == 1]
    say("filas", len(rows), "con_2+_senales", multi, "sin_senal_y_familia_unica", len(none), none)
    say("solo_carga_fuera_del_universo", len(only_q))
    with open(os.path.join(a.outdir, "validation_log.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
