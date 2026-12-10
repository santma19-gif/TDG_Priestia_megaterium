#!/usr/bin/env python3
"""Contraste de las 48 reacciones de UDP-azúcares de iJA1121 con ChEBI, Rhea, KEGG y BiGG.

Solo lee el SBML y las respuestas archivadas en raw/ y raw_supplement/; no hace consultas de red.
Los recálculos son comprobaciones aritméticas: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio.
"""
import collections
import csv
import importlib.util
import json
import os
import re
import sys
from fractions import Fraction as F

BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "udp_sugars")
spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec)
sys.dont_write_bytecode = True
spec.loader.exec_module(clf)

REPRESENTATIVES = ["bm00552", "bm01589", "bm01598", "bm01554"]
HEXOSE = collections.Counter({"C": 6, "H": 10, "O": 5})
HEXNAC = collections.Counter({"C": 8, "H": 13, "N": 1, "O": 5})
Z = dict(C=6, H=1, N=7, O=8, P=15, S=16)

METABOLITES = [  # metabolito SBML, ChEBI iónico, ChEBI neutro, KEGG, BiGG
    ("UDP[c]", "58223", "17659", "C00015", "udp"),
    ("UDPG[c]", "58885", "18066", "C00029", "udpg"),
    ("UDPNAG[c]", "57705", "16264", "C00043", "uacgam"),
    ("UDPNAGA[c]", "67138", None, "C00203", "udpacgal"),
    ("UMP[c]", "57865", "16695", "C00105", "ump"),
    ("C05897[c]", "61387", None, "C05897", None),
    ("UAAGMDA[c]", "61388", None, "C05898", None),
    ("UTP[c]", "46398", "15713", "C00075", None),
]
RHEA_CHECK = {  # reacción Rhea: [(ChEBI, coeficiente con productos positivos)]
    "RHEA:17285": ("rhea__ec_2.4.1.336.tsv", [("17815", -1), ("58885", -1), ("75799", 1), ("58223", 1), ("15378", 1)]),
    "RHEA:39031": ("rhea__ec_2.4.1.315.tsv", [("75799", -1), ("58885", -1), ("76264", 1), ("58223", 1), ("15378", 1)]),
    "RHEA:39027": ("rhea__ec_2.4.1.315.tsv", [("76264", -1), ("58885", -1), ("76265", 1), ("58223", 1), ("15378", 1)]),
    "RHEA:31227": ("rhea__ec_2.4.1.227.tsv", [("61387", -1), ("57705", -1), ("61388", 1), ("58223", 1), ("15378", 1)]),
}


def chebi(i):
    d = json.load(open(os.path.join(HERE, "raw", f"chebi__{i}.json"), encoding="utf-8"))
    ch = d.get("chemical_data") or {}
    return dict(id=i, name=d.get("ascii_name") or d.get("name"), formula=ch.get("formula"), charge=ch.get("charge"),
                smiles=(d.get("default_structure") or {}).get("smiles"))


def electrons(el, q):
    if not el or not set(el) <= set(Z):
        return None
    return int(sum(Z[e] * n for e, n in el.items()) - (q or 0))


def kegg_formula(c):
    t = open(os.path.join(HERE, "raw", f"kegg_compound__{c}.txt"), encoding="utf-8").read()
    return re.search(r"FORMULA\s+(\S+)", t).group(1)


def bigg_met(m):
    try:
        d = json.load(open(os.path.join(HERE, "raw", f"bigg_iYO844_met__{m}.json"), encoding="utf-8"))
        return d.get("formula"), d.get("charge")
    except json.JSONDecodeError:  # no existe en iYO844: se usa la entrada universal, que lista todas las cargas
        d = json.load(open(os.path.join(HERE, "raw", f"bigg_universal_met__{m}.json"), encoding="utf-8"))
        return ";".join(d.get("formulae") or []) + " (universal)", ";".join(str(x) for x in d.get("charges") or [])


def write(name, data):
    with open(os.path.join(HERE, "tables", name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(data[0].keys()))
        for r in data:
            w.writerow(list(r.values()))


def main():
    os.makedirs(os.path.join(HERE, "tables"), exist_ok=True)
    mets, rxns = clf.load_model(clf.SBML)
    boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
    internal = [k for k in rxns if k not in boundary and k != "biomass"]
    for k in internal:
        if all(mets[m]["el"] for m in rxns[k]["s"]):
            rxns[k]["delta"] = clf.delta(rxns[k], mets)
            rxns[k]["dq"] = clf.delta_q(rxns[k], mets)
        else:
            rxns[k]["delta"] = None
            rxns[k]["dq"] = clf.delta_q(rxns[k], mets)
    classified = list(csv.DictReader(open(os.path.join(BASE, "tables", "reaction_classification_234.tsv"), encoding="utf-8"), delimiter="\t"))
    group = sorted(r["reaction_id"] for r in classified if r["currency_signature"] in ("+UDPG[c]|-UDP[c]", "+UDPNAG[c]|-UDP[c]"))
    if len(group) != 48:
        sys.exit(f"Se esperaban 48 reacciones y hay {len(group)}.")

    contrast = []
    charge_override = {}
    formula_override = {}
    for m, ion, neu, kg, bg in METABOLITES:
        ch = chebi(ion)
        chn = chebi(neu) if neu else None
        bf, bq = bigg_met(bg) if bg else (None, None)
        el = mets[m]["el"]
        ce = clf.elements(ch["formula"])
        contrast.append(collections.OrderedDict(
            metabolite=m, sbml_name=mets[m]["name"], sbml_formula=mets[m]["formula"], sbml_charge=mets[m]["charge"],
            sbml_electrons=electrons(el, mets[m]["charge"]), sbml_parity_even=(electrons(el, mets[m]["charge"]) or 0) % 2 == 0,
            sbml_annotation=";".join(mets[m]["ann"]), chebi_ionic=f"CHEBI:{ion}", chebi_name=ch["name"], chebi_formula=ch["formula"], chebi_charge=ch["charge"],
            chebi_electrons=electrons(ce, ch["charge"]), chebi_smiles=ch["smiles"],
            formula_match_chebi=mets[m]["formula"] == ch["formula"], charge_match_chebi=mets[m]["charge"] == ch["charge"],
            chebi_neutral=f"CHEBI:{neu}" if neu else "", chebi_neutral_formula=chn["formula"] if chn else "",
            kegg=kg, kegg_formula=kegg_formula(kg), formula_match_kegg=mets[m]["formula"] == kegg_formula(kg),
            bigg_iYO844=bg or "", bigg_formula=bf or "", bigg_charge="" if bq is None else bq))
        if mets[m]["charge"] != ch["charge"]:
            charge_override[m] = ch["charge"]
        if mets[m]["formula"] != ch["formula"]:
            formula_override[m] = ch["formula"]
    write("metabolite_contrast.tsv", contrast)

    ext = []
    for rid, (src, stoich) in RHEA_CHECK.items():
        line = next(x for x in open(os.path.join(HERE, "raw", src), encoding="utf-8") if x.startswith(rid + "\t"))
        v, q = collections.Counter(), 0
        for c, n in stoich:
            info = chebi(c)
            for e, a in clf.elements(info["formula"]).items():
                v[e] += n * a
            q += n * (info["charge"] or 0)
        ext.append(collections.OrderedDict(reaction=rid, equation=line.split("\t")[1], chebi=line.split("\t")[2], elemental_delta=clf.fmt_vector({e: x for e, x in v.items() if x}), charge_delta=q, ec=line.split("\t")[3], source_file=src))
    poly_a, poly_b = chebi("132224")["formula"], chebi("132356")["formula"]
    unit_a = re.match(r"\((.+?)\)n", poly_a).group(1)
    unit_b = re.match(r"\((.+?)\)n", poly_b).group(1)
    ext.append(collections.OrderedDict(reaction="RHEA:15845", equation="n UDP-alpha-D-glucose + poliglicerol fosfato = glucosil-poliglicerol fosfato + n UDP + n H(+)", chebi="CHEBI:132224;CHEBI:58885;CHEBI:132356;CHEBI:58223;CHEBI:15378",
                                       elemental_delta="unidad " + clf.fmt_vector({e: clf.elements(unit_b)[e] - clf.elements(unit_a)[e] for e in set(clf.elements(unit_a)) | set(clf.elements(unit_b)) if clf.elements(unit_b)[e] != clf.elements(unit_a)[e]}),
                                       charge_delta="", ec="EC:2.4.1.52", source_file="rhea__ec_2.4.1.52.tsv"))
    write("external_reaction_balance.tsv", ext)

    def alt_balance(r, charges=None, formulas=None):
        charges = charges or {}
        formulas = formulas or {}
        v, q = collections.Counter(), 0
        for m, c in r["s"].items():
            el = clf.elements(formulas[m]) if m in formulas else mets[m]["el"]
            for e, a in el.items():
                v[e] += c * a
            q += c * (charges.get(m, mets[m]["charge"]) or 0)
        return {e: x for e, x in v.items() if x}, q

    donors = {"UDPG[c]", "UDPNAG[c]", "UDPNAGA[c]"}
    out = []
    for k in group:
        r = rxns[k]
        d = r["delta"]
        don = {m: -c for m, c in r["s"].items() if m in donors and c < 0}
        n = max(don.values())
        accs = [m for m, c in r["s"].items() if c < 0 and m not in donors and m != "H2O[c]"]
        prods = [m for m, c in r["s"].items() if c > 0 and m not in ("UDP[c]", "UMP[c]")]
        name = r["name"]
        if set(don) == {"UDPG[c]", "UDPNAGA[c]"}:
            sub, h_u = "teicoico_menor_n30", 2
        elif "C05897[c]" in accs:
            sub, h_u = "MurG_lipido_II", 1
        elif "UDPNAG[c]" in don:
            sub, h_u = "LTA_GlcNAc_n24", 1
        elif "cpd15661[c]" in accs:
            sub, h_u = "poliglicerolP_Glc_n45", 1
        elif n == 24:
            sub, h_u = "LTA_Glc_n24", 1
        elif "monoglucosyl" in name:
            sub, h_u = "glucolipido_mono", 1
        elif "diglucosyl" in name:
            sub, h_u = "glucolipido_di", 1
        else:
            sub, h_u = "glucolipido_tri", 1
        residue, residue_ok = "", ""
        if len(accs) == 1 and len(prods) == 1:
            diff = collections.Counter(mets[prods[0]]["el"])
            diff.subtract(mets[accs[0]]["el"])
            res = {e: x / n for e, x in diff.items() if x}
            expected = HEXNAC if "UDPNAG[c]" in don else HEXOSE
            residue = clf.fmt_vector(res).replace("+", "")
            residue_ok = res == dict(expected)
        elif sub == "teicoico_menor_n30":
            p = collections.Counter(mets[prods[0]]["el"])
            p.subtract(collections.Counter({"H": 2, "O": 1}))
            res = {e: x / n for e, x in p.items() if x}
            residue = "unidad_polimero " + clf.fmt_vector(res).replace("+", "")
            residue_ok = res == {"C": 14, "H": 23, "N": 1, "O": 13, "P": 1}
        residue_after = residue_ok
        if len(accs) == 1 and len(prods) == 1:
            subs = {m: clf.elements(f) for m, f in formula_override.items() if m in (accs[0], prods[0])}
            diff = collections.Counter(subs.get(prods[0], mets[prods[0]]["el"]))
            diff.subtract(subs.get(accs[0], mets[accs[0]]["el"]))
            residue_after = {e: x / n for e, x in diff.items() if x} == dict(HEXNAC if "UDPNAG[c]" in don else HEXOSE)
        expected_dh = -n * h_u
        extra_h = F(d["H"]) - expected_dh
        q_after = alt_balance(r, charges={m: q for m, q in charge_override.items() if m in ("UDP[c]", "UMP[c]")})[1]
        formulas = {m: f for m, f in formula_override.items() if m in r["s"]}
        d_after, q_after_all = alt_balance(r, charges=charge_override, formulas=formulas)
        closes = set(d_after) == {"H"} and d_after["H"] == -n * h_u and q_after_all == d_after["H"]
        status = {"glucolipido_mono": "E1_equivalente_Rhea", "glucolipido_di": "E1_equivalente_Rhea", "glucolipido_tri": "E1_equivalente_Rhea",
                  "poliglicerolP_Glc_n45": "E1_equivalente_Rhea", "MurG_lipido_II": "E1_equivalente_Rhea_con_formula_adicional",
                  "teicoico_menor_n30": "E2_equivalente_BiGG", "LTA_Glc_n24": "E3_sin_reaccion_externa_exacta", "LTA_GlcNAc_n24": "E3_sin_reaccion_externa_exacta"}[sub]
        ext_ref = {"glucolipido_mono": "RHEA:17285", "glucolipido_di": "RHEA:39031", "glucolipido_tri": "RHEA:39027", "poliglicerolP_Glc_n45": "RHEA:15845",
                   "MurG_lipido_II": "RHEA:31227", "teicoico_menor_n30": "BiGG:TECA4S", "LTA_Glc_n24": "", "LTA_GlcNAc_n24": ""}[sub]
        if not (residue_after is True and closes and (extra_h == 0 or sub == "MurG_lipido_II")):
            status = "PENDIENTE_criterio_no_cumplido"
        out.append(collections.OrderedDict(
            reaction_id=k, representative=k in REPRESENTATIVES, subgroup=sub, name=name, equation=clf.equation(r), units_transferred=int(n),
            delta_elements=clf.fmt_vector(d), delta_charge=clf.fmt_num(r["dq"]), delta_H=clf.fmt_num(d["H"]), expected_delta_H=expected_dh, h_per_unit=h_u,
            extra_H_beyond_units=clf.fmt_num(extra_h, True), residue_per_unit=residue, residue_expected=residue_ok, residue_expected_with_chebi_formulas=residue_after,
            delta_charge_with_chebi_charges=clf.fmt_num(q_after), delta_elements_with_chebi_formulas=clf.fmt_vector(d_after), delta_charge_with_all_chebi=clf.fmt_num(q_after_all),
            closes_with_n_protons_after_chebi=closes, formula_substitutions=";".join(f"{m}={f}" for m, f in formulas.items()),
            external_equivalent=ext_ref, status=status, ec=";".join(x.split("/", 1)[1] for x in r["ann"] if x.startswith("ec-code/")), gpr=r["gpr"]))
    write("reaction_generalization_48.tsv", out)

    ctrl = []
    keys = {"UDP[c]", "UDPG[c]", "UDPNAG[c]"}
    for k in internal:
        if k in group or not keys & set(rxns[k]["s"]) or rxns[k]["delta"] is None:
            continue
        r = rxns[k]
        d = r["delta"]
        ctrl.append(collections.OrderedDict(
            reaction_id=k, name=r["name"], equation=clf.equation(r), delta_elements=clf.fmt_vector(d), delta_charge=clf.fmt_num(r["dq"]),
            contains_UDP="UDP[c]" in r["s"],
            delta_charge_UDP_minus3=clf.fmt_num(alt_balance(r, charges={"UDP[c]": -3})[1]),
            delta_charge_UDP_minus3_UMP_minus2=clf.fmt_num(alt_balance(r, charges={"UDP[c]": -3, "UMP[c]": -2})[1]),
            delta_elements_if_UDP_H12=clf.fmt_vector(alt_balance(r, formulas={"UDP[c]": "C9H12N2O12P2"})[0])))
    write("udp_control_reactions.tsv", ctrl)

    def count(field):
        return collections.Counter(x[field] for x in out)

    lines = ["reacciones_grupo %d" % len(out), "subgrupos %s" % dict(count("subgroup")), "estado %s" % dict(count("status")),
             "residuo_correcto_con_SBML %d" % sum(1 for x in out if x["residue_expected"] is True),
             "residuo_correcto_con_formulas_ChEBI %d" % sum(1 for x in out if x["residue_expected_with_chebi_formulas"] is True),
             "cierran_tras_chebi_y_n_protones %d" % sum(1 for x in out if x["closes_with_n_protons_after_chebi"]),
             "exceso_H %s" % dict(count("extra_H_beyond_units")),
             "controles_total %d" % len(ctrl), "controles_con_UDP %d" % sum(1 for x in ctrl if x["contains_UDP"]),
             "controles_balanceados_con_UDP_rotos_si_H12 %d" % sum(1 for x in ctrl if x["contains_UDP"] and x["delta_elements"] == "0" and x["delta_elements_if_UDP_H12"] != "0"),
             "controles_balanceados_con_UDP %d" % sum(1 for x in ctrl if x["contains_UDP"] and x["delta_elements"] == "0")]
    open(os.path.join(HERE, "tables", "analysis_log.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
