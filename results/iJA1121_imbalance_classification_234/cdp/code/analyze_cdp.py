#!/usr/bin/env python3
"""Análisis de las 19 reacciones del bloque CDP de iJA1121.

Usa el SBML, la clasificación existente y las respuestas archivadas. No consulta la red.
Los recálculos son aritméticos: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio con: python3 -I -B <este_archivo> [--outdir <carpeta>]
La carpeta de salida debe estar vacía o no existir: el script no sobrescribe resultados.
"""
import argparse, collections, csv, glob, importlib.util, json, os, re, sys
from fractions import Fraction as F
BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "cdp")
ap = argparse.ArgumentParser(); ap.add_argument("--outdir", default=os.path.join(HERE, "tables_final")); ARGS = ap.parse_args()
OUT = ARGS.outdir
if os.path.isdir(OUT) and os.listdir(OUT): sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec); spec.loader.exec_module(clf)
E = clf.elements
GROP = E("C3H6O5P")
PS_CORE, CDPDAG_CORE, PGP_CORE = E("C8H11NO10P"), E("C14H17N3O15P2"), E("C8H11O13P2")
Z = dict(C=6, H=1, N=7, O=8, P=15, S=16)
SIGS = ("+CDPGL[c]|-CMP[c]", "+CMP[c]|-SER[c]")

def chebi(i):
    p = os.path.join(HERE, "raw", f"chebi__{i}.json")
    if not os.path.exists(p): p = os.path.join(HERE, "raw_supplement3", f"chebi__{i}.json")
    d = json.load(open(p, encoding="utf-8")); c = d.get("chemical_data") or {}
    return dict(formula=c.get("formula"), charge=c.get("charge"), name=d.get("ascii_name") or d.get("name"), smiles=(d.get("default_structure") or {}).get("smiles"))
def kegg(c):
    return re.search(r"FORMULA\s+(\S+)", open(os.path.join(HERE, "raw", f"kegg_compound__{c}.txt"), encoding="utf-8").read()).group(1)
def bigg(m):
    for src in (("raw", f"bigg_iYO844_met__{m}.json"), ("raw_supplement", f"bigg_universal_met__{m}.json")):
        p = os.path.join(HERE, *src)
        if os.path.exists(p):
            try:
                d = json.load(open(p, encoding="utf-8"))
                return (d.get("formula") or ";".join(d.get("formulae") or []), d["charge"] if d.get("charge") is not None else ";".join(str(x) for x in d.get("charges") or []))
            except json.JSONDecodeError:
                pass
    return "", ""
def electrons(el, q):
    return int(sum(Z[e] * n for e, n in el.items()) - (q or 0)) if el and set(el) <= set(Z) else None
def fmt(v):
    return "".join(f"{e}{'' if v[e] == 1 else int(v[e])}" for e in sorted(v) if v[e])
def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(list(rows[0].keys()))
        for r in rows: w.writerow(list(r.values()))

mets, rxns = clf.load_model(clf.SBML)
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass"]
for k in internal:
    r = rxns[k]; ok = all(mets[m]["el"] for m in r["s"])
    r["delta"] = clf.delta(r, mets) if ok else None; r["dq"] = clf.delta_q(r, mets)
classified = list(csv.DictReader(open(os.path.join(BASE, "tables", "reaction_classification_234.tsv"), encoding="utf-8"), delimiter="\t"))
info = {r["reaction_id"]: r for r in classified}
group = sorted(r["reaction_id"] for r in classified if r["currency_signature"] in SIGS)
if len(group) != 19: sys.exit(f"Se esperaban 19 y hay {len(group)}")

def alt(r, charges=None, formulas=None):
    charges, formulas = charges or {}, formulas or {}
    v, q = collections.Counter(), F(0)
    for m, c in r["s"].items():
        for e, a in (E(formulas[m]) if m in formulas else mets[m]["el"]).items(): v[e] += c * a
        q += c * (charges.get(m, mets[m]["charge"]) or 0)
    return {e: x for e, x in v.items() if x}, q

METS = [("CMP[c]", "60377", "C00055", "cmp"), ("CDPGL[c]", "58311", "C00513", "cdpglyc"), ("SER[c]", "33384", "C00065", "ser__L"), ("C04881[c]", "132210", "C04881", "unagama"),
        ("CTP[c]", "37563", "C00063", "ctp"), ("CDP[c]", "58069", "C00112", "cdp"), ("GL3P[c]", "57597", "C00093", "glyc3p"), ("PPI[c]", "33019", "C00013", "ppi")]
contrast, CHG, FRM = [], {}, {}
for m, ci, kg, bg in METS:
    c = chebi(ci); s = mets[m]; bf, bq = bigg(bg)
    contrast.append(collections.OrderedDict(metabolite=m, sbml_name=s["name"], sbml_formula=s["formula"], sbml_charge=s["charge"], sbml_electrons=electrons(s["el"], s["charge"]),
        chebi=f"CHEBI:{ci}", chebi_name=c["name"], chebi_formula=c["formula"], chebi_charge=c["charge"], chebi_electrons=electrons(E(c["formula"]), c["charge"]), chebi_smiles=c["smiles"],
        formula_match_chebi=s["formula"] == c["formula"], charge_match_chebi=s["charge"] == c["charge"], kegg=kg, kegg_formula=kegg(kg), formula_equals_kegg=s["formula"] == kegg(kg),
        bigg=bg, bigg_formula=bf, bigg_charge=bq, block_participant=m in ("CMP[c]", "CDPGL[c]", "SER[c]", "C04881[c]")))
    if s["charge"] != c["charge"]: CHG[m] = c["charge"]
    if s["formula"] != c["formula"]: FRM[m] = c["formula"]
write("metabolite_contrast.tsv", contrast)

def bigg2(m):
    d = json.load(open(os.path.join(HERE, "raw_supplement2", f"bigg_universal_met__{m}.json"), encoding="utf-8"))
    return (m, ";".join(d.get("formulae") or []), ";".join(str(x) for x in d.get("charges") or []))
BIGG_PS = {"cpd15553[c]": bigg2("ps140"), "cpd15555[c]": bigg2("ps160"), "cpd15557[c]": bigg2("ps180")}
lip = []
PS_FIX = {}
for k in group:
    r = rxns[k]
    if "SER[c]" not in r["s"]: continue
    dag = next(m for m, c in r["s"].items() if c < 0 and m != "SER[c]"); ps = next(m for m, c in r["s"].items() if c > 0 and m not in ("H[c]", "CMP[c]"))
    R2 = collections.Counter(mets[dag]["el"]); R2.subtract(CDPDAG_CORE); R2 = +R2
    exp = collections.Counter(PS_CORE); exp.update(R2)
    PS_FIX[ps] = fmt(exp)
    lip.append(collections.OrderedDict(reaction_id=k, cdp_dag=dag, cdp_dag_name=mets[dag]["name"], cdp_dag_sbml=mets[dag]["formula"], cdp_dag_charge=mets[dag]["charge"], R2_inferred_from_CHEBI_58332=fmt(R2), R_is_saturated_alkyl=R2["H"] == 2 * R2["C"] + 2,
        cdp_dag_charge_match=mets[dag]["charge"] == chebi("58332")["charge"], phosphatidylserine=ps, ps_name=mets[ps]["name"], ps_sbml=mets[ps]["formula"], ps_charge_sbml=mets[ps]["charge"], ps_expected_from_CHEBI_57262=fmt(exp), ps_expected_charge=chebi("57262")["charge"],
        delta_H_sbml_minus_expected=int(mets[ps]["el"]["H"] - exp["H"]), formula_other_elements_match=all(mets[ps]["el"][e] == exp[e] for e in set(exp) | set(mets[ps]["el"]) if e != "H"),
        bigg_ps=BIGG_PS.get(ps, ("", "", ""))[0], bigg_ps_formula=BIGG_PS.get(ps, ("", "", ""))[1], bigg_ps_charge=BIGG_PS.get(ps, ("", "", ""))[2]))
write("lipid_class_contrast.tsv", lip)

out = []
for k in group:
    r = rxns[k]; d, dq = r["delta"], r["dq"]; row = info[k]
    sub = ""; rep = k in ("bm00534", "bm00623", "bm01580", "bm01563")
    units = 1; res = ""; res_ok = ""; acc_formula_issue = ""; ext = ""; fnote = ""
    if "SER[c]" in r["s"]:
        sub = "PS_ramificada" if k in ("bm00534", "bm00535", "bm00536", "bm00537", "bm00538", "bm00539") else "PS_lineal"
        ps = next(m for m, c in r["s"].items() if c > 0 and m not in ("H[c]", "CMP[c]"))
        forms = {ps: PS_FIX[ps]}; chg = {"CMP[c]": CHG["CMP[c]"], ps: chebi("57262")["charge"]}
        d2, q2 = alt(r, chg, forms)
        # alternativa aritmética: mantener la especie SBML y añadir 1 H+ como producto
        a2_d, a2_q = alt(r, {"CMP[c]": CHG["CMP[c]"]}); a2_d = dict(a2_d); a2_d["H"] = a2_d.get("H", 0) + 1; a2_q += 1
        closes = not d2 and q2 == 0; alt_closes = not {e: v for e, v in a2_d.items() if v} and a2_q == 0
        ext = "RHEA:16913;BiGG:PSSA140/PSSA160/PSSA180" if sub == "PS_lineal" else "RHEA:16913 (clase)"
        state = ("Respaldado" if sub == "PS_lineal" else "Probable") if closes else "No resuelto"
        fnote = "No se determina qué pieza difiere: las descarboxilasas del modelo cierran con la misma especie y 2 H+, mientras RHEA:20828 usa 1 H+ con PS(1-)"
        detail = "Especie exacta en BiGG (PSSA) y clase en Rhea/ChEBI" if sub == "PS_lineal" else "Solo a nivel de clase en Rhea/ChEBI; sin entrada específica para acilos ramificados"
        h_needed = 1
    else:
        n = -r["s"]["CDPGL[c]"]; units = int(n)
        acc = next(m for m, c in r["s"].items() if c < 0 and m != "CDPGL[c]"); prod = next(m for m, c in r["s"].items() if c > 0 and m != "CMP[c]")
        forms = {m: f for m, f in FRM.items() if m in r["s"]}
        chg = {"CMP[c]": CHG["CMP[c]"]}
        pe = collections.Counter(mets[prod]["el"]); ae = collections.Counter(E(forms[acc]) if acc in forms else mets[acc]["el"]); pe.subtract(ae)
        unit = {e: x / n for e, x in pe.items() if x}
        res = fmt({e: unit[e] for e in unit}) if all(x.denominator == 1 for x in unit.values()) else str({e: float(x) for e, x in unit.items()})
        res_ok = unit == dict(GROP)
        d2, q2 = alt(r, chg, forms)
        closes = set(d2) == {"H"} and d2["H"] == -n and q2 == -n and res_ok; alt_closes = ""
        sub = "WTA_TagB_TagF" if acc == "C04881[c]" else "LTA_CDPglicerol"
        ext = "RHEA:33815;RHEA:13565" if sub == "WTA_TagB_TagF" else "BiGG:LIPO4S24_BS (iYO844); química unitaria RHEA:13565"
        state = ("Respaldado" if sub == "WTA_TagB_TagF" else "Probable") if closes else "No resuelto"
        fnote = "Hipótesis pendiente: KEGG EC 2.7.8.20 y la bibliografía sobre LtaS indican fosfatidilglicerol como donante, no CDP-glicerol" if sub == "LTA_CDPglicerol" else "Reacción agrupada: TagB (n=1) + TagF (n=44); C04881 con fórmula neutra de KEGG y carga -2"
        detail = "BiGG LIPO4S24_BS (iYO844) y química unitaria de Rhea; sin reacción curada para este donante y aceptor" if sub == "LTA_CDPglicerol" else "Rhea y ChEBI con especie exacta del aceptor y del polímero (n=44)"
        h_needed = units
    func = {"PS_ramificada": "No evaluada", "PS_lineal": "No evaluada", "LTA_CDPglicerol": "Hipótesis pendiente; función no validada", "WTA_TagB_TagF": "Coherente con Rhea; no validada en DSM 319"}[sub]
    out.append(collections.OrderedDict(reaction_id=k, representative=rep, subgroup=sub, name=r["name"], equation=clf.equation(r), direction="reversible" if r["lb"] < 0 < r["ub"] else "irreversible", cdp_metabolite="CDPGL[c]" if "CDPGL[c]" in r["s"] else next(m for m, c in r["s"].items() if c < 0 and m != "SER[c]"),
        delta_elements=clf.fmt_vector(d), delta_charge=clf.fmt_num(dq), units_transferred=units, residue_per_unit=res, residue_is_glycerophosphate=res_ok,
        formula_substitutions=";".join(f"{m}={f}" for m, f in forms.items()), charge_substitutions=";".join(f"{m}={v}" for m, v in chg.items()),
        delta_after_chebi=clf.fmt_vector(d2) if d2 else "0", delta_charge_after_chebi=clf.fmt_num(q2), protons_needed_after_chebi=int(-d2["H"]) if d2 else 0, closes_after_substitution=closes, arithmetic_alternative_keep_sbml_ps_add_1H=alt_closes,
        evidence_state=state, evidence_detail=detail, external_reference=ext, functional_status=func, reservation=fnote, ec=row["ec"], gpr=row["gpr"]))
write("reaction_table_19.tsv", out)

ctrl = []
ps_ids = set(PS_FIX)
cmp_like = {"CMP[c]", "CDPGL[c]"}
dag_ids = {m for k in group for m in rxns[k]["s"] if "CDP-1,2" in mets[m]["name"]}
for k in internal:
    r = rxns[k]
    if k in group or r["delta"] is None or not (cmp_like | ps_ids | dag_ids) & set(r["s"]): continue
    forms = {m: PS_FIX[m] for m in r["s"] if m in ps_ids}
    chg1 = {"CMP[c]": -2}; chg2 = dict(chg1); chg2.update({m: -1 for m in r["s"] if m in ps_ids})
    d1, q1 = alt(r, chg1)
    d2, q2 = alt(r, chg2, forms)
    ctrl.append(collections.OrderedDict(reaction_id=k, name=r["name"], equation=clf.equation(r), delta_elements=clf.fmt_vector(r["delta"]), delta_charge=clf.fmt_num(r["dq"]), contains_CMP="CMP[c]" in r["s"], contains_PS=bool(ps_ids & set(r["s"])), contains_CDPDAG=bool(dag_ids & set(r["s"])),
        delta_charge_CMP_minus2=clf.fmt_num(q1), delta_elements_with_PS_chebi=clf.fmt_vector(d2) if d2 else "0", delta_charge_with_PS_and_CMP_chebi=clf.fmt_num(q2)))
write("control_reactions.tsv", ctrl)

pgp = []
for k in internal:
    r = rxns[k]
    if k in group or "GL3P[c]" not in r["s"] or "CMP[c]" not in r["s"] or not dag_ids & set(r["s"]): continue
    dag = next(m for m in r["s"] if m in dag_ids); p = next(m for m, c in r["s"].items() if c > 0 and m != "CMP[c]")
    R2 = collections.Counter(mets[dag]["el"]); R2.subtract(CDPDAG_CORE); R2 = +R2
    exp = collections.Counter(PGP_CORE); exp.update(R2)
    pgp.append(collections.OrderedDict(reaction_id=k, name=r["name"], equation=clf.equation(r), delta_elements=clf.fmt_vector(r["delta"]), delta_charge=clf.fmt_num(r["dq"]), pgp=p, pgp_sbml=mets[p]["formula"], pgp_charge_sbml=mets[p]["charge"], pgp_expected_from_CHEBI_60110=fmt(exp), pgp_expected_charge=chebi("60110")["charge"], delta_H_sbml_minus_expected=int(mets[p]["el"]["H"] - exp["H"])))
write("pg_synthase_control.tsv", pgp)

# Comprobación de que el polímero WTA coincide con la plantilla de ChEBI
poly = mets["cpd15661[c]"]; base = E("C74H122N2O22P3"); n = (poly["el"]["C"] - base["C"]) / GROP["C"]
exp = collections.Counter(base)
for e, a in GROP.items(): exp[e] += n * a
poly_ok = dict(+exp) == dict(+collections.Counter(poly["el"]))
rhea_units = {"RHEA:13565_unidad": (E("C12H19N3O13P2"), -2, [(E("C9H12N3O8P"), -2), (GROP, -1), (E("H"), 1)])}
rb = []
for rid, (src, stoich) in {"RHEA:20828": ("../raw_supplement3/rhea__ec_4.1.1.65.tsv", [("57262", -1), ("15378", -1), ("64612", 1), ("16526", 1)]), "RHEA:16913": ("rhea__ec_2.7.8.8.tsv", [("58332", -1), ("33384", -1), ("57262", 1), ("60377", 1), ("15378", 1)]), "RHEA:33815": ("rhea__ec_2.7.8.44.tsv", [("132210", -1), ("58311", -1), ("132211", 1), ("60377", 1), ("15378", 1)]), "RHEA:12593": ("rhea__ec_2.7.8.5.tsv", [("58332", -1), ("57597", -1), ("60110", 1), ("60377", 1), ("15378", 1)]), "RHEA:13361": ("rhea__ec_2.7.7.39.tsv", [("57597", -1), ("37563", -1), ("15378", -1), ("58311", 1), ("33019", 1)])}.items():
    line = next(x for x in open(os.path.join(HERE, "raw", src), encoding="utf-8") if x.startswith(rid + "\t"))
    v, q = collections.Counter(), 0
    for c, m in stoich:
        i = chebi(c)
        for e, a in E(i["formula"]).items(): v[e] += m * a
        q += m * (i["charge"] or 0)
    rb.append(collections.OrderedDict(reaction=rid, equation=line.split("\t")[1], chebi=line.split("\t")[2], elemental_delta=clf.fmt_vector({e: x for e, x in v.items() if x}) , charge_delta=q))
cdg, cmpg = chebi("58311"), chebi("60377"); unit = E(re.match(r"\((.+?)\)n", chebi("132224")["formula"]).group(1))
u = collections.Counter(E(cdg["formula"])); [u.subtract(x) for x in (E(cmpg["formula"]), unit, E("H"))]
rb.append(collections.OrderedDict(reaction="RHEA:13565 (unidad)", equation="CDP-glycerol = CMP + residuo GroP (CHEBI:132224) + H(+)", chebi="CHEBI:58311;CHEBI:60377;CHEBI:132224;CHEBI:15378", elemental_delta=clf.fmt_vector({e: -x for e, x in u.items() if x}), charge_delta=(cmpg["charge"] - 1 + 1) - cdg["charge"]))
write("external_reaction_balance.tsv", rb)

exc = []
for k, why in (("bm01563", "Dentro de las 19: 2 H adicionales por la fórmula de C04881[c]"), ("bm01551", "Fuera de las 19 (firma distinta): CTP + GL3P = PPI + CDP-glicerol")):
    r = rxns[k]
    forms = {m: f for m, f in FRM.items() if m in r["s"]}; chg = {m: q for m, q in CHG.items() if m in r["s"]}
    d2, q2 = alt(r, chg, forms)
    exc.append(collections.OrderedDict(reaction_id=k, in_block=k in group, reason=why, equation=clf.equation(r), delta_elements=clf.fmt_vector(r["delta"]), delta_charge=clf.fmt_num(r["dq"]), formula_substitutions=";".join(f"{m}={f}" for m, f in forms.items()), charge_substitutions=";".join(f"{m}={v}" for m, v in chg.items()), delta_after_chebi=clf.fmt_vector(d2) if d2 else "0", delta_charge_after_chebi=clf.fmt_num(q2), external_reference="RHEA:33815;RHEA:13565" if k == "bm01563" else "RHEA:13361 (H+ como sustrato)", closes_with_protons=set(d2) == {"H"} and d2["H"] == q2))
write("exceptions.tsv", exc)

cmpc = []
for k in internal:
    r = rxns[k]
    if "CMP[c]" not in r["s"] or r["delta"] is None: continue
    q0 = r["dq"]; q1 = alt(r, {"CMP[c]": -2})[1]
    cmpc.append(collections.OrderedDict(reaction_id=k, in_block=k in group, delta_elements=clf.fmt_vector(r["delta"]), delta_charge_sbml=clf.fmt_num(q0), delta_charge_CMP_minus2=clf.fmt_num(q1), effect="sin_cambio" if abs(q0) == abs(q1) else ("mejora" if abs(q1) < abs(q0) else "empeora")))
write("cmp_charge_effect.tsv", cmpc)
write("literature_references.tsv", [
    collections.OrderedDict(pmid="21255105", doi="10.1111/j.1365-2958.2010.07472.x", reference="Wörmann ME et al. Mol Microbiol 79(3):566-83", evidence="Resumen en PubMed: LtaS de B. subtilis y ortólogos usan fosfatidilglicerol como sustrato", used_for="Reserva funcional de las reacciones LTA", access="Resumen"),
    collections.OrderedDict(pmid="23401520", doi="10.1073/pnas.1217337110", reference="Richter SG et al. PNAS 110(9):3531-6", evidence="Resumen en PubMed: LtaS polimeriza poliglicerol fosfato desde fosfatidilglicerol en S. aureus", used_for="Reserva funcional de las reacciones LTA", access="Resumen")])
reg = []
USE = {"chebi": "Fórmula y carga", "rhea": "Ecuación de referencia", "kegg_compound": "Fórmula KEGG", "kegg_ec_link": "Reacciones por EC", "kegg_reaction": "Ecuación KEGG", "bigg_iYO844_met": "Fórmula y carga en iYO844", "bigg_universal_met": "Fórmula y carga en BiGG", "bigg_universal_rxn": "Ecuación en BiGG", "bigg_search": "Búsqueda de reacciones", "metacyc": "Intento de consulta"}
for folder in ("raw", "raw_supplement", "raw_supplement2", "raw_supplement3"):
    for x in csv.DictReader(open(os.path.join(HERE, folder, "manifest.tsv"), encoding="utf-8"), delimiter="\t"):
        note = ""
        if x["source"] == "chebi" and x["identifier"] == "17156": note = "Consulta errónea: la entrada no corresponde a CDP-glicerol; no se usó"
        if x["source"] == "metacyc": note = "Tiempo de espera agotado; sin datos"
        if x["http_status"] == "404": note = "Identificador inexistente en BiGG; sin datos"
        reg.append(collections.OrderedDict(batch=folder, source=x["source"], identifier=x["identifier"], used_for=USE.get(x["source"], ""), url=x["url"], retrieved_utc=x["retrieved_utc"], http_status=x["http_status"], sha256=x["sha256"], raw_file=os.path.join(folder, x["file"]), note=note))
write("query_register.tsv", reg)

log = ["reacciones %d" % len(out), "subgrupos %s" % dict(collections.Counter(x["subgroup"] for x in out)), "estado %s" % dict(collections.Counter(x["evidence_state"] for x in out)), "funcional %s" % dict(collections.Counter(x["functional_status"] for x in out)),
       "polimero_cpd15661_coincide_chebi_n %s %s" % (float(n), poly_ok), "carga_polimero_sbml %d esperada %d" % (poly["charge"], -(n + 3)),
       "controles %d" % len(ctrl), "controles_CMP_balanceados %d" % sum(1 for c in ctrl if c["contains_CMP"] and c["delta_elements"] == "0"), "controles_con_PS %d" % sum(1 for c in ctrl if c["contains_PS"]),
       "pg_synthase %d offset_H %s" % (len(pgp), dict(collections.Counter(p["delta_H_sbml_minus_expected"] for p in pgp))),
       "cmp_efecto_controles %s" % dict(collections.Counter(c["effect"] for c in cmpc if not c["in_block"])), "cmp_efecto_bloque %s" % dict(collections.Counter(c["effect"] for c in cmpc if c["in_block"])),
       "consultas_registradas %d" % len(reg)]
open(os.path.join(OUT, "analysis_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
