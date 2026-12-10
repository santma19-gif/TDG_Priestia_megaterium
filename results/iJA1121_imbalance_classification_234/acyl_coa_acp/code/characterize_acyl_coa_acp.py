#!/usr/bin/env python3
"""Caracterización preliminar del bloque Acil-CoA y ACP de iJA1121 (24 reacciones).

Sin consultas de red. Lee el SBML, la clasificación de las 234 reacciones y el GFF de DSM 319.
El universo son las firmas "+COA[c]" (15) y "+ACP[c]|-COA[c]" (9) de currency_signature_families.tsv.
Los recálculos y escenarios son aritméticos: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio. La carpeta de salida debe estar vacía o no existir.
"""
import argparse, collections, copy, csv, hashlib, importlib.util, os, re, sys
from fractions import Fraction as F

BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "acyl_coa_acp")
sys.dont_write_bytecode = True
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=os.path.join(HERE, "tables"))
OUT = ap.parse_args().outdir
if os.path.isdir(OUT) and os.listdir(OUT):
    sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clf)
E = clf.elements
if hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest() != clf.EXPECTED_SHA256:
    sys.exit("SBML distinto del evaluado.")

SIGS = ("+COA[c]", "+ACP[c]|-COA[c]")
# Incremento neto de cada grupo acilo (RCO sustituye a un H del portador), con carboxilos libres en forma ácida.
# Se asigna a partir del nombre del metabolito en el SBML: es una convención de cálculo, no un dato externo.
ACYL = {
    "ACCOA[c]": "C2H2O", "MALCOA[c]": "C3H2O3", "IBCOA[c]": "C4H6O", "MBCOA[c]": "C5H8O", "MBUTCOA[c]": "C5H8O",
    "PMTCOA[c]": "C16H30O", "TDCOA[c]": "C14H26O", "C00412[c]": "C18H34O", "C01033[c]": "C5H8O",
    "cpd11432[c]": "C17H32O", "cpd11434[c]": "C17H32O", "cpd11435[c]": "C14H26O", "cpd11437[c]": "C15H28O",
    "cpd11439[c]": "C15H28O", "cpd11441[c]": "C16H30O",
    "SUCCOA[c]": "C4H4O3", "C00527[c]": "C5H6O3", "C10OCOA[c]": "C10H16O2",
}
CARBOXYL_ACYL = {"SUCCOA[c]", "C00527[c]", "MALCOA[c]"}
COA, ACP, GL3P = "COA[c]", "ACP[c]", "GL3P[c]"


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(list(r.values()))


def fnum(x):
    x = F(x)
    return str(int(x)) if x.denominator == 1 else str(float(x))


def signed(x):
    x = F(x)
    return ("+" if x > 0 else "") + fnum(x)


mets, rxns = clf.load_model(clf.SBML)
classified = list(csv.DictReader(open(os.path.join(BASE, "tables", "reaction_classification_234.tsv"), encoding="utf-8"), delimiter="\t"))
info = {r["reaction_id"]: r for r in classified}
group = sorted(k for k, r in info.items() if r["currency_signature"] in SIGS)
if len(group) != 24 or len(set(group)) != 24:
    sys.exit(f"Se esperaban 24 y hay {len(group)}")
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass"]


def has_formula(k):
    return all(mets[m]["el"] for m in rxns[k]["s"])


def d_el(k, M=None):
    M = M or mets
    return clf.delta(rxns[k], M)


def d_q(k, M=None):
    return clf.delta_q(rxns[k], M or mets)


def H_of(m):
    return F(mets[m]["el"].get("H", 0))


def electrons_parity(m):
    el = mets[m]["el"]
    if not el or not set(el) <= set(clf.Z):
        return "no_evaluable"
    return "par" if int(sum(clf.Z[e] * n for e, n in el.items()) - (mets[m]["charge"] or 0)) % 2 == 0 else "impar"


def style(m):
    return "KEGG_C" if re.match(r"C\d{5}\[", m) else ("ModelSEED_cpd" if m.startswith("cpd") else "abreviatura")


acyl_inc = {m: collections.Counter(E(f)) for m, f in ACYL.items()}
coa_el, coa_q = mets[COA]["el"], mets[COA]["charge"]


def thioester_delta(m):
    """Exceso de H y de carga del resto CoA de un acil-CoA respecto a COA[c] más el grupo acilo."""
    return H_of(m) - H_of(COA) - acyl_inc[m]["H"], F((mets[m]["charge"] or 0) - coa_q)


for m in ACYL:
    check = collections.Counter(coa_el)
    for e, n in acyl_inc[m].items():
        check[e] += n
    obs = collections.Counter(mets[m]["el"])
    for e in set(check) | set(obs):
        if e != "H" and check[e] != obs[e]:
            sys.exit(f"Incremento de acilo incoherente para {m}: {e}")

delta_h = {}  # metabolito -> (exceso H, exceso carga, referencia)
for m in ACYL:
    delta_h[m] = (*thioester_delta(m), "COA[c] + acilo")


def scaffold_delta(prod, scaffold, acyl_met):
    return H_of(prod) - H_of(scaffold) - acyl_inc[acyl_met]["H"], F((mets[prod]["charge"] or 0) - (mets[scaffold]["charge"] or 0))


def thioester_in(k):
    return [m for m in rxns[k]["s"] if m in ACYL]


FAMILY = {}
for k in internal:
    s = rxns[k]["s"]
    te = thioester_in(k)
    if COA in s and ACP in s and len(te) == 1:
        FAMILY[k] = "ACP_CoA"
        acp_sp = next((m for m in s if m not in (COA, ACP) and m != te[0] and s[m] * s[te[0]] < 0), None)
        if acp_sp:
            delta_h.setdefault(acp_sp, (*scaffold_delta(acp_sp, ACP, te[0]), "ACP[c] + acilo"))

for k in internal:
    s = rxns[k]["s"]
    te = thioester_in(k)
    if COA in s and GL3P in s and len(te) == 1 and s[COA] > 0:
        FAMILY[k] = "GPAT"
        lpa = next(m for m in s if m not in (COA, GL3P, te[0]))
        delta_h.setdefault(lpa, (*scaffold_delta(lpa, GL3P, te[0]), "GL3P[c] + acilo"))
lpas = {m for m, v in delta_h.items() if v[2].startswith("GL3P")}
for k in internal:
    s = rxns[k]["s"]
    te = thioester_in(k)
    lp = [m for m in s if m in lpas and s[m] < 0]
    if COA in s and len(te) == 1 and len(lp) == 1 and len(s) == 4 and s[COA] > 0:
        FAMILY[k] = "AGPAT"
        pa = next(m for m in s if m not in (COA, te[0], lp[0]))
        delta_h.setdefault(pa, (*scaffold_delta(pa, lp[0], te[0]), "LPA + acilo"))
for prod, scaf, te in (("C16254[c]", "C15973[c]", "SUCCOA[c]"), ("C06157[c]", "C15973[c]", "C00527[c]")):
    delta_h[prod] = (*scaffold_delta(prod, scaf, te), f"{scaf} + acilo")


def predicted(k):
    """Suma de coeficientes por excesos locales, más el H[c] explícito; las referencias valen 0."""
    s = rxns[k]["s"]
    if any(m not in delta_h and m not in (COA, ACP, GL3P, "H[c]", "C15973[c]") for m in s):
        return None, None
    # En S3 el LPA es el armazón de referencia del producto: su exceso se hereda y no se cuenta dos veces.
    skip = {m for m in s if m in lpas and s[m] < 0} if FAMILY.get(k) == "AGPAT" else set()
    dh = sum(F(s[m]) * delta_h[m][0] for m in s if m in delta_h and m not in skip) + F(s.get("H[c]", 0))
    dq = sum(F(s[m]) * delta_h[m][1] for m in s if m in delta_h and m not in skip) + F(s.get("H[c]", 0))
    return dh, dq


def subgroup(k):
    fam = FAMILY.get(k)
    s = rxns[k]["s"]
    if fam == "ACP_CoA":
        return "S1_transacilacion_ACP_CoA"
    if fam == "GPAT":
        return "S2_GL3P_aciltransferasa"
    if fam == "AGPAT":
        return "S3_LPA_aciltransferasa"
    if "C15973[c]" in s:
        return "S4_lipoil_aciltransferasa"
    if "GA1P[c]" in s:
        return "S5_N_acetilacion_GlcN1P"
    if "AONA[c]" in s:
        return "S6_tiolasa_con_AONA"
    sys.exit(f"Sin subgrupo: {k}")


CONV = {(F(1), F(0)): "H+1 (H33, -3)", (F(4), F(3)): "H+4 q+3 (H36, 0)", (F(4), F(0)): "H+4 q0 (H36, -3)", (F(0), F(0)): "H+0 (H32, -3)", (F(-1), F(-1)): "H-1 q-1 (carboxilato)", (F(0), F(-1)): "H+0 q-1 (H32, -4)"}


def variant(k):
    te = thioester_in(k)
    if not te:
        return "no_aplica"
    return f"{te[0]}: resto CoA {CONV.get(thioester_delta(te[0]), str(thioester_delta(te[0])))}"


BOND = {
    "S1_transacilacion_ACP_CoA": "Tioéster por tioéster: el acilo pasa entre ACP y CoA; número de tioésteres constante",
    "S2_GL3P_aciltransferasa": "Tioéster consumido; se forma un éster O-acilo con el glicerol",
    "S3_LPA_aciltransferasa": "Tioéster consumido; se forma un éster O-acilo en LPA",
    "S4_lipoil_aciltransferasa": "Tioéster por tioéster: el acilo pasa de CoA a dihidrolipoil-lisina",
    "S5_N_acetilacion_GlcN1P": "Tioéster consumido; se forma una amida (N-acetilo)",
    "S6_tiolasa_con_AONA": "Según la ecuación, el aceptor no es un tioéster: AONA es un aminoácido oxo; transformación no interpretable tal como está escrita",
}
TRANSF = {
    "S1_transacilacion_ACP_CoA": "Transferencia reversible de acilo entre ACP y CoA",
    "S2_GL3P_aciltransferasa": "Acilación de sn-glicerol-3-fosfato a 1-acil-G3P (LPA)",
    "S3_LPA_aciltransferasa": "Acilación de 1-acil-G3P (LPA) a ácido fosfatídico",
    "S4_lipoil_aciltransferasa": "Transferencia de acilo entre CoA y el brazo dihidrolipoilo de la enzima",
    "S5_N_acetilacion_GlcN1P": "N-acetilación de glucosamina-1-fosfato",
    "S6_tiolasa_con_AONA": "Por nombre y EC, tiólisis/condensación de 3-oxoacil-CoA; por metabolitos, no cuadra",
}
RELATION = {
    "S1_transacilacion_ACP_CoA": "Abastece de acil-CoA a S2 y S3; mismas especies acil-CoA que S3",
    "S2_GL3P_aciltransferasa": "Su producto LPA es sustrato de S3",
    "S3_LPA_aciltransferasa": "Consume LPA producido en S2 o en sus gemelas balanceadas; acil-CoA de S1",
    "S4_lipoil_aciltransferasa": "Sin relación metabólica directa con S1-S3",
    "S5_N_acetilacion_GlcN1P": "Sin relación con S1-S4; gemela balanceada bm00361; C04256 solo figura como control en udp_sugars",
    "S6_tiolasa_con_AONA": "AONA también en bm01635 (fuera de las 24)",
}

gff = "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"
products = {}
for line in open(gff, encoding="utf-8"):
    if line.startswith("#"):
        continue
    c = line.rstrip("\n").split("\t")
    if len(c) < 9 or c[2] != "CDS":
        continue
    at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
    if at.get("locus_tag"):
        products[at["locus_tag"]] = (at.get("gene", ""), at.get("product", "").replace("%2C", ","))


def genes_of(k):
    return sorted(set(re.findall(r"BMD_\d+", info[k]["gpr"] if k in info else rxns[k]["gpr"] or "")))


def carrier_species(k):
    s = rxns[k]["s"]
    acp = [m for m in s if re.search(r"ACP|\[acp\]|carrier", mets[m]["name"] or "")]
    coa = [m for m in s if re.search(r"CoA", mets[m]["name"] or "")]
    return coa, acp


CURRENCY = ("H[c]", "H2O[c]", "ATP[c]", "ADP[c]", "AMP[c]", "PPI[c]", "PI[c]")
rows = []
for k in group:
    r, row = rxns[k], info[k]
    sg = subgroup(k)
    coa, acp = carrier_species(k)
    p_h, p_q = predicted(k)
    d = d_el(k)
    only_h = set(d) == {"H"}
    ok = (only_h and p_h == F(d["H"]) and p_q == F(d_q(k))) if p_h is not None else ""
    name_own, name_prev2 = "", ""
    if sg.startswith("S1"):
        sp = next(m for m in acp if m != ACP)
        nm = mets[sp]["name"].split("|")[0].replace("-ACP", "").replace("-[acp]", "").lower()
        alts = {nm} | ({"stearyl"} if nm == "octodecanoyl" else set())
        name_own = any(a in r["name"].lower() for a in alts)
        prev = "bm%05d" % (int(k[2:]) - 2)
        name_prev2 = any(a in rxns[prev]["name"].lower() for a in alts) if prev in rxns else ""
    rel = [RELATION[sg]]
    if row["twins_formula_balanced"]:
        rel.append("gemelas balanceadas: " + row["twins_formula_balanced"])
    rows.append(collections.OrderedDict(
        reaction_id=k, subgroup=sg, variant=variant(k), name=r["name"], equation=clf.equation(r),
        compartment=";".join(sorted({mets[m]["comp"] for m in r["s"]})),
        direction="bloqueada_0_0" if r["lb"] == 0 and r["ub"] == 0 else ("reversible" if r["lb"] < 0 < r["ub"] else "irreversible"),
        lower_bound=fnum(r["lb"]), upper_bound=fnum(r["ub"]), delta_elements=clf.fmt_vector(d), delta_charge=clf.fmt_num(d_q(k)),
        coefficients=";".join(f"{m}:{fnum(c)}" for m, c in r["s"].items()),
        acyl_coa_or_coa_species=";".join(coa), acp_species=";".join(acp),
        odd_electron_species=";".join(m for m in r["s"] if electrons_parity(m) == "impar"),
        currency_present=";".join(m for m in CURRENCY if m in r["s"]) or "ninguno",
        additional_metabolites=";".join(m for m in r["s"] if m not in coa + acp and m not in CURRENCY),
        ec=row["ec"], gpr=row["gpr"], gene_products=" | ".join(f"{g}: {products.get(g, ('', 'sin CDS en GFF'))[1]}" for g in genes_of(k)),
        apparent_transformation=TRANSF[sg], bond_change=BOND[sg],
        delta_H_predicted=signed(p_h) if p_h is not None else "no_aplica", delta_charge_predicted=signed(p_q) if p_q is not None else "no_aplica", prediction_matches_observed=ok,
        name_contains_own_acp_substrate=name_own, name_of_reaction_two_before_contains_substrate=name_prev2,
        relation_within_block=" ; ".join(rel), primary_group=row["primary_group"], currency_signature=row["currency_signature"], tags=row["tags"], evidence_status="Sin contraste externo",
    ))
write("reaction_table_24.tsv", rows)

by = collections.defaultdict(list)
for x in rows:
    by[x["subgroup"]].append(x)
JUST = {
    "S1_transacilacion_ACP_CoA": "Mismos reactivos de intercambio (COA + acil-ACP <=> ACP + acil-CoA) y mismo GPR. El lado ACP no presenta exceso; el vector depende solo de la representación del acil-CoA",
    "S2_GL3P_aciltransferasa": "Mismo EC y GPR. Al exceso del acil-CoA se suma +1 H en el LPA respecto a GL3P más acilo",
    "S3_LPA_aciltransferasa": "Mismo EC y GPR. El ácido fosfatídico cierra respecto a LPA más acilo; el vector depende solo del acil-CoA",
    "S4_lipoil_aciltransferasa": "Mismo EC y GPR. El vector refleja la forma del carboxilo libre en el acil-CoA frente al producto",
    "S5_N_acetilacion_GlcN1P": "Reacción única. Tiene una gemela balanceada (bm00361) que solo difiere en el identificador del producto",
    "S6_tiolasa_con_AONA": "Reacción única con desbalance de múltiples elementos. Sustituir AONA por C80COA cerraría masa y carga",
}
write("subgroups.tsv", [collections.OrderedDict(
    subgroup=sg, n=len(v), reactions=";".join(x["reaction_id"] for x in v),
    vectors=" | ".join(f"{a}[q{b}]x{n}" for (a, b), n in sorted(collections.Counter((x["delta_elements"], x["delta_charge"]) for x in v).items())),
    variants=" | ".join(f"{a}x{n}" for a, n in sorted(collections.Counter(x["variant"] for x in v).items())),
    ec=";".join(sorted({x["ec"] for x in v})), gpr=";".join(sorted({x["gpr"] for x in v})), transformation=TRANSF[sg], bond_change=BOND[sg], justification=JUST[sg], evidence_status="Sin contraste externo",
) for sg, v in sorted(by.items())])

species = sorted({m for k in group for m in rxns[k]["s"] if m in delta_h} | {COA, ACP, GL3P})
inter_set = [k for k in internal if has_formula(k)]
sp_rows = []
for m in species:
    v = delta_h.get(m, (F(0), F(0), "referencia"))
    n_block = sum(1 for k in group if m in rxns[k]["s"])
    tot = [k for k in inter_set if m in rxns[k]["s"]]
    sp_rows.append(collections.OrderedDict(
        metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], id_style=style(m), annotation=";".join(mets[m]["ann"]),
        electron_parity=electrons_parity(m), reference=v[2], acyl_increment=ACYL.get(m, ""), H_excess=signed(v[0]), charge_excess=signed(v[1]),
        n_reactions_in_block=n_block, n_internal_reactions=len(tot), n_internal_mass_balanced=sum(1 for k in tot if all(x == 0 for x in d_el(k).values())),
    ))
write("species_accounting.tsv", sp_rows)

comp = []
EC_SET = {"2.3.1.15", "2.3.1.51", "2.3.1.61", "2.3.1.157", "2.3.1.16"}
for k in internal:
    s = rxns[k]["s"]
    ec = {x.split("/", 1)[1] for x in rxns[k]["ann"] if x.startswith("ec-code/")}
    if k in group or not has_formula(k):
        continue
    if not (k in FAMILY or (COA in s and ACP in s) or ec & EC_SET):
        continue
    d = d_el(k)
    p_h, p_q = predicted(k)
    only_h = (not any(d.values())) or set(d) == {"H"}
    comp.append(collections.OrderedDict(
        reaction_id=k, family=FAMILY.get(k, "EC_o_CoA_ACP_relacionada"), status="en_234" if k in info else ("7_criticas" if k in clf.CRITICAL else "masa_balanceada"),
        name=rxns[k]["name"], equation=clf.equation(rxns[k]), delta_elements=clf.fmt_vector(d) if any(d.values()) else "0", delta_charge=clf.fmt_num(d_q(k)), h_coefficient=fnum(s.get("H[c]", 0)),
        thioester=";".join(thioester_in(k)), ec=";".join(sorted(ec)), gpr=rxns[k]["gpr"] or "",
        delta_H_predicted=signed(p_h) if p_h is not None else "no_aplica", prediction_matches=(only_h and p_h == F(d.get("H", 0))) if p_h is not None else "",
    ))
write("internal_comparators.tsv", comp)

frag = {k for k, r in info.items() if r["primary_group"] == "ACP_fragmento"}
block_mets = {m for k in group for m in rxns[k]["s"]}
rel_rows = []
for k, r in info.items():
    if k in group:
        continue
    s = rxns[k]["s"]
    named = [m for m in s if re.search(r"CoA|ACP|\[acp\]", mets[m]["name"] or "")]
    if not named and k not in frag:
        continue
    rel_rows.append(collections.OrderedDict(
        reaction_id=k, relation="ACP_fragmento" if k in frag else "contiene_CoA_o_ACP_fuera_de_firma", primary_group=r["primary_group"], currency_signature=r["currency_signature"], equation=clf.equation(rxns[k]),
        delta_elements=r["delta_elements"], delta_charge=r["delta_charge"], shared_metabolites_with_24=";".join(sorted((set(s) & block_mets) - {"H[c]"})), incorporated_to_24=False,
    ))
write("relation_to_other_patterns.tsv", sorted(rel_rows, key=lambda x: (x["relation"], x["reaction_id"])))

gene_rows = []
for g in sorted({g for k in group for g in genes_of(k)}):
    gene_rows.append(collections.OrderedDict(locus_tag=g, gene=products.get(g, ("", ""))[0], product=products.get(g, ("", "sin CDS en GFF"))[1], reactions=";".join(k for k in group if g in genes_of(k))))
write("gene_annotation_context.tsv", gene_rows)


def scenario(label, change):
    M = copy.deepcopy(mets)
    for m, (dh, dq) in change.items():
        M[m]["el"] = collections.Counter(M[m]["el"])
        M[m]["el"]["H"] += dh
        M[m]["charge"] = (M[m]["charge"] or 0) + dq
    closed, broke_mass, broke_any, repaired, still = [], [], [], [], []
    for k in inter_set:
        if k not in group and not (set(rxns[k]["s"]) & set(change)):
            continue
        b0 = not any(d_el(k).values())
        b1 = not any(clf.delta(rxns[k], M).values())
        if k in group:
            (closed if b1 and d_q(k, M) == 0 else still).append(k)
        elif b0 and not b1:
            broke_mass.append(k)
        elif not b0 and b1:
            repaired.append(k)
    return collections.OrderedDict(
        scenario=label, species_changed=";".join(f"{m}({signed(a)}H,{signed(b)}q)" for m, (a, b) in sorted(change.items())),
        n_block_closed_mass_and_charge=len(closed), block_closed=";".join(closed), block_not_closed=";".join(still),
        n_other_reactions_mass_balance_lost=len(broke_mass), other_reactions_mass_balance_lost=";".join(broke_mass),
        n_other_reactions_mass_balance_gained=len(repaired), other_reactions_mass_balance_gained=";".join(repaired),
    )


norm = {m: (-v[0], -v[1]) for m, v in delta_h.items() if m in ACYL and m in block_mets and m not in ("SUCCOA[c]", "C10OCOA[c]") and (v[0] or v[1])}
g3p = {GL3P: (F(1), F(0))}
scen = [
    scenario("E1_resto_CoA_homogeneo_como_COA", norm),
    scenario("E2_solo_GL3P_mas_1H", g3p),
    scenario("E3_E1_mas_GL3P_mas_1H", {**norm, **g3p}),
]
write("arithmetic_scenarios.tsv", scen)

vec = collections.Counter((x["delta_elements"], x["delta_charge"]) for x in rows)
coa_all = [m for m, v in mets.items() if v["el"] and v["el"].get("N") == 7 and v["el"].get("P") == 3 and v["el"].get("S", 0) >= 1 and re.search(r"CoA", v["name"] or "")]
s1 = by["S1_transacilacion_ACP_CoA"]
closure = next(iter([k for k in group if subgroup(k).startswith("S6")]))
M = copy.deepcopy(rxns[closure])
M["s"] = collections.OrderedDict(("C80COA[c]" if m == "AONA[c]" else m, c) for m, c in M["s"].items())
log = [
    "reacciones %d unicas %d" % (len(rows), len({x["reaction_id"] for x in rows})),
    "firmas %s" % dict(collections.Counter(x["currency_signature"] for x in rows)),
    "subgrupos %s" % dict(collections.Counter(x["subgroup"] for x in rows)),
    "solape_ACP_fragmento %d" % len(set(group) & frag),
    "vectores_distintos %d" % len(vec),
    "vectores %s" % sorted((f"{a}[q{b}]", n) for (a, b), n in vec.items()),
    "prediccion_coincide %d de %d evaluables" % (sum(1 for x in rows if x["prediction_matches_observed"] is True), sum(1 for x in rows if x["prediction_matches_observed"] != "")),
    "direccion %s" % dict(collections.Counter(x["direction"] for x in rows)),
    "compartimentos %s" % dict(collections.Counter(x["compartment"] for x in rows)),
    "moneda %s" % dict(collections.Counter(x["currency_present"] for x in rows)),
    "S1_nombre_propio_contiene_sustrato %d de %d" % (sum(1 for x in s1 if x["name_contains_own_acp_substrate"] is True), len(s1)),
    "S1_nombre_dos_antes_contiene_sustrato %d de %d" % (sum(1 for x in s1 if x["name_of_reaction_two_before_contains_substrate"] is True), len(s1)),
    "comparadores %d masa_balanceada %d" % (len(comp), sum(1 for x in comp if x["delta_elements"] == "0")),
    "comparadores_prediccion_coincide %d de %d evaluables" % (sum(1 for x in comp if x["prediction_matches"] is True), sum(1 for x in comp if x["prediction_matches"] != "")),
    "familias_comparadores %s" % dict(collections.Counter((x["family"], x["status"]) for x in comp)),
    "acil_CoA_modelo_por_carga_paridad %s" % sorted(collections.Counter((mets[m]["charge"], electrons_parity(m)) for m in coa_all).items(), key=str),
    "acil_CoA_modelo_total %d" % len(coa_all),
    "bm01621_con_C80COA_delta %s q %s" % (clf.fmt_vector(clf.delta(M, mets)) or "0", clf.fmt_num(clf.delta_q(M, mets))),
    "bm01555_C04256 %s q%s vs NAGA1P %s q%s" % (mets["C04256[c]"]["formula"], mets["C04256[c]"]["charge"], mets["NAGA1P[c]"]["formula"], mets["NAGA1P[c]"]["charge"]),
    "relacion_ACP_fragmento %d otros_CoA_ACP %d" % (sum(1 for x in rel_rows if x["relation"] == "ACP_fragmento"), sum(1 for x in rel_rows if x["relation"] != "ACP_fragmento")),
    "ACP_fragmento_comparten_metabolitos %d" % sum(1 for x in rel_rows if x["relation"] == "ACP_fragmento" and x["shared_metabolites_with_24"]),
    "escenarios %s" % [(x["scenario"], x["n_block_closed_mass_and_charge"], x["n_other_reactions_mass_balance_lost"], x["n_other_reactions_mass_balance_gained"]) for x in scen],
]
open(os.path.join(OUT, "characterization_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
