#!/usr/bin/env python3
"""Caracterización interna del grupo G2: complejos de 2-oxoácido deshidrogenasa (13 reacciones).

Fase 1 (pasos 1-4). Sin consultas de red. Lee el SBML, la clasificación de las 234 reacciones y el GFF de DSM 319.
Los cálculos son aritméticos: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio. La carpeta de salida debe estar vacía o no existir.
"""
import argparse, collections, csv, hashlib, importlib.util, os, platform, re, sys
from fractions import Fraction as F

BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "oxoacid_dehydrogenase")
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
SBML_SHA = hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest()
if SBML_SHA != clf.EXPECTED_SHA256:
    sys.exit("SBML distinto del evaluado.")
E = clf.elements

G2 = "bm00287 bm00288 bm01186 bm01187 bm01188 bm01190 bm01191 bm01192 bm01193 bm01194 bm01195 bm01196 bm01197".split()
CLASS = os.path.join(BASE, "tables", "reaction_classification_234.tsv")
GFF = "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"
THDP, LIP, DHLIP = "THDP[c]", "C15972[c]", "C15973[c]"  # ThDP; lipoil-lisina; dihidrolipoil-lisina


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(list(r.values()))


def fnum(x):
    x = F(x)
    return str(int(x)) if x.denominator == 1 else str(float(x))


def vec(d):
    return clf.fmt_vector({e: x for e, x in d.items() if x}) or "0"


mets, rxns = clf.load_model(clf.SBML)
info = {r["reaction_id"]: r for r in csv.DictReader(open(CLASS, encoding="utf-8"), delimiter="\t")}
SIG = {"+UDPG[c]|-UDP[c]", "+UDPNAG[c]|-UDP[c]", "+CDPGL[c]|-CMP[c]", "+CMP[c]|-SER[c]", "+AMP[c]|+PPI[c]|-ATP[c]|-DALA[c]", "+AMP[c]|+PPI[c]|-ATP[c]|-LYS[c]", "+COA[c]", "+ACP[c]|-COA[c]"}
pending = {k for k, r in info.items() if r["currency_signature"] not in SIG and r["primary_group"] != "ACP_fragmento"}
assert all(k in info for k in G2) and len(set(G2)) == 13, "G2 no coincide con la clasificación"
assert set(G2) <= pending, "G2 contiene reacciones ya investigadas"
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass" and all(mets[m]["el"] for m in rxns[k]["s"])]


def parity(m):
    el = mets[m]["el"] or {}
    if not el or not set(el) <= set(clf.Z):
        return "no_evaluable"
    return "par" if int(sum(clf.Z[e] * n for e, n in el.items()) - (mets[m]["charge"] or 0)) % 2 == 0 else "impar"


def kind(k):
    s = rxns[k]["s"]
    if THDP in s and "CO2[c]" in s and s[THDP] < 0:
        return "SG1_descarboxilacion_E1"
    if THDP in s and LIP in s:
        return "SG2_transferencia_reductora_E1"
    return "SG3_reaccion_agregada"


def acid_of(k):
    return next(m for m, c in rxns[k]["s"].items() if c < 0 and m not in (THDP, LIP, "NAD[c]", "COA[c]"))


def adduct_of(k):
    s = rxns[k]["s"]
    if kind(k) == "SG1_descarboxilacion_E1":
        return next(m for m, c in s.items() if c > 0 and m != "CO2[c]")
    return next(m for m, c in s.items() if c < 0 and m != LIP)


COMPLEX = {"PYR[c]": "piruvato deshidrogenasa", "AKG[c]": "2-oxoglutarato deshidrogenasa", "OBUT[c]": "2-oxoácido de cadena ramificada (2-oxobutanoato)", "OMVAL[c]": "2-oxoácido de cadena ramificada (valina)",
           "3MOP[c]": "2-oxoácido de cadena ramificada (isoleucina)", "4MOP[c]": "2-oxoácido de cadena ramificada (leucina)", "C00322[c]": "2-oxoadipato"}
products = {}
for line in open(GFF, encoding="utf-8"):
    c = line.rstrip("\n").split("\t")
    if line.startswith("#") or len(c) < 9 or c[2] != "CDS":
        continue
    at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
    if at.get("locus_tag"):
        products[at["locus_tag"]] = (at.get("gene", ""), at.get("product", "").replace("%2C", ","))

# Pasos 1-2. Tabla individual y asignación de cada reacción a su complejo (por el aducto que comparten).
adduct_complex = {}
for k in G2:
    if kind(k) == "SG1_descarboxilacion_E1":
        adduct_complex[adduct_of(k)] = acid_of(k)
rows = []
for k in G2:
    r, row = rxns[k], info[k]
    kd = kind(k)
    acid = acid_of(k) if kd != "SG2_transferencia_reductora_E1" else adduct_complex.get(adduct_of(k), "")
    if kd == "SG3_reaccion_agregada":
        acid = acid_of(k)
    genes = sorted(set(re.findall(r"BMD_\d+", row["gpr"])))
    rows.append(collections.OrderedDict(
        reaction_id=k, subgroup=kd, complex=COMPLEX.get(acid, ""), oxoacid=acid, name=r["name"], equation=clf.equation(r),
        compartment=";".join(sorted({mets[m]["comp"] for m in r["s"]})), direction="reversible" if r["lb"] < 0 < r["ub"] else "irreversible",
        lower_bound=fnum(r["lb"]), upper_bound=fnum(r["ub"]), delta_elements=row["delta_elements"], delta_charge=row["delta_charge"],
        coefficients=";".join(f"{m}:{fnum(c)}" for m, c in r["s"].items()), h_coefficient=fnum(r["s"].get("H[c]", 0)),
        odd_electron_species=";".join(m for m in r["s"] if parity(m) == "impar"), generic_R_species=";".join(m for m in r["s"] if "R" in (mets[m]["el"] or {})),
        ec=row["ec"], gpr=row["gpr"], gpr_logic=("and" if " and " in row["gpr"] else ("or" if " or " in row["gpr"] else ("único" if row["gpr"] else "sin GPR"))),
        gene_products=" | ".join(f"{g}: {products.get(g, ('', 'sin CDS'))[1]}" for g in genes) or "sin GPR", primary_group=row["primary_group"], tags=row["tags"], evidence_status="Sin contraste externo",
    ))
write("reaction_table_13.tsv", rows)

species = sorted({m for k in G2 for m in rxns[k]["s"]})
kegg = lambda m: next((a.split("/", 1)[1] for a in mets[m]["ann"] if a.startswith("kegg.compound/")), "")
write("metabolites.tsv", [collections.OrderedDict(metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], electron_parity=parity(m), kegg_id_sbml=kegg(m),
                                                    n_g2_reactions=sum(1 for k in G2 if m in rxns[k]["s"]), n_internal_reactions=sum(1 for k in internal if m in rxns[k]["s"])) for m in species])

# Paso 3. Descomposición aritmética por especie intermedia.
acc = []


def counter(m):
    return collections.Counter(mets[m]["el"])


for k in G2:
    if kind(k) != "SG1_descarboxilacion_E1":
        continue
    a, x = acid_of(k), adduct_of(k)
    t = next(kk for kk in G2 if kind(kk) == "SG2_transferencia_reductora_E1" and adduct_of(kk) == x)
    y = next(m for m, c in rxns[t]["s"].items() if c > 0 and m != THDP)
    exp_x = counter(THDP) + counter(a)
    exp_x.subtract(counter("CO2[c]"))
    dx = counter(x)
    dx.subtract(exp_x)
    qx = (mets[x]["charge"] or 0) - (mets[THDP]["charge"] or 0) - (mets[a]["charge"] or 0)
    pair = collections.Counter()
    for kk in (k, t):
        for m, c in rxns[kk]["s"].items():
            for e, n in mets[m]["el"].items():
                pair[e] += c * n
    pq = sum(c * (mets[m]["charge"] or 0) for kk in (k, t) for m, c in rxns[kk]["s"].items())
    acc.append(collections.OrderedDict(
        oxoacid=a, oxoacid_formula=mets[a]["formula"], oxoacid_charge=mets[a]["charge"], decarboxylation=k, adduct=x, adduct_formula=mets[x]["formula"], adduct_charge=mets[x]["charge"], adduct_parity=parity(x),
        adduct_excess_vs_ThDP_plus_acid_minus_CO2=vec(dx), adduct_charge_excess=fnum(qx), transfer=t, acyl_dihydrolipoyl=y, acyl_dihydrolipoyl_formula=mets[y]["formula"], acyl_dihydrolipoyl_charge=mets[y]["charge"],
        pair_delta_elements=vec(pair), pair_delta_charge=fnum(pq), acid_deprotonation=fnum(-(mets[a]["charge"] or 0)),
        pair_residual_equals_acid_deprotonation=(set(k2 for k2, v in pair.items() if v) <= {"H"} and pair.get("H", 0) == -(mets[a]["charge"] or 0) and pq == -(mets[a]["charge"] or 0)),
    ))
write("intermediate_accounting.tsv", acc)

# Paso 3. Recorridos completos: E1 (dos pasos) + E2 hacia acil-CoA + E3 (regeneración del lipoilo).
touch = collections.defaultdict(list)
for k in internal:
    for m in rxns[k]["s"]:
        touch[m].append(k)


def orient(k, consumed):
    return 1 if rxns[k]["s"][consumed] < 0 else -1


e3 = [k for k in internal if DHLIP in rxns[k]["s"] and LIP in rxns[k]["s"] and "NAD[c]" in rxns[k]["s"]]
paths = []
for x in acc:
    y = x["acyl_dihydrolipoyl"]
    for e2 in [k for k in touch[y] if k not in G2 and "COA[c]" in rxns[k]["s"] and DHLIP in rxns[k]["s"]]:
        sg2 = orient(e2, y)
        allowed = not (sg2 == -1 and not rxns[e2]["lb"] < 0)  # se traza igualmente, pero se marca si el sentido no está permitido
        for k3 in e3:
            sg3 = orient(k3, DHLIP)
            if sg3 == -1 and not rxns[k3]["lb"] < 0:
                continue
            s = collections.Counter()
            for kk, sg in ((x["decarboxylation"], 1), (x["transfer"], 1), (e2, sg2), (k3, sg3)):
                for m, c in rxns[kk]["s"].items():
                    s[m] += sg * c
            v = collections.Counter()
            for m, c in s.items():
                for e, n in mets[m]["el"].items():
                    v[e] += c * n
            q = sum(c * (mets[m]["charge"] or 0) for m, c in s.items())
            net = {m: c for m, c in s.items() if c}
            paths.append(collections.OrderedDict(
                oxoacid=x["oxoacid"], reactions=f"{x['decarboxylation']};{x['transfer']};{e2}{'' if sg2 == 1 else '(inversa)'};{k3}{'' if sg3 == 1 else '(inversa)'}",
                e2_direction_allowed=allowed, e2_in_234=e2 in info, e2_delta=vec(clf.delta(rxns[e2], mets)), net_equation=" + ".join(f"{fnum(-c) if -c != 1 else ''}{m}" for m, c in net.items() if c < 0) + " => " + " + ".join(f"{fnum(c) if c != 1 else ''}{m}" for m, c in net.items() if c > 0),
                net_delta_elements=vec(v), net_delta_charge=fnum(q)))
write("complex_paths.tsv", paths)

# Paso 3. Reacciones del modelo que comparten especies con G2 (antecedentes y comparadores).
key = {m for k in G2 for m in rxns[k]["s"]} - {"H[c]", "CO2[c]", "NAD[c]", "NADH[c]", "COA[c]", "PYR[c]", "AKG[c]"}
rel = []
for k in internal:
    if k in G2 or not set(rxns[k]["s"]) & key:
        continue
    d = clf.delta(rxns[k], mets)
    rel.append(collections.OrderedDict(reaction_id=k, name=rxns[k]["name"], equation=clf.equation(rxns[k]), mass_balanced=not any(d.values()), delta_elements=vec(d), delta_charge=clf.fmt_num(clf.delta_q(rxns[k], mets)),
                                       status=("investigada (bloque Acil-CoA y ACP, S4)" if k in ("bm00289", "bm01215") else ("en las 234" if k in info else "balanceada, fuera de las 234")), shared_species=";".join(sorted(set(rxns[k]["s"]) & key)), gpr=rxns[k]["gpr"] or ""))
write("related_reactions.tsv", rel)
lumped = []
for k in internal:
    s = rxns[k]["s"]
    for a in ("PYR[c]", "AKG[c]", "OBUT[c]", "OMVAL[c]", "3MOP[c]", "4MOP[c]", "C00322[c]"):
        if a in s and "COA[c]" in s and "NAD[c]" in s and "CO2[c]" in s:
            d = clf.delta(rxns[k], mets)
            lumped.append(collections.OrderedDict(oxoacid=a, reaction_id=k, in_g2=k in G2, name=rxns[k]["name"], equation=clf.equation(rxns[k]), delta_elements=vec(d), delta_charge=clf.fmt_num(clf.delta_q(rxns[k], mets)), gpr=rxns[k]["gpr"] or ""))
write("lumped_reactions.tsv", lumped or [collections.OrderedDict(oxoacid="", reaction_id="ninguna", in_g2="", name="", equation="", delta_elements="", delta_charge="", gpr="")])

genes = sorted({g for k in G2 for g in re.findall(r"BMD_\d+", info[k]["gpr"])} | {g for x in rel for g in re.findall(r"BMD_\d+", x["gpr"])})
write("gene_annotation_context.tsv", [collections.OrderedDict(locus_tag=g, gene=products.get(g, ("", ""))[0], product=products.get(g, ("", "sin CDS"))[1], g2_reactions=";".join(k for k in G2 if g in info[k]["gpr"])) for g in genes])

log = [
    f"comando: python3 -I -B {' '.join(sys.argv)}", f"python {platform.python_version()}", f"sbml {clf.SBML} sha256 {SBML_SHA}",
    f"clasificacion {CLASS} sha256 {hashlib.sha256(open(CLASS, 'rb').read()).hexdigest()}", f"gff {GFF} sha256 {hashlib.sha256(open(GFF, 'rb').read()).hexdigest()}",
    "reacciones %d unicas %d; todas pendientes tras bloques y G1: %s" % (len(rows), len({x['reaction_id'] for x in rows}), set(G2) <= pending),
    "subgrupos %s" % dict(collections.Counter(x["subgroup"] for x in rows)),
    "vectores %s" % sorted(collections.Counter((x["delta_elements"], x["delta_charge"]) for x in rows).items()),
    "direccion %s" % dict(collections.Counter(x["direction"] for x in rows)),
    "gpr_logica %s" % sorted((x["reaction_id"], x["gpr_logic"]) for x in rows),
    "aductos_paridad_impar %d de %d" % (sum(1 for x in acc if x["adduct_parity"] == "impar"), len(acc)),
    "exceso_aducto %s" % sorted(collections.Counter((x["adduct_excess_vs_ThDP_plus_acid_minus_CO2"], x["adduct_charge_excess"]) for x in acc).items()),
    "par_E1_residuo_igual_desprotonacion_acido %d de %d" % (sum(1 for x in acc if x["pair_residual_equals_acid_deprotonation"]), len(acc)),
    "recorridos %d; netos %s" % (len(paths), sorted(collections.Counter((x["oxoacid"], x["net_delta_elements"], x["net_delta_charge"]) for x in paths).items())),
    "relacionadas %d (balanceadas %d)" % (len(rel), sum(1 for x in rel if x["mass_balanced"])),
    "agregadas_con_CoA_NAD_CO2 %s" % [(x["oxoacid"], x["reaction_id"], x["delta_elements"], x["delta_charge"]) for x in lumped],
]
open(os.path.join(OUT, "characterization_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
