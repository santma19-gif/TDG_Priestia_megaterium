#!/usr/bin/env python3
"""Caracterización interna automatizada de un grupo de G3 a G11 (fase 1, pasos 1 a 4).

Sin consultas de red. Lee el SBML, la clasificación de las 234 reacciones, la asignación de grupos
(internal_G3_G11/group_assignment.tsv), el GFF de DSM 319 y, como antecedentes, las tablas de los
bloques anteriores (solo para registrar en qué tablas aparece cada metabolito).
Los cálculos son aritméticos: no modifican ni corrigen el modelo, y no asignan niveles de evidencia.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/characterize_group.py --group G3 [--outdir <carpeta_vacia>]
Por defecto escribe en <carpeta del grupo>/tables/. La carpeta de salida debe estar vacía o no existir.
"""
import argparse, collections, csv, glob, hashlib, importlib.util, os, platform, re, sys
from fractions import Fraction as F

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
SHARED = os.path.join(BASE, "internal_G3_G11")
ASSIGN = os.path.join(SHARED, "group_assignment.tsv")
CLASS = os.path.join(BASE, "tables", "reaction_classification_234.tsv")
HOFF = os.path.join(BASE, "tables", "h_offset_candidates.tsv")
GFF = "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"
# Bloques anteriores: se registran solo las tablas derivadas, no las respuestas originales (raw).
PRIOR = {"UDP": "udp_sugars/tables", "CDP": "cdp/tables_final", "ATP": "atp_amp_ppi/tables", "ATP_ext": "atp_amp_ppi/external/tables",
         "Acil": "acyl_coa_acp/tables", "Acil_ext": "acyl_coa_acp/external/tables", "G1": "acp_fatty_acid/tables", "G1_ext": "acp_fatty_acid/external/tables",
         "G2": "oxoacid_dehydrogenase/tables", "G2_ext": "oxoacid_dehydrogenase/external/tables", "Siete_criticas": "tables/critical_reactions_reference_7.tsv"}
# Metabolitos frecuentes que no definen una relación entre reacciones (documentado en el README común).
CURRENCY = {"H[c]", "H2O[c]", "ATP[c]", "ADP[c]", "AMP[c]", "PPI[c]", "PI[c]", "NAD[c]", "NADH[c]", "NADP[c]", "NADPH[c]", "CO2[c]", "NH4[c]", "O2[c]",
            "GTP[c]", "GDP[c]", "CTP[c]", "CDP[c]", "CMP[c]", "UTP[c]", "UDP[c]", "UMP[c]", "COA[c]", "GLU[c]", "GLN[c]", "AKG[c]", "FAD[c]", "FADH2[c]"}

ap = argparse.ArgumentParser()
ap.add_argument("--group", required=True)
ap.add_argument("--outdir")
a = ap.parse_args()
A = [r for r in csv.DictReader(open(ASSIGN, encoding="utf-8"), delimiter="\t")]
ROWS = [r for r in A if r["group"] == a.group]
if not ROWS:
    sys.exit(f"Grupo desconocido: {a.group}")
FOLDER = os.path.join(BASE, ROWS[0]["folder"])
OUT = a.outdir or os.path.join(FOLDER, "tables")
if os.path.isdir(OUT) and os.listdir(OUT):
    sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clf)
SBML_SHA = hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest()
if SBML_SHA != clf.EXPECTED_SHA256:
    sys.exit("SBML distinto del evaluado.")

IDS = [r["reaction_id"] for r in ROWS]
N = int(ROWS[0]["declared_n"])
if len(IDS) != N or len(set(IDS)) != N:
    sys.exit(f"{a.group}: se esperaban {N} reacciones únicas y hay {len(IDS)} ({len(set(IDS))} únicas)")
if len({r["reaction_id"] for r in A}) != len(A) or len(A) != 91:
    sys.exit("La asignación común no tiene 91 reacciones únicas")

mets, rxns = clf.load_model(clf.SBML)
info = {r["reaction_id"]: r for r in csv.DictReader(open(CLASS, encoding="utf-8"), delimiter="\t")}
missing = [k for k in IDS if k not in info or k not in rxns]
if missing:
    sys.exit(f"Reacciones ausentes de la clasificación o del SBML: {missing}")
hoff = list(csv.DictReader(open(HOFF, encoding="utf-8"), delimiter="\t"))
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass" and all(mets[m]["el"] for m in rxns[k]["s"])]


EMPTY = []


def write(name, rows, cols=None):
    if not rows:
        EMPTY.append(name)
        return
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        cols = cols or (list(rows[0].keys()) if rows else ["sin_filas"])
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])


def fnum(x):
    x = F(x)
    return str(int(x)) if x.denominator == 1 else str(float(x))


def vec(d):
    return clf.fmt_vector({e: x for e, x in d.items() if x}) or "0"


def parity(m):
    el = mets[m]["el"] or {}
    if not el or not set(el) <= set(clf.Z) or mets[m]["charge"] is None:
        return "no_evaluable"
    return "par" if int(sum(clf.Z[e] * n for e, n in el.items()) - mets[m]["charge"]) % 2 == 0 else "impar"


def generic(m):
    f = mets[m]["formula"] or ""
    return bool(re.search(r"R|X", re.sub(r"(Br|Rb|Re|Rh|Ru|Ra|Rn|Xe)", "", f)))


def kegg(m):
    return ";".join(x.split("/", 1)[1] for x in mets[m]["ann"] if x.startswith("kegg.compound/"))


def balanced(k):
    return not clf.delta(rxns[k], mets) and clf.delta_q(rxns[k], mets) == 0


def directions(k):
    r = rxns[k]
    d = []
    if r["ub"] > 0:
        d.append(1)
    if r["lb"] < 0:
        d.append(-1)
    return d


GSET = set(IDS)
GMETS = sorted({m for k in IDS for m in rxns[k]["s"]})
use = collections.defaultdict(list)
for k in internal:
    for m in rxns[k]["s"]:
        use[m].append(k)

# 1. Tabla de reacciones
rt = []
for k in IDS:
    r, c = rxns[k], info[k]
    d, q = clf.delta(r, mets), clf.delta_q(r, mets)
    comps = sorted({mets[m]["comp"] for m in r["s"]})
    nof = [m for m in r["s"] if not mets[m]["formula"]]
    noq = [m for m in r["s"] if mets[m]["charge"] is None]
    gen = [m for m in r["s"] if generic(m)]
    odd = [m for m in r["s"] if parity(m) == "impar"]
    hcand = sorted({x["metabolite"] + "(" + x["h_offset"] + ")" for x in hoff if k in x["reactions"].split(";") and x["metabolite"] in r["s"]})
    prot = []
    if d and set(d) == {"H"} and d["H"] == q:
        for m, co in r["s"].items():
            kk = -d["H"] / co
            if kk.denominator == 1 and m != "H[c]":
                opened = sum(1 for o in use.get(m, []) if o != k and balanced(o))
                prot.append(f"{m}({'+' if kk > 0 else ''}{fnum(kk)} H+; abre {opened})")
    evaluable = "completa" if not nof and not noq and not gen else ("parcial_generica" if not nof and not noq else "incompleta")
    rt.append(collections.OrderedDict(
        reaction_id=k, group=a.group, name=r["name"], equation=clf.equation(r), compartments=";".join(comps), lower_bound=fnum(F(r["lb"]).limit_denominator()),
        upper_bound=fnum(F(r["ub"]).limit_denominator()), reversible=r["lb"] < 0 < r["ub"], delta_elements=vec(d), delta_H=fnum(d.get("H", 0)), delta_charge=fnum(q),
        elements_in_residual=";".join(sorted(d)) or "ninguno", primary_group_234=c["primary_group"], evaluability=evaluable,
        missing_formula=";".join(nof), missing_charge=";".join(noq), generic_species=";".join(gen), odd_electron_species=";".join(odd),
        h_offset_candidates=";".join(hcand), protonation_offset_candidates=";".join(prot), twin_one_metabolite=c["twin_one_metabolite"], twins_formula_balanced=c["twins_formula_balanced"],
        twins_same_ids_balanced=c["twins_same_ids_balanced"], arith_coefficient_closes=c["arith_coefficient_closes"], arith_substitution_closes=c["arith_substitution_closes"],
        arith_multiple_of_model_met=c["arith_multiple_of_model_met"], name_incongruence=c["name_incongruence"], high_or_nonint_coef=";".join(x for x in (c["high_coef_mets"], c["nonint_coef_mets"]) if x),
        polymer_species=c["polymer_mets"], ec=c["ec"], gpr=r["gpr"], reaction_kegg=";".join(x.split("/", 1)[1] for x in r["ann"] if x.startswith("kegg.reaction/")),
        tags_234=c["tags"]))
for row in rt:
    k = row["reaction_id"]
    tw = []
    for sub in [x for x in row["arith_substitution_closes"].split(";") if "->" in x]:
        old, new = sub.split("->")
        target = frozenset((new if mm == old else mm) for mm in rxns[k]["s"] if mm not in CURRENCY)
        tw += [f"{o}({'balanceada' if balanced(o) else 'desbalanceada'})" for o in internal if o != k and frozenset(mm for mm in rxns[o]["s"] if mm not in CURRENCY) == target]
    row["substitution_twin_in_model"] = ";".join(tw)
write(f"reaction_table_{N}.tsv", rt)

# 2. Metabolitos del grupo
byformula = collections.defaultdict(list)
for mm, v in mets.items():
    if v["formula"]:
        byformula[(frozenset(v["el"].items()), v["charge"])].append(mm)
mt = []
for m in GMETS:
    s = mets[m]
    ins = [k for k in IDS if m in rxns[k]["s"]]
    uses = use.get(m, [])
    hc = [x for x in hoff if x["metabolite"] == m]
    mt.append(collections.OrderedDict(
        metabolite=m, name=s["name"], formula=s["formula"] or "", charge="" if s["charge"] is None else s["charge"], compartment=s["comp"], electron_parity=parity(m),
        generic_formula=generic(m), kegg_compound=kegg(m), id_style=clf.style(m), currency=m in CURRENCY, n_reactions_in_group=len(ins), reactions_in_group=";".join(ins),
        same_formula_and_charge=";".join(x for x in byformula.get((frozenset(s["el"].items()), s["charge"]), []) if x != m) if s["formula"] else "",
        n_internal_reactions_model=len(uses), n_internal_balanced_model=sum(1 for k in uses if balanced(k)),
        h_offset_exercise=";".join(f"{x['h_offset']}:cierra {x['n_reactions_closed']}, abre {x['n_balanced_reactions_affected']}" for x in hc)))
write("metabolites.tsv", mt)

# 3. Patrones de vector
vp = collections.defaultdict(list)
for r in rt:
    vp[(r["delta_elements"], r["delta_charge"])].append(r["reaction_id"])
pt = []
for (v, q), ks in sorted(vp.items(), key=lambda x: (-len(x[1]), x[0])):
    h, qq = F(rt[IDS.index(ks[0])]["delta_H"]), F(q)
    if v == "0":
        rel = "solo_carga"
    elif not re.fullmatch(r"H[+-]\d+", v):
        rel = "otros_elementos"
    else:
        rel = "H_igual_carga" if qq == h else ("carga_0" if qq == 0 else "otra_relacion")
    pt.append(collections.OrderedDict(delta_elements=v, delta_charge=q, H_charge_relation=rel, n_in_group=len(ks), reactions=";".join(ks),
                                      n_in_234_same_vector=sum(1 for x in info.values() if x["delta_elements"] == v and x["delta_charge"] == q)))
write("vector_patterns.tsv", pt)

# 4. Relaciones internas: metabolitos compartidos (no frecuentes) y parejas consecutivas con su balance neto
rel = []
for i, x in enumerate(IDS):
    for y in IDS[i + 1:]:
        sh = sorted((set(rxns[x]["s"]) & set(rxns[y]["s"])) - CURRENCY)
        if not sh:
            continue
        for m in sh:
            same_sign = rxns[x]["s"][m] * rxns[y]["s"][m] > 0
            n_m = sum(1 for k in IDS if m in rxns[k]["s"])
            if same_sign and (n_m > 2 or not (len(directions(x)) == 2 or len(directions(y)) == 2)):
                continue  # mismo papel en ambas ecuaciones: subproducto o sustrato común, no intermediario
            label = "consecutiva_invirtiendo" if same_sign else "consecutiva"
            for dx in (1, -1):
                for dy in (1, -1):
                    cx, cy = rxns[x]["s"][m] * dx, rxns[y]["s"][m] * dy
                    if cx > 0 > cy or cy > 0 > cx:
                        first, second, df, ds = (x, y, dx, dy) if cx > 0 else (y, x, dy, dx)
                        p, c = abs(rxns[first]["s"][m]), abs(rxns[second]["s"][m])
                        net = collections.Counter()
                        for k, sign, w in ((first, df, c), (second, ds, p)):
                            for mm, co in rxns[k]["s"].items():
                                net[mm] += sign * co * w
                        net = {mm: co for mm, co in net.items() if co}
                        dd = collections.Counter()
                        qq = F(0)
                        for mm, co in net.items():
                            for e, n in mets[mm]["el"].items():
                                dd[e] += co * n
                            qq += co * (mets[mm]["charge"] or 0)
                        key = frozenset((mm, co / max(abs(v) for v in net.values())) for mm, co in net.items() if mm != "H[c]")
                        eq = [o for o in internal if o not in GSET and frozenset((mm, co / max(abs(v) for mm2, v in rxns[o]["s"].items() if mm2 != "H[c]")) for mm, co in rxns[o]["s"].items() if mm != "H[c]") in (key, frozenset((mm, -c2) for mm, c2 in key))]
                        rel.append(collections.OrderedDict(
                            reaction_a=x, reaction_b=y, shared_metabolite=m, relation=label, producer=first, consumer=second,
                            producer_direction="directa" if df == 1 else "inversa", consumer_direction="directa" if ds == 1 else "inversa",
                            direction_allowed_by_model=dx in directions(x) and dy in directions(y), scale=f"{fnum(c)}:{fnum(p)}", net_equation=" + ".join(f"{fnum(-co)} {mm}" for mm, co in net.items() if co < 0) + " => " + " + ".join(f"{fnum(co)} {mm}" for mm, co in net.items() if co > 0),
                            net_delta_elements=vec(dd), net_delta_charge=fnum(qq), net_equivalent_in_model=";".join(f"{o}({'balanceada' if balanced(o) else 'desbalanceada'})" for o in eq)))
        if not any(r["reaction_a"] == x and r["reaction_b"] == y for r in rel):
            rel.append(collections.OrderedDict(reaction_a=x, reaction_b=y, shared_metabolite=";".join(sh), relation="comparten_metabolito", producer="", consumer="",
                                               producer_direction="", consumer_direction="", direction_allowed_by_model="", scale="", net_equation="", net_delta_elements="", net_delta_charge="", net_equivalent_in_model=""))
RCOLS = ["reaction_a", "reaction_b", "shared_metabolite", "relation", "producer", "consumer", "producer_direction", "consumer_direction", "direction_allowed_by_model", "scale", "net_equation", "net_delta_elements", "net_delta_charge", "net_equivalent_in_model"]
write("internal_relations.tsv", rel, RCOLS)

# 4b. Recorridos: componentes conexos de las relaciones consecutivas con 3 o más reacciones.
# Cada reacción se orienta una vez según las relaciones; si no hay orientación coherente se registra.
cons = [r for r in rel if r["relation"].startswith("consecutiva")]
adj = collections.defaultdict(set)
for r in cons:
    adj[r["reaction_a"]].add(r["reaction_b"]); adj[r["reaction_b"]].add(r["reaction_a"])
seen, paths = set(), []
for start in IDS:
    if start in seen or start not in adj:
        continue
    comp, stack = [], [start]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x); comp.append(x); stack += sorted(adj[x] - seen)
    if len(comp) < 3:
        continue
    comp = [k for k in IDS if k in comp]
    best = None
    for allowed_only in (True, False):
        opts = [r for r in cons if r["reaction_a"] in comp and (r["direction_allowed_by_model"] or not allowed_only)]
        orient = {}
        ok = True
        for r in opts:
            want = {r["producer"]: 1 if r["producer_direction"] == "directa" else -1, r["consumer"]: 1 if r["consumer_direction"] == "directa" else -1}
            if all(orient.get(k, v) == v for k, v in want.items()):
                orient.update(want)
        if set(orient) == set(comp):
            best = (orient, allowed_only)
            break
    if not best:
        paths.append(collections.OrderedDict(reactions=";".join(comp), orientation="sin orientación coherente", uses_disallowed_direction="", net_equation="", net_delta_elements="", net_delta_charge="", cancelled_intermediates=""))
        continue
    orient, allowed_only = best
    net = collections.Counter()
    for k in comp:
        for mm, co in rxns[k]["s"].items():
            net[mm] += orient[k] * co
    canc = sorted(mm for mm in set().union(*[set(rxns[k]["s"]) for k in comp]) if net[mm] == 0 and mm not in CURRENCY)
    net = {mm: co for mm, co in net.items() if co}
    dd, qq = collections.Counter(), F(0)
    for mm, co in net.items():
        for e, n in mets[mm]["el"].items():
            dd[e] += co * n
        qq += co * (mets[mm]["charge"] or 0)
    paths.append(collections.OrderedDict(
        reactions=";".join(comp), orientation=";".join(f"{k}:{'directa' if orient[k] == 1 else 'inversa'}" for k in comp),
        uses_disallowed_direction=any(orient[k] not in directions(k) for k in comp),
        net_equation=" + ".join(f"{fnum(-co)} {mm}" for mm, co in net.items() if co < 0) + " => " + " + ".join(f"{fnum(co)} {mm}" for mm, co in net.items() if co > 0),
        net_delta_elements=vec(dd), net_delta_charge=fnum(qq), cancelled_intermediates=";".join(canc)))
write("pathway_sums.tsv", paths, ["reactions", "orientation", "uses_disallowed_direction", "net_equation", "net_delta_elements", "net_delta_charge", "cancelled_intermediates"])

# 5. Comparadores del modelo: reacciones fuera del grupo con los mismos metabolitos no frecuentes
cmp_rows = []
for k in IDS:
    key = frozenset(m for m in rxns[k]["s"] if m not in CURRENCY)
    if not key:
        continue
    for o in internal:
        if o in GSET or o == k:
            continue
        if any(F(co).denominator != 1 for co in rxns[o]["s"].values()):
            continue  # seudorreacciones de composición con coeficientes no enteros
        ok = frozenset(m for m in rxns[o]["s"] if m not in CURRENCY)
        inter = key & ok
        if len(inter) >= max(2, len(key) - 1) and len(inter) >= 1:
            dd, qq = clf.delta(rxns[o], mets), clf.delta_q(rxns[o], mets)
            cmp_rows.append(collections.OrderedDict(reaction_id=k, comparator=o, comparator_name=rxns[o]["name"], shared_non_currency=";".join(sorted(inter)),
                                                    comparator_equation=clf.equation(rxns[o]), comparator_balanced=balanced(o), comparator_delta_elements=vec(dd),
                                                    comparator_delta_charge=fnum(qq), comparator_in_234=o in info))
write("model_comparators.tsv", cmp_rows, ["reaction_id", "comparator", "comparator_name", "shared_non_currency", "comparator_equation", "comparator_balanced", "comparator_delta_elements", "comparator_delta_charge", "comparator_in_234"])

# 6. Genes del GPR en el GFF de DSM 319
ann = {}
for l in open(GFF, encoding="utf-8"):
    c = l.rstrip("\n").split("\t")
    if l.startswith("#") or len(c) < 9 or c[2] != "CDS":
        continue
    at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
    lt = at.get("locus_tag", "")
    if lt:
        ann[lt] = (at.get("gene", ""), at.get("product", "").replace("%2C", ","))
gt = []
for k in IDS:
    for lt in sorted(set(re.findall(r"BMD_\d+", rxns[k]["gpr"]))):
        g, p = ann.get(lt, ("", ""))
        gt.append(collections.OrderedDict(reaction_id=k, locus_tag=lt, in_gff=lt in ann, gff_gene=g, gff_product=p, gpr=rxns[k]["gpr"]))
write("gene_annotation_context.tsv", gt, ["reaction_id", "locus_tag", "in_gff", "gff_gene", "gff_product", "gpr"])

# 7. Antecedentes: tablas de bloques anteriores que mencionan metabolitos o reacciones del grupo
files = []
for blk, p in PRIOR.items():
    full = os.path.join(BASE, p)
    files += [(blk, f) for f in (sorted(glob.glob(full + "/*.tsv")) if os.path.isdir(full) else [full])]
text = {f: open(f, encoding="utf-8").read() for _, f in files}
an = []
for x in GMETS + IDS:
    if x in CURRENCY:
        continue
    pat = re.compile(r"(?<![\w])" + re.escape(x) + r"(?![\w\[])")
    hits = [(b, os.path.relpath(f, BASE)) for b, f in files if pat.search(text[f])]
    if hits:
        an.append(collections.OrderedDict(item=x, kind="reaccion" if x in GSET else "metabolito", n_tables=len(hits), blocks=";".join(sorted({b.split("_")[0] for b, _ in hits})),
                                          tables=";".join(sorted({t for _, t in hits}))))
write("antecedent_mentions.tsv", an, ["item", "kind", "n_tables", "blocks", "tables"])

# 8. Registro
ins = [CLASS, ASSIGN, HOFF, GFF, clf.SBML]
log = [f"grupo {a.group} ({ROWS[0]['group_name']}); carpeta {ROWS[0]['folder']}",
       f"reacciones {len(IDS)} (declaradas {N}); únicas {len(set(IDS))}",
       f"metabolitos {len(GMETS)}; frecuentes excluidos de relaciones {sorted(set(GMETS) & CURRENCY)}",
       f"evaluabilidad {dict(collections.Counter(r['evaluability'] for r in rt))}",
       f"vectores distintos {len(pt)}; relación H-carga {dict(collections.Counter(p['H_charge_relation'] for p in pt))}",
       f"especies con paridad impar {sorted({m for r in rt for m in r['odd_electron_species'].split(';') if m})}",
       f"relaciones internas {len(rel)} (consecutivas {sum(1 for r in rel if r['relation'].startswith('consecutiva'))})",
       f"recorridos de 3 o más reacciones {len(paths)}",
       f"comparadores del modelo {len(cmp_rows)} (balanceados {sum(1 for r in cmp_rows if r['comparator_balanced'])})",
       f"genes del GPR {len(gt)} (en el GFF {sum(1 for r in gt if r['in_gff'])})",
       f"antecedentes {len(an)} elementos mencionados en tablas previas",
       "entradas (sha256):"] + [f"  {p} {hashlib.sha256(open(p, 'rb').read()).hexdigest()}" for p in ins] + [
       f"tablas no generadas por no tener filas: {EMPTY or 'ninguna'}",
       f"entorno: Python {platform.python_version()}; sin consultas de red"]
open(os.path.join(OUT, "characterization_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log[:10]))
