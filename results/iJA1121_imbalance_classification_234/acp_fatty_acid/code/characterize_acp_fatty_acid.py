#!/usr/bin/env python3
"""Caracterización interna del grupo G1: síntesis de ácidos grasos y cofactores con ACP (20 reacciones).

Fase 1 (pasos 1-4). Sin consultas de red. Lee el SBML, la clasificación de las 234 reacciones, el GFF de DSM 319
y, como reutilización trazada, las respuestas KEGG ya archivadas por el bloque Acil-CoA y ACP.
Los cálculos son aritméticos: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio. La carpeta de salida debe estar vacía o no existir.
"""
import argparse, collections, csv, hashlib, importlib.util, os, platform, re, sys
from fractions import Fraction as F

BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "acp_fatty_acid")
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
SBML_SHA = hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest()
if SBML_SHA != clf.EXPECTED_SHA256:
    sys.exit("SBML distinto del evaluado.")

G1 = "bm00682 bm00683 bm01535 bm01536 bm01537 bm01539 bm01540 bm01516 bm01517 bm01519 bm01520 bm01559 bm01542 bm01543 bm01545 bm01546 bm01547 bm00688 bm00689 bm00696".split()
CLASS = os.path.join(BASE, "tables", "reaction_classification_234.tsv")
GFF = "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"
KEGG_ARCH = os.path.join(BASE, "acyl_coa_acp", "external", "raw_round2")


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
assert all(k in info and info[k]["primary_group"] == "ACP_fragmento" for k in G1), "G1 no coincide con ACP_fragmento"
assert sorted(G1) == sorted(k for k, r in info.items() if r["primary_group"] == "ACP_fragmento"), "ACP_fragmento no son exactamente las 20 de G1"
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass" and all(mets[m]["el"] for m in rxns[k]["s"])]

# Paso 1-2. Formas de ACP: expandida (con fosfopanteteína, N2 P1 R S) o abreviada (acilo-S-R, sin N ni P).
ACP_NAME = re.compile(r"ACP|\[acp\]|acyl-carrier|acyl carrier", re.I)


def form(m):
    el = mets[m]["el"] or {}
    if not (ACP_NAME.search(mets[m]["name"] or "") or m.endswith("ACP[c]")) or "R" not in el:
        return None
    if el.get("N", 0) >= 2 and el.get("P", 0) >= 1 and el.get("S", 0) >= 1:
        return "expandida"
    if el.get("S", 0) >= 1 and not el.get("N") and not el.get("P"):
        return "abreviada"
    return "otra"


FORM = {m: form(m) for m in mets if form(m)}
FRAG = collections.Counter(mets["ACP[c]"]["el"])
FRAG.subtract({"H": 1, "S": 1, "R": 1})
FRAG = +FRAG  # C11H20N2O7P: lo que la forma expandida añade a la abreviada
FRAG_TXT = "".join(f"{e}{FRAG[e]}" for e in sorted(FRAG))


def n_expanded(k):
    return sum(F(c) for m, c in rxns[k]["s"].items() if FORM.get(m) == "expandida")


def has_form(k, f):
    return any(FORM.get(m) == f for m in rxns[k]["s"])


def residual(k):
    d = collections.Counter(clf.delta(rxns[k], mets))
    n = n_expanded(k)
    for e, x in FRAG.items():
        d[e] -= n * x
    return {e: x for e, x in d.items() if x}, n


CHAIN = [("octadec", 18), ("hexadec", 16), ("tetradec", 14), ("dodec", 12), ("undec", 11), ("dec", 10), ("oct", 8), ("hept", 7), ("hex", 6), ("pent", 5), ("acetoacetyl", 4), ("but", 4), ("acetyl", 2), ("malonyl", 3), ("glutaryl", 5), ("pimeloyl", 7), ("lipoyl", 8)]


def chain(text, reaction_name=False):
    """Longitud de cadena aproximada por nombre. En nombres de reacción usa la anotación (c16:0) o el primer segmento."""
    s = (text or "").lower()
    if reaction_name:
        m = re.search(r"\((?:n-)?c(\d+):0\)", s)
        if m:
            return f"c{m.group(1)}:0", int(m.group(1))
        s = s.split("|")[0]
    s = s.replace("decarboxylat", "")
    for tok, n in CHAIN:
        if tok in s:
            return tok, n
    return None, None


def subgroup(k):
    s = rxns[k]["s"]
    if "SAM[c]" in s:
        return "SG4_lipoato"
    if any(m in s for m in ("MMEACP[c]", "GMEACP[c]", "PMEACP[c]", "C20374[c]", "C20378[c]")):
        return "SG3_biotina_esteres_metilicos"
    if "MALACP[c]" in s:
        return "SG1_condensacion_cadena_recta"
    return "SG2_enoil_reductasa_cadena_recta"


products = {}
for line in open(GFF, encoding="utf-8"):
    if line.startswith("#"):
        continue
    c = line.rstrip("\n").split("\t")
    if len(c) >= 9 and c[2] == "CDS":
        at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        if at.get("locus_tag"):
            products[at["locus_tag"]] = (at.get("gene", ""), at.get("product", "").replace("%2C", ","))


def kegg_archived(cid):
    p = os.path.join(KEGG_ARCH, f"kegg_compound__{cid}.txt")
    if not os.path.exists(p):
        return None
    m = re.search(r"FORMULA\s+(\S+)", open(p, encoding="utf-8").read())
    return m.group(1) if m else None


TRANSF = {
    "SG1_condensacion_cadena_recta": "Condensación de acil-ACP con malonil-ACP a 3-oxoacil-ACP y CO2 (KAS)",
    "SG2_enoil_reductasa_cadena_recta": "Reducción de trans-2-enoil-ACP a acil-ACP (enoil-ACP reductasa)",
    "SG3_biotina_esteres_metilicos": "Elongación de ésteres metílicos de acil-ACP en la síntesis del pimeloílo de la biotina",
    "SG4_lipoato": "Inserción de dos azufres en octanoil-ACP para formar lipoil-ACP (enzima SAM radical)",
}

# Pasos 1-3. Tabla individual.
rows = []
for k in G1:
    r, row = rxns[k], info[k]
    res, n = residual(k)
    exp = [m for m in r["s"] if FORM.get(m) == "expandida"]
    abr = [m for m in r["s"] if FORM.get(m) == "abreviada"]
    genes = sorted(set(re.findall(r"BMD_\d+", row["gpr"])))
    tok, nchain = chain(r["name"], reaction_name=True)
    chains = sorted({chain(mets[m]["name"])[1] for m in exp + abr if chain(mets[m]["name"])[1]})
    rows.append(collections.OrderedDict(
        reaction_id=k, subgroup=subgroup(k), name=r["name"], equation=clf.equation(r),
        compartment=";".join(sorted({mets[m]["comp"] for m in r["s"]})), direction="reversible" if r["lb"] < 0 < r["ub"] else "irreversible",
        delta_elements=row["delta_elements"], delta_charge=row["delta_charge"],
        coefficients=";".join(f"{m}:{fnum(c)}" for m, c in r["s"].items()),
        acp_expanded_species=";".join(f"{m}({fnum(r['s'][m])})" for m in exp), acp_abbreviated_species=";".join(f"{m}({fnum(r['s'][m])})" for m in abr),
        net_expanded_coefficient=fnum(n), fragment=FRAG_TXT, residual_after_fragment=vec(res), residual_charge=row["delta_charge"],
        abbreviated_charges=";".join(f"{m}:{mets[m]['charge']}" for m in abr), cofactors=";".join(m for m in r["s"] if m in ("NADH[c]", "NAD[c]", "NADPH[c]", "NADP[c]", "H[c]", "CO2[c]", "SAM[c]", "SULDO[c]")),
        ec=row["ec"], gpr=row["gpr"], gene_products=" | ".join(f"{g}: {products.get(g, ('', 'sin CDS'))[1]}" for g in genes) or "sin GPR",
        name_chain_token=tok or "", name_chain_length=nchain or "", equation_chain_lengths=";".join(str(x) for x in chains), name_matches_equation_chain=(nchain in chains) if nchain else "",
        substitution_closure_in_classification=row["arith_substitution_closes"], apparent_transformation=TRANSF[subgroup(k)], evidence_status="Sin contraste externo",
    ))
write("reaction_table_20.tsv", rows)

# Paso 1. Metabolitos de G1.
species = sorted({m for k in G1 for m in rxns[k]["s"]})
kegg_id = lambda m: next((a.split("/", 1)[1] for a in mets[m]["ann"] if a.startswith("kegg.compound/")), "")
met_rows = []
for m in species:
    kid = kegg_id(m)
    kf = kegg_archived(kid) if kid else None
    met_rows.append(collections.OrderedDict(
        metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], acp_form=FORM.get(m, ""), kegg_id_sbml=kid,
        kegg_formula_archived=kf or "", formula_equals_archived_kegg=(collections.Counter(E(kf)) == collections.Counter(mets[m]["el"])) if kf else "",
        kegg_source="acyl_coa_acp/external/raw_round2 (reutilizado; observación Q14)" if kf else "",
        n_g1_reactions=sum(1 for k in G1 if m in rxns[k]["s"]), n_internal_reactions=sum(1 for k in internal if m in rxns[k]["s"]),
    ))
write("metabolites.tsv", met_rows)

# Paso 3. Formas de ACP en todo el modelo.
survey = []
for k in internal:
    s = rxns[k]["s"]
    if not any(m in FORM for m in s):
        continue
    d = clf.delta(rxns[k], mets)
    bal = not any(d.values())
    n = n_expanded(k)
    cat = "mixta" if has_form(k, "expandida") and has_form(k, "abreviada") else ("solo_expandida" if has_form(k, "expandida") else ("solo_abreviada" if has_form(k, "abreviada") else "otra"))
    res, _ = residual(k)
    survey.append(collections.OrderedDict(
        reaction_id=k, form_category=cat, net_expanded_coefficient=fnum(n), mass_balanced=bal, delta_elements=vec(d), residual_after_fragment=vec(res),
        in_234=k in info, in_g1=k in G1, primary_group=info.get(k, {}).get("primary_group", "balanceada" if bal else ("7_criticas" if k in clf.CRITICAL else "")), equation=clf.equation(rxns[k]),
    ))
write("acp_form_survey.tsv", survey)

# Paso 3. Ciclos de elongación de cadena recta: KAS de G1 -> intermedios abreviados -> enoil reductasa de G1.
touch = collections.defaultdict(list)
for k in internal:
    for m in rxns[k]["s"]:
        touch[m].append(k)


def oriented(k, consumed):
    """Signo con el que la reacción consume la especie: +1 en el sentido escrito, -1 si debe invertirse."""
    return 1 if rxns[k]["s"][consumed] < 0 else -1


cycles = []
MAX_STEPS = 14  # pasos máximos por recorrido desde la condensación hasta la primera especie expandida
KAS = [k for k in G1 if "MALACP[c]" in rxns[k]["s"]]
for kas in KAS:
    oxo = next(m for m, c in rxns[kas]["s"].items() if c > 0 and FORM.get(m) == "abreviada")
    paths, frontier = [], [([(kas, 1)], oxo)]
    while frontier:
        path, cur = frontier.pop()
        if len(path) > MAX_STEPS:
            continue
        for k in touch[cur]:
            if k in [x for x, _ in path]:
                continue
            sg = oriented(k, cur)
            if sg == -1 and not rxns[k]["lb"] < 0:
                continue
            nxt = [m for m, c in rxns[k]["s"].items() if c * sg > 0 and FORM.get(m) in ("abreviada", "expandida") and m != "ACP[c]"]
            for m in nxt:
                if FORM[m] == "expandida":
                    paths.append(path + [(k, sg)])
                else:
                    frontier.append((path + [(k, sg)], m))
    for pp in sorted(paths):
        p = [k for k, _ in pp]
        s = collections.Counter()
        for k, sg in pp:
            for m, c in rxns[k]["s"].items():
                s[m] += sg * c
        v, q = collections.Counter(), F(0)
        for m, c in s.items():
            for e, x in mets[m]["el"].items():
                v[e] += c * x
            q += c * (mets[m]["charge"] or 0)
        cycles.append(collections.OrderedDict(
            start_reaction=kas, reactions=";".join(f"{k}{'' if sg == 1 else '(inversa)'}" for k, sg in pp), end_species=next(m for m, c in s.items() if c > 0 and FORM.get(m) == "expandida" and m != "ACP[c]"), steps_balanced=";".join(f"{k}:{not any(clf.delta(rxns[k], mets).values())}" for k in p),
            g1_reactions_in_cycle=";".join(k for k in p if k in G1), cycle_delta_elements=vec(v), cycle_delta_charge=fnum(q),
        ))
write("elongation_cycles.tsv", cycles)

# Paso 3. Nombres frente a ecuaciones (observación; la pregunta Q08 del bloque Acil sigue abierta).
names = []
for k in G1:
    tok, n = chain(rxns[k]["name"], reaction_name=True)
    found = []
    for off in range(-4, 5):
        kk = "bm%05d" % (int(k[2:]) + off)
        if kk in rxns and n and n in {chain(mets[m]["name"])[1] for m in rxns[kk]["s"] if m in FORM}:
            found.append(off)
    names.append(collections.OrderedDict(reaction_id=k, name=rxns[k]["name"], name_chain_token=tok or "", name_chain_length=n or "", own_equation_matches=0 in found, offsets_with_matching_chain=";".join(str(x) for x in found)))
write("name_check.tsv", names)

# Paso 4. Sustituciones aritméticas registradas en la clasificación: ¿misma especie o isómero?
subs = []
for k in G1:
    for pair in filter(None, info[k]["arith_substitution_closes"].split(";")):
        a, b = pair.split("->")
        subs.append(collections.OrderedDict(reaction_id=k, replaced=a, candidate=b, replaced_name=mets[a]["name"], candidate_name=mets[b]["name"],
                                            same_formula_after_fragment=collections.Counter(mets[b]["el"]) == collections.Counter(mets[a]["el"]) + FRAG,
                                            candidate_is_branched=bool(re.search(r"methyl", mets[b]["name"], re.I)), replaced_is_branched=bool(re.search(r"methyl", mets[a]["name"], re.I))))
write("substitution_check.tsv", subs)

# Paso 3. Reductasas duplicadas NADH/NADPH sobre el mismo sustrato.
dup = collections.defaultdict(list)
for k in G1:
    if subgroup(k) == "SG2_enoil_reductasa_cadena_recta":
        sub = next(m for m, c in rxns[k]["s"].items() if c < 0 and FORM.get(m) == "abreviada")
        dup[sub].append(k)
write("reductase_pairs.tsv", [collections.OrderedDict(substrate=s, substrate_name=mets[s]["name"], reactions=";".join(v), cofactors=";".join("NADH" if "NADH[c]" in rxns[k]["s"] else "NADPH" for k in v), ec=";".join(info[k]["ec"] for k in v), gpr=";".join(info[k]["gpr"] or "sin GPR" for k in v)) for s, v in sorted(dup.items())])

gene_rows = [collections.OrderedDict(locus_tag=g, gene=products.get(g, ("", ""))[0], product=products.get(g, ("", "sin CDS"))[1], reactions=";".join(k for k in G1 if g in info[k]["gpr"])) for g in sorted({g for k in G1 for g in re.findall(r"BMD_\d+", info[k]["gpr"])})]
write("gene_annotation_context.tsv", gene_rows)

cat = collections.Counter((x["form_category"], x["net_expanded_coefficient"] != "0", x["mass_balanced"]) for x in survey)
pred_ok = [x for x in rows if x["residual_after_fragment"] == "0"]
log = [
    f"comando: python3 -I -B {' '.join(sys.argv)}", f"python {platform.python_version()}", f"sbml {clf.SBML} sha256 {SBML_SHA}",
    f"clasificacion {CLASS} sha256 {hashlib.sha256(open(CLASS, 'rb').read()).hexdigest()}", f"gff {GFF} sha256 {hashlib.sha256(open(GFF, 'rb').read()).hexdigest()}",
    f"kegg_archivado {KEGG_ARCH} (reutilizado, sin consultas nuevas)",
    "reacciones %d unicas %d" % (len(rows), len({x['reaction_id'] for x in rows})),
    "subgrupos %s" % dict(collections.Counter(x["subgroup"] for x in rows)),
    "fragmento %s" % FRAG_TXT,
    "especies_ACP_modelo %s" % dict(collections.Counter(FORM.values())),
    "vectores %s" % sorted(collections.Counter((x["delta_elements"], x["delta_charge"]) for x in rows).items()),
    "residuo_cero_tras_fragmento %d de 20: %s" % (len(pred_ok), [x["reaction_id"] for x in pred_ok]),
    "residuos_no_cero %s" % [(x["reaction_id"], x["residual_after_fragment"], x["delta_charge"]) for x in rows if x["residual_after_fragment"] != "0"],
    "encuesta_modelo (categoria, neto_expandido_distinto_de_0, masa_balanceada) %s" % sorted(cat.items(), key=str),
    "mixtas_netas_no_cero_y_no_G1 %s" % [x["reaction_id"] for x in survey if x["net_expanded_coefficient"] != "0" and not x["in_g1"]],
    "ciclos %d balanceados %d (limite %d pasos); inicios %s" % (len(cycles), sum(1 for x in cycles if x["cycle_delta_elements"] == "0" and x["cycle_delta_charge"] == "0"), MAX_STEPS, dict(collections.Counter(x["start_reaction"] for x in cycles))),
    "G1_cubiertas_por_algun_ciclo %s" % sorted({k for x in cycles for k in x["g1_reactions_in_cycle"].split(";")}),
    "nombres_con_cadena_en_desfase_+1 %d de %d con token" % (sum(1 for x in names if "1" in x["offsets_with_matching_chain"].split(";")), sum(1 for x in names if x["name_chain_length"])),
    "nombres_coinciden_propia_ecuacion %d de 20" % sum(1 for x in names if x["own_equation_matches"]),
    "kegg_archivado_coincide %d de %d con archivo" % (sum(1 for x in met_rows if x["formula_equals_archived_kegg"] is True), sum(1 for x in met_rows if x["kegg_formula_archived"])),
    "sustituciones %d candidato_ramificado_y_original_lineal %d" % (len(subs), sum(1 for x in subs if x["candidate_is_branched"] and not x["replaced_is_branched"])),
]
open(os.path.join(OUT, "characterization_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
