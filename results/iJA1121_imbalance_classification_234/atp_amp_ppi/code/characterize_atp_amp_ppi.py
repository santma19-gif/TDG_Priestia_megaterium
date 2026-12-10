#!/usr/bin/env python3
"""Caracterización preliminar del bloque ATP -> AMP + PPI de iJA1121.

Sin consultas de red. Lee el SBML, la clasificación existente, el GFF de DSM 319 y respuestas ya archivadas en cdp/.
Los recálculos son aritméticos: no modifican ni corrigen el modelo.
Ejecutar desde la raíz del repositorio. La carpeta de salida debe estar vacía o no existir.
"""
import argparse, collections, csv, hashlib, importlib.util, json, os, re, sys
from fractions import Fraction as F
BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "atp_amp_ppi")
sys.dont_write_bytecode = True
ap = argparse.ArgumentParser(); ap.add_argument("--outdir", default=os.path.join(HERE, "tables")); ARGS = ap.parse_args(); OUT = ARGS.outdir
if os.path.isdir(OUT) and os.listdir(OUT): sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)
spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec); spec.loader.exec_module(clf)
E = clf.elements
SIGS = ("+AMP[c]|+PPI[c]|-ATP[c]|-DALA[c]", "+AMP[c]|+PPI[c]|-ATP[c]|-LYS[c]")
if hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest() != clf.EXPECTED_SHA256: sys.exit("SBML distinto del evaluado.")
def fmt(v):
    return "".join(f"{e}{'' if v[e] == 1 else fmtn(v[e])}" for e in sorted(v) if v[e])
def fmtn(x):
    return str(int(x)) if F(x).denominator == 1 else str(float(x))
def write(n, rows):
    with open(os.path.join(OUT, n), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(list(rows[0].keys()))
        for r in rows: w.writerow(list(r.values()))
mets, rxns = clf.load_model(clf.SBML)
classified = list(csv.DictReader(open(os.path.join(BASE, "tables", "reaction_classification_234.tsv"), encoding="utf-8"), delimiter="\t"))
info = {r["reaction_id"]: r for r in classified}
group = sorted(r["reaction_id"] for r in classified if r["currency_signature"] in SIGS)
if len(group) != 19: sys.exit(f"Se esperaban 19 y hay {len(group)}")
boundary = {k for k, r in rxns.items() if len(r["s"]) == 1}
internal = [k for k in rxns if k not in boundary and k != "biomass"]
for k in internal:
    r = rxns[k]; r["delta"] = clf.delta(r, mets) if all(mets[m]["el"] for m in r["s"]) else None; r["dq"] = clf.delta_q(r, mets)
CORE = {"ATP[c]", "AMP[c]", "PPI[c]", "H[c]"}
RES = {"LYS[c]": (collections.Counter(E("C6H14N2O")), F(2), "lisilo con ambas aminas protonadas"), "DALA[c]": (collections.Counter(E("C3H5NO")), F(0), "D-alanilo con amina neutra")}
def alt(r, chg=None):
    chg = chg or {}
    return sum(c * chg.get(m, mets[m]["charge"] or 0) for m, c in r["s"].items())
out = []
for k in group:
    r = rxns[k]; d = r["delta"]; n = -r["s"]["ATP[c]"]
    aa = "LYS[c]" if "LYS[c]" in r["s"] else "DALA[c]"
    acc = next(m for m, c in r["s"].items() if c < 0 and m not in CORE | {aa}); prod = next(m for m, c in r["s"].items() if c > 0 and m not in CORE)
    res0, qres, label = RES[aa]
    diff = collections.Counter(mets[prod]["el"]); diff.subtract(mets[acc]["el"])
    per = {e: F(x) / n for e, x in diff.items() if x}
    exp = collections.Counter(mets[acc]["el"])
    for e, a in res0.items(): exp[e] += n * a
    exp_q = (mets[acc]["charge"] or 0) + n * qres
    hc = r["s"].get("H[c]", F(0))
    sub = "Lys_PG" if aa == "LYS[c]" else ("DAla_WTA_n45" if n == 45 else ("DAla_LTA_n24_variante" if hc != 0 else "DAla_LTA_n24"))
    fam = "PG con acilos lineales" if acc in ("cpd15536[c]", "cpd15538[c]", "cpd15540[c]") else ("PG con acilos ramificados" if aa == "LYS[c]" else "polímero de glicerofosfato")
    ionised = (d.get("H") == -n and r["dq"] == -n) if aa == "DALA[c]" else ""
    out.append(collections.OrderedDict(
        reaction_id=k, subgroup=sub, acceptor_family=fam, name=r["name"], equation=clf.equation(r), direction="reversible" if r["lb"] < 0 < r["ub"] else "irreversible",
        amino_acid=aa, units_atp=int(n), h_coefficient_net=fmtn(hc), delta_elements=clf.fmt_vector(d), delta_charge=clf.fmt_num(r["dq"]), delta_H_per_atp=fmtn(F(d["H"]) / n), delta_H_equals_delta_charge=d.get("H") == r["dq"] and set(d) == {"H"},
        acceptor=acc, acceptor_formula=mets[acc]["formula"], acceptor_charge=mets[acc]["charge"], product=prod, product_name=mets[prod]["name"], product_formula=mets[prod]["formula"], product_charge=mets[prod]["charge"],
        residue_per_unit=fmt(per) if all(F(x).denominator == 1 for x in per.values()) else str({e: float(x) for e, x in per.items()}), residue_expected=fmt(res0), residue_matches=per == dict(res0), residue_model=label,
        expected_product_from_acceptor=fmt(exp), expected_product_charge=fmtn(exp_q), product_formula_matches_expected=dict(+exp) == dict(+collections.Counter(mets[prod]["el"])), product_charge_matches_expected=(mets[prod]["charge"] or 0) == exp_q,
        delta_charge_with_ATP_minus4_PPI_minus3=clf.fmt_num(alt(r, {"ATP[c]": -4, "PPI[c]": -3})),
        arithmetic_net_H_closes=set(d) == {"H"} and d["H"] == r["dq"], arithmetic_product_protonation_closes_mass_and_charge=ionised,
        ec=info[k]["ec"], gpr=info[k]["gpr"], preliminary_status="Sin contraste externo"))
write("reaction_table_19.tsv", out)

mset = sorted({m for k in group for m in rxns[k]["s"]})
write("metabolites.tsv", [collections.OrderedDict(metabolite=m, name=mets[m]["name"], formula=mets[m]["formula"], charge=mets[m]["charge"], compartment=mets[m]["comp"], annotation=";".join(mets[m]["ann"]), n_reactions_in_block=sum(1 for k in group if m in rxns[k]["s"]), electrons=sum(clf.Z[e] * n for e, n in mets[m]["el"].items()) - (mets[m]["charge"] or 0) if set(mets[m]["el"]) <= set(clf.Z) else "") for m in mset])

ctrl = []
for k in internal:
    r = rxns[k]
    if k in group or not {"ATP[c]", "AMP[c]", "PPI[c]"} <= set(r["s"]): continue
    ctrl.append(collections.OrderedDict(reaction_id=k, name=r["name"], equation=clf.equation(r), delta_elements=clf.fmt_vector(r["delta"]) if r["delta"] is not None else "sin_formula", delta_charge=clf.fmt_num(r["dq"]), h_coefficient_net=fmtn(r["s"].get("H[c]", F(0))), in_234=k in info, signature=info.get(k, {}).get("currency_signature", ""), ec=";".join(x.split("/", 1)[1] for x in r["ann"] if x.startswith("ec-code/")), delta_charge_ATP_minus4_PPI_minus3=clf.fmt_num(alt(r, {"ATP[c]": -4, "PPI[c]": -3})), bond_class={"6.1": "aminoacil", "6.2": "tioéster", "6.3": "amida o C-N"}.get(".".join(next((x.split("/", 1)[1] for x in r["ann"] if x.startswith("ec-code/")), "").split(".")[:2]), "")))
write("internal_comparators.tsv", ctrl)

CDP = os.path.join(BASE, "cdp")
arch = []
for folder, source, ident, purpose in [("raw", "chebi", "33019", "PPI(3-)"), ("raw", "bigg_universal_met", "ppi", "PPI en BiGG"), ("raw_supplement", "bigg_universal_met", "atp", "ATP en BiGG"), ("raw_supplement", "bigg_universal_met", "amp", "AMP en BiGG"), ("raw_supplement", "bigg_universal_met", "ala__D", "D-alanina en BiGG"), ("raw_supplement", "bigg_universal_rxn", "LIPO3S24_BS", "LTA con D-Ala en iYO844"), ("raw_supplement", "bigg_universal_rxn", "TECA2S", "WTA con D-Ala en iSB619")]:
    x = next(y for y in csv.DictReader(open(os.path.join(CDP, folder, "manifest.tsv"), encoding="utf-8"), delimiter="\t") if y["source"] == source and y["identifier"] == ident)
    arch.append(collections.OrderedDict(batch="cdp/" + folder, source=source, identifier=ident, purpose=purpose, url=x["url"], retrieved_utc=x["retrieved_utc"], http_status=x["http_status"], sha256=x["sha256"], file_matches_manifest=hashlib.sha256(open(os.path.join(CDP, folder, x["file"]), "rb").read()).hexdigest() == x["sha256"]))
write("archived_pertinent_queries.tsv", arch)

def bigg_rx(name):
    p = os.path.join(CDP, "raw_supplement"); rj = json.load(open(os.path.join(p, f"bigg_universal_rxn__{name}.json"), encoding="utf-8"))
    v = collections.Counter(); q = F(0)
    for x in rj["metabolites"]:
        mj = json.load(open(os.path.join(p, f"bigg_universal_met__{x['bigg_id']}.json"), encoding="utf-8")); s = F(str(x["stoichiometry"]))
        for e, a in E(mj["formulae"][0]).items(): v[e] += s * a
        q += s * (mj["charges"][-1] if mj["charges"] else 0)
    return collections.OrderedDict(reaction=name, name=rj["name"], equation=rj["reaction_string"].replace("&#8652;", "<=>"), elemental_delta=clf.fmt_vector({e: x for e, x in v.items() if x}), charge_delta=fmtn(q), models=";".join(m["bigg_id"] for m in rj["models_containing_reaction"]))
write("archived_bigg_reactions.tsv", [bigg_rx("LIPO3S24_BS"), bigg_rx("TECA2S")])

gff = "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"
genes = []
pat = re.compile(r"\bdlt[A-E]\b|\bmprF\b|\blysS\b|D-alanine--|D-alanyl carrier|D-alanyl-lipoteichoic|D-alanyl transfer|lysylphosphatidylglycerol|lysyltransferase|multiple peptide resistance|lysyl-tRNA|lysine--tRNA|phosphoribitol", re.I)
for l in open(gff, encoding="utf-8"):
    if l.startswith("#"): continue
    c = l.rstrip("\n").split("\t")
    if len(c) < 9 or c[2] != "CDS": continue
    at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
    prod = at.get("product", "").replace("%2C", ","); tag = at.get("locus_tag", "")
    if tag == "BMD_5108" or pat.search(prod) or pat.search(at.get("gene", "")):
        genes.append(collections.OrderedDict(locus_tag=tag, gene=at.get("gene", ""), product=prod, in_model_gpr_of_block=tag == "BMD_5108"))
write("gene_annotation_context.tsv", genes or [collections.OrderedDict(locus_tag="", gene="", product="sin coincidencias", in_model_gpr_of_block="")])
extra = []
for m in mets:
    if re.search(r"tRNA|carrier|DltC", mets[m]["name"], re.I) and re.search(r"lys|ala", mets[m]["name"], re.I): extra.append(m)
lys_trna = sorted(m for m in mets if re.search(r"lys.*tRNA|tRNA.*lys", mets[m]["name"], re.I))
all_trna = sorted(m for m in mets if "tRNA" in mets[m]["name"])
log = ["reacciones %d" % len(out), "subgrupos %s" % dict(collections.Counter(x["subgroup"] for x in out)),
       "firma_H_igual_carga %d" % sum(1 for x in out if x["delta_H_equals_delta_charge"]), "residuo_correcto %d" % sum(1 for x in out if x["residue_matches"]),
       "producto_coincide_formula %d" % sum(1 for x in out if x["product_formula_matches_expected"]), "producto_coincide_carga %d" % sum(1 for x in out if x["product_charge_matches_expected"]),
       "delta_carga_cambia_con_ATP_PPI %d" % sum(1 for x in out if x["delta_charge_with_ATP_minus4_PPI_minus3"] != x["delta_charge"]),
       "comparadores %d balanceados_masa %d" % (len(ctrl), sum(1 for x in ctrl if x["delta_elements"] == "0")),
       "metabolitos_lys_tRNA %s" % lys_trna, "metabolitos_tRNA %s" % all_trna, "metabolitos_ala_carrier_tRNA %s" % extra]
open(os.path.join(OUT, "characterization_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
