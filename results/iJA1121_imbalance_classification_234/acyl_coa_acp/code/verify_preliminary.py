#!/usr/bin/env python3
"""Comprobaciones finales de la caracterización del bloque Acil-CoA y ACP.

Uso, desde la raíz del repositorio: verify_preliminary.py RERUN1 RERUN2
RERUN1 y RERUN2 son dos ejecuciones independientes del script de caracterización en carpetas externas.
"""
import csv, filecmp, hashlib, importlib.util, os, re, sys

B = "results/iJA1121_imbalance_classification_234"
A = os.path.join(B, "acyl_coa_acp")
T = os.path.join(A, "tables")
sys.dont_write_bytecode = True
rerun1, rerun2 = sys.argv[1], sys.argv[2]
out, fails = [], 0


def check(label, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    out.append(f"{'OK' if ok else 'FALLO'}\t{label}\t{detail}")


def R(n, base=T):
    return list(csv.DictReader(open(os.path.join(base, n), encoding="utf-8"), delimiter="\t"))


spec = importlib.util.spec_from_file_location("clf", os.path.join(B, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clf)
mets, rxns = clf.load_model(clf.SBML)

table = R("reaction_table_24.tsv")
ids = [x["reaction_id"] for x in table]
classified = {x["reaction_id"]: x for x in R("reaction_classification_234.tsv", os.path.join(B, "tables"))}
fam = {x["currency_signature"]: x["reactions"].split(";") for x in R("currency_signature_families.tsv", os.path.join(B, "tables"))}
expected = set(fam["+COA[c]"]) | set(fam["+ACP[c]|-COA[c]"])
check("24_reacciones", len(ids) == 24, str(len(ids)))
check("sin_duplicados", len(set(ids)) == 24)
check("coinciden_con_familias_de_firma", set(ids) == expected)
check("coinciden_con_clasificacion", set(ids) == {k for k, x in classified.items() if x["currency_signature"] in ("+COA[c]", "+ACP[c]|-COA[c]")})
check("sin_solape_con_ACP_fragmento", not (set(ids) & {k for k, x in classified.items() if x["primary_group"] == "ACP_fragmento"}))

check("ecuaciones_reproducibles", all(x["equation"] == clf.equation(rxns[x["reaction_id"]]) == classified[x["reaction_id"]]["equation"] for x in table))
check("balance_elemental_reproducible", all(x["delta_elements"] == clf.fmt_vector(clf.delta(rxns[x["reaction_id"]], mets)) == classified[x["reaction_id"]]["delta_elements"] for x in table))
check("balance_de_carga_reproducible", all(x["delta_charge"] == clf.fmt_num(clf.delta_q(rxns[x["reaction_id"]], mets)) == classified[x["reaction_id"]]["delta_charge"] for x in table))
pred = [x["prediction_matches_observed"] for x in table]
check("prediccion_22_de_22", pred.count("True") == 22 and pred.count("False") == 0, f"{pred.count('True')} True")

sub = R("subgroups.tsv")
members = [i for x in sub for i in x["reactions"].split(";")]
check("subgrupos_particion", sorted(members) == sorted(ids) and sum(int(x["n"]) for x in sub) == 24)
check("subgrupo_tabla_igual_subgrupos", all(next(s["subgroup"] for s in sub if x["reaction_id"] in s["reactions"].split(";")) == x["subgroup"] for x in table))
reps = R("representative_reactions.tsv")
check("representativas_validas", all(x["reaction_id"] in ids for x in reps) and len({x["reaction_id"] for x in reps}) == len(reps), str(len(reps)))
check("representativas_cubren_subgrupos", {x["subgroup"] for x in reps} == {x["subgroup"] for x in sub})
check("sin_nivel_de_evidencia", all(x["evidence_status"] == "Sin contraste externo" for x in table + reps + sub))
questions = R("open_questions.tsv")
qids = set(re.findall(r"bm\d{5}", " ".join(x["affected_reactions"] for x in questions)))
check("preguntas_reacciones_validas", qids <= set(ids), str(sorted(qids - set(ids))))

rep = open(os.path.join(A, "preliminary_report.md"), encoding="utf-8").read()
check("informe_cita_todas_las_representativas", all(f"`{x['reaction_id']}`" in rep for x in reps))
check("informe_numero_representativas", f"Se seleccionan {len(reps)} de las 24" in rep)
for x in sub:
    code, n = x["subgroup"].split("_")[0], x["n"]
    check(f"informe_{code}_n", re.search(rf"\| {code} [^|]+\| {n} \|", rep) is not None)
for s, frag in zip(R("arithmetic_scenarios.tsv"), ("E1", "E2", "E3")):
    pat = rf"\| {frag}:[^|]+\| {s['n_block_closed_mass_and_charge']} \| {s['n_other_reactions_mass_balance_lost']} \| {s['n_other_reactions_mass_balance_gained']}"
    check(f"informe_escenario_{frag}", re.search(pat, rep) is not None)
vec = {(x["delta_elements"], x["delta_charge"]) for x in table}
check("informe_11_vectores", len(vec) == 11 and "Hay 11 vectores distintos" in rep)
log = open(os.path.join(T, "characterization_log.txt"), encoding="utf-8").read()
check("informe_comparadores", "comparadores_prediccion_coincide 14 de 14" in log and "14 de 14 comparadores" in rep)
check("informe_otros_8", "relacion_ACP_fragmento 20 otros_CoA_ACP 8" in log and "Otras 8 reacciones" in rep)

names = sorted(n for n in os.listdir(rerun1))
check("rerun_iguales_entre_si", filecmp.cmpfiles(rerun1, rerun2, names, shallow=False)[0] == names and sorted(os.listdir(rerun2)) == names)
check("rerun_igual_a_tablas", filecmp.cmpfiles(rerun1, T, names, shallow=False)[0] == names, f"{len(names)} archivos")

SBMLS = ["models/iJA1121/41598_2019_55041_MOESM2_ESM.xml", "data/models/iJA1121/iJA1121.xml"]
for p in SBMLS:
    check(f"sha256_{os.path.basename(p)}", hashlib.sha256(open(p, "rb").read()).hexdigest() == clf.EXPECTED_SHA256)
MEMOTE = {"reporte_DSM_319_bactabolize.html": ("28a12e8e41ae9308", 3792236), "reporte_DSM_319_gapseq.html": ("c99f51516ea5f2a2", 4463465), "reporte_NBRC_15308_bactabolize.html": ("bc7d561c33433c8b", 3792342), "reporte_NBRC_15308_gapseq.html": ("d671254960891bd4", 4477672), "reporte_iJA1121.html": ("6048012a17ff5f4c", 4308467)}
for n, (h, size) in MEMOTE.items():
    p = os.path.join("results/memote", n)
    check(f"memote_{n}", os.path.getsize(p) == size and hashlib.sha256(open(p, "rb").read()).hexdigest().startswith(h))
marker = os.path.getmtime(os.path.join(B, "atp_amp_ppi", "external", "verification_log.txt"))
newer = []
for d, ds, fs in os.walk("."):
    if d.startswith("./.git") or d.startswith("./" + A):
        continue
    newer += [os.path.join(d, f) for f in fs if os.path.getmtime(os.path.join(d, f)) > marker]
check("sin_cambios_fuera_de_la_carpeta", not newer, ";".join(newer[:10]))
check("sin_pycache", not [d for d, ds, fs in os.walk(B) if d.endswith("__pycache__")])

out.append("RESULTADO SIN FALLOS" if fails == 0 else f"RESULTADO CON {fails} FALLOS")
open(os.path.join(A, "verification_log.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
