#!/usr/bin/env python3
"""Comprobaciones de la caracterización interna de G1 y generación del manifiesto SHA-256.

Uso, desde la raíz del repositorio: verify_preliminary.py RERUN1 RERUN2
RERUN1 y RERUN2 son dos ejecuciones independientes de los dos scripts del grupo en carpetas externas.
Escribe verification_log.txt, run_log.txt y manifest_sha256.tsv en la carpeta del grupo; no sobrescribe.
"""
import csv, filecmp, hashlib, importlib.util, os, platform, re, sys

B = "results/iJA1121_imbalance_classification_234"
A = B + "/acp_fatty_acid"
T = A + "/tables"
sys.dont_write_bytecode = True
r1, r2 = sys.argv[1], sys.argv[2]
for f in ("verification_log.txt", "run_log.txt", "manifest_sha256.tsv"):
    if os.path.exists(os.path.join(A, f)):
        sys.exit(f"{f} ya existe; no se sobrescribe.")
out, fails = [], 0


def check(label, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    out.append(f"{'OK' if ok else 'FALLO'}\t{label}\t{detail}")


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


spec = importlib.util.spec_from_file_location("clf", B + "/code/classify_ija1121_imbalances.py")
clf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clf)
mets, rxns = clf.load_model(clf.SBML)
cls = {x["reaction_id"]: x for x in R(B + "/tables/reaction_classification_234.tsv")}
t = R(T + "/reaction_table_20.tsv")
ids = [x["reaction_id"] for x in t]
check("20_reacciones_sin_duplicados", len(ids) == 20 and len(set(ids)) == 20)
check("coinciden_con_ACP_fragmento", set(ids) == {k for k, x in cls.items() if x["primary_group"] == "ACP_fragmento"})
check("ecuaciones_reproducibles", all(x["equation"] == clf.equation(rxns[x["reaction_id"]]) == cls[x["reaction_id"]]["equation"] for x in t))
check("balances_reproducibles", all(x["delta_elements"] == clf.fmt_vector(clf.delta(rxns[x["reaction_id"]], mets)) == cls[x["reaction_id"]]["delta_elements"] and x["delta_charge"] == cls[x["reaction_id"]]["delta_charge"] for x in t))
sub = R(T + "/subgroups.tsv")
check("subgrupos_particion", sorted(k for s in sub for k in s["reactions"].split(";")) == sorted(ids))
check("subgrupo_tabla_coincide", all(next(s["subgroup"] for s in sub if x["reaction_id"] in s["reactions"].split(";")) == x["subgroup"] for x in t))
reps = R(T + "/representative_reactions.tsv")
check("representativas_validas", all(x["reaction_id"] in ids for x in reps) and {x["subgroup"] for x in reps} == {s["subgroup"] for s in sub}, str(len(reps)))
check("sin_niveles_de_evidencia", all(x["evidence_status"] == "Sin contraste externo" for x in t + reps + sub))
rep = open(A + "/preliminary_report.md", encoding="utf-8").read()
zero = [x["reaction_id"] for x in t if x["residual_after_fragment"] == "0"]
check("informe_17_residuo_cero", len(zero) == 17 and "En 17 de las 20 reacciones" in rep)
cyc = R(T + "/elongation_cycles.tsv")
closed = [x for x in cyc if x["cycle_delta_elements"] == "0" and x["cycle_delta_charge"] == "0"]
check("informe_ciclos", len(cyc) == 18 and len(closed) == 16 and all(x["start_reaction"] not in ("bm00682", "bm00683") for x in closed) and "De 18 recorridos" in rep and "los 16 de cadena recta" in rep)
covered = {k for x in cyc for k in x["g1_reactions_in_cycle"].split(";")}
check("informe_19_en_ciclos", len(covered) == 19 and "bm00696" not in covered and "19 de las 20" in rep)
sv = R(T + "/acp_form_survey.tsv")
mixed = {x["reaction_id"] for x in sv if x["net_expanded_coefficient"] != "0" and x["form_category"] == "mixta"}
check("informe_mixtas_son_G1", mixed == set(ids))
check("informe_encuesta", sum(1 for x in sv if x["form_category"] == "solo_abreviada" and x["mass_balanced"] == "True") == 22 and sum(1 for x in sv if x["form_category"] == "solo_expandida" and x["mass_balanced"] == "True" and x["net_expanded_coefficient"] == "0") == 106 and sum(1 for x in sv if x["form_category"] == "solo_expandida" and x["mass_balanced"] == "False") == 9)
nm = R(T + "/name_check.tsv")
check("informe_nombres", sum(1 for x in nm if x["own_equation_matches"] == "True") == 2 and sum(1 for x in nm if "1" in x["offsets_with_matching_chain"].split(";")) == 12 and sum(1 for x in nm if x["name_chain_length"]) == 14)
st = R(T + "/substitution_check.tsv")
check("informe_sustituciones", len(st) == 14 and all(x["candidate_is_branched"] == "True" and x["replaced_is_branched"] == "False" for x in st))
mt = R(T + "/metabolites.tsv")
check("informe_KEGG_14", sum(1 for x in mt if x["formula_equals_archived_kegg"] == "True") == 14 and sum(1 for x in mt if x["kegg_formula_archived"]) == 14)
check("informe_cita_representativas", all(f"`{x['reaction_id']}`" in rep for x in reps))
names = sorted(os.listdir(r1))
strip = lambda p: [l for l in open(p, encoding="utf-8") if not l.startswith("comando:")]
check("rerun_iguales", sorted(os.listdir(r2)) == names and all(filecmp.cmp(os.path.join(r1, n), os.path.join(r2, n), shallow=False) for n in names if n != "characterization_log.txt") and strip(os.path.join(r1, "characterization_log.txt")) == strip(os.path.join(r2, "characterization_log.txt")), "el log solo difiere en la ruta de salida del comando")
check("rerun_igual_a_tablas_salvo_comando", all(filecmp.cmp(os.path.join(r1, n), os.path.join(T, n), shallow=False) for n in names if n != "characterization_log.txt"), f"{len(names)} archivos")
strip = lambda p: [l for l in open(p, encoding="utf-8") if not l.startswith("comando:")]
check("log_igual_salvo_ruta", strip(os.path.join(r1, "characterization_log.txt")) == strip(os.path.join(T, "characterization_log.txt")))
SH = clf.EXPECTED_SHA256
for p in ("models/iJA1121/41598_2019_55041_MOESM2_ESM.xml", "data/models/iJA1121/iJA1121.xml"):
    check("sha256_" + os.path.basename(p), hashlib.sha256(open(p, "rb").read()).hexdigest() == SH)
MEMOTE = {"reporte_DSM_319_bactabolize.html": ("28a12e8e41ae9308", 3792236), "reporte_DSM_319_gapseq.html": ("c99f51516ea5f2a2", 4463465), "reporte_NBRC_15308_bactabolize.html": ("bc7d561c33433c8b", 3792342), "reporte_NBRC_15308_gapseq.html": ("d671254960891bd4", 4477672), "reporte_iJA1121.html": ("6048012a17ff5f4c", 4308467)}
for n, (h, s) in MEMOTE.items():
    p = "results/memote/" + n
    check("memote_" + n, os.path.getsize(p) == s and hashlib.sha256(open(p, "rb").read()).hexdigest().startswith(h))
marker = os.path.getmtime(B + "/acyl_coa_acp/external/verification_log.txt")
newer = [os.path.join(d, f) for d, ds, fs in os.walk(".") if not d.startswith("./.git") and not d.startswith("./" + A) for f in fs if os.path.getmtime(os.path.join(d, f)) > marker]
check("sin_cambios_fuera_de_G1", not newer, ";".join(newer[:8]))
check("sin_pycache", not [d for d, ds, fs in os.walk(B) if d.endswith("__pycache__")])
out.append("RESULTADO SIN FALLOS" if fails == 0 else f"RESULTADO CON {fails} FALLOS")
open(os.path.join(A, "verification_log.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
open(os.path.join(A, "run_log.txt"), "w", encoding="utf-8").write("\n".join([
    "Reproducción de la fase 1 de G1, desde la raíz del repositorio:",
    "python3 -I -B results/iJA1121_imbalance_classification_234/acp_fatty_acid/code/characterize_acp_fatty_acid.py [--outdir <carpeta_vacia>]",
    "python3 -I -B results/iJA1121_imbalance_classification_234/acp_fatty_acid/code/selection_tables.py [--tables <carpeta>]",
    "python3 -I -B results/iJA1121_imbalance_classification_234/acp_fatty_acid/code/verify_preliminary.py <rerun1> <rerun2>",
    "Parámetros: límite de recorridos 14 pasos; desfases de nombres -4 a +4; fragmento = ACP[c] - H - S - R.",
    f"Entorno: Python {platform.python_version()} ({sys.executable}); sin consultas de red.",
    "Entradas: ver hashes en tables/characterization_log.txt.",
]) + "\n")
rows = []
for d, ds, fs in os.walk(A):
    for f in sorted(fs):
        p = os.path.join(d, f)
        if f != "manifest_sha256.tsv":
            rows.append((os.path.relpath(p, A), os.path.getsize(p), hashlib.sha256(open(p, "rb").read()).hexdigest()))
with open(os.path.join(A, "manifest_sha256.tsv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["path", "bytes", "sha256"])
    w.writerows(sorted(rows))
print("\n".join(out))
