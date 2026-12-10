#!/usr/bin/env python3
"""Comprobaciones de la caracterización interna de G2 y manifiesto SHA-256.

Uso, desde la raíz del repositorio: verify_preliminary.py RERUN1 RERUN2
RERUN1 y RERUN2 son dos ejecuciones independientes de los dos scripts del grupo en carpetas externas.
"""
import csv, filecmp, hashlib, importlib.util, os, platform, re, sys

B = "results/iJA1121_imbalance_classification_234"
A = B + "/oxoacid_dehydrogenase"
T = A + "/tables"
G1 = B + "/acp_fatty_acid"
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
t = R(T + "/reaction_table_13.tsv")
ids = [x["reaction_id"] for x in t]
EXPECTED = "bm00287 bm00288 bm01186 bm01187 bm01188 bm01190 bm01191 bm01192 bm01193 bm01194 bm01195 bm01196 bm01197".split()
check("13_reacciones_sin_duplicados", sorted(ids) == sorted(EXPECTED) and len(set(ids)) == 13)
check("en_clasificacion_y_en_S2", all(cls[k]["primary_group"].startswith("solo_H") and cls[k]["primary_group"] != "solo_H_polimero" for k in ids))
prior = set()
for f in (B + "/udp_sugars/tables/reaction_generalization_48.tsv", B + "/cdp/tables_final/reaction_table_19.tsv", B + "/atp_amp_ppi/tables/reaction_table_19.tsv", B + "/acyl_coa_acp/tables/reaction_table_24.tsv", G1 + "/tables/reaction_table_20.tsv"):
    prior |= {x["reaction_id"] for x in R(f)}
check("sin_solape_con_bloques_ni_G1", not set(ids) & prior, str(len(prior)))
check("ecuaciones_reproducibles", all(x["equation"] == clf.equation(rxns[x["reaction_id"]]) == cls[x["reaction_id"]]["equation"] for x in t))
check("balances_reproducibles", all(x["delta_elements"] == clf.fmt_vector(clf.delta(rxns[x["reaction_id"]], mets)) == cls[x["reaction_id"]]["delta_elements"] and x["delta_charge"] == cls[x["reaction_id"]]["delta_charge"] for x in t))
sub = R(T + "/subgroups.tsv")
check("subgrupos_particion", sorted(k for s in sub for k in s["reactions"].split(";")) == sorted(ids))
check("subgrupo_tabla_coincide", all(next(s["subgroup"] for s in sub if x["reaction_id"] in s["reactions"].split(";")) == x["subgroup"] for x in t))
reps = R(T + "/representative_reactions.tsv")
check("representativas_validas", all(x["reaction_id"] in ids for x in reps) and {x["subgroup"] for x in reps} == {s["subgroup"] for s in sub}, str(len(reps)))
check("sin_niveles_de_evidencia", all(x["evidence_status"] == "Sin contraste externo" for x in t + reps + sub))
rep = open(A + "/preliminary_report.md", encoding="utf-8").read()
acc = R(T + "/intermediate_accounting.tsv")
check("informe_parejas_6_de_6", len(acc) == 6 and all(x["pair_residual_equals_acid_deprotonation"] == "True" for x in acc) and "En las 6 parejas" in rep)
check("informe_aductos_impares", all(x["adduct_parity"] == "impar" for x in acc) and "Los seis aductos" in rep)
paths = R(T + "/complex_paths.tsv")
check("informe_recorridos", len(paths) == 6 and all(x["net_delta_elements"] == "H+1" and x["net_delta_charge"] == "1" for x in paths) and [x["oxoacid"] for x in paths if x["e2_direction_allowed"] == "False"] == ["AKG[c]"] and "**H+1 y carga +1**" in rep and "el modelo no permite" in rep)
lum = {x["reaction_id"]: x for x in R(T + "/lumped_reactions.tsv")}
check("informe_agregadas", lum["bm01693"]["delta_elements"] == "0" and lum["bm01688"]["delta_elements"] == "0" and lum["bm01188"]["delta_elements"] == "H+4" and "**balanceadas**" in rep)
vec = sorted({(x["delta_elements"], x["delta_charge"]) for x in t})
check("informe_vectores", vec == sorted([("H+4", "+3"), ("H+5", "+2"), ("H-3", "-2"), ("H-3", "0")]))
check("informe_gpr", {x["reaction_id"] for x in t if x["gpr_logic"] == "and"} == {"bm01186", "bm01190"})
check("informe_cita_representativas", all(f"`{x['reaction_id']}`" in rep for x in reps))
names = sorted(os.listdir(r1))
strip = lambda p: [l for l in open(p, encoding="utf-8") if not l.startswith("comando:")]
check("rerun_iguales", sorted(os.listdir(r2)) == names and all(filecmp.cmp(os.path.join(r1, n), os.path.join(r2, n), shallow=False) for n in names if n != "characterization_log.txt") and strip(os.path.join(r1, "characterization_log.txt")) == strip(os.path.join(r2, "characterization_log.txt")))
check("rerun_igual_a_tablas", all(filecmp.cmp(os.path.join(r1, n), os.path.join(T, n), shallow=False) for n in names if n != "characterization_log.txt") and strip(os.path.join(r1, "characterization_log.txt")) == strip(os.path.join(T, "characterization_log.txt")), f"{len(names)} archivos")
for m, base in ((G1 + "/manifest_sha256.tsv", G1), (G1 + "/external/manifest_sha256.tsv", G1 + "/external")):
    rows = R(m)
    check("manifiesto_G1_" + os.path.relpath(m, G1), all(hashlib.sha256(open(os.path.join(base, x["path"]), "rb").read()).hexdigest() == x["sha256"] for x in rows), f"{len(rows)} archivos")
SH = clf.EXPECTED_SHA256
for p in ("models/iJA1121/41598_2019_55041_MOESM2_ESM.xml", "data/models/iJA1121/iJA1121.xml"):
    check("sha256_" + os.path.basename(p), hashlib.sha256(open(p, "rb").read()).hexdigest() == SH)
MEMOTE = {"reporte_DSM_319_bactabolize.html": ("28a12e8e41ae9308", 3792236), "reporte_DSM_319_gapseq.html": ("c99f51516ea5f2a2", 4463465), "reporte_NBRC_15308_bactabolize.html": ("bc7d561c33433c8b", 3792342), "reporte_NBRC_15308_gapseq.html": ("d671254960891bd4", 4477672), "reporte_iJA1121.html": ("6048012a17ff5f4c", 4308467)}
for n, (h, s) in MEMOTE.items():
    p = "results/memote/" + n
    check("memote_" + n, os.path.getsize(p) == s and hashlib.sha256(open(p, "rb").read()).hexdigest().startswith(h))
marker = os.path.getmtime(G1 + "/external/manifest_sha256.tsv")
newer = [os.path.join(d, f) for d, ds, fs in os.walk(".") if not d.startswith("./.git") and not d.startswith("./" + A) for f in fs if os.path.getmtime(os.path.join(d, f)) > marker]
check("sin_cambios_fuera_de_G2", not newer, ";".join(newer[:8]))
check("sin_pycache", not [d for d, ds, fs in os.walk(B) if d.endswith("__pycache__")])
out.append("RESULTADO SIN FALLOS" if fails == 0 else f"RESULTADO CON {fails} FALLOS")
open(os.path.join(A, "verification_log.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
open(os.path.join(A, "run_log.txt"), "w", encoding="utf-8").write("\n".join([
    "Reproducción de la fase 1 de G2, desde la raíz del repositorio:",
    "python3 -I -B results/iJA1121_imbalance_classification_234/oxoacid_dehydrogenase/code/characterize_oxoacid_dehydrogenase.py [--outdir <carpeta_vacia>]",
    "python3 -I -B results/iJA1121_imbalance_classification_234/oxoacid_dehydrogenase/code/selection_tables.py [--tables <carpeta>]",
    "python3 -I -B results/iJA1121_imbalance_classification_234/oxoacid_dehydrogenase/code/verify_preliminary.py <rerun1> <rerun2>",
    "Parámetros: E2 identificada como reacción con el acil-dihidrolipoilo, CoA y dihidrolipoil-lisina; E3 como reacción con lipoil-lisina, dihidrolipoil-lisina y NAD; los recorridos se trazan aunque el sentido de E2 no esté permitido, y se marca.",
    f"Entorno: Python {platform.python_version()} ({sys.executable}); sin consultas de red.",
    "Entradas: ver hashes en tables/characterization_log.txt.",
]) + "\n")
rows = []
for d, ds, fs in os.walk(A):
    for f in sorted(fs):
        if f != "manifest_sha256.tsv":
            p = os.path.join(d, f)
            rows.append((os.path.relpath(p, A), os.path.getsize(p), hashlib.sha256(open(p, "rb").read()).hexdigest()))
with open(os.path.join(A, "manifest_sha256.tsv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["path", "bytes", "sha256"])
    w.writerows(sorted(rows))
print("\n".join(out))
