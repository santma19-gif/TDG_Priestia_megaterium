#!/usr/bin/env python3
"""Verificación de la caracterización interna de un grupo de G3 a G11.

Comprueba cobertura, duplicados, conteos, fórmulas y coeficientes, vectores, separación de masa y carga,
coherencia de tablas derivadas, correspondencia con el informe, integridad de entradas y reproducibilidad
(dos ejecuciones nuevas en carpetas vacías comparadas byte a byte con las tablas del grupo).
Escribe <grupo>/verification_log.txt y, si no hay fallos, <grupo>/manifest_sha256.tsv.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/verify_group.py --group G3 --rerun1 <vacía> --rerun2 <vacía>
"""
import argparse, collections, csv, filecmp, hashlib, importlib.util, os, re, subprocess, sys
from fractions import Fraction as F

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
CODE = os.path.join(BASE, "internal_G3_G11", "code")
ASSIGN = os.path.join(BASE, "internal_G3_G11", "group_assignment.tsv")
LEVELS = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?|Parcial|Sin respaldo|Validad[oa]s?|Indirecto por homolog\w*)\b(?!_)", re.I)

ap = argparse.ArgumentParser()
ap.add_argument("--group", required=True)
ap.add_argument("--rerun1", required=True)
ap.add_argument("--rerun2", required=True)
a = ap.parse_args()
A = list(csv.DictReader(open(ASSIGN, encoding="utf-8"), delimiter="\t"))
rows = [r for r in A if r["group"] == a.group]
G = os.path.join(BASE, rows[0]["folder"])
IDS = [r["reaction_id"] for r in rows]
N = int(rows[0]["declared_n"])
res = []


def check(name, ok, detail=""):
    res.append(("OK" if ok else "FALLO", name, str(detail)))


def R(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


spec = importlib.util.spec_from_file_location("clf", os.path.join(BASE, "code", "classify_ija1121_imbalances.py"))
clf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clf)
mets, rxns = clf.load_model(clf.SBML)
info = {r["reaction_id"]: r for r in R(os.path.join(BASE, "tables", "reaction_classification_234.tsv"))}
T = os.path.join(G, "tables")
S = os.path.join(G, "selection")
rt = R(os.path.join(T, f"reaction_table_{N}.tsv"))
mt = R(os.path.join(T, "metabolites.tsv"))
vp = R(os.path.join(T, "vector_patterns.tsv"))

# 1-3. Cobertura, duplicados y conteos
ids = [r["reaction_id"] for r in rt]
check("cobertura_exacta", sorted(ids) == sorted(IDS) and len(ids) == N, f"{len(ids)} de {N}")
check("sin_duplicados", len(set(ids)) == len(ids))
check("asignacion_global_91_unicas", len(A) == 91 and len({r["reaction_id"] for r in A}) == 91)
check("sin_solape_con_otros_grupos", not (set(IDS) & {r["reaction_id"] for r in A if r["group"] != a.group}))
check("patrones_particion", sorted(x for p in vp for x in p["reactions"].split(";")) == sorted(IDS) and sum(int(p["n_in_group"]) for p in vp) == N)
species = sorted({m for k in IDS for m in rxns[k]["s"]})
check("metabolitos_completos", sorted(m["metabolite"] for m in mt) == species, len(species))
sg = R(os.path.join(S, "subgroups.tsv"))
check("subgrupos_particion", sorted(x for s in sg for x in s["reactions"].split(";")) == sorted(IDS), len(sg))

# 4-6. Fórmulas, coeficientes, vectores y separación de masa y carga
check("ecuaciones_reproducibles", all(r["equation"] == clf.equation(rxns[r["reaction_id"]]) for r in rt))
check("formulas_y_cargas_del_SBML", all((m["formula"] == (mets[m["metabolite"]]["formula"] or "")) and (m["charge"] == ("" if mets[m["metabolite"]]["charge"] is None else str(mets[m["metabolite"]]["charge"]))) for m in mt))
def fnum(x):
    x = F(x)
    return str(int(x)) if x.denominator == 1 else str(float(x))
vok = all(r["delta_elements"] == (clf.fmt_vector(clf.delta(rxns[r["reaction_id"]], mets)) or "0") and r["delta_charge"] == fnum(clf.delta_q(rxns[r["reaction_id"]], mets)) for r in rt)
check("vectores_reproducibles_desde_SBML", vok)
check("vectores_iguales_a_la_clasificacion_234", all(r["delta_elements"] == info[r["reaction_id"]]["delta_elements"] and abs(F(r["delta_charge"]) - F(info[r["reaction_id"]]["delta_charge"])) <= F(1, 10**6) for r in rt))  # la tabla de las 234 redondea a 6 decimales
check("masa_y_carga_separadas", all(not re.search(r"[qQ]|carga", r["delta_elements"]) and re.fullmatch(r"-?\d+(\.\d+)?", r["delta_charge"]) for r in rt))
check("delta_H_coherente", all(F(r["delta_H"]) == clf.delta(rxns[r["reaction_id"]], mets).get("H", 0) for r in rt))

# 7. Coherencia de tablas derivadas
prot_ok = all(not r["protonation_offset_candidates"] or (re.fullmatch(r"H[+-]\d+", r["delta_elements"]) and F(r["delta_H"]) == F(r["delta_charge"])) for r in rt)
check("protonacion_solo_en_H_igual_carga", prot_ok)
relp = os.path.join(T, "internal_relations.tsv")
rel = R(relp) if os.path.exists(relp) else []
check("relaciones_dentro_del_grupo", all(x["reaction_a"] in IDS and x["reaction_b"] in IDS and all(m in rxns[x["reaction_a"]]["s"] and m in rxns[x["reaction_b"]]["s"] for m in x["shared_metabolite"].split(";")) for x in rel), len(rel))
pp = os.path.join(T, "pathway_sums.tsv")
check("recorridos_dentro_del_grupo", all(set(x["reactions"].split(";")) <= set(IDS) for x in (R(pp) if os.path.exists(pp) else [])))
hy = R(os.path.join(S, "hypotheses.tsv")) if os.path.exists(os.path.join(S, "hypotheses.tsv")) else []
qs = R(os.path.join(S, "open_questions.tsv")) if os.path.exists(os.path.join(S, "open_questions.tsv")) else []
rp = R(os.path.join(S, "representative_reactions.tsv"))
check("representativas_validas", all(x["reaction_id"] in IDS and x["priority"] in ("1", "2") for x in rp) and len(rp) < N, f"{len(rp)} de {N}")
check("preguntas_validas", all(set(x["reactions"].split(";")) <= set(IDS) and x["priority"] in ("1", "2") for x in qs), len(qs))
check("hipotesis_validas", all(set(x["reactions"].split(";")) <= set(IDS) for x in hy), len(hy))
lev = [f for d in (T, S) for f in os.listdir(d) if f.endswith(".tsv") and LEVELS.search(open(os.path.join(d, f), encoding="utf-8").read())]
check("sin_niveles_de_evidencia_en_tablas", not lev, lev)

# 8. Correspondencia con el informe
rep = open(os.path.join(G, "preliminary_report.md"), encoding="utf-8").read()
check("informe_menciona_todas_las_reacciones", all(k in rep for k in IDS), [k for k in IDS if k not in rep])
check("informe_menciona_hipotesis_y_preguntas", all(re.search(r"\b" + h["hypothesis_id"] + r"\b", rep) for h in hy) and all(re.search(r"\b" + q["question_id"] + r"\b", rep) for q in qs))
check("informe_numero_de_reacciones", re.search(rf"\b{N} reacciones\b", rep) is not None)
mm = re.search(r"\b(\d+) metabolitos\b", rep)
check("informe_numero_de_metabolitos", mm is not None and int(mm.group(1)) == len(species), mm.group(1) if mm else "sin dato")
check("informe_sin_niveles_de_evidencia", not LEVELS.search(rep), LEVELS.findall(rep)[:3])
check("informe_diez_secciones", all(re.search(rf"^## {i}\. ", rep, re.M) for i in range(1, 11)))
check("readme_presente", os.path.exists(os.path.join(G, "README.md")))

# 9. Integridad de entradas
log = open(os.path.join(T, "characterization_log.txt"), encoding="utf-8").read()
ins = re.findall(r"^  (\S+) ([0-9a-f]{64})$", log, re.M)
check("entradas_sin_cambios", ins and all(hashlib.sha256(open(p, "rb").read()).hexdigest() == h for p, h in ins), len(ins))
check("SBML_hash_esperado", hashlib.sha256(open(clf.SBML, "rb").read()).hexdigest() == clf.EXPECTED_SHA256)

# 10. Reproducibilidad
def same(d1, d2):
    a1, a2 = sorted(os.listdir(d1)), sorted(os.listdir(d2))
    return a1 == a2 and all(filecmp.cmp(os.path.join(d1, f), os.path.join(d2, f), shallow=False) for f in a1)
ok = True
for d in (a.rerun1, a.rerun2):
    for sub, script in (("tables", "characterize_group.py"), ("selection", "selection_tables.py")):
        p = subprocess.run([sys.executable, "-I", "-B", os.path.join(CODE, script), "--group", a.group, "--outdir", os.path.join(d, sub)], capture_output=True, text=True)
        ok = ok and p.returncode == 0
check("dos_ejecuciones_nuevas_sin_error", ok)
check("reproduccion_tablas_identica", ok and same(T, os.path.join(a.rerun1, "tables")) and same(T, os.path.join(a.rerun2, "tables")))
check("reproduccion_seleccion_identica", ok and same(S, os.path.join(a.rerun1, "selection")) and same(S, os.path.join(a.rerun2, "selection")))

with open(os.path.join(G, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
if not fails:
    files = sorted(os.path.relpath(os.path.join(d, f), G) for d, _, fs in os.walk(G) for f in fs if f != "manifest_sha256.tsv")
    shared = [os.path.join(CODE, f) for f in ("characterize_group.py", "selection_tables.py", "verify_group.py")] + [ASSIGN]
    with open(os.path.join(G, "manifest_sha256.tsv"), "w", encoding="utf-8") as f:
        f.write("path\tbytes\tsha256\n")
        for p in files:
            full = os.path.join(G, p)
            f.write(f"{p}\t{os.path.getsize(full)}\t{hashlib.sha256(open(full, 'rb').read()).hexdigest()}\n")
        for full in shared:
            f.write(f"{os.path.relpath(full, G)}\t{os.path.getsize(full)}\t{hashlib.sha256(open(full, 'rb').read()).hexdigest()}\n")
print(f"{a.group}: {len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
