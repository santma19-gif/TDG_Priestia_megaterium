#!/usr/bin/env python3
"""Verificación de la adenda de C16737 (2026-11-13). Solo biblioteca estándar, sin red.

Uso, desde la raíz del repositorio:
    python3 -I -B .../addendum_C16737/code/verify_c16737.py --baseline <sha256 previos> --git-before <git status previo> --obsidian-before <sha256 del vault>
Escribe addendum_C16737/verification_log.txt.
"""
import argparse, collections, csv, difflib, hashlib, os, re, subprocess, sys, tempfile

sys.dont_write_bytecode = True
T = "results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi"
FR = os.path.join(T, "final_review_2026-11-13")
A = os.path.join(FR, "addendum_C16737")
SR = os.path.join(T, "structural_review")
VAULT = "/Users/mattew/Library/Mobile Documents/com~apple~CloudDocs/Obsidian/TDG-2026/TDG_Priestia"
ap = argparse.ArgumentParser()
ap.add_argument("--baseline", required=True)
ap.add_argument("--git-before", required=True)
ap.add_argument("--obsidian-before", required=True)
a = ap.parse_args()
res = []


def check(n, ok, d=""):
    res.append(("OK" if ok else "FALLO", n, str(d)))


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else ""


def load(p, strip=True):
    d = {}
    for l in open(p, encoding="utf-8"):
        h, path = l[:64], l[66:].rstrip("\n")
        d[path[2:] if strip and path.startswith("./") else path] = h
    return d


base = load(a.baseline)
D = {r["species"]: r for r in R(os.path.join(A, "d2_species_final.tsv"))}
d2c = {r["species"]: r for r in R(os.path.join(SR, "d2_changes.tsv"))}

# 1. Solo cambia C16737
others = [s for s in D if s != "C16737[c]"]
check("01_35_especies", len(D) == 35)
check("02_otras_34_sin_cambio", len(others) == 34 and all(D[s]["d2_current"] == D[s]["d2_final_review"] and D[s]["changed_in_this_update"] == "False" for s in others))
# 2. Estado previo coherente con la revisión estructural (fuente independiente)
check("03_estado_previo_coherente_con_d2_changes", all(D[s]["d2_structural_review"] == d2c[s]["d2_after"] for s in d2c) and collections.Counter(r["d2_final_review"] for r in D.values()) == {"Documentada": 25, "Inferida": 5, "Provisional": 3, "No establecida": 2})
check("04_totales_actuales", collections.Counter(r["d2_current"] for r in D.values()) == {"Documentada": 26, "Inferida": 4, "Provisional": 3, "No establecida": 2})
# 3. C16737
c = D["C16737[c]"]
e = d2c["C16737[c]"]
check("05_C16737_Documentada_con_evidencia", c["d2_final_review"] == "Inferida" and c["d2_current"] == "Documentada" and e["reciprocal_kegg_xref"] == "True" and e["kegg_inchikey"] == e["chebi_inchikey"] and e["comparison_result"] == "coincidencia completa")
check("06_C16737_par_SBML_registrado_como_limitacion", c["sbml_pair_registered_in_chebi"] == "False" and "aspecto separado" in c["note"])
# 4. Fuentes de estado de las 35 especies intactas
src = [p for p in base if p.startswith(T + "/") and not p.startswith(FR + "/")]
bad = [p for p in src if base[p] != sha(p)]
check("07_tablas_registros_y_revisiones_previas_intactos", not bad and len(src) > 0, bad[:5] or len(src))
# 5. Reproducibilidad
tmp = tempfile.mkdtemp(prefix="c16737_")
p = subprocess.run([sys.executable, "-I", "-B", os.path.join(A, "code", "build_d2_final.py"), "--out", os.path.join(tmp, "d.tsv")], capture_output=True, text=True)
check("08_tabla_reproducible", p.returncode == 0 and sha(os.path.join(tmp, "d.tsv")) == sha(os.path.join(A, "d2_species_final.tsv")), p.stderr[-200:])
# 6. Documentación: cambios limitados a C16737
old = open(os.path.join(A, "previous_versions", "final_review_report.md"), encoding="utf-8").read().splitlines()
new = open(os.path.join(FR, "final_review_report.md"), encoding="utf-8").read().splitlines()
ins = [l for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, old, new).get_opcodes() if tag != "equal" for l in new[j1:j2]]
dele = [l for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, old, new).get_opcodes() if tag != "equal" for l in old[i1:i2]]
check("09_informe_final_solo_cambios_de_C16737", sha(os.path.join(A, "previous_versions", "final_review_report.md")) == base.get(os.path.join(FR, "final_review_report.md")) and all(("C16737" in l or "addendum_C16737" in l) for l in ins if l.strip()) and all("C16737" in l for l in dele), len(ins))
dl_old = open(os.path.join(A, "previous_versions", "decision_log.tsv"), encoding="utf-8").read()
dl_new = open(os.path.join(FR, "decision_log.tsv"), encoding="utf-8").read()
added = dl_new[len(dl_old):].splitlines()
check("10_decision_log_solo_fila_nueva_de_C16737", dl_new.startswith(dl_old) and len(added) == 1 and added[0].split("\t")[1] == "C16737[c]" and sha(os.path.join(A, "previous_versions", "decision_log.tsv")) == base.get(os.path.join(FR, "decision_log.tsv")))
rd = open(os.path.join(A, "README.md"), encoding="utf-8").read()
check("11_aclaracion_registrada", "autorizar a Claude a actualizar únicamente la clasificación y documentación de C16737" in rd and "**no forma parte**" in rd)
# 7. Alcance
now = set()
for root, dirs, files in os.walk("."):
    dirs[:] = [d for d in dirs if d not in (".git", ".venv")]
    for f in files:
        now.add(os.path.relpath(os.path.join(root, f)))
allowed_mod = {os.path.join(FR, "final_review_report.md"), os.path.join(FR, "decision_log.tsv")}
mod = [p for p in base if p in now and p not in allowed_mod and base[p] != sha(p)]
gone = [p for p in base if p not in now]
newf = [p for p in now if p not in base and not p.startswith(A + "/")]
check("12_sin_cambios_fuera_del_alcance", not mod and not gone and not newf, {"mod": mod[:5], "gone": gone[:5], "new": newf[:5]})
check("13_git_status_igual", subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True).stdout == open(a.git_before).read())
ob = load(a.obsidian_before, strip=False)
ob_now = sorted(os.path.join(r, f) for r, ds, fs in os.walk(VAULT) for f in fs if "/.obsidian" not in r and not r.endswith(".obsidian"))
check("14_obsidian_intacto", sorted(ob) == ob_now and all(ob[p] == sha(p) for p in ob), len(ob))
LEV = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?)\b")
check("15_sin_niveles_de_reacciones", not [f for f in os.listdir(A) if f.endswith((".md", ".tsv")) and LEV.search(open(os.path.join(A, f), encoding="utf-8").read())])
check("16_sin_Rhea_ni_TX02", not [p for p in now if p not in base and re.search(r"rhea|tx02", p, re.I)])
with open(os.path.join(A, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
