#!/usr/bin/env python3
"""Verificación de la revisión final de TX01 (2026-11-13). Solo biblioteca estándar, sin red.

Uso, desde la raíz del repositorio:
    python3 -I -B .../final_review_2026-11-13/code/verify_final.py --baseline <sha256 previos> --git-before <git status previo> --obsidian-before <sha256 del vault>
Escribe final_review_2026-11-13/verification_log.txt.
"""
import argparse, collections, csv, difflib, hashlib, os, re, subprocess, sys

sys.dont_write_bytecode = True
H = "results/iJA1121_imbalance_classification_234/external_research_planning"
T = os.path.join(H, "tx01_chebi")
FR = os.path.join(T, "final_review_2026-11-13")
SR = os.path.join(T, "structural_review")
REPORT = os.path.join(T, "tx01_chebi_report.md")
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
DL = {r["item"]: r for r in R(os.path.join(FR, "decision_log.tsv"))}
rep = open(REPORT, encoding="utf-8").read().splitlines()
row = lambda sp: next(l for l in rep if l.startswith(f"| {sp} "))

# 1. C20248
r38 = row("C20248")
check("01_C20248_179152_no_preferido_sin_advertencia", "~~CHEBI:179152~~" in r38 and "Corrección del 2026-11-13" in r38 and "WUOUUTDOPPNBHW" in r38 and DL["P1"]["preferred_chebi"] == "CHEBI:61125")
# 2. CHEBI:61125 evaluado con evidencia archivada y sin elevación
p1 = DL["P1"]
check("02_61125_con_evidencia_archivada_y_sin_elevar", p1["d2_final"] == "Inferida" and "raw/chebi__61125.json" in p1["evidence"] and "referencia cruzada" in p1["justification"] and os.path.exists(os.path.join(T, "raw", "chebi__61125.json")))
# 3. C05172
r59 = row("C05172 (con Se, 0)")
check("03_C05172_separa_KEGG_y_SBML", all(s in r59 for s in ("64331", "no discriminada", "KEGG→ChEBI")) and DL["P2"]["d2_final"].startswith("Documentada") and "igualmente" not in r59)
# 4. C01028
c = DL["C01028"]
d2c = {d["species"]: d for d in R(os.path.join(SR, "d2_changes.tsv"))}
check("04_C01028_correspondencia_vs_tautomeria", c["d2_final"].startswith("Documentada (correspondencia KEGG→ChEBI)") and "no discriminada" in c["decision"] and "sin discriminar" in d2c["C01028[c]"]["justification"])
# 5. C16737
check("05_C16737_Inferida_con_justificacion", DL["P4"]["d2_final"].startswith("Inferida") and d2c["C16737[c]"]["d2_after"] == "Inferida" and all(s in DL["P4"]["justification"] for s in ("identidad estructural está respaldada", "no está documentado", "no indica que la identidad sea incorrecta")))
# 6. Cifra de inventario
l116 = rep[115]
check("06_inventario_35_en_el_informe", "35 especies" in l116 and "que no se ha modificado" not in l116 and "35" in rep[3])
# 6b. Solo cambiaron las líneas autorizadas del informe
old = open(os.path.join(FR, "previous_versions", "tx01_chebi_report.md"), encoding="utf-8").read().splitlines()
changed = sorted({i + 1 for tag, i1, i2, _, _ in difflib.SequenceMatcher(None, old, rep).get_opcodes() if tag != "equal" for i in range(i1, i2)})
check("06b_solo_lineas_38_59_88_89_116", changed == [38, 59, 88, 89, 116] and len(old) == len(rep) and sha(os.path.join(FR, "previous_versions", "tx01_chebi_report.md")) == base.get(REPORT), changed)
# 7-8. Inventario, preguntas y relaciones
cg = os.path.join(H, "cross_group_questions.tsv")
tx = [r for r in R(cg) if r["transversal_theme"] == "TX01"]
inv = set(s for r in tx for s in r["species_to_query"].split(";"))
check("07_35_especies_y_12_preguntas_TX01", len(inv) == 35 and len(tx) == 12 and base.get(cg) == sha(cg))
mm, qm = os.path.join(H, "master_question_matrix.tsv"), os.path.join(H, "question_reaction_metabolite_map.tsv")
check("08_42_preguntas_y_relaciones_intactas", len(R(mm)) == 42 and base.get(mm) == sha(mm) and base.get(qm) == sha(qm))
# 9. Registros originales y comparaciones
prot = [p for p in base if p.startswith(T + "/") and p != REPORT and "/final_review_2026-11-13/" not in p]
bad = [p for p in prot if base[p] != sha(p)]
check("09_registros_y_comparaciones_intactos", not bad and any("/raw/" in p for p in prot) and any("/structural_review/" in p for p in prot), bad[:5] or len(prot))
# 9b. Nada fuera del alcance
now = {}
for root, dirs, files in os.walk("."):
    dirs[:] = [d for d in dirs if d not in (".git", ".venv")]
    for f in files:
        p = os.path.relpath(os.path.join(root, f))
        now[p] = None
new = [p for p in now if p not in base]
gone = [p for p in base if p not in now]
mod = [p for p in base if p in now and p != REPORT and base[p] != sha(p)]
check("09b_sin_cambios_fuera_del_alcance", not gone and not mod and all(p.startswith(FR + "/") for p in new), {"nuevos_fuera": [p for p in new if not p.startswith(FR + "/")][:5], "modificados": mod[:5], "eliminados": gone[:5]})
# 10. Entorno virtual y Git
venv = os.path.join(SR, ".venv")
ign = subprocess.run(["git", "check-ignore", "-q", os.path.join(venv, "pyvenv.cfg")]).returncode == 0
tracked = subprocess.run(["git", "ls-files", venv], capture_output=True, text=True).stdout.strip()
check("10_venv_disponible_e_ignorado", os.path.exists(os.path.join(venv, "bin", "python")) and ign and not tracked and os.path.exists(os.path.join(SR, "requirements_lock.txt")))
check("10b_git_status_igual", subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True).stdout == open(a.git_before).read())
# 11. Obsidian
ob = load(a.obsidian_before, strip=False)
ob_now = sorted(os.path.join(r, f) for r, ds, fs in os.walk(VAULT) for f in fs if "/.obsidian" not in r and not r.endswith(".obsidian"))
check("11_obsidian_intacto", sorted(ob) == ob_now and all(ob[p] == sha(p) for p in ob), len(ob))
# 12. Sin niveles de reacciones
LEV = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?)\b")
check("12_sin_niveles_de_reacciones", not [f for f in os.listdir(FR) if f.endswith((".md", ".tsv")) and LEV.search(open(os.path.join(FR, f), encoding="utf-8").read())])
# 13. Sin Rhea ni TX02
check("13_sin_Rhea_ni_TX02", not [p for p in new if re.search(r"rhea|tx02", p, re.I)] and not [p for p in now if re.search(r"rhea|tx02", os.path.basename(p), re.I) and p not in base])
# 14. Coherencia de D2: las especies Documentadas tienen el par del SBML registrado
mp = R(os.path.join(T, "species_chebi_mapping.tsv"))
doc_final = {s for s, r in d2c.items() if r["d2_after"] == "Documentada"} | {m["species"] for m in mp if m["d2_state"] == "Documentada"}
pair_ok = {m["species"] for m in mp if m["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML"}
check("14_Documentadas_con_par_SBML_registrado", doc_final <= pair_ok and len(doc_final) == 25, len(doc_final))
with open(os.path.join(FR, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
