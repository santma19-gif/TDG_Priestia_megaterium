#!/usr/bin/env python3
"""Verificación de la revisión estructural de TX01.

Uso, desde la raíz del repositorio y con el entorno aislado:
    .../structural_review/.venv/bin/python -I -B .../structural_review/code/verify_structural.py --rebuild <vacía> --baseline <sha256 previos> --git-before <git status previo>
Escribe structural_review/verification_log.txt.
"""
import argparse, collections, csv, filecmp, hashlib, os, re, subprocess, sys

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
H = os.path.join(BASE, "external_research_planning")
T = os.path.join(H, "tx01_chebi")
SR = os.path.join(T, "structural_review")
ap = argparse.ArgumentParser()
ap.add_argument("--rebuild", required=True)
ap.add_argument("--baseline", required=True)
ap.add_argument("--git-before", required=True)
a = ap.parse_args()
res = []


def check(n, ok, d=""):
    res.append(("OK" if ok else "FALLO", n, str(d)))


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


base = {l[66:].rstrip("\n"): l[:64] for l in open(a.baseline)}
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else ""
SC = R(os.path.join(SR, "structural_comparison.tsv"))
TA = R(os.path.join(SR, "tautomer_review.tsv"))
DC = R(os.path.join(SR, "d2_changes.tsv"))
MAP = R(os.path.join(T, "species_chebi_mapping.tsv"))
inv = list(dict.fromkeys(s for r in R(os.path.join(H, "cross_group_questions.tsv")) if r["transversal_theme"] == "TX01" for s in r["species_to_query"].split(";")))

check("01_35_especies_presentes", len(inv) == 35 and sorted({r["species"][:-3] for r in SC if r["role"] == "candidato"}) == sorted(inv))
check("01_todos_los_candidatos_comparados", sorted((m["species"], m["chebi_id"]) for m in MAP) == sorted((r["species"], r["chebi_id"]) for r in SC if r["role"] == "candidato"))
for f, n in (("cross_group_questions.tsv", "02_preguntas_TX01_intactas"), ("master_question_matrix.tsv", "03_42_preguntas_intactas"), ("question_reaction_metabolite_map.tsv", "04_relaciones_pregunta_reaccion_especie_intactas")):
    p = os.path.join(H, f)
    check(n, base.get(p) == sha(p))
check("03_42_preguntas_y_prioridades", len(R(os.path.join(H, "master_question_matrix.tsv"))) == 42 and collections.Counter(r["original_priority"] for r in R(os.path.join(H, "master_question_matrix.tsv"))) == {"P1": 20, "P2": 22})
# 5. Cambios D2
allowed = {"Documentada", "Inferida", "Provisional", "No establecida"}
ok5 = all(d["d2_after"] in allowed and d["justification"] and d["evidence"] for d in DC)
doc = all(d["comparison_result"] == "coincidencia completa" or d["comparison_result"].startswith("constitución y estereoquímica idénticas") for d in DC if d["d2_after"] == "Documentada")
doc2 = all(d["reciprocal_kegg_xref"] == "True" and d["sbml_pair_in_entry"] == "True" for d in DC if d["d2_after"] == "Documentada")
check("05_cambios_D2_con_evidencia_y_justificacion", ok5 and doc and doc2, f"{sum(1 for d in DC if d['changed'] == 'True')} cambios de {len(DC)} reevaluadas")
check("05_solo_reevaluadas_las_15", len(DC) == 15 and all(d["d2_before"] == "Inferida" for d in DC))
# 6-7. Tautómeros
check("06_tres_casos_de_tautomeria_explicitos", sorted({t["species"] for t in TA}) == ["C01028[c]", "C03557[c]", "C05172[c]"] and len(TA) == 6 and all("no discriminada" in t["conclusion"] and t["sbml_distinguishes"] == "False" for t in TA))
pairs = collections.defaultdict(set)
for t in TA:
    pairs[t["species"]].add((t["formula"].replace(" ", ""), t["charge"]))
check("07_tautomeros_con_el_mismo_par_y_no_confundidos_con_protonacion", all(len(v) == 1 for v in pairs.values()) and all("conjugado" not in t["relation_to_other"] for t in TA))
# 8. 41 → 35
plan_files = [p for p in base if p.startswith(H + "/") and "/tx01_chebi/" not in p]
check("08_planificacion_sin_cambios_por_la_cifra_41", all(base[p] == sha(p) for p in plan_files) and os.path.exists(os.path.join(H, "CHANGELOG_2026-11-13_inventario_35.md")), len(plan_files))
# 9. Registros de TX01
tx = [p for p in base if p.startswith(T + "/") and "/structural_review/" not in p]
check("09_registros_y_resultados_de_TX01_intactos", all(base[p] == sha(p) for p in tx), len(tx))
# 10. Fuera del alcance
out = [p for p in base if "/structural_review/" not in p]
changed = [p for p in out if base[p] != sha(p)]
check("10_sin_cambios_fuera_del_alcance", not changed, changed[:5] or len(out))
# 11. Git
now = subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True).stdout
check("11_git_sin_cambios", now == open(a.git_before).read())
# Reproducibilidad
p = subprocess.run([sys.executable, "-I", "-B", os.path.join(SR, "code", "compare_structures.py"), "--outdir", a.rebuild], capture_output=True, text=True)
check("12_resultados_reproducibles", p.returncode == 0 and all(filecmp.cmp(os.path.join(SR, f), os.path.join(a.rebuild, f), shallow=False) for f in ("structural_comparison.tsv", "tautomer_review.tsv", "d2_changes.tsv")), p.stderr[-200:])
LEV = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?)\b", re.I)
check("13_sin_niveles_de_reacciones", not [f for f in ("structural_comparison.tsv", "tautomer_review.tsv", "d2_changes.tsv") if LEV.search(open(os.path.join(SR, f), encoding="utf-8").read())])
check("14_documentacion_presente", all(os.path.getsize(os.path.join(SR, f)) > 0 for f in ("README.md", "structural_review_report.md", "requirements_lock.txt")))
with open(os.path.join(SR, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
