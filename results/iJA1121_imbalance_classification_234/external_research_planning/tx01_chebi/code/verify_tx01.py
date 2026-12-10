#!/usr/bin/env python3
"""Verificación de la sesión TX01 (ChEBI): cobertura, trazabilidad, coherencia de D2 y de las comparaciones.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/verify_tx01.py --rebuild <carpeta_vacía> --baseline <sha256 de archivos fuera de tx01_chebi>
Escribe tx01_chebi/verification_log.txt.
"""
import argparse, collections, csv, filecmp, hashlib, os, re, subprocess, sys

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
H = os.path.join(BASE, "external_research_planning")
T = os.path.join(H, "tx01_chebi")
ap = argparse.ArgumentParser()
ap.add_argument("--rebuild", required=True)
ap.add_argument("--baseline", required=True)
a = ap.parse_args()
res = []


def check(n, ok, d=""):
    res.append(("OK" if ok else "FALLO", n, str(d)))


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def el(f):
    c = collections.Counter()
    for e, n in re.findall(r"([A-Z][a-z]?|R)(\d*)", f or ""):
        c[e] += int(n or 1)
    return c


TX = [r for r in R(os.path.join(H, "cross_group_questions.tsv")) if r["transversal_theme"] == "TX01"]
inv = list(dict.fromkeys(s for r in TX for s in r["species_to_query"].split(";")))
M = R(os.path.join(T, "species_chebi_mapping.tsv"))
F = R(os.path.join(T, "species_forms.tsv"))
Q = R(os.path.join(T, "question_assessment.tsv"))
S = R(os.path.join(T, "source_registry.tsv"))
REG = R(os.path.join(T, "raw", "query_register.tsv"))
TSV = ["species_chebi_mapping.tsv", "species_forms.tsv", "question_assessment.tsv", "source_registry.tsv"]

# 1-3. Cobertura
check("01_especies_del_inventario_consideradas", sorted({m["species"][:-3] for m in M}) == sorted(inv) and len(inv) == 35, f"{len(inv)} especies (el encargo citaba 41)")
check("02_doce_preguntas_cubiertas", sorted(q["question_key"] for q in Q) == sorted(r["question_key"] for r in TX) and len(Q) == 12)
dup = [k for k, v in collections.Counter((m["species"], m["chebi_id"]) for m in M).items() if v > 1]
check("03_sin_especies_omitidas_ni_filas_duplicadas", not dup and all(any(m["species"] == s + "[c]" for m in M) for s in inv), dup)
# 4. Fuentes verificables
ok200 = {(r["source"], r["identifier"]) for r in REG if r["http_status"] == "200" and r["file"] and os.path.exists(os.path.join(T, "raw", r["file"]))}
check("04_candidatos_con_registro_archivado", all(("chebi", m["chebi_id"].split(":")[1]) in ok200 for m in M) and all(("kegg_compound", m["species"][:-3]) in ok200 and ("kegg_mol", m["species"][:-3]) in ok200 for m in M))
check("04_formas_con_registro_archivado", all(("chebi", f["chebi_id"].split(":")[1]) in ok200 for f in F))
check("04_registro_de_fuentes_completo", len(S) == len(REG) and all(s["url"].startswith("https://") for s in S))
# 5. D2
allowed = {"Documentada", "Inferida", "Provisional", "No establecida"}
check("05_estados_D2_validos_y_justificados", all(m["d2_state"] in allowed and m["justification"] for m in M))
doc_ok = all(m["candidate_origin"].startswith("enlazado") and m["reciprocal_kegg_xref"] == "True" and m["constitution_vs_kegg"].startswith("idéntica") and m["stereochemistry"].startswith("sin estereoquímica") for m in M if m["d2_state"] == "Documentada")
check("05_documentada_solo_con_xref_reciproca_constitucion_y_sin_estereoquimica", doc_ok)
check("05_sin_documentada_por_solo_formula_o_xref", not [m for m in M if m["d2_state"] in ("Documentada", "Inferida") and not m["constitution_vs_kegg"].startswith("idéntica")])
# 6-7. Comparación de pares y formas
cmp_ok = all((m["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML") == (bool(m["chebi_formula"]) and el(m["chebi_formula"]) == el(m["sbml_formula"]) and m["chebi_charge"] == m["sbml_charge"]) for m in M)
check("06_pares_comparados_para_la_misma_representacion", cmp_ok)
fok = all((f["pair_matches_sbml"] == "True") == (el(f["formula"]) == el(f["sbml_formula"]) and f["charge"] == f["sbml_charge"]) for f in F)
check("07_formas_registradas_por_separado", fok and not [k for k, v in collections.Counter((f["species"], f["chebi_id"]) for f in F).items() if v > 1] and all(";" not in f["charge"] for f in F))
# 8. Especies especiales
spec = {m["species"]: m["special_species"] for m in M}
check("08_Mo_Se_R_identificadas", {s for s, v in spec.items() if v == "Mo"} == {"C18237[c]", "C21485[c]", "C19871[c]"} and {s for s, v in spec.items() if v == "Se"} == {"C05172[c]"} and {s for s, v in spec.items() if v == "R"} == {"C04261[c]", "C00615[c]"})
check("08_R_sin_equivalencia_forzada", all(m["d2_state"] in ("Provisional", "No establecida") for m in M if m["special_species"] == "R"))
qa = {q["question_key"]: q for q in Q}
check("08_limitaciones_en_preguntas", "Mo" in qa["G6-Q01"]["methodological_limitations"] and "Se" in qa["G11-Q01"]["methodological_limitations"] and "R" in qa["G7-Q03"]["methodological_limitations"]
      and "NH3" in qa["G6-Q03"]["methodological_limitations"] and "PPI" in qa["G10-Q01"]["methodological_limitations"])
# 9. C16737
c16 = [m for m in M if m["species"] == "C16737[c]"]
check("09_C16737_conserva_carga_menos_1", c16 and all(m["sbml_charge"] == "-1" and m["sbml_formula"] == "C6H10O6" for m in c16) and all(f["sbml_charge"] == "-1" for f in F if f["species"] == "C16737[c]"))
# 10. Rhea
check("10_preguntas_pendientes_de_Rhea", sorted(q["question_key"] for q in Q if q["requires_rhea"] == "True") == sorted(["G3-Q02", "G6-Q03", "G7-Q03", "G7-Q07", "G9-Q01"]))
# 11. Sin niveles de clasificación
LEV = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?)\b", re.I)
docs = TSV + ["README.md", "tx01_chebi_report.md"]
hits = [f for f in docs if os.path.exists(os.path.join(T, f)) and LEV.search(re.sub(r"(nivel|categoría)[^.\n]*Respaldada[^.\n]*", "", open(os.path.join(T, f), encoding="utf-8").read()))]
check("11_sin_niveles_de_clasificacion_de_reacciones", not hits, hits)
# 12. Integridad fuera de la carpeta
base = {l[66:].rstrip("\n"): l[:64] for l in open(a.baseline)}
changed = [f for f, h in base.items() if not os.path.exists(f) or hashlib.sha256(open(f, "rb").read()).hexdigest() != h]
check("12_archivos_fuera_de_tx01_chebi_intactos", not changed, changed[:5] or len(base))
# Reproducibilidad
p = subprocess.run([sys.executable, "-I", "-B", os.path.join(T, "code", "analyze_tx01.py"), "--outdir", a.rebuild], capture_output=True, text=True)
check("13_tablas_reproducibles_desde_raw", p.returncode == 0 and all(filecmp.cmp(os.path.join(T, f), os.path.join(a.rebuild, f), shallow=False) for f in TSV), p.stderr[-200:])
with open(os.path.join(T, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
