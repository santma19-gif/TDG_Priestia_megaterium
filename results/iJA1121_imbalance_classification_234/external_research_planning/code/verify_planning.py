#!/usr/bin/env python3
"""Verificación de la matriz de planificación de la investigación externa de G3 a G11 (versión ajustada).

Comprueba las 42 preguntas, sus textos y prioridades, TX01 y TX02, la ausencia de vínculos espurios con H[c]
y la conservación de las menciones literales de protones, las relaciones implícitas, la cobertura de las 91
reacciones, los temas principales y secundarios, la clasificación de dependencias, la correspondencia entre
tablas y script generador, la coherencia de identificadores y documentos, y (si se indica una línea base)
la integridad de los archivos fuera de esta carpeta. Escribe verification_log.txt en esta carpeta.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/code/verify_planning.py --rebuild <carpeta_vacía> [--baseline <sha256 de archivos externos>]
"""
import argparse, collections, csv, filecmp, glob, hashlib, os, re, subprocess, sys

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
H = os.path.join(BASE, "external_research_planning")
SH = os.path.join(BASE, "internal_G3_G11")
ap = argparse.ArgumentParser()
ap.add_argument("--rebuild", required=True)
ap.add_argument("--baseline")
a = ap.parse_args()
LEVELS = re.compile(r"\b(Respaldad[oa]s?|Probables?|No resuelt[oa]s?|Parcial|Sin respaldo|Validad[oa]s?|Indirecto por homolog\w*)\b(?!_)", re.I)
res = []


def check(n, ok, d=""):
    res.append(("OK" if ok else "FALLO", n, str(d)))


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


TSV = ["master_question_matrix.tsv", "cross_group_questions.tsv", "question_reaction_metabolite_map.tsv", "research_dependencies.tsv",
       "manual_review_cases.tsv", "research_priorities.tsv", "research_themes.tsv", "execution_sessions.tsv"]
bad = []
for f in TSV:
    lines = open(os.path.join(H, f), encoding="utf-8").read().splitlines()
    n = len(lines[0].split("\t"))
    if any(len(l.split("\t")) != n for l in lines) or len(set(lines[0].split("\t"))) != n:
        bad.append(f)
check("00_tsv_legibles_y_encabezados_consistentes", not bad, bad)

A = R(os.path.join(SH, "group_assignment.tsv"))
G = {r["reaction_id"]: r["group"] for r in A}
FOLD = collections.OrderedDict((r["group"], r["folder"]) for r in A)
src, hyps = {}, {}
for g, f in FOLD.items():
    for q in R(os.path.join(BASE, f, "selection", "open_questions.tsv")):
        src[f"{g}-{q['question_id']}"] = q
    hyps[g] = R(os.path.join(BASE, f, "selection", "hypotheses.tsv"))
M = R(os.path.join(H, "master_question_matrix.tsv"))
MK = {r["question_key"]: r for r in M}
C = R(os.path.join(H, "cross_group_questions.tsv"))
Q = R(os.path.join(H, "question_reaction_metabolite_map.tsv"))
T = R(os.path.join(H, "research_themes.tsv"))
D = R(os.path.join(H, "research_dependencies.tsv"))
P = R(os.path.join(H, "research_priorities.tsv"))
S = R(os.path.join(H, "execution_sessions.tsv"))
MR = R(os.path.join(H, "manual_review_cases.tsv"))

# 1-3. Preguntas, identificadores, textos y prioridades
check("01_42_preguntas_exactas", len(M) == 42 and sorted(MK) == sorted(src), len(M))
check("02_identificadores_globales_estables", [r["global_id"] for r in M] == [f"Q{i:03d}" for i in range(1, 43)] and all(r["question_key"] == k for r, k in zip(M, src)))
check("02_textos_originales_conservados", all(MK[k]["question"] == src[k]["question"] and MK[k]["original_question_id"] == k.split("-")[1] for k in src))
pc = collections.Counter(r["original_priority"] for r in M)
check("03_prioridades_20_P1_22_P2", pc == {"P1": 20, "P2": 22} and all(MK[k]["original_priority"] == "P" + src[k]["priority"] for k in src), dict(pc))
# 4. TX01 y TX02
tx1 = [r for r in C if r["transversal_theme"] == "TX01"]
tx2 = [r for r in C if r["transversal_theme"] == "TX02"]
check("04_TX01_12_preguntas_de_las_42", len(tx1) == 12 and all(r["counted_in_12_transversal"] == "True" and r["question_key"] in src for r in tx1))
check("04_TX02_4_preguntas_de_las_42", len(tx2) == 4 and all(r["counted_in_12_transversal"] == "False" and r["question_key"] in src for r in tx2))
curated = sorted(r["question_key"] for r in tx1 if r["requires_curated_equation"] == "True")
check("04_TX01_cinco_requieren_ecuacion_curada", curated == sorted(["G3-Q02", "G6-Q03", "G7-Q03", "G7-Q07", "G9-Q01"]), curated)
full = sorted(r["question_key"] for r in tx1 if r["fully_resolved_by_source"] == "True")
check("04_TX01_solo_G9-Q02_sin_parte_pendiente", full == ["G9-Q02"], full)
overlap = sorted(r["question_key"] for r in tx1 if r["requires_curated_equation"] == "True" and r["other_limitations"])
check("04_TX01_solapamiento_registrado", overlap == ["G3-Q02", "G6-Q03", "G7-Q03"], overlap)
t2 = {r["question_key"]: r for r in tx2}
check("04_TX02_partes_pendientes", t2["G3-Q01"]["part_pending_after_theme"] == "Ninguna" and t2["G7-Q02"]["part_pending_after_theme"] == "Ninguna"
      and "anómero" in t2["G7-Q01"]["part_pending_after_theme"] and "Rhea" in t2["G8-Q01"]["part_pending_after_theme"] and "provisional" in t2["G8-Q01"]["identity_status_D2"] and "anotación KEGG explícita" in t2["G8-Q01"]["identity_status_D2"])
# 5-6. Protones
spurious = {("G7-Q01", "bm00296"), ("G7-Q06", "bm00286"), ("G8-Q01", "bm00014"), ("G8-Q01", "bm00015"), ("G9-Q01", "bm00804"), ("G9-Q03", "bm00857")}
check("05_sin_vinculos_espurios_de_H_desde_la_pregunta", not [r for r in Q if r["metabolite"] == "H[c]" and r["link_basis"] == "especie mencionada en la pregunta"])
check("05_cinco_casos_sin_H", not [r for r in Q if r["metabolite"] == "H[c]" and (r["question_key"], r["reaction_id"]) in spurious - {("G9-Q03", "bm00857")}])
expected_h = set()
for k, q in src.items():
    g = k.split("-")[0]
    rx = q["reactions"].split(";")
    texts = [" ".join([q["question"], q["internal_motivation"], q["potential_sources"]])] + [h["observation"] + " " + h["proposed_explanation"] for h in hyps[g] if set(h["reactions"].split(";")) & set(rx)]
    mt = {m["metabolite"]: m for m in R(os.path.join(BASE, FOLD[g], "tables", "metabolites.tsv"))}
    for t in texts:
        for x in re.finditer(r"(?<![\w])H\[c\]", t):
            for rid in rx:
                if rid in t[max(0, x.start() - 100):x.end() + 100] and rid in mt.get("H[c]", {}).get("reactions_in_group", "").split(";"):
                    expected_h.add((k, rid))
got_h = {(r["question_key"], r["reaction_id"]) for r in Q if r["metabolite"] == "H[c]"}
check("06_menciones_literales_de_H_conservadas", got_h == expected_h and ("G9-Q03", "bm00857") in got_h, sorted(got_h))
# 7. Relaciones implícitas
imp = {(r["question_key"], r["reaction_id"], r["metabolite"]) for r in Q if r["relation_type"] == "implícita"}
check("07_dos_relaciones_implicitas", imp == {("G5-Q01", "bm01223", "UDCPP[c]"), ("G11-Q01", "bm01145", "C05172[c]")}, sorted(imp))
check("07_implicitas_no_alteran_preguntas", all(r["reaction_id"] not in src[r["question_key"]]["reactions"].split(";") for r in Q if r["relation_type"] == "implícita") and len(M) == 42)
check("07_tipos_de_relacion_validos", {r["relation_type"] for r in Q} <= {"explícita", "implícita"})
# 8. Cobertura y grupos
cons = R(os.path.join(SH, "tables", "consolidated_reactions.tsv"))
check("08_91_reacciones_y_grupos", len(cons) == 91 == len(G) and all(G[r["reaction_id"]] == r["group"] for r in cons) and all(G[r["reaction_id"]] == r["group"] == r["reaction_group_in_assignment"] for r in Q))
expl = {r["reaction_id"] for r in Q if r["relation_type"] == "explícita"}
check("08_89_explicitas_y_2_implicitas", len(expl) == 89 and set(G) - expl == {"bm01223", "bm01145"} and {r["reaction_id"] for r in Q} == set(G))
check("08_reacciones_de_cada_pregunta_en_el_mapa", all({x["reaction_id"] for x in Q if x["question_key"] == k and x["relation_type"] == "explícita"} == set(src[k]["reactions"].split(";")) for k in src))
# 9. Temas principales y secundarios
main = [q for t in T for q in t["questions"].split(";")]
check("09_un_tema_principal_por_pregunta", sorted(main) == sorted(src) and len(main) == len(set(main)))
check("09_tema_principal_coincide", all(MK[q]["research_theme"] == t["theme_id"] for t in T for q in t["questions"].split(";")))
sec_ok = all(t not in (MK[k]["research_theme"],) for k in MK for t in MK[k]["secondary_themes"].split(";") if t)
sec_tab = {(q, t["theme_id"]) for t in T for q in t["secondary_questions"].split(";") if q}
sec_mat = {(k, t) for k in MK for t in MK[k]["secondary_themes"].split(";") if t}
check("09_temas_secundarios_sin_duplicar_preguntas", sec_ok and sec_tab == sec_mat and len(M) == 42, sorted(sec_mat))
# 10-11. Dependencias
prior = [d for d in D if d["item_type"] == "pregunta-antecedente"]
check("10_categorias_de_antecedentes", {d["relation"] for d in prior} <= {"antecedente documental", "dependencia documental", "dependencia científica"} and len(prior) == 18, collections.Counter(d["relation"] for d in prior))
sci = sorted((d["from_item"], d["prior_block"]) for d in prior if d["relation"] == "dependencia científica")
check("11_cuatro_dependencias_cientificas", sci == sorted([("G3-Q05", "Acil-CoA y ACP"), ("G4-Q02", "CDP"), ("G5-Q03", "UDP"), ("G10-Q01", "ATP → AMP + PPI y CDP")]) and all(d["pending_proposal"] for d in prior if d["relation"] == "dependencia científica"), sci)
g5 = [d for d in prior if d["from_item"] == "G5-Q03"][0]
check("11_advertencia_UDP_criterio_1_0", "criterio 1.0" in g5["already_documented"] and "validación independiente" in g5["investigable_without_repeating"])
cited = sorted({c for d in prior for c in re.findall(r"\(([\w/.\-]+\.(?:tsv|md))\)", d["already_documented"])} | {c for d in prior for c in re.findall(r"(?<![\w/])(tables/[\w.\-]+\.tsv)\b", d["already_documented"])})
missing = [c for c in cited if not os.path.exists(os.path.join(BASE, c))]
check("11_rutas_de_antecedentes_existen", not missing, missing or len(cited))
# 12. Tablas generadas por el script
p = subprocess.run([sys.executable, "-I", "-B", os.path.join(H, "code", "build_planning.py"), "--outdir", a.rebuild], capture_output=True, text=True)
check("12_tablas_iguales_a_una_regeneracion", p.returncode == 0 and all(filecmp.cmp(os.path.join(H, f), os.path.join(a.rebuild, f), shallow=False) for f in TSV), p.stderr[-200:])
# 13. Identificadores de temas
ids = {t["theme_id"] for t in T}
used = {r["research_theme"] for r in M} | {x for r in M for x in r["secondary_themes"].split(";") if x} | {r["theme_id"] for r in P} | {x for s in S for x in s["themes"].split(";")} | {r["transversal_theme"] for r in C}
check("13_identificadores_de_temas_consistentes", used <= ids and {r["theme_id"] for r in P} == ids and ids >= {"TX01", "TX02"}, sorted(used - ids))
check("13_identificadores_unicos", len({r["global_id"] for r in M}) == 42 and len(ids) == len(T) and len({r["case_id"] for r in MR}) == len(MR))
check("13_casos_manuales_separados", all(r["is_external_question"] == "False" and r["group_matches_assignment"] == "True" for r in MR))
pairs = collections.defaultdict(set)
for d in D:
    if d["item_type"] == "pregunta-pregunta":
        pairs[frozenset((d["from_item"], d["to_item"]))].add(d["relation"])
check("13_sin_relaciones_contradictorias", all(len(v) == 1 for v in pairs.values()))
# 14. Coherencia de documentos
readme = open(os.path.join(H, "README.md"), encoding="utf-8").read()
plan = open(os.path.join(H, "consolidated_research_plan.md"), encoding="utf-8").read()
dec = open(os.path.join(H, "planning_methodological_decisions.md"), encoding="utf-8").read()
check("14_decisiones_documentadas", all(re.search(rf"^## D{i}\. ", dec, re.M) for i in range(1, 5)) and "planning_methodological_decisions.md" in readme and "planning_methodological_decisions.md" in plan)
check("14_cifras_coherentes_en_documentos", all(x in plan for x in ("G3-Q02, G6-Q03, G7-Q03, G7-Q07 y G9-Q01", "G9-Q02", "42", "TX02")) and "42" in readme and "execution_sessions.tsv" in readme)
stale = [x for x in ("En 4 de ellas", "cuatro necesitan", "4 de ellas (G6-Q03") if x in plan or x in readme]
check("14_sin_afirmaciones_obsoletas", not stale, stale)
lev = [f for f in TSV if LEVELS.search(re.sub(r"solapamiento parcial", "", open(os.path.join(H, f), encoding="utf-8").read(), flags=re.I))]
check("14_sin_niveles_de_evidencia", not lev, lev)
check("14_archivos_de_origen_existen", all(os.path.exists(r["source_file"]) for r in M) and all(os.path.exists(x) for r in Q for x in r["source_files"].split(";")))
# 15. Integridad fuera de la carpeta
if a.baseline:
    base = {l[66:].rstrip("\n"): l[:64] for l in open(a.baseline)}
    changed = [f for f, h in base.items() if not os.path.exists(f) or hashlib.sha256(open(f, "rb").read()).hexdigest() != h]
    check("15_archivos_fuera_de_la_carpeta_intactos", not changed, changed[:5] or len(base))
else:
    check("15_archivos_fuera_de_la_carpeta_intactos", False, "sin línea base: no evaluado")

srcs = [os.path.join(SH, "group_assignment.tsv"), os.path.join(SH, "tables", "consolidated_reactions.tsv")] + sorted(p for f in FOLD.values() for p in glob.glob(os.path.join(BASE, f, "selection", "*.tsv")) + [os.path.join(BASE, f, "tables", "metabolites.tsv")])
with open(os.path.join(H, "verification_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
    f.write("# fuentes leídas (sha256)\n")
    for s_ in srcs:
        f.write(f"# {s_}\t{hashlib.sha256(open(s_, 'rb').read()).hexdigest()}\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
