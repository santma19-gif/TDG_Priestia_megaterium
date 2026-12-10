#!/usr/bin/env python3
"""Comprobación del alcance después de la verificación retrospectiva (2026-11-13). Solo biblioteca estándar, sin red.

Compara el repositorio con la línea base tomada antes de la adenda de C16737.
Uso, desde la raíz del repositorio:
    python3 -I -B .../addendum_C16737/code/verify_scope_retro.py --baseline <sha256 previos a la adenda> --git-before <git status previo> --obsidian-before <sha256 del vault>
Escribe addendum_C16737/structural_verification_evidence/scope_check_log.txt.
"""
import argparse, collections, csv, hashlib, os, subprocess, sys

sys.dont_write_bytecode = True
H = "results/iJA1121_imbalance_classification_234/external_research_planning"
T = os.path.join(H, "tx01_chebi")
FR = os.path.join(T, "final_review_2026-11-13")
A = os.path.join(FR, "addendum_C16737")
E = os.path.join(A, "structural_verification_evidence")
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


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else ""


def load(p, strip=True):
    d = {}
    for l in open(p, encoding="utf-8"):
        h, path = l[:64], l[66:].rstrip("\n")
        d[path[2:] if strip and path.startswith("./") else path] = h
    return d


base = load(a.baseline)
now = set()
for root, dirs, files in os.walk("."):
    dirs[:] = [d for d in dirs if d not in (".git", ".venv")]
    for f in files:
        now.add(os.path.relpath(os.path.join(root, f)))
ALLOWED_MOD = {os.path.join(FR, "final_review_report.md"), os.path.join(FR, "decision_log.tsv")}
mod = sorted(p for p in base if p in now and base[p] != sha(p))
check("01_solo_modificados_los_autorizados", set(mod) == ALLOWED_MOD, mod)
check("02_ningun_archivo_eliminado", not [p for p in base if p not in now])
new = sorted(p for p in now if p not in base)
check("03_archivos_nuevos_solo_en_la_adenda", new and all(p.startswith(A + "/") for p in new), [p for p in new if not p.startswith(A + "/")][:5] or len(new))
# Fase estructural: sus archivos, incluido el registro, tienen el hash previo a la adenda
srf = [p for p in base if p.startswith(SR + "/")]
check("04_fase_estructural_igual_que_antes_de_la_adenda", srf and all(base[p] == sha(p) for p in srf), len(srf))
check("05_registro_estructural_actual_es_la_ejecucion_retrospectiva", sha(os.path.join(SR, "verification_log.txt")) == sha(os.path.join(E, "verification_log_retrospective_adjusted_baseline.txt")))
EXP = {
    "baseline_structural_original.txt": "30cd6fa974ebc8bdb25d9146aa86937463b357136e0d5550a9ede61b1b6c604b",
    "baseline_structural_adjusted.txt": "300af541c6aefe116ae29f3d3736c37cf5a8c98da879ceb71b3de3896e1c0b38",
    "git_status_before_structural.txt": "32b8ef3c36b0e936e7ea00b32e21f3d49dbdc509fcfc56cbfb512ecba07ce51a",
    "verification_log_post_C16737_2_fallos.txt": "20433ee74ae1fed01a10d2eb8a7ff059598d0a4f57e44fb2926687cbf9585ed9",
    "verification_log_retrospective_adjusted_baseline.txt": "04ea7eb248e6ff2afff3faac97df13cc5bd9a63854a50ba9bd581f1eee8f44ca",
}
check("06_evidencias_con_los_hashes_registrados", all(sha(os.path.join(E, f)) == h for f, h in EXP.items()))
fail_log = open(os.path.join(E, "verification_log_post_C16737_2_fallos.txt"), encoding="utf-8").read().splitlines()
check("07_registro_con_dos_fallos_identificados", [l.split("\t")[1] for l in fail_log if l.startswith("FALLO")] == ["09_registros_y_resultados_de_TX01_intactos", "10_sin_cambios_fuera_del_alcance"])
o = open(os.path.join(E, "baseline_structural_original.txt")).read().splitlines()
j = open(os.path.join(E, "baseline_structural_adjusted.txt")).read().splitlines()
diff = [(x, y) for x, y in zip(o, j) if x != y]
check("08_linea_base_ajustada_solo_cambia_el_informe", len(o) == len(j) and len(diff) == 1 and diff[0][0].endswith("tx01_chebi/tx01_chebi_report.md") and diff[0][1][:64] == sha(os.path.join(T, "tx01_chebi_report.md")))
retro = open(os.path.join(E, "verification_log_retrospective_adjusted_baseline.txt"), encoding="utf-8").read().splitlines()
check("09_retrospectiva_17_OK", len(retro) == 17 and all(l.startswith("OK\t") for l in retro))
# Planificación, D1-D4 y criterio 1.0
crit = "docs/metodologia/criterio_clasificacion_desbalances.md"
plan = [p for p in base if p.startswith(H + "/") and not p.startswith(T + "/")] + [crit]
check("10_planificacion_D1_D4_y_criterio_intactos", all(base.get(p) == sha(p) for p in plan) and os.path.join(H, "planning_methodological_decisions.md") in plan, len(plan))
# Estados D2
D = list(csv.DictReader(open(os.path.join(A, "d2_species_final.tsv"), encoding="utf-8"), delimiter="\t"))
check("11_TX01_final_26_4_3_2", collections.Counter(r["d2_current"] for r in D) == {"Documentada": 26, "Inferida": 4, "Provisional": 3, "No establecida": 2} and [r["species"] for r in D if r["changed_in_this_update"] == "True"] == ["C16737[c]"])
check("12_git_status_igual", subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True).stdout == open(a.git_before).read())
ob = load(a.obsidian_before, strip=False)
ob_now = sorted(os.path.join(r, f) for r, ds, fs in os.walk(VAULT) for f in fs if "/.obsidian" not in r and not r.endswith(".obsidian"))
check("13_obsidian_intacto", sorted(ob) == ob_now and all(ob[p] == sha(p) for p in ob), len(ob))
with open(os.path.join(E, "scope_check_log.txt"), "w", encoding="utf-8") as f:
    for x in res:
        f.write("\t".join(x) + "\n")
fails = [x for x in res if x[0] != "OK"]
print(f"{len(res) - len(fails)} OK, {len(fails)} fallos")
for x in fails:
    print("  ", *x)
sys.exit(1 if fails else 0)
