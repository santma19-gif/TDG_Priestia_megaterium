#!/usr/bin/env python3
"""Tabla consolidada de estados D2 de las 35 especies de TX01, antes y después de la actualización de C16737.

Uso, desde la raíz del repositorio:
    python3 -I -B .../addendum_C16737/code/build_d2_final.py --out <archivo.tsv>
Solo lee tablas archivadas; no usa la red.
"""
import argparse, csv, os, re, sys

sys.dont_write_bytecode = True
T = "results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi"
ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
a = ap.parse_args()


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


# 1. Estado D2 por especie en TX01 (tabla de la sección 2 del informe; copia previa a la revisión final)
tx01 = {}
for l in open(os.path.join(T, "final_review_2026-11-13", "previous_versions", "tx01_chebi_report.md"), encoding="utf-8"):
    m = re.match(r"\| (C\d{5}) \(.*?\) \| (.*?) \| (Documentada|Inferida|Provisional|No establecida) \|", l)
    if m:
        tx01[m.group(1) + "[c]"] = (m.group(2), m.group(3))
# 2. Revisión estructural
d2c = {r["species"]: r for r in R(os.path.join(T, "structural_review", "d2_changes.tsv"))}
# 3. Revisión final (sin cambios de estado): candidato preferido de C20248 (P1) y representación de KEGG en C05172 (P2)
pref = {"C20248[c]": "CHEBI:61125", "C05172[c]": "CHEBI:64331 (representación de KEGG; tautómero 29269 no discriminado en el SBML)"}
# 4. Par del SBML registrado en ChEBI (cualquier forma)
pair = {}
for f in R(os.path.join(T, "species_forms.tsv")):
    pair[f["species"]] = pair.get(f["species"], False) or f["pair_matches_sbml"] == "True"
# 5. Actualización autorizada por el usuario el 2026-11-13
UPDATE = {"C16737[c]": ("Documentada", "D2 se refiere a la correspondencia de identidad KEGG→ChEBI; el par del SBML (C6H10O6, -1), no registrado en ChEBI, se registra como aspecto separado")}

rows = []
for sp in sorted(tx01):
    cand, st0 = tx01[sp]
    st1 = d2c[sp]["d2_after"] if sp in d2c else st0
    best = pref.get(sp) or (d2c[sp]["chebi_id"] if sp in d2c else cand)
    st2 = st1  # revisión final: ningún cambio de estado
    st3, note = UPDATE.get(sp, (st2, ""))
    rows.append([sp, best, st0, st1, st2, st3, str(st3 != st2), str(pair.get(sp, False)), note])
assert len(rows) == 35, len(rows)
with open(a.out, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["species", "preferred_chebi", "d2_tx01", "d2_structural_review", "d2_final_review", "d2_current", "changed_in_this_update", "sbml_pair_registered_in_chebi", "note"])
    w.writerows(rows)
from collections import Counter
print("antes:", dict(Counter(r[4] for r in rows)), "después:", dict(Counter(r[5] for r in rows)))
