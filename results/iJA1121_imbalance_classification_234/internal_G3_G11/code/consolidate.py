#!/usr/bin/env python3
"""Consolidación de la caracterización interna de G3 a G11.

Lee la asignación común y, de cada grupo, la tabla de reacciones, la selección redactada y su
verification_log.txt. Escribe tablas consolidadas, comprueba la cobertura global y el estado de
verificación de cada grupo, y genera verification_log.txt y manifest_sha256.tsv del consolidado.
No asigna niveles de evidencia.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/consolidate.py [--outdir <carpeta_vacia>]
"""
import argparse, collections, csv, glob, hashlib, os, re, sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
SH = os.path.join(BASE, "internal_G3_G11")
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=os.path.join(SH, "tables"))
OUT = ap.parse_args().outdir
if os.path.isdir(OUT) and os.listdir(OUT):
    sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t")) if os.path.exists(p) else []


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(list(r.values()))


A = R(os.path.join(SH, "group_assignment.tsv"))
groups = list(collections.OrderedDict.fromkeys(r["group"] for r in A))
info = {r["reaction_id"]: r for r in R(os.path.join(BASE, "tables", "reaction_classification_234.tsv"))}
SIG = {"+UDPG[c]|-UDP[c]", "+UDPNAG[c]|-UDP[c]", "+CDPGL[c]|-CMP[c]", "+CMP[c]|-SER[c]", "+AMP[c]|+PPI[c]|-ATP[c]|-DALA[c]", "+AMP[c]|+PPI[c]|-ATP[c]|-LYS[c]", "+COA[c]", "+ACP[c]|-COA[c]"}
g2 = {r["reaction_id"] for r in R(os.path.join(BASE, "oxoacid_dehydrogenase", "tables", "reaction_table_13.tsv"))}
expected = {k for k, r in info.items() if r["currency_signature"] not in SIG and r["primary_group"] != "ACP_fragmento"} - g2

rows, qrows, summary, checks = [], [], [], []
for g in groups:
    ga = [r for r in A if r["group"] == g]
    folder = os.path.join(BASE, ga[0]["folder"])
    rt = R(glob.glob(os.path.join(folder, "tables", "reaction_table_*.tsv"))[0])
    sg = R(os.path.join(folder, "selection", "subgroups.tsv"))
    hy = R(os.path.join(folder, "selection", "hypotheses.tsv"))
    nh = R(os.path.join(folder, "selection", "cases_without_hypothesis.tsv"))
    rp = R(os.path.join(folder, "selection", "representative_reactions.tsv"))
    qs = R(os.path.join(folder, "selection", "open_questions.tsv"))
    vlog = [l.rstrip("\n").split("\t") for l in open(os.path.join(folder, "verification_log.txt"), encoding="utf-8")]
    sub = {x: s["subgroup"] for s in sg for x in s["reactions"].split(";")}
    hyp = collections.defaultdict(list)
    for h in hy:
        for x in h["reactions"].split(";"):
            hyp[x].append(h["hypothesis_id"])
    qq = collections.defaultdict(list)
    for q in qs:
        for x in q["reactions"].split(";"):
            qq[x].append(q["question_id"])
    rep = {r["reaction_id"]: r["priority"] for r in rp}
    nohyp = {r["reaction_id"] for r in nh}
    for r in rt:
        k = r["reaction_id"]
        dh, dq = Fr(r["delta_H"]), Fr(r["delta_charge"])
        if r["delta_elements"] == "0":
            rel = "solo_carga"
        elif not re.fullmatch(r"H[+-]\d+", r["delta_elements"]):
            rel = "otros_elementos"
        else:
            rel = "H_igual_carga" if dq == dh else ("carga_0" if dq == 0 else "otra_relacion")
        rows.append(collections.OrderedDict(
            group=g, folder=ga[0]["folder"], reaction_id=k, subgroup=sub.get(k, ""), name=r["name"][:120], delta_elements=r["delta_elements"], delta_charge=r["delta_charge"],
            H_charge_relation=rel, evaluability=r["evaluability"], odd_electron_species=r["odd_electron_species"], hypotheses=";".join(hyp.get(k, [])),
            without_internal_hypothesis=k in nohyp, representative_priority=rep.get(k, ""), questions=";".join(qq.get(k, []))))
    for q in qs:
        qrows.append(collections.OrderedDict(group=g, question_id=q["question_id"], priority=q["priority"], n_reactions=len(q["reactions"].split(";")), reactions=q["reactions"],
                                             question=q["question"], evidence_type=q["evidence_type"], potential_sources=q["potential_sources"]))
    fails = [x for x in vlog if x[0] != "OK"]
    summary.append(collections.OrderedDict(
        group=g, group_name=ga[0]["group_name"], folder=ga[0]["folder"], reactions=len(rt), subgroups=len(sg), hypotheses=len(hy), without_hypothesis=len(nohyp),
        representatives_p1=sum(1 for r in rp if r["priority"] == "1"), representatives_p2=sum(1 for r in rp if r["priority"] == "2"),
        questions_p1=sum(1 for q in qs if q["priority"] == "1"), questions_p2=sum(1 for q in qs if q["priority"] == "2"),
        partially_evaluable=sum(1 for r in rt if r["evaluability"] != "completa"), verification_checks=len(vlog), verification_failures=len(fails)))
    checks.append((f"{g}_verificacion_sin_fallos", not fails and len(vlog) > 0, f"{len(vlog)} comprobaciones"))
    checks.append((f"{g}_cobertura_declarada", len(rt) == int(ga[0]["declared_n"]) and {r["reaction_id"] for r in rt} == {r["reaction_id"] for r in ga}, f"{len(rt)} de {ga[0]['declared_n']}"))
    checks.append((f"{g}_cada_reaccion_con_hipotesis_o_sin_hipotesis", all(hyp.get(r["reaction_id"]) or r["reaction_id"] in nohyp for r in rt)))

ids = [r["reaction_id"] for r in rows]
checks += [
    ("nueve_grupos", len(groups) == 9 and groups == [f"G{i}" for i in range(3, 12)], ",".join(groups)),
    ("91_reacciones", len(ids) == 91, len(ids)),
    ("sin_identificadores_repetidos", len(set(ids)) == len(ids)),
    ("ninguna_omitida", not (expected - set(ids)), sorted(expected - set(ids))),
    ("ninguna_ajena", not (set(ids) - expected), sorted(set(ids) - expected)),
    ("asignacion_igual_a_tablas", sorted(ids) == sorted(r["reaction_id"] for r in A)),
]
write("consolidated_reactions.tsv", rows)
write("consolidated_questions.tsv", qrows)
write("group_summary.tsv", summary)
with open(os.path.join(SH, "verification_log.txt"), "w", encoding="utf-8") as f:
    for name, ok, *d in checks:
        f.write("\t".join(["OK" if ok else "FALLO", name, str(d[0]) if d else ""]) + "\n")
fails = [c for c in checks if not c[1]]
if not fails:
    files = sorted(os.path.relpath(os.path.join(d, x), SH) for d, _, fs in os.walk(SH) for x in fs if x != "manifest_sha256.tsv")
    with open(os.path.join(SH, "manifest_sha256.tsv"), "w", encoding="utf-8") as f:
        f.write("path\tbytes\tsha256\n")
        for p in files:
            full = os.path.join(SH, p)
            f.write(f"{p}\t{os.path.getsize(full)}\t{hashlib.sha256(open(full, 'rb').read()).hexdigest()}\n")
print(f"consolidado: {len(checks) - len(fails)} OK, {len(fails)} fallos")
for c in fails:
    print("  ", c)
sys.exit(1 if fails else 0)
