#!/usr/bin/env python3
"""Verificación independiente de los resultados finales del bloque CDP.

No modifica resultados. Escribe solo el registro indicado en --log.
Uso, desde la raíz del repositorio:
  python3 -I -B verify_outputs.py --run2 <carpeta_segunda_ejecucion> --log <archivo>
"""
import argparse, collections, csv, hashlib, json, os, re, sys
import xml.etree.ElementTree as ET
from fractions import Fraction as F
ap = argparse.ArgumentParser(); ap.add_argument("--run2", required=True); ap.add_argument("--log", required=True); a = ap.parse_args()
C = "results/iJA1121_imbalance_classification_234/cdp"; FIN = os.path.join(C, "tables_final")
log = []; fails = []
def say(*x): log.append(" ".join(str(i) for i in x))
def check(name, ok, detail=""):
    say(("OK   " if ok else "FALLO"), name, detail)
    if not ok: fails.append(name)
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
EXPECT = {"analysis_log.txt","cmp_charge_effect.tsv","control_reactions.tsv","exceptions.tsv","external_reaction_balance.tsv","lipid_class_contrast.tsv","literature_references.tsv","metabolite_contrast.tsv","pg_synthase_control.tsv","query_register.tsv","reaction_table_19.tsv"}
have = set(os.listdir(FIN)); check("tables_final sin faltantes ni sobrantes", have == EXPECT, f"faltan={sorted(EXPECT-have)} sobran={sorted(have-EXPECT)}")
two = set(os.listdir(a.run2)); check("segunda ejecución con los mismos archivos", two == have, f"dif={sorted(two ^ have)}")
same = [f for f in sorted(have & two) if sha(os.path.join(FIN, f)) == sha(os.path.join(a.run2, f))]
check("tablas idénticas entre ejecuciones", len(same) == len(have), f"{len(same)}/{len(have)}")
reg = list(csv.DictReader(open(os.path.join(FIN, "query_register.tsv"), encoding="utf-8"), delimiter="\t"))
rows, bad_hash, missing, extra, unl = [], [], [], [], []
for folder in ("raw", "raw_supplement", "raw_supplement2", "raw_supplement3"):
    p = os.path.join(C, folder); man = list(csv.DictReader(open(os.path.join(p, "manifest.tsv"), encoding="utf-8"), delimiter="\t")); say("manifiesto", folder, len(man))
    listed = set()
    for r in man:
        listed.add(r["file"]); rows.append((folder, r["source"], r["identifier"], r["url"], r["retrieved_utc"], r["http_status"], r["sha256"], os.path.join(folder, r["file"])))
        f = os.path.join(p, r["file"])
        if not os.path.exists(f): missing.append(f)
        elif sha(f) != r["sha256"]: bad_hash.append(f)
    disk = set(os.listdir(p)) - {"manifest.tsv"}; unl += sorted(disk - listed)
check("registro idéntico a los manifiestos", [(r["batch"], r["source"], r["identifier"], r["url"], r["retrieved_utc"], r["http_status"], r["sha256"], r["raw_file"]) for r in reg] == rows, f"{len(reg)} filas")
check("archivos crudos presentes", not missing, str(missing)); check("hashes de crudos correctos", not bad_hash, str(bad_hash)); check("sin archivos crudos no listados", not unl, str(unl))
check("consultas previas intactas en número", [sum(1 for x in rows if x[0] == f) for f in ("raw", "raw_supplement", "raw_supplement2")] == [96, 47, 15])
PRE = {"control_reactions.tsv":"2d388cbe4780fb42","external_reaction_balance.tsv":"f57cc82e71aae473","lipid_class_contrast.tsv":"cd479c646115ae00","metabolite_contrast.tsv":"967c243404acd312","pg_synthase_control.tsv":"6e69877cf0706ed3","reaction_table_19.tsv":"2461a07577e05e52"}
for f, h in PRE.items(): check("preliminar sin cambios " + f, sha(os.path.join(C, "tables", f))[:16] == h)
check("analysis_log preliminar presente", os.path.getsize(os.path.join(C, "tables", "analysis_log.txt")) == 423)
REF = {"models/iJA1121/41598_2019_55041_MOESM2_ESM.xml":"2d13f6d31b96b54fc2f220a2854305bdf0578f95adaf04b1522c169d2ab805d6","data/models/iJA1121/iJA1121.xml":"2d13f6d31b96b54fc2f220a2854305bdf0578f95adaf04b1522c169d2ab805d6","results/memote/reporte_DSM_319_bactabolize.html":"28a12e8e41ae9308cbe7b07586aa13d993495e6f3c627036803fe45a31700a13","results/memote/reporte_DSM_319_gapseq.html":"c99f51516ea5f2a20e169b2afbb766c3b92a481c6e788d4c7e946a608829d162","results/memote/reporte_NBRC_15308_bactabolize.html":"bc7d561c33433c8bf7bd1a0c8de8af08b2257906b172e7f551b8b26dea43ccd5","results/memote/reporte_NBRC_15308_gapseq.html":"d671254960891bd41b68a874ba52f5499dd66a018491abcad14b112194347428","results/memote/reporte_iJA1121.html":"6048012a17ff5f4cc8dfda12f0e8030146b8b47a9d58633ca4d508ca8df771f3"}
for f, h in REF.items(): check("hash " + f, sha(f) == h, sha(f))
check("clasificación de 234 sin cambios", sha("results/iJA1121_imbalance_classification_234/tables/reaction_classification_234.tsv")[:16] == "f1842019cc904f32")
# Recalculo independiente desde el SBML (no usa el código de clasificación)
NS = "{http://www.sbml.org/sbml/level3/version1/core}"; FBC = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"
fix = lambda s, p: re.sub(r"__(\d+)__", lambda m: chr(int(m.group(1))), s[len(p):] if s.startswith(p) else s)
m = ET.parse("models/iJA1121/41598_2019_55041_MOESM2_ESM.xml").getroot().find(NS + "model")
sp = {fix(s.get("id"), "M_"): (s.get(FBC + "chemicalFormula"), int(s.get(FBC + "charge") or 0)) for s in m.find(NS + "listOfSpecies")}
def el(f):
    b = collections.Counter()
    for x, n in re.findall(r"([A-Z][a-z]?)(\d*)", f or ""): b[x] += int(n) if n else 1
    return b
rx = {}
for r in m.find(NS + "listOfReactions"):
    d = {}
    for l, g in (("listOfReactants", -1), ("listOfProducts", 1)):
        e = r.find(NS + l)
        if e is not None:
            for x in e: d[fix(x.get("species"), "M_")] = d.get(fix(x.get("species"), "M_"), F(0)) + g * F(x.get("stoichiometry"))
    rx[fix(r.get("id"), "R_")] = d
T = list(csv.DictReader(open(os.path.join(FIN, "reaction_table_19.tsv"), encoding="utf-8"), delimiter="\t"))
ids = sorted(x["reaction_id"] for x in T)
exp_ids = sorted(["bm00534","bm00535","bm00536","bm00537","bm00538","bm00539","bm00623","bm00624","bm00625","bm01563"] + [f"bm0{n}" for n in range(1580, 1589)])
check("19 reacciones esperadas", ids == exp_ids, f"{len(ids)}")
dif = []
for x in T:
    d = rx[x["reaction_id"]]; v = collections.Counter(); q = F(0)
    for s, c in d.items():
        for e, n in el(sp[s][0]).items(): v[e] += c * n
        q += c * sp[s][1]
    v = {e: n for e, n in v.items() if n}
    txt = ";".join(f"{e}{int(v[e]):+d}" for e in sorted(v)) or "0"; qtxt = f"{int(q):+d}" if q else "0"
    if txt != x["delta_elements"] or qtxt != x["delta_charge"]: dif.append((x["reaction_id"], txt, qtxt, x["delta_elements"], x["delta_charge"]))
check("desbalances recalculados de forma independiente", not dif, str(dif))
pat = collections.Counter((x["subgroup"], x["delta_elements"], x["delta_charge"], x["evidence_state"]) for x in T)
check("patrones por subgrupo", pat == collections.Counter({("PS_ramificada","H-1","0","Probable"):6,("PS_lineal","H-1","0","Respaldado"):3,("LTA_CDPglicerol","H-24","0","Probable"):9,("WTA_TagB_TagF","H-47","0","Respaldado"):1}), str(dict(pat)))
check("LTA como hipótesis pendiente", all("Hipótesis pendiente" in x["functional_status"] for x in T if x["subgroup"] == "LTA_CDPglicerol"))
check("ninguna reacción validada funcionalmente", not any(x["functional_status"].lower().startswith("valid") for x in T))
check("referencia externa en cada reacción", all(x["external_reference"] for x in T))
c = {x["metabolite"]: x for x in csv.DictReader(open(os.path.join(FIN, "metabolite_contrast.tsv"), encoding="utf-8"), delimiter="\t")}
check("CMP: fórmula coincide, carga no", c["CMP[c]"]["formula_match_chebi"] == "True" and c["CMP[c]"]["charge_match_chebi"] == "False" and c["CMP[c]"]["sbml_charge"] == "-1" and c["CMP[c]"]["chebi_charge"] == "-2")
check("CMP presente en las 19", all("CMP[c]" in rx[i] for i in ids))
ex = {x["reaction_id"]: x for x in csv.DictReader(open(os.path.join(FIN, "exceptions.tsv"), encoding="utf-8"), delimiter="\t")}
check("excepción bm01563", ex["bm01563"]["in_block"] == "True" and ex["bm01563"]["delta_after_chebi"] == "H-45" and ex["bm01563"]["closes_with_protons"] == "True")
check("excepción bm01551 fuera del bloque", ex["bm01551"]["in_block"] == "False" and "bm01551" not in ids and ex["bm01551"]["delta_elements"] == "H+1")
big = os.path.join(C, "raw_supplement")
rj = json.load(open(os.path.join(big, "bigg_universal_rxn__LIPO4S24_BS.json"), encoding="utf-8"))
vb = collections.Counter(); qb = F(0)
for x in rj["metabolites"]:
    mj = json.load(open(os.path.join(big, f"bigg_universal_met__{x['bigg_id']}.json"), encoding="utf-8")); s = F(str(x["stoichiometry"]))
    for e, n in el(mj["formulae"][0]).items(): vb[e] += s * n
    qb += s * (mj["charges"][-1] if mj["charges"] else 0)
say("BiGG LIPO4S24_BS elementos", {e: float(n) for e, n in vb.items() if n} or "balanceada", "carga", float(qb))
check("LIPO4S24_BS balanceada en elementos", not {e: n for e, n in vb.items() if n})
say("RESULTADO", "SIN FALLOS" if not fails else f"FALLOS: {fails}")
open(a.log, "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(log))
