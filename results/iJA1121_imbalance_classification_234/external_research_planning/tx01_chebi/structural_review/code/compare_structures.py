#!/usr/bin/env python3
"""Revisión estructural de TX01 con RDKit (sin consultas de red).

Usa los registros archivados por la sesión TX01 (../raw/: mol de KEGG y JSON de ChEBI) y sus tablas
(../species_chebi_mapping.tsv, ../species_forms.tsv), sin modificarlos. Para cada especie y candidato:
InChI e InChIKey estándar calculados desde el mol de KEGG, comparados con los registrados en ChEBI por bloques:
  bloque 1 (14 caracteres): constitución, con H móviles normalizados por InChI;
  bloque 2 (8 caracteres): estereoquímica (y capas isotópicas);
  carácter final: protonación (N neutro; M, O... protones retirados o añadidos).
Además: centros estereogénicos asignados y no asignados en KEGG, y SMILES canónicos con carga para distinguir
tautómeros que el InChI estándar unifica. Reevalúa el estado D2 solo de las especies Inferidas por la
limitación estereoquímica. No asigna niveles a reacciones.

Uso, desde la raíz del repositorio y con el entorno aislado:
    results/.../tx01_chebi/structural_review/.venv/bin/python -I -B results/.../tx01_chebi/structural_review/code/compare_structures.py [--outdir <carpeta>]
"""
import argparse, collections, csv, json, os, re, sys

sys.dont_write_bytecode = True
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.inchi import MolToInchi, MolToInchiKey
from rdkit.Chem import rdinchi

RDLogger.DisableLog("rdApp.*")
BASE = "results/iJA1121_imbalance_classification_234"
T = os.path.join(BASE, "external_research_planning", "tx01_chebi")
RAW = os.path.join(T, "raw")
SR = os.path.join(T, "structural_review")
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=SR)
OUT = ap.parse_args().outdir
os.makedirs(OUT, exist_ok=True)


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(["" if v is None else v for v in r.values()])


def chebi(i):
    p = os.path.join(RAW, f"chebi__{i}.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p, encoding="utf-8"))
    ds, cd = d.get("default_structure") or {}, d.get("chemical_data") or {}
    rel = collections.defaultdict(set)
    for side in ("incoming_relations", "outgoing_relations"):
        for x in (d.get("ontology_relations") or {}).get(side, []):
            if x.get("relation_type") in ("is conjugate acid of", "is conjugate base of", "is tautomer of"):
                rel[x["relation_type"]].add(str(x["final_id"] if side == "outgoing_relations" else x["init_id"]))
    return dict(smiles=ds.get("smiles") or "", inchi=ds.get("standard_inchi") or "", key=ds.get("standard_inchi_key") or "", formula=cd.get("formula") or "", charge=cd.get("charge"), name=d.get("name", ""), rel=rel)


def kegg(c):
    p = os.path.join(RAW, f"kegg_mol__{c}.mol")
    if not os.path.exists(p):
        return None, "sin mol de KEGG"
    block = open(p, encoding="utf-8", errors="replace").read()
    if re.search(r"^\s+\S+\s+\S+\s+\S+\s+R#?\s", block, re.M) or re.search(r"\sR\s+0\s+0", block):
        return None, "el mol de KEGG contiene átomos R (entidad genérica)"
    m = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
    if m is None:
        m = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
        if m is None:
            return None, "RDKit no pudo leer el mol de KEGG"
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            pass
    return m, ""


def stereo(m):
    if m is None:
        return "", ""
    centers = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    assigned = sum(1 for _, c in centers if c != "?")
    return f"{assigned} asignados / {len(centers) - assigned} sin asignar", len(centers) - assigned


def blocks(k):
    return (k[:14], k[15:23], k[-1]) if k and len(k) == 27 else ("", "", "")


def canon(m):
    try:
        return Chem.MolToSmiles(Chem.RemoveHs(m, sanitize=False), isomericSmiles=True)
    except Exception:
        return ""


M = R(os.path.join(T, "species_chebi_mapping.tsv"))
FORMS = R(os.path.join(T, "species_forms.tsv"))
cand_ids = {(m["species"], m["chebi_id"]) for m in M}
extra = [dict(species=f["species"], chebi_id=f["chebi_id"], candidate_origin="forma relacionada (no candidato)", reciprocal_kegg_xref="", constitution_vs_kegg="", d2_state="", stereochemistry="")
         for f in FORMS if (f["species"], f["chebi_id"]) not in cand_ids]
rows, kcache = [], {}
for r in M + extra:
    s = r["species"][:-3]
    if s not in kcache:
        km, why = kegg(s)
        ki = MolToInchi(km) if km is not None else ""
        kk = MolToInchiKey(km) if km is not None else ""
        kcache[s] = (km, why, ki, kk, stereo(km), canon(km) if km is not None else "")
    km, why, ki, kk, (st_txt, unassigned), ksmi = kcache[s]
    c = chebi(r["chebi_id"].split(":")[1])
    ck = c["key"] if c else ""
    ci = c["inchi"] if c else ""
    cm = Chem.MolFromSmiles(c["smiles"]) if c and c["smiles"] else None
    csmi = canon(cm) if cm is not None else ""
    kb, cb = blocks(kk), blocks(ck)
    if not kk or not ck:
        res, detail = "no evaluable", why or ("ChEBI no registra InChIKey (entidad de clase o genérica)" if c else "registro ChEBI ausente")
    elif kk == ck:
        res, detail = "coincidencia completa", "InChIKey idéntico: constitución, estereoquímica y protonación"
    elif kb[0] == cb[0] and kb[1] == cb[1]:
        res, detail = "constitución y estereoquímica idénticas; distinta protonación", f"último carácter KEGG {kb[2]}, ChEBI {cb[2]}"
    elif kb[0] == cb[0]:
        if unassigned:
            res, detail = "coincidencia parcial: estereoquímica no especificada en KEGG", f"{unassigned} centros sin asignar en el mol de KEGG; ChEBI especifica la configuración"
        elif "/t" not in ci and "/b" not in ci:
            res, detail = "coincidencia parcial: estereoquímica no especificada en ChEBI", "KEGG especifica configuración y ChEBI no"
        else:
            res, detail = "incompatibilidad estereoquímica", "Ambas especifican estereoquímica y el bloque 2 difiere"
    else:
        res, detail = "constitución distinta", "El bloque 1 del InChIKey difiere" + (" (posible tautómero o representación no normalizada: el grafo de átomos pesados coincidía en TX01)" if r["constitution_vs_kegg"].startswith("idéntica") else "")
    rows.append(collections.OrderedDict(
        species=r["species"], chebi_id=r["chebi_id"], role="candidato" if (r["species"], r["chebi_id"]) in cand_ids else "forma relacionada", chebi_name=c["name"] if c else "", candidate_origin=r["candidate_origin"], reciprocal_kegg_xref=r["reciprocal_kegg_xref"],
        kegg_inchikey=kk, chebi_inchikey=ck, block1_constitution_equal=kb[0] == cb[0] if kk and ck else "", block2_stereo_equal=kb[1] == cb[1] if kk and ck else "",
        protonation_char_kegg=kb[2], protonation_char_chebi=cb[2], kegg_stereocenters=st_txt, chebi_stereo_layers="".join(sorted({l[0] for l in ci.split("/")[1:] if l[:1] in ("t", "b")})) or "ninguna",
        kegg_canonical_smiles=ksmi, chebi_canonical_smiles=csmi, comparison_result=res, detail=detail,
        tx01_d2_state=r["d2_state"], tx01_stereochemistry=r["stereochemistry"], kegg_inchi=ki, chebi_inchi=ci,
        sources=f"{RAW}/kegg_mol__{r['species'][:-3]}.mol; {RAW}/chebi__{r['chebi_id'].split(':')[1]}.json"))
write("structural_comparison.tsv", rows)

# ---------------------------------------------------------------- D2: solo las Inferidas por la limitación estereoquímica
rank = {"Documentada": 3, "Inferida": 2, "Provisional": 1, "No establecida": 0}
by = collections.defaultdict(list)
for m in M:
    by[m["species"]].append(m)


def best_tx01(ms):
    b = None
    for m in ms:
        k = (rank[m["d2_state"]], m["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML")
        if b is None or k > (rank[b["d2_state"]], b["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML"):
            b = m
    return b


changes = []
for s, ms in by.items():
    b = best_tx01(ms)
    if b["d2_state"] != "Inferida" or b["stereochemistry"].startswith("sin estereoquímica"):
        continue  # no forma parte de las 15 reevaluadas (Inferidas por la limitación estereoquímica)
    sc = next(x for x in rows if x["species"] == s and x["chebi_id"] == b["chebi_id"])
    others = [x for x in rows if x["species"] == s and x["chebi_id"] != b["chebi_id"]]
    ok = (b["candidate_origin"].startswith("enlazado") and b["reciprocal_kegg_xref"] == "True" and sc["block1_constitution_equal"] is True and sc["block2_stereo_equal"] is True
          and sc["comparison_result"] in ("coincidencia completa", "constitución y estereoquímica idénticas; distinta protonación")
          and b["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML")
    new = "Documentada" if ok else "Inferida"
    why = ("Referencia cruzada recíproca KEGG↔ChEBI; InChIKey calculado desde el mol de KEGG con los bloques de constitución y estereoquímica iguales al de ChEBI; la entrada tiene el mismo par fórmula-carga que el SBML"
           if ok else f"Se conserva Inferida: {sc['comparison_result']}" + ("" if b["candidate_origin"].startswith("enlazado") else "; el candidato procede de una búsqueda sin referencia cruzada en ninguna dirección, requisito de Documentada")
           + ("" if b["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML" else "; el par fórmula-carga del SBML no corresponde a esta entrada ni a ninguna forma registrada, así que la representación pertinente no es compatible"))
    if s in ("C01028[c]",):
        why += ". La correspondencia KEGG→ChEBI se establece con CHEBI:16570, cuyo SMILES canónico coincide con el mol de KEGG; con respecto al SBML, 16570 y su tautómero 57820 siguen sin discriminar (tautomer_review.tsv)"
    changes.append(collections.OrderedDict(
        species=s, chebi_id=b["chebi_id"], d2_before=b["d2_state"], d2_after=new, changed=new != b["d2_state"], comparison_result=sc["comparison_result"],
        kegg_inchikey=sc["kegg_inchikey"], chebi_inchikey=sc["chebi_inchikey"], reciprocal_kegg_xref=b["reciprocal_kegg_xref"], sbml_pair_in_entry=b["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML",
        other_candidates="; ".join(f"{x['chebi_id']}: {x['comparison_result']}" for x in others) or "ninguno", justification=why,
        evidence=f"structural_comparison.tsv ({s}, {b['chebi_id']}); {sc['sources']}"))
write("d2_changes.tsv", changes)

# ---------------------------------------------------------------- tautómeros
TAUT = {"C01028[c]": ["16570", "57820"], "C03557[c]": ["15573", "57418"], "C05172[c]": ["29269", "64331"]}
trows = []
for s, ids in TAUT.items():
    km, why, ki, kk, _, ksmi = kcache[s[:-3]]
    infos = {i: chebi(i) for i in ids}
    for i in ids:
        c = infos[i]
        cm = Chem.MolFromSmiles(c["smiles"]) if c["smiles"] else None
        csmi = canon(cm) if cm is not None else ""
        other = [j for j in ids if j != i][0]
        rel = "is tautomer of" if other in c["rel"].get("is tautomer of", set()) else ("conjugado ácido-base" if other in c["rel"].get("is conjugate acid of", set()) | c["rel"].get("is conjugate base of", set()) else "sin relación registrada en ChEBI")
        trows.append(collections.OrderedDict(
            species=s, chebi_id=f"CHEBI:{i}", chebi_name=c["name"], formula=c["formula"], charge=c["charge"], chebi_smiles=c["smiles"], chebi_canonical_smiles=csmi,
            chebi_inchikey=c["key"], same_inchikey_as_other=c["key"] == infos[other]["key"], relation_to_other=f"{rel} (CHEBI:{other})",
            kegg_canonical_smiles=ksmi, kegg_inchikey=kk, kegg_depiction_matches=csmi == ksmi and bool(csmi), sbml_pair=f"{next(m['sbml_formula'] for m in M if m['species'] == s)}, {next(m['sbml_charge'] for m in M if m['species'] == s)}",
            sbml_distinguishes=False,
            conclusion=("KEGG dibuja este tautómero; eso describe la representación de KEGG, no demuestra la del SBML. Correspondencia no discriminada" if csmi == ksmi and csmi else "KEGG no dibuja este tautómero; sigue siendo compatible con el par del SBML. Correspondencia no discriminada")))
write("tautomer_review.tsv", trows)
print(f"RDKit {rdBase.rdkitVersion}; InChI estándar 1 (capa InChI=1S); comparaciones {len(rows)}; reevaluadas {len(changes)}; cambios {sum(1 for c in changes if c['changed'])}; "
      f"resultados {dict(collections.Counter(r['comparison_result'] for r in rows))}")
