#!/usr/bin/env python3
"""Tabla de la simulación retrospectiva del criterio común sobre G2 (13) y Acil-CoA/ACP (24).

Combina los niveles originales, leídos de las tablas archivadas de cada bloque, con los niveles
por componente asignados en la simulación del 2026-11-13. No consulta la red, no modifica las
tablas de evidencia y no recalcula balances: los niveles de masa y carga, la especie decisiva y
la justificación se registran aquí tal como se decidieron en la simulación revisada por el usuario.

Criterio aplicado: docs/metodologia/criterio_clasificacion_desbalances.md (versión 1.0).
Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/criterion_2026-11-13/code/build_retrospective_simulation.py --outdir <carpeta_vacia>
"""
import argparse, collections, csv, os, sys

B = "results/iJA1121_imbalance_classification_234"
SRC = {"G2": B + "/oxoacid_dehydrogenase/external/tables/reaction_evidence.tsv",
       "Acil": B + "/acyl_coa_acp/external/tables/reaction_evidence.tsv"}
EV = {"G2": "G2-RE; G2-ME; G2-RC", "Acil": "RE; ME; SA"}
R, P = "Respaldado", "Probable"

# reacción: (masa, carga, elemento decisivo, justificación)
SIM = {
    # G2, SG1: descarboxilación E1
    "bm00288": (P, P, "H+ omitido; aducto C05381", "Masa: falta un H+ frente a las referencias globales de E1 (identificado, no justificado; ubicación por analogía). Carga: aducto con paridad impar (contradictoria)."),
    "bm01186": (P, P, "H+ omitido; aducto C05125", "Masa: H+ identificado; su ubicación se apoya en CHEBI:58939 y en un precedente de modelado (BiGG PDHam1hi), que no basta para justificarlo (antes componente H Respaldado). Carga: aducto contradictorio."),
    "bm01190": (P, P, "H+ omitido; aducto C21017", "Igual que bm00288."),
    "bm01192": (P, P, "H+ omitido; aducto C15978", "Igual que bm00288."),
    "bm01194": (P, P, "H+ omitido; aducto C15976", "Igual que bm00288."),
    "bm01196": (P, P, "H+ omitido; aducto C15974", "Igual que bm00288."),
    # G2, SG2: transferencia reductora E1
    "bm00287": (P, P, "Aducto C05381; carboxilo de C16254", "Masa: el carboxilo del aducto y de C16254 solo cierra con formas derivadas por analogía. Carga: aducto contradictorio."),
    "bm01187": (R, P, "Aducto C05125", "Masa: fórmulas emparejadas en ChEBI; el par lipoilo/acil-dihidrolipoilo se cancela (relación química). Carga: aducto contradictorio."),
    "bm01191": (R, P, "Aducto C21017", "Igual que bm01187."),
    "bm01193": (R, P, "Aducto C15978", "Igual que bm01187."),
    "bm01195": (R, P, "Aducto C15976", "Igual que bm01187."),
    "bm01197": (R, P, "Aducto C15974", "Igual que bm01187."),
    # G2, SG3
    "bm01188": (P, P, "COA[c]; H+ producto de más", "Masa: H+ producto de más frente a RHEA:30795 (identificado, no justificado; antes componente H Respaldado). Carga: COA[c] C21H32N7O16P3S/-3 con paridad impar (contradictoria); ChEBI empareja esa fórmula con -4."),
    # Acil, S1
    "bm01500": (R, P, "COA[c]", "Masa: H33 documentado en ModelSEED frente a la fórmula del anión de COA[c]; par ACP cancelado. Carga: el 0 observado requiere el -3 de COA[c] (contradictoria)."),
    "bm01501": (R, P, "COA[c]", "Igual que bm01500."),
    "bm01502": (R, P, "COA[c]", "Igual que bm01500."),
    "bm01503": (R, P, "COA[c]", "Igual que bm01500."),
    "bm01504": (R, P, "COA[c]", "Igual que bm01500."),
    "bm01505": (R, P, "COA[c]", "Igual que bm01500."),
    "bm01506": (P, P, "COA[c]; identidad de TDCOA", "Masa: identidad de TDCOA asignada por nombre, corroborada por la fórmula (inferida). Carga: el +3 observado requiere el -3 de COA[c] (contradictoria); con la carga documentada sería +4. Par ACP cancelado."),
    "bm01630": (R, P, "COA[c]", "Masa: C01033 neutra emparejada en ChEBI; par ACP cancelado. Carga: COA[c] contradictoria."),
    "bm01508": (R, P, "C00412[c]; COA[c]", "Masa: fórmula neutra de C00412 documentada. Carga: C00412 y COA[c] contradictorias; la relación entre ambas no predice su diferencia, así que no se cancelan."),
    # Acil, S2
    "bm00510": (R, P, "GL3P[c]", "Masa: GL3P y LPA documentados; PMTCOA y COA[c] se cancelan. Carga: GL3P[c] contradictoria."),
    "bm00511": (P, P, "GL3P[c]; COA[c]; TDCOA; cpd15331", "Masa: identidad de TDCOA inferida y forma de cpd15331 no documentada. Carga: GL3P[c] y COA[c] contradictorias."),
    "bm00512": (P, P, "GL3P[c]; C00412[c]; COA[c]; cpd15329", "Masa: forma de cpd15329 no documentada. Carga: GL3P[c], C00412 y COA[c] contradictorias."),
    # Acil, S3
    "bm00520": (P, P, "COA[c]; identidad de TDCOA", "Masa: identidad de TDCOA inferida; LPA y PA se cancelan. Carga: COA[c] contradictoria."),
    "bm00521": (R, P, "C00412[c]; COA[c]", "Masa: fórmula de C00412 documentada; LPA y PA se cancelan. Carga: C00412 y COA[c] contradictorias."),
    "bm00522": (R, P, "COA[c]", "Masa: H33 documentado en ModelSEED; LPA y PA se cancelan. Carga: el 0 observado requiere el -3 de COA[c] (contradictoria)."),
    "bm00523": (R, P, "COA[c]", "Igual que bm00522."),
    "bm00524": (R, P, "COA[c]", "Igual que bm00522."),
    "bm00525": (R, P, "COA[c]", "Igual que bm00522."),
    "bm00526": (R, P, "COA[c]", "Igual que bm00522."),
    "bm00527": (R, P, "COA[c]", "Igual que bm00522."),
    # Acil, S4 a S6
    "bm00289": (P, P, "C16254 en forma ácida", "Masa: producto en forma ácida frente al carboxilato de RHEA:15213 (identificado, no justificado). Carga: C16254 solo con fórmula KEGG, sin carga registrada (incompleta); SUCCOA y COA[c] se cancelan."),
    "bm01215": (R, P, "COA[c]", "Masa: C00527 neutra documentada; par lipoilo coherente. Carga: COA[c] contradictoria. El motivo original (sin Rhea ni ChEBI específicos) corresponde al respaldo bioquímico."),
    "bm01555": (R, P, "GA1P[c]; C04256[c]", "Masa: fórmulas emparejadas en ChEBI; el H+ coincide con RHEA:13725; ACCOA y COA[c] se cancelan. Carga: GA1P y C04256 contradictorias."),
    "bm01621": (P, P, "AONA", "AONA es incoherente con la ecuación; la sustitución por C80COA es una inferencia. ACCOA y COA[c] se cancelan."),
}

ap = argparse.ArgumentParser()
ap.add_argument("--outdir", required=True)
OUT = ap.parse_args().outdir
if os.path.isdir(OUT) and os.listdir(OUT):
    sys.exit(f"{OUT} ya contiene archivos; no se sobrescribe.")
os.makedirs(OUT, exist_ok=True)

GLOBAL = {(R, R): "Respaldada", (R, P): "Probable", (P, R): "Probable", (P, P): "Probable"}
rows, seen = [], set()
for blk, path in SRC.items():
    for x in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        k = x["reaction_id"]
        if k not in SIM:
            sys.exit(f"Falta la simulación de {k}")
        seen.add(k)
        mass, charge, dec, why = SIM[k]
        g = GLOBAL[(mass, charge)]
        rows.append(collections.OrderedDict(
            reaction_id=k, block=blk, subgroup=x["subgroup"], delta_elements=x["delta_elements"], delta_charge=x["delta_charge"],
            original_explanation_level=x["explanation_level"], mass_component=mass, charge_component=charge, simulated_explanation_level=g,
            level_changed="Sí" if g != x["explanation_level"] else "No", decisive_element=dec, justification=why, evidence=EV[blk],
            biochemical_support_unchanged=x["biochemical_support"], functional_support_unchanged=x["functional_support"]))
if seen != set(SIM) or len(rows) != 37:
    sys.exit(f"Universo inesperado: {len(rows)} filas; sobrantes {sorted(set(SIM) - seen)}")
with open(os.path.join(OUT, "retrospective_simulation.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(list(rows[0]))
    for r in rows:
        w.writerow(list(r.values()))
c = collections.Counter((r["block"], r["original_explanation_level"], r["simulated_explanation_level"]) for r in rows)
for k in sorted(c):
    print(*k, c[k], sep="\t")
