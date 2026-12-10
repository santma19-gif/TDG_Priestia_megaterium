#!/usr/bin/env python3
"""Tablas de juicio del grupo G2: subgrupos, reacciones representativas y preguntas para la fase externa.

Selección manual registrada para trazabilidad. No consulta fuentes externas. No sobrescribe.
Uso, desde la raíz del repositorio: python3 -I -B selection_tables.py [--tables <carpeta_de_tablas>]
"""
import argparse, csv, os, sys

sys.dont_write_bytecode = True
ap = argparse.ArgumentParser()
ap.add_argument("--tables", default="results/iJA1121_imbalance_classification_234/oxoacid_dehydrogenase/tables")
T = ap.parse_args().tables
known = {r["reaction_id"]: r for r in csv.DictReader(open(os.path.join(T, "reaction_table_13.tsv"), encoding="utf-8"), delimiter="\t")}

SUBGROUPS = [
    ("SG1_descarboxilacion_E1", "bm01186;bm00288;bm01190;bm01192;bm01194;bm01196", "H+4 q+3 (x5); H+5 q+2 (bm00288)", "2-oxoácido + ThDP -> CO2 + hidroxialquil-ThDP. El vector es el exceso del aducto respecto a ThDP + oxoácido - CO2; los seis aductos tienen paridad de electrones impar.", "Mismo paso enzimático (E1, descarboxilación) en los complejos de piruvato, 2-oxoglutarato y cadena ramificada"),
    ("SG2_transferencia_reductora_E1", "bm01187;bm00287;bm01191;bm01193;bm01195;bm01197", "H-3 q-2 (x5); H-3 q0 (bm00287)", "Hidroxialquil-ThDP + lipoil-lisina -> ThDP + S-acil-dihidrolipoil-lisina. Cada una forma pareja con una de SG1 a través del aducto.", "Segundo paso de E1; su suma con la descarboxilación deja exactamente el grado de desprotonación del oxoácido"),
    ("SG3_reaccion_agregada", "bm01188", "H+4 q+3", "2-oxoadipato + CoA + NAD -> glutaril-CoA + CO2 + NADH + H, en un solo paso.", "Única reacción agregada en G2; análoga a bm01688 (2-oxoglutarato), que está balanceada"),
]
REPRESENTATIVES = [
    (1, "bm01186", "Descarboxilación del complejo de piruvato; vector tipo de SG1. GPR con AND.", "bm01190;bm01192;bm01194;bm01196", "Comparador balanceado: bm01693"),
    (1, "bm01187", "Transferencia reductora de piruvato; vector tipo de SG2. GPR con OR, distinto de su pareja.", "bm01191;bm01193;bm01195;bm01197", "Comparador balanceado: bm01693"),
    (1, "bm00288", "Descarboxilación de 2-oxoglutarato: oxoácido dianiónico y vector propio (H+5, carga +2).", "", "Comparador balanceado: bm01688"),
    (1, "bm00287", "Transferencia de 2-oxoglutarato: vector propio (H-3, carga 0). Su producto C16254 ya apareció en el bloque Acil-CoA y ACP (S4).", "", "Antecedente: bm00289 en S4"),
    (1, "bm01188", "Reacción agregada con glutaril-CoA (C00527), especie ya estudiada en el bloque Acil-CoA y ACP.", "", "Comparador análogo: bm01688"),
    (2, "bm01190", "Cadena ramificada con 2-oxobutanoato; única de su complejo con GPR AND.", "bm01191", ""),
    (2, "bm01197", "Cadena ramificada con 4-metil-2-oxopentanoato; caso tipo de las variantes ramificadas con GPR OR.", "bm01196", ""),
]
QUESTIONS = [
    ("Q01", "¿Qué fórmula y carga tienen ThDP y los hidroxialquil-ThDP en ChEBI y KEGG? ¿Corresponden las del modelo a una misma forma de protonación?", "SG1;SG2", "Aducto neutro con fórmula de otra forma, frente a ThDP con otra convención.", "ChEBI, KEGG", "Alta"),
    ("Q02", "¿Las reacciones de referencia de los dos pasos de E1 incluyen H+? ¿Dónde se consume el protón del oxoácido?", "SG1;SG2", "H+ en la descarboxilación, en la transferencia o en ninguna.", "Rhea, KEGG, BiGG", "Alta"),
    ("Q03", "¿Existen en KEGG reacciones con los mismos compuestos que los pasos de E1 del modelo, y cierran con fórmulas de KEGG?", "SG1;SG2", "Ecuaciones tomadas de KEGG con especies en otra forma, o de otra fuente.", "KEGG", "Alta"),
    ("Q04", "¿Cómo representan las fuentes la lipoil-lisina y la S-acil-dihidrolipoil-lisina (formas con R)?", "SG2", "Convención de R comparable o no con la del modelo.", "KEGG, ChEBI, Rhea", "Media"),
    ("Q05", "¿Qué forma tienen el 2-oxoadipato y el glutaril-CoA en las fuentes, y existe la reacción agregada de bm01188?", "bm01188", "La forma de glutaril-CoA ya se estudió en el bloque Acil-CoA y ACP; falta el 2-oxoadipato y la reacción.", "ChEBI, KEGG, Rhea", "Media"),
    ("Q06", "¿Por qué los pasos de E1 tienen lógica GPR distinta (AND en bm01186 y bm01190; OR en sus parejas)?", "SG1;SG2", "Error de anotación o convención.", "Bibliografía, UniProt", "Media"),
    ("Q07", "¿Representan las fuentes y otros modelos estos complejos en pasos, de forma agregada o de ambas maneras?", "SG1;SG2", "La coexistencia con bm01693 y bm01688 puede ser redundancia de modelado.", "BiGG, KEGG", "Media"),
    ("Q08", "¿Actúa el complejo de cadena ramificada sobre 2-oxobutanoato en Bacillus?", "bm01190;bm01191", "Actividad descrita o extrapolación del modelo.", "Bibliografía, UniProt", "Baja"),
]


def write(name, header, rows):
    p = os.path.join(T, name)
    if os.path.exists(p):
        sys.exit(f"{p} ya existe; no se sobrescribe.")
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


ids = [k for _, r, *_ in SUBGROUPS for k in r.split(";")]
if sorted(ids) != sorted(known) or len(ids) != 13:
    sys.exit("Los subgrupos no cubren exactamente las 13 reacciones")
for _, k, *_ in REPRESENTATIVES:
    if k not in known:
        sys.exit(f"{k} no pertenece a G2")
write("subgroups.tsv", ["subgroup", "reactions", "vectors", "description", "justification", "evidence_status"], [(*x, "Sin contraste externo") for x in SUBGROUPS])
write("representative_reactions.tsv", ["priority", "reaction_id", "subgroup", "delta_elements", "delta_charge", "equation", "justification", "reactions_covered", "notes", "evidence_status"],
      [(p, k, known[k]["subgroup"], known[k]["delta_elements"], known[k]["delta_charge"], known[k]["equation"], j, c, n, "Sin contraste externo") for p, k, j, c, n in REPRESENTATIVES])
write("open_questions.tsv", ["question_id", "question", "affected", "alternatives", "candidate_sources", "priority", "status"], [(*q, "Abierta") for q in QUESTIONS])
print("subgrupos", len(SUBGROUPS), "representativas", len(REPRESENTATIVES), "preguntas", len(QUESTIONS))
