#!/usr/bin/env python3
"""Tablas de juicio del grupo G1: subgrupos, reacciones representativas y preguntas para la fase externa.

El contenido es una selección manual registrada aquí para que quede trazada. No consulta fuentes externas.
Ejecutar desde la raíz del repositorio, después de characterize_acp_fatty_acid.py. No sobrescribe.
Uso: python3 -I -B selection_tables.py [--tables <carpeta_de_tablas>]
"""
import argparse, csv, os, sys

sys.dont_write_bytecode = True
ap = argparse.ArgumentParser()
ap.add_argument("--tables", default="results/iJA1121_imbalance_classification_234/acp_fatty_acid/tables")
T = ap.parse_args().tables
known = {r["reaction_id"]: r for r in csv.DictReader(open(os.path.join(T, "reaction_table_20.tsv"), encoding="utf-8"), delimiter="\t")}

SUBGROUPS = [
    ("SG1_condensacion_cadena_recta", "bm01535;bm01536;bm01537;bm01539;bm01540", "C-11 H-20 N-2 O-7 P-1, q0 (x5)", "Acil-ACP expandido + malonil-ACP -> 3-oxoacil-ACP abreviado + CO2 + ACP. Pierden un fragmento C11H20N2O7P; residuo 0.", "Misma transformación (KAS) y mismo tipo de unión entre formas de ACP"),
    ("SG2_enoil_reductasa_cadena_recta", "bm01516;bm01517;bm01519;bm01520;bm01559;bm01542;bm01543;bm01545;bm01546;bm01547", "C+11 H+20 N+2 O+7 P+1, q0 (x10)", "trans-2-enoil-ACP abreviado -> acil-ACP expandido. Ganan el fragmento; residuo 0. Cinco pares NADH/NADPH sobre el mismo sustrato.", "Misma transformación (enoil reductasa) y unión inversa a SG1"),
    ("SG3_biotina_esteres_metilicos", "bm00682;bm00683;bm00688;bm00689", "C-11 H-19 ..., q+2 (x2); C+11 H+20 ..., q-1 (x2)", "Mismo patrón de unión que SG1 y SG2 en la vía de ésteres metílicos de la biotina. Residuo H+1 y carga +2 en la condensación; carga -1 en la reductasa.", "Vía distinta (BioC-BioH) con dos efectos adicionales: H+ y carga de las especies abreviadas"),
    ("SG4_lipoato", "bm00696", "C-11 H-16 N-2 O-7 P-1, q+7", "Octanoil-ACP expandido -> lipoil-ACP abreviado, con SAM y donador de azufre. Residuo H+4 y carga +7.", "Reacción única de modificación terminal; no forma parte de un ciclo"),
]

REPRESENTATIVES = [
    (1, "bm01535", "Condensación de cadena recta tipo (SG1). Tiene el GPR más amplio (fabH, fabF y BMD_2082) y su nombre no corresponde a la cadena de la ecuación.", "bm01536;bm01537;bm01540", "Su ciclo con bm01519 o bm01547 cierra masa y carga"),
    (1, "bm01516", "Reductasa con NADH (SG2). Forma par con bm01542 sobre el mismo sustrato; nombre de «aldehyde reductase».", "bm01519;bm01520;bm01559", "EC 1.3.1.9; GPR fabI"),
    (1, "bm01542", "Reductasa con NADPH (SG2), par de bm01516.", "bm01543;bm01545;bm01546;bm01547", "EC 1.3.1.10 con el mismo GPR fabI: comprobar la especificidad de cofactor"),
    (1, "bm00682", "Condensación en la vía de biotina (SG3): además del fragmento, le falta el H[c] que sí tienen las de SG1, y la especie abreviada tiene carga 0.", "bm00683", "Su ciclo no cierra: H+1, carga +1"),
    (1, "bm00696", "Única de SG4. El residuo H+4 y carga +7 no se explica por el fragmento.", "", "Enzima SAM radical; GPR lipA"),
    (2, "bm01539", "Entrada al ciclo desde acetoacetil-ACP; su recorrido hasta octanoil-ACP pasa por 10 reacciones balanceadas.", "", "Ciclo largo; cierra masa y carga"),
    (2, "bm01517", "Reductasa sin GPR y con EC 2.3.1.86, propio de la sintasa de tipo I.", "bm01543", "Caso de anotación distinto dentro de SG2"),
    (2, "bm00688", "Reductasa de la vía de biotina (SG3): el fragmento explica la masa, pero la especie abreviada con carga 0 deja carga -1.", "bm00689", "Contraste de cargas entre especies abreviadas"),
]

QUESTIONS = [
    ("Q01", "¿Las fórmulas de las especies acil-[acp] de KEGG representan con R todo el ACP, incluida la fosfopanteteína?", "Las 20", "Explicaría el fragmento C11H20N2O7P en las uniones. Las 14 especies abreviadas con archivo KEGG coinciden con él, pero es una observación reutilizada (pregunta Q14 del bloque Acil-CoA y ACP).", "KEGG (C00229, C05xxx, C2037x, C16239), ChEBI", "Alta"),
    ("Q02", "¿De qué fuente proceden las especies expandidas (por ejemplo C140ACP, C25H47N2O8PRS)?", "Las 20", "Fuente distinta a KEGG, o construcción manual.", "BiGG (myrsACP y similares), ModelSEED", "Alta"),
    ("Q03", "¿Qué convención de carga siguen las especies abreviadas (C05xxx con -1; C2037x y LPACP con 0)?", "bm00682;bm00683;bm00688;bm00689;bm00696", "Carga copiada de la forma expandida frente a carga de la fórmula abreviada.", "KEGG, ChEBI, BiGG", "Media"),
    ("Q04", "¿Las reacciones de referencia de KAS y enoil reductasa incluyen H+? ¿Por qué la condensación de biotina no lo incluye?", "bm00682;bm00683;SG1;SG2", "H+ omitido en la vía de biotina frente a otra representación del malonil.", "Rhea, KEGG, BiGG", "Alta"),
    ("Q05", "¿Cuál es la estequiometría de referencia de la lipoil sintasa y cómo se representan el donador de azufre y los electrones?", "bm00696", "El residuo H+4, carga +7, puede proceder del donador de azufre, de los H+ o del estado redox del producto.", "Rhea, KEGG, bibliografía", "Alta"),
    ("Q06", "¿La enoil reductasa de B. megaterium usa NADH, NADPH o ambos? ¿Hay un gen distinto de fabI para la variante con NADPH?", "SG2", "Duplicación real de cofactor frente a doble entrada de modelado; asociación del GPR.", "UniProt, bibliografía, homología local", "Media"),
    ("Q07", "¿Por qué los nombres no corresponden a la ecuación? En 12 de 14 nombres con cadena, esta coincide con la reacción siguiente.", "Las 20", "Desplazamiento de filas al construir el modelo; relacionado con la pregunta Q08 del bloque Acil-CoA y ACP.", "Modelos plantilla", "Baja"),
    ("Q08", "¿Proceden los pasos de cadena recta de una fuente basada en KEGG y los de cadena ramificada de ModelSEED?", "SG1;SG2", "Origen mixto de la ruta; requiere los modelos plantilla iMZ1055 e iBsu1103.", "Modelos plantilla", "Media"),
    ("Q09", "¿Cómo se conecta este grupo con las transacilaciones S1 del bloque Acil-CoA y ACP, que consumen C140ACP y otras especies expandidas?", "bm01516;bm01520;bm01542;bm01545", "Dependencia de modelado; no es una causa del desbalance.", "Resultados internos", "Baja"),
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
if sorted(ids) != sorted(known) or len(ids) != 20:
    sys.exit("Los subgrupos no cubren exactamente las 20 reacciones")
for _, k, *_ in REPRESENTATIVES:
    if k not in known:
        sys.exit(f"{k} no pertenece a G1")
write("subgroups.tsv", ["subgroup", "reactions", "vectors", "description", "justification", "evidence_status"], [(*x, "Sin contraste externo") for x in SUBGROUPS])
write("representative_reactions.tsv", ["priority", "reaction_id", "subgroup", "delta_elements", "delta_charge", "equation", "justification", "reactions_covered", "notes", "evidence_status"],
      [(p, k, known[k]["subgroup"], known[k]["delta_elements"], known[k]["delta_charge"], known[k]["equation"], j, c, n, "Sin contraste externo") for p, k, j, c, n in REPRESENTATIVES])
write("open_questions.tsv", ["question_id", "question", "affected", "alternatives", "candidate_sources", "priority", "status"], [(*q, "Abierta") for q in QUESTIONS])
print("subgrupos", len(SUBGROUPS), "representativas", len(REPRESENTATIVES), "preguntas", len(QUESTIONS))
