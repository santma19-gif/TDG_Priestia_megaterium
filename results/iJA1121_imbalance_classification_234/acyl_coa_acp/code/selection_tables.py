#!/usr/bin/env python3
"""Tablas de selección del bloque Acil-CoA y ACP: casos representativos y preguntas externas.

El contenido es un juicio manual registrado aquí para que quede trazado. No consulta fuentes externas.
Ejecutar desde la raíz del repositorio, después de characterize_acyl_coa_acp.py. No sobrescribe.
"""
import csv, os, sys

T = "results/iJA1121_imbalance_classification_234/acyl_coa_acp/tables"
sys.dont_write_bytecode = True
known = {r["reaction_id"]: r for r in csv.DictReader(open(os.path.join(T, "reaction_table_24.tsv"), encoding="utf-8"), delimiter="\t")}

REPRESENTATIVES = [
    (1, "bm01500", "Caso tipo de las 6 transacilaciones con acil-CoA ramificado (resto CoA H33, carga -3). Vector H+1 q0 compartido con bm00510 por otro motivo.", "bm01501;bm01502;bm01503;bm01504;bm01505", "GPR BMD_4208, anotado como fabG; EC 2.3.1.0; nombre desplazado"),
    (1, "bm00510", "Único caso de S2 sin exceso en el acil-CoA: todo el vector procede del LPA frente a GL3P. Sus gemelas ramificadas bm00513-bm00518 cierran.", "", "GPR con plsY, plsX y BMD_2823; EC 2.3.1.15"),
    (1, "bm00522", "Caso tipo de las 6 reacciones de S3 con acil-CoA ramificado. Contrasta con bm00519, balanceada con palmitoil-CoA.", "bm00523;bm00524;bm00525;bm00526;bm00527", "GPR plsC o BMD_2504; EC 2.3.1.51"),
    (1, "bm01555", "Único caso de S5. Es casi idéntica a bm00361, balanceada, y solo cambia el producto (C04256 frente a NAGA1P).", "", "GPR BMD_0067 (gcaD); EC 2.3.1.157"),
    (1, "bm01621", "Único caso de S6 y único con desbalance de varios elementos. Sustituir AONA por C80COA cierra masa y carga; bm00489 es la reacción equivalente balanceada.", "", "GPR BMD_4991 (fadA); EC 2.3.1.16"),
    (2, "bm01506", "Variante de S1 con resto CoA H36 y carga 0 (TDCOA): vector H+4 q+3.", "bm00511;bm00520", "EC 2.3.1.1, distinto del resto de S1; nombre desplazado"),
    (2, "bm01508", "Variante de S1 con C00412: fórmula tipo H36 y carga -3, por lo que la carga no sigue a la fórmula. Vector H+4 q0.", "bm00512;bm00521", "EC 2.3.1.3; nombre de oxidorreductasa"),
    (2, "bm00511", "Caso de S2 con dos efectos a la vez: exceso del acil-CoA (+4) y del LPA (+1). Vector H-3 q-3.", "bm00512", "GPR con plsY, plsX y BMD_2823"),
    (2, "bm00289", "S4 con succinil-CoA: el carboxilo libre está desprotonado en el sustrato y protonado en el producto. Límites 0 y 0 en el SBML.", "", "GPR BMD_2925 (odhB); EC 2.3.1.61"),
    (2, "bm01215", "S4 con glutaril-CoA (resto CoA H36, carga 0): distinto mecanismo numérico que bm00289 con el mismo EC y GPR.", "", "GPR BMD_2925 (odhB); EC 2.3.1.61"),
    (3, "bm01630", "Variante de S1 escrita en sentido inverso, con C01033. bm01408 hace lo mismo con MBCOA y está balanceada.", "", "EC 2.3.1.0; el nombre no coincide ni con el desplazamiento de dos posiciones"),
]

QUESTIONS = [
    ("Q01", "¿Qué fórmula y carga corresponden a la coenzima A libre y a los acil-CoA a pH fisiológico?", "Las 24", "COA[c] es C21H32N7O16P3S con carga -3 y número impar de electrones. Error de carga en COA[c] o convención del modelo.", "ChEBI, Rhea, BiGG, ModelSEED, KEGG", "Alta"),
    ("Q02", "¿De dónde proceden las fórmulas con resto CoA H36 de TDCOA, C00412, C01033 y C00527, y por qué C00412 conserva carga -3?", "bm00511;bm00512;bm00520;bm00521;bm01215;bm01506;bm01508;bm01630", "Fórmula neutra de otra base de datos o error de un metabolito concreto.", "KEGG, ModelSEED, BiGG, modelos fuente", "Alta"),
    ("Q03", "¿De dónde procede el resto CoA H33 de los seis acil-CoA ramificados?", "bm00522;bm00523;bm00524;bm00525;bm00526;bm00527;bm01500;bm01501;bm01502;bm01503;bm01504;bm01505", "Forma con carga -3 coherente por paridad o fórmula de una fuente distinta.", "ModelSEED, BiGG, modelo fuente", "Alta"),
    ("Q04", "¿Qué forma de GL3P y de LPA es la correcta, y por qué LPA tiene un H más que GL3P más acilo?", "bm00510;bm00511;bm00512", "Pieza errónea GL3P[c] o LPA. Ya figura GL3P entre las cargas discrepantes de los bloques UDP y CDP; bm01551 comparte el exceso.", "ChEBI, Rhea, LIPID MAPS, BiGG", "Alta"),
    ("Q05", "¿Existe en Bacillus una transacilación directa entre acil-ACP y acil-CoA, o estas 9 reacciones son puentes de modelado?", "bm01500;bm01501;bm01502;bm01503;bm01504;bm01505;bm01506;bm01508;bm01630", "Reacción enzimática real o reacción añadida para conectar rutas. BMD_4208 está anotado como fabG.", "Bibliografía, BiGG iYO844, UniProt", "Alta"),
    ("Q06", "¿Qué donador de acilo usan PlsX, PlsY y PlsC en Bacillus, y es correcta su asociación a reacciones con acil-CoA?", "bm00510;bm00511;bm00512;bm00520;bm00521;bm00522;bm00523;bm00524;bm00525;bm00526;bm00527", "Acil-CoA, acil-ACP o acil-fosfato. BMD_2823 está anotado solo como proteína de membrana.", "Bibliografía, UniProt, BiGG iYO844", "Media"),
    ("Q07", "¿Qué significan los EC 2.3.1.0, 2.3.1.1 y 2.3.1.3 asignados a estas transacilaciones, y el 2.3.1.2 de sus gemelas balanceadas?", "bm01500;bm01501;bm01502;bm01503;bm01504;bm01505;bm01506;bm01508;bm01630", "Identificadores provisionales numerados o asignaciones reales.", "ExPASy ENZYME, KEGG", "Media"),
    ("Q08", "¿Por qué el sustrato de ocho reacciones de S1 aparece en el nombre de la reacción situada dos posiciones antes? ¿Afecta al GPR o a otras anotaciones?", "bm01500;bm01501;bm01502;bm01503;bm01504;bm01505;bm01506;bm01508", "Desplazamiento de filas en el proceso de construcción o coincidencia de nomenclatura. No se puede determinar con el SBML.", "Modelos fuente, Material suplementario", "Media"),
    ("Q09", "¿C04256 y NAGA1P son el mismo compuesto u otros isómeros? ¿bm01555 duplica a bm00361?", "bm01555", "Duplicado con fórmula errónea o reacción distinta. Tienen KEGG distintos y fórmulas que difieren en 2 H.", "KEGG, ChEBI", "Media"),
    ("Q10", "¿Es AONA un identificador erróneo en bm01621, y lo es también en bm01635?", "bm01621", "Identificador intercambiado con C80COA o reacción incompleta.", "KEGG, BiGG", "Media"),
    ("Q11", "¿Cómo debe representarse el carboxilo libre en succinil- y glutaril-CoA y en sus productos lipoilados? ¿Por qué bm00289 tiene límites 0 y 0?", "bm00289;bm01215", "Protonación del carboxilo o desactivación deliberada de la reacción.", "ChEBI, Rhea, material del artículo", "Media"),
    ("Q12", "¿Los 4 H[c] de bm00477 compensan la fórmula de TDCOA? ¿Hay otras compensaciones de este tipo?", "bm00511;bm00520;bm01506", "Compensación manual o estequiometría real. bm00477 está balanceada en masa y tiene delta de carga -1.", "Modelos fuente, BiGG", "Baja"),
    ("Q13", "¿C01033 y MBCOA representan el mismo 2-metilbutanoil-CoA con distinta estereoquímica?", "bm01630", "Isómeros reales o duplicados. Tienen KEGG distintos y fórmulas que difieren en 4 H.", "KEGG, ChEBI", "Baja"),
    ("Q14", "¿Qué relación hay entre estas formas de ACP y los 20 fragmentos tipo ACP? (Patrón separado; no se incorpora al bloque.)", "ninguna reacción de las 24", "Fórmulas truncadas independientes o mismo origen. Solo comparten ACP[c] y C140ACP[c].", "KEGG, ModelSEED", "Baja"),
]


def write(name, header, rows):
    path = os.path.join(T, name)
    if os.path.exists(path):
        sys.exit(f"{path} ya existe; no se sobrescribe.")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


for p, k, *_ in REPRESENTATIVES:
    if k not in known:
        sys.exit(f"{k} no pertenece a las 24")
write("representative_reactions.tsv", ["priority", "reaction_id", "subgroup", "variant", "delta_elements", "delta_charge", "equation", "justification", "reactions_covered", "ec_gpr_notes", "evidence_status"],
      [(p, k, known[k]["subgroup"], known[k]["variant"], known[k]["delta_elements"], known[k]["delta_charge"], known[k]["equation"], why, cov, notes, "Sin contraste externo") for p, k, why, cov, notes in REPRESENTATIVES])
write("open_questions.tsv", ["question_id", "question", "affected_reactions", "alternatives_to_distinguish", "candidate_sources", "priority", "status"],
      [(*q, "Abierta") for q in QUESTIONS])
print("representativas", len(REPRESENTATIVES), "preguntas", len(QUESTIONS))
