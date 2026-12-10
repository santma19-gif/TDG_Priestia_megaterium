#!/usr/bin/env python3
"""Matriz maestra de planificación de la investigación externa de G3 a G11.

Lee, sin modificarlos, la asignación de grupos, las tablas consolidadas y, de cada grupo, las preguntas,
hipótesis y metabolitos archivados. Añade el contenido de planificación redactado (temas, relaciones,
dependencias, casos de revisión manual y prioridades) y escribe las tablas de esta carpeta.
No consulta fuentes externas ni asigna niveles de evidencia.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/code/build_planning.py [--outdir <carpeta>]
Por defecto escribe en external_research_planning/. Se detiene si alguna tabla de salida ya existe.
"""
import argparse, collections, csv, os, re, sys

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
HERE = os.path.join(BASE, "external_research_planning")
SH = os.path.join(BASE, "internal_G3_G11")
OUTS = ["master_question_matrix.tsv", "cross_group_questions.tsv", "question_reaction_metabolite_map.tsv", "research_dependencies.tsv",
        "manual_review_cases.tsv", "research_priorities.tsv", "research_themes.tsv", "execution_sessions.tsv"]
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=HERE)
OUT = ap.parse_args().outdir
os.makedirs(OUT, exist_ok=True)
if any(os.path.exists(os.path.join(OUT, f)) for f in OUTS):
    sys.exit(f"{OUT} ya contiene tablas de salida; no se sobrescriben.")
CURRENCY = {"H", "H2O", "ATP", "ADP", "AMP", "PPI", "PI", "NAD", "NADH", "NADP", "NADPH", "CO2", "NH4", "O2", "GTP", "GDP", "CTP", "CDP", "CMP", "UTP", "UDP", "UMP", "COA", "GLU", "GLN", "AKG", "FAD", "FADH2"}


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t")) if os.path.exists(p) else []


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(list(r.values()))


A = R(os.path.join(SH, "group_assignment.tsv"))
FOLDER = collections.OrderedDict((r["group"], r["folder"]) for r in A)
GROUP_OF = {r["reaction_id"]: r["group"] for r in A}

# ---------------------------------------------------------------- contenido redactado de planificación
# Tema principal de cada pregunta (cada pregunta original pertenece a un solo tema principal).
THEMES = collections.OrderedDict([
    ("TX01", ("transversal", "Forma registrada en ChEBI de especies con identificador KEGG que no siguen la convención iónica del resto de la ecuación",
              "Misma discrepancia de representación (especies KEGG, casi todas con carga 0, combinadas con formas iónicas del modelo) y mismo tipo de evidencia: los pares fórmula-carga registrados en ChEBI. G7-Q05 incluye C16737 (C6H10O6, carga -1, paridad impar), que no tiene carga 0",
              "Pares fórmula-carga y estados de protonación de cada especie en ChEBI; no ecuaciones curadas",
              ["G3-Q02", "G6-Q01", "G6-Q03", "G7-Q03", "G7-Q05", "G7-Q07", "G8-Q02", "G9-Q01", "G9-Q02", "G9-Q03", "G10-Q01", "G11-Q01"])),
    ("TX02", ("transversal", "Especies con 2 H más que las especies relacionadas, con la misma carga",
              "Misma discrepancia estructural (2 H sin cambio de carga, que no es una protonación) en especies de tres grupos; se resuelve con la fórmula y la carga de cada especie",
              "Fórmula y carga de acil-adenilatos, β-D-glucosa 6-fosfato, celobiosa 6-fosfato y HTPA en ChEBI; G7-Q01 y G8-Q01 conservan partes que ChEBI no resuelve",
              ["G3-Q01", "G7-Q01", "G7-Q02", "G8-Q01"])),
    ("TS01", ("específica", "Cardiolipina sintasa: producto liberado y versiones duplicadas",
              "Una sola reacción curada explica las 8 reacciones del subgrupo", "Ecuación curada de la cardiolipina sintasa", ["G4-Q01"])),
    ("TS02", ("específica", "Undecaprenil fosfato: C00348 frente a UDCPP",
              "Dos representaciones de la misma especie en el ciclo del transportador", "Fórmula, carga e identidad del undecaprenil fosfato", ["G5-Q01"])),
    ("TD01", ("dependiente", "Unidades poliméricas de peptidoglicano y teicoico",
              "Compite con TS02 para explicar las reacciones de SG1 de G5; conviene resolver primero TS02", "Representación de las especies poliméricas", ["G5-Q02"])),
    ("TS03", ("específica", "Identidad de especies cuyo identificador no encaja con la ecuación",
              "Mismo tipo de comprobación metodológica (identidad de un identificador concreto), aunque cada especie es distinta",
              "Identidad química y fórmula de HPCOA, AONA, el producto de bm01553 y la flavoproteína genérica", ["G3-Q04", "G3-Q05", "G5-Q06", "G11-Q02"])),
    ("TS04", ("específica", "Identidad de la reacción bm01629",
              "Nombre, EC y GPR que describen otra actividad", "Reacción y gen que corresponden al identificador", ["G10-Q02"])),
    ("TS05", ("específica", "Presencia de H+ en ecuaciones curadas",
              "Mismo tipo de evidencia (si la ecuación curada incluye un H+) para residuos atribuidos a un H+ ausente o adicional; cada reacción se consulta por separado",
              "Ecuación curada de cada reacción, con sus H+", ["G6-Q02", "G6-Q04", "G8-Q03", "G11-Q03"])),
    ("TS06", ("específica", "Formas de especies concretas sin patrón común",
              "Agrupación por tipo de evidencia (forma de una especie en ChEBI), no por causa química; cada especie tiene una discrepancia distinta",
              "Fórmula y carga de biotinil-AMP, dTDP-glucosa, cianuro y tiocianato", ["G3-Q03", "G5-Q05", "G11-Q04"])),
    ("TS07", ("específica", "Ecuaciones y arquitecturas curadas de reacciones concretas",
              "Agrupación por tipo de evidencia (ecuación curada completa); cada pregunta se investiga por separado",
              "Ecuación curada y arquitectura de cada ruta", ["G3-Q06", "G7-Q06", "G11-Q07", "G11-Q08"])),
    ("TB01", ("dependiente", "Preguntas ligadas a especies de bloques anteriores",
              "Usan especies cuyo comportamiento ya se documentó en UDP, CDP o Acil-CoA y ACP; deben leerse esos antecedentes antes, sin reabrir los bloques",
              "Forma de CDP-glicerol, alcance de la representación de UDP y forma de N-acetilglucosamina 1-fosfato", ["G4-Q02", "G5-Q03", "G5-Q04"])),
    ("TR01", ("específica", "Procedencia de representaciones convencionales",
              "Mismo tipo de fuente (modelo plantilla o ModelSEED): convenciones de R, longitud de polímeros, tRNA y reacciones de composición",
              "Cómo construye el modelo plantilla esas representaciones", ["G4-Q03", "G7-Q04", "G11-Q05", "G11-Q06"])),
])

# Especies que se consultarían en TX01 y tipo de discrepancia, por pregunta (tomadas de la hipótesis asociada).
TX = {
    "G3-Q02": ("C00249;C16241", "Ácidos en forma ácida (carga 0) frente a aniones; la gemela bm01626 cierra en masa con carga -1", True, "Cómo escribe Rhea las ligasas (EC 6.2.1.3, EC 6.3.1.20)", "Carga -1 de la reacción gemela bm01626"),
    "G6-Q01": ("C05924;C19848;C18237;C21485;C19871", "Intermediarios del cofactor de molibdeno con carga 0, fosforilados; residuo que se compensa en el recorrido", False, "", "Paridad de las especies con Mo, no evaluable"),
    "G6-Q03": ("C20239;C20248;C15996", "Especies carboxiladas con carga 0 junto a NH3[c] como amonio (+1)", True, "Si QueE y QueC liberan amoníaco o amonio (Rhea)", "Convención NH3/NH4+ del modelo"),
    "G7-Q03": ("C04261;C00615", "Fosfohistidina proteica con carga 0 frente a sacarosa 6-fosfato (-2)", True, "Representación del PTS en la ecuación curada (Rhea)", "Representación de especies con R (proteína genérica)"),
    "G7-Q05": ("C16737;C04349", "Formas ácidas frente a aniones; C16737 con carga -1 y paridad impar", False, "", "Discrepancia de fórmula en la isomerización (C16737 frente a DEKEGLU)"),
    "G7-Q07": ("C00497", "D-malato en forma ácida; descomposición exacta frente a la gemela bm00370", True, "Ecuación curada de EC 1.1.1.83 (Rhea)", ""),
    "G8-Q02": ("C04462;C01028;C00986;C00940;C02362", "Especies KEGG con carga 0; la protonación de cada una cierra su reacción", False, "", "Convención de NH3[c] (H4N, +1)"),
    "G9-Q01": ("C15667", "N5-CAIR con carga 0 entre AIR (-1) y CAIR (-3)", True, "Ecuaciones curadas de PurK y PurE, incluido el protón que deja la pareja (Rhea)", ""),
    "G9-Q02": ("C00802", "Oxalureato con carga 0 frente a glioxilato (-1)", False, "", ""),
    "G9-Q03": ("C01368;C05822", "3'-nucleótidos con carga 0 frente a 5'-nucleótidos aniónicos", False, "", "Carga -1 de las reacciones gemelas bm00918 y bm00915"),
    "G10-Q01": ("C03427;C04217", "Difosfatos de prenilo con carga 0 frente a GGPP e IPP (-3)", False, "", "Carga de PPI, cuestión abierta de los bloques ATP y CDP"),
    "G11-Q01": ("C02798;C03557;C03167;C05172;C20247;C01278;C00296;C05770;C03589", "Especies KEGG con carga 0; la protonación de cada una cierra su reacción, salvo en bm01248 y bm00639", False, "", "Paridad de C05172 (Se); representación de PEP en bm01248"),
}
TX2 = {
    "G3-Q01": ("C05993;C05983", "Acil-adenilatos con 2 H más y la misma carga", "Fórmula y carga", "", "provisional (anotación KEGG del SBML; equivalencia con ChEBI por verificar)"),
    "G7-Q01": ("C01172", "β-D-glucosa 6-fosfato con 2 H más que G6P y la misma carga", "Fórmula y carga", "Si C01172 es la misma especie que G6P: identidad del anómero y decisión de modelado", "provisional (anotación KEGG del SBML; equivalencia con ChEBI por verificar)"),
    "G7-Q02": ("C04534", "Celobiosa 6-fosfato con 2 H más que TRE6P y la misma carga", "Fórmula y carga", "", "provisional (anotación KEGG del SBML; equivalencia con ChEBI por verificar)"),
    "G8-Q01": ("C20258", "HTPA con 2 H más que la convención de la ruta", "Fórmula y carga", "Cómo representan DapA y DapB las fuentes curadas, HTPA o DHDP (Rhea)", "provisional: el SBML no tiene anotación KEGG explícita, solo un identificador con estilo KEGG"),
}

# Temas secundarios (D4): la pregunta conserva su tema principal y su identificador.
SECONDARY = {
    "G3-Q02": ["TS07"], "G6-Q03": ["TS05"], "G7-Q03": ["TS07"], "G7-Q07": ["TS05"], "G9-Q01": ["TS05"],
    "G7-Q01": ["TS03"], "G8-Q01": ["TS07"], "G4-Q02": ["TS06"],
}
# Relaciones implícitas por especie: la reacción no figura en la pregunta, pero contiene una especie que la pregunta investiga.
IMPLICIT = [
    ("G5-Q01", "bm01223", "UDCPP[c]", "G5-Q01 pregunta si C00348 y UDCPP son la misma especie; UDCPP es producto de bm01223"),
    ("G11-Q01", "bm01145", "C05172[c]", "G11-Q01 consulta la carga de C05172 (selenofosfato), producto de bm01145"),
]
# Vista complementaria por fuente; no cambia la prioridad de los temas.
SESSIONS = [
    ("S1", "Sesión ChEBI", "TX01;TX02;TS06", "G4-Q02 (parte de forma química de CDP-glicerol)", "Pares fórmula-carga, estados de protonación e identidad química (D2)"),
    ("S2", "Sesión Rhea", "TS01;TS05;TS07", "Partes de ecuación curada de G3-Q02, G6-Q03, G7-Q03, G7-Q07, G9-Q01 (TX01) y G8-Q01 (TX02)", "Ecuaciones curadas y presencia de H+"),
    ("S3", "Otras fuentes", "TS02;TD01;TS03;TS04;TB01;TR01", "G7-Q01 (identidad del anómero y decisión de modelado)", "KEGG, UniProt, modelo plantilla y antecedentes de los bloques anteriores"),
]

# Relaciones entre preguntas (bidireccionales salvo dependencia directa).
QREL = [
    ("G3-Q01", "G7-Q01", "evidencia potencialmente compartida", "Misma discrepancia (2 H a la misma carga) en especies distintas; misma fuente (ChEBI)"),
    ("G3-Q01", "G8-Q01", "evidencia potencialmente compartida", "Misma discrepancia en especies distintas; misma fuente"),
    ("G7-Q01", "G7-Q02", "solapamiento parcial", "Mismo grupo y misma discrepancia en dos fosfoazúcares distintos"),
    ("G8-Q02", "G11-Q01", "evidencia potencialmente compartida", "Mismo patrón (especies KEGG con carga 0) en especies distintas; misma fuente"),
    ("G6-Q01", "G6-Q02", "solapamiento parcial", "Misma hipótesis H1 de G6; G6-Q02 cubre el H adicional de bm01240"),
    ("G6-Q03", "G8-Q02", "solapamiento parcial", "Ambas involucran la convención de NH3[c] (H4N, +1) junto a especies neutras"),
    ("G6-Q04", "G11-Q03", "solapamiento parcial", "Formiato aniónico junto a especies neutras en reacciones distintas; ambas preguntan por un H+ en la ecuación curada"),
    ("G5-Q01", "G5-Q02", "dependencia directa", "En SG1 de G5 compiten H1 (C00348) y H2 (peptidoglicano con R): resolver G5-Q01 condiciona la interpretación de G5-Q02"),
    ("G4-Q03", "G11-Q02", "evidencia potencialmente compartida", "Ambas dependen de la convención de R del ácido graso genérico C00162 (bm01228, bm01229, bm01180)"),
    ("G3-Q04", "G3-Q05", "equivalencia temática", "Ambas comprueban si un identificador de especie es erróneo; especies y reacciones distintas"),
    ("G4-Q01", "G11-Q04", "sin relación demostrable", "Comparten la especie H2SO3, pero en G4 aparece como sustituto aparente del glicerol y en G11 como producto esperado de la rodanasa"),
    ("G9-Q01", "G9-Q03", "sin relación demostrable", "Ambas están en TX01, pero involucran especies y reacciones distintas sin relación química"),
    ("G3-Q02", "G7-Q07", "sin relación demostrable", "Ambas tratan de ácidos en forma ácida, en especies y reacciones distintas; solo comparten el tipo de evidencia de TX01"),
]

# Dependencias con bloques anteriores y otros antecedentes.
# Categorías: «antecedente documental» (conviene consultarlo, no condiciona la pregunta); «dependencia documental»
# (la pregunta usa explícitamente información o una conclusión anterior); «dependencia científica» (el resultado
# puede modificar la interpretación de algo anterior, o depende de resolver otra cuestión científica).
PRIOR = [
    ("G3-Q05", "Acil-CoA y ACP", "AONA[c]; bm01621", "Pregunta Q10 del bloque Acil-CoA y ACP: AONA en bm01621, sustitución por C80COA y gemela bm00489 (acyl_coa_acp/external/tables/open_questions.tsv)", "Identidad de AONA en bm01635; la evidencia puede afectar también a la Q10 del bloque Acil-CoA y ACP y a bm01621", "dependencia científica"),
    ("G3-Q01", "Acil-CoA y ACP", "COA[c], ACCOA[c], PROPCOA[c]", "Formas de la familia de COA, con paridad impar (acyl_coa_acp/external/tables/metabolite_evidence.tsv)", "Solo los acil-adenilatos; las especies de CoA no se reinvestigan", "antecedente documental"),
    ("G3-Q06", "Acil-CoA y ACP", "C01033[c]", "Exceso de C01033 frente a COA (H+4, q+3) en acyl_coa_acp/tables/species_accounting.tsv, usado en la hipótesis H5 de G3", "Arquitectura de la oxidación del 2-metilbutanoil-CoA", "dependencia documental"),
    ("G3-Q02", "ATP → AMP + PPI", "bm01618; bm01249", "Usadas como comparadores: con ATP -4 y PPI -3 su carga seguía en -1 (atp_amp_ppi/tables/internal_comparators.tsv)", "Formas de palmitato y lipoato", "antecedente documental"),
    ("G4-Q02", "CDP", "CDPGL[c]; bm01551", "bm01551 examinada fuera de las 19: con cargas de ChEBI quedan H+1 y carga +1 (cdp/cdp_report.md); restar 1 H a CDPGL cerraría bm01551 y las 9 reacciones de LTA del bloque CDP (tables/h_offset_candidates.tsv)", "Forma de CDP-glicerol y ecuación de RHEA:13361; su resultado puede afectar a la interpretación de las 9 reacciones de LTA, que no se reabren", "dependencia científica"),
    ("G4-Q02", "Acil-CoA y ACP", "GL3P[c]", "GL3P con fórmula del dianión y carga -1 (acyl_coa_acp/external/tables/metabolite_evidence.tsv), usada en la hipótesis H2 de G4", "No se reinvestiga GL3P", "dependencia documental"),
    ("G5-Q03", "UDP", "UDP[c]; bm01556", "UDP[c] con la fórmula de UDP(3-) y carga -2; +1 H cierra 47 reacciones; bm01556 como control (udp_sugars/tables/). La conclusión del bloque UDP no se ha reevaluado con el criterio 1.0", "Si la reacción curada de TagA sigue el mismo patrón; la forma de UDP no se reinvestiga y la conclusión anterior no debe tratarse como validación independiente bajo el criterio 1.0", "dependencia científica"),
    ("G5-Q04", "Acil-CoA y ACP", "C04256[c]; NAGA1P[c]", "C04256 con fórmula neutra y carga -1; bm01555 y su gemela bm00361 (acyl_coa_acp/external/tables/metabolite_evidence.tsv)", "Forma usada por GlmU y duplicación bm01550/bm00362", "dependencia documental"),
    ("G5-Q01", "UDP", "C00348[c]", "C00348 aparece en udp_control_reactions.tsv, sin caracterizar (udp_sugars/tables/udp_control_reactions.tsv)", "Toda la pregunta; el bloque UDP no la estudió", "antecedente documental"),
    ("G5-Q02", "UDP, CDP y ATP", "cpd15661[c]; cpd15663[c]", "Hipótesis pendientes sobre LTA, WTA y D-alanina (cdp/cdp_report.md)", "Representación de los polímeros; no presupone esas hipótesis", "antecedente documental"),
    ("G10-Q01", "ATP → AMP + PPI y CDP", "PPI[c]", "Carga de PPI (HO7P2, -2) con paridad impar, cuestión abierta en esos bloques (atp_amp_ppi/tables/internal_comparators.tsv)", "Solo los difosfatos de prenilo; la carga residual de la fitoeno sintasa depende de resolver la carga de PPI, que no se reinvestiga aquí", "dependencia científica"),
    ("G6-Q01", "ATP → AMP + PPI y CDP", "ATP[c], PPI[c], CTP[c], GTP[c]", "Nucleótidos con paridad impar; hipótesis del bloque ATP (atp_amp_ppi/tables/internal_comparators.tsv)", "Solo los intermediarios del cofactor de molibdeno", "antecedente documental"),
    ("G6-Q04", "Siete reacciones críticas", "DHP[c]; bm01146", "bm01146 produce DHP, sustrato de bm01175 (tables/critical_reactions_reference_7.tsv)", "Ecuación curada de bm01175", "antecedente documental"),
    ("G9-Q01", "Evaluación MEMOTE", "CAIR[c]", "Pregunta del Índice de preguntas (Obsidian) sobre la creación neta de CAIR; sin relación demostrable con el balance", "Solo el balance de PurK y PurE; la pregunta de MEMOTE queda fuera", "antecedente documental"),
    ("G11-Q06", "Clasificación de las 234 (no evaluables)", "bm01405; bm01407", "Reacciones de composición sin fórmula (tables/not_evaluable_reactions_4.tsv)", "Procedencia de las reacciones de composición", "antecedente documental"),
    ("G11-Q07", "Patrones de desbalance (Obsidian, §6)", "bm00458", "Hipótesis de agua insuficiente; la caracterización de G11 mostró que no basta (H-6)", "Estequiometría curada de la nitrogenasa", "dependencia documental"),
    ("G11-Q02", "Patrones de desbalance (Obsidian, §6)", "C03161[c]; C03024[c]", "Hipótesis registrada: C03161 con fórmula PR y C03024 con H2R", "Fórmulas en KEGG", "dependencia documental"),
    ("G11-Q05", "Patrones de desbalance (Obsidian, §6)", "bm01205", "Hipótesis registrada: representaciones distintas del tRNA", "Procedencia en el modelo plantilla", "dependencia documental"),
]

# Casos de revisión manual (grupos según group_assignment.tsv; ver la discrepancia documentada en el README).
MANUAL = [
    ("MR01", "bm01406", "G11", "G3", "Seudorreacción de composición: cpd16488 → 26 lípidos con coeficientes del orden de 1e-5; el residuo es casi la fórmula de cpd16488; nombre de otra enzima", "Si la reacción se diseñó para conservar elementos y qué papel tiene en las simulaciones", "inspección del modelo; revisión de anotaciones", "G11-Q06"),
    ("MR02", "bm00458", "G11", "G3", "Solo O+3 con H balanceado; añadir 3 H2O deja H-6, así que la hipótesis de agua insuficiente no basta", "Qué cambio de la ecuación reproduce el residuo y si la reacción se usa en las simulaciones", "consulta bibliográfica; inspección del modelo", "G11-Q07"),
    ("MR03", "bm00656", "G11", "G3", "Productos incoherentes con la reacción (2 E4P y 2 N2) y coeficiente 1,5 de O2", "Qué especies y coeficientes corresponden a la reacción", "consulta bibliográfica; inspección del modelo", "G11-Q08"),
    ("MR04", "bm00597;bm00598;bm00599;bm00600;bm00601;bm00602;bm00603;bm00604", "G4", "G4", "Cada cardiolipina sintasa con H2SO3 tiene una gemela balanceada con glicerol (bm01639–bm01646) y ambas coexisten", "Cuál de las dos versiones lleva flujo en las simulaciones y si alguna está bloqueada", "verificación de simulaciones; inspección del modelo", "relacionada con G4-Q01, sin depender de ella"),
    ("MR05", "bm01557;bm01558", "G5", "G4", "Los nombres parecen intercambiados; los GPR sí corresponden a cada ecuación", "Si los nombres están intercambiados en el SBML o en la fuente", "revisión de anotaciones", "ninguna"),
    ("MR06", "bm00391;bm00392", "G3", "G7", "Límites 0 y 0: la pareja del acetato está bloqueada; la agregada bm00279 está balanceada", "Por qué están bloqueadas y si el bloqueo es intencional", "inspección del modelo", "relacionada con G3-Q01, sin depender de ella"),
    ("MR07", "bm01565;bm01566;bm01567;bm01570", "G5", "G5", "Reacciones con polímeros y especies con R; dos explicaciones aritméticas compiten en SG1", "Cómo se construyeron las especies poliméricas y si su desbalance afecta a las simulaciones", "inspección del modelo; consulta del modelo plantilla", "G5-Q01; G5-Q02"),
    ("MR08", "bm01148", "G7", "G5", "La fórmula de la dextrina es de 4 glucosas y la ecuación libera 2", "Qué longitud de cadena supone la estequiometría", "inspección del modelo; consulta del modelo plantilla", "G7-Q04"),
    ("MR09", "bm01618;bm00604;bm01553;bm01629", "G3;G4;G5;G10", "", "Nombres, EC o GPR que no corresponden a la ecuación (consolidated_report.md, sección B)", "Si son errores de anotación del SBML", "revisión de anotaciones", "G5-Q06 y G10-Q02 para bm01553 y bm01629"),
]

# Prioridades propuestas (orden de ejecución).
PRIOS = [
    (1, "TX01", "Aborda la parte de forma química de 12 preguntas con una consulta por especie en una fuente accesible; solo G9-Q02 queda sin parte pendiente", "Partes de ecuación curada de G3-Q02, G6-Q03, G7-Q03, G7-Q07 y G9-Q01 (temas secundarios TS05 y TS07)", "Carga de cada especie KEGG en ChEBI", "Especies sin entrada en ChEBI, especies con R o Se, y microespecies a pH distinto del fisiológico"),
    (2, "TX02", "Misma fuente que TX01; conviene hacerla en la misma sesión; aborda la fórmula y la carga de 12 reacciones en tres grupos", "Identidad del anómero de G7-Q01 (TS03) y ecuación curada de G8-Q01 (TS07); MR06 se interpreta mejor con G3-Q01 resuelta", "Fórmula y carga de 5 especies", "Si las fuentes registran solo la forma neutra, no permitirá decidir la carga del modelo"),
    (3, "TS01", "Una reacción curada explica 8 reacciones de un mismo subgrupo", "MR04 (qué versión se usa) se interpreta con este resultado", "Producto de la cardiolipina sintasa", "No dirá cuál de las dos versiones debe conservar el modelo"),
    (4, "TS03", "Preguntas de identidad; G3-Q05 sirve también para Q10 del bloque Acil-CoA y ACP", "MR09 (anotaciones) para bm01553", "Identidad de 4 identificadores", "La identidad no explica la procedencia del error"),
    (5, "TS02", "Condiciona TD01; afecta a 5 reacciones del ciclo del undecaprenilo", "TD01 y MR07", "Forma e identidad del undecaprenil fosfato", "Las especies poliméricas pueden no tener referencia curada"),
    (6, "TD01", "Depende de TS02", "MR07", "Representación de los polímeros", "Representación convencional, difícil de contrastar"),
    (7, "TB01", "Requiere leer primero los antecedentes de CDP, UDP y Acil-CoA y ACP; su resultado no debe reabrir esos bloques", "Ninguna", "Forma de CDP-glicerol, alcance de UDP y forma de N-acetilglucosamina 1-fosfato", "Riesgo de duplicar trabajo si no se parte de los antecedentes"),
    (8, "TS05", "Puede compartir sesión de consulta de ecuaciones curadas con las partes pendientes de TX01", "Ninguna", "Si las ecuaciones curadas incluyen el H+", "La presencia de H+ depende de la convención de cada fuente"),
    (9, "TS06", "Formas de especies concretas, sin patrón común; misma fuente que TX01", "Ninguna", "Fórmula y carga de 4 especies", "Cada respuesta afecta a una sola reacción o a un par"),
    (10, "TS07", "Ecuaciones completas de reacciones concretas; menor rendimiento por consulta", "MR02 y MR03", "Ecuaciones curadas", "Algunas reacciones pueden no tener equivalente curado"),
    (11, "TS04", "Identidad de una reacción mal anotada", "MR09", "Reacción y gen de bm01629", "Afecta a la anotación, no al balance"),
    (12, "TR01", "Requiere el modelo plantilla o ModelSEED, que no se obtuvieron en bloques anteriores", "MR01 y MR08", "Procedencia de representaciones convencionales", "Disponibilidad de las plantillas (iMZ1055, iBsu1103)"),
]

# ---------------------------------------------------------------- lectura de las fuentes y construcción
master, qmap, crossrows, deps, themes_rows, prio_rows, manual_rows = [], [], [], [], [], [], []
GID = {}
theme_of = {q: t for t, v in THEMES.items() for q in v[4]}
qinfo = {}
for g, folder in FOLDER.items():
    sel = os.path.join(BASE, folder, "selection")
    qs = R(os.path.join(sel, "open_questions.tsv"))
    hy = R(os.path.join(sel, "hypotheses.tsv"))
    rp = {r["reaction_id"]: r["priority"] for r in R(os.path.join(sel, "representative_reactions.tsv"))}
    nohyp = {r["reaction_id"] for r in R(os.path.join(sel, "cases_without_hypothesis.tsv"))}
    mt = {m["metabolite"]: m for m in R(os.path.join(BASE, folder, "tables", "metabolites.tsv"))}
    for q in qs:
        key = f"{g}-{q['question_id']}"
        rx = q["reactions"].split(";")
        hyps = [h for h in hy if set(h["reactions"].split(";")) & set(rx)]
        text = " ".join([q["question"], q["internal_motivation"], q["potential_sources"]])
        htext = " ".join(h["observation"] + " " + h["proposed_explanation"] for h in hyps)

        def mentioned(t, rid, allow_currency):
            out = []
            for m in mt:
                base = m[:-3]
                if rid not in mt[m]["reactions_in_group"].split(";"):
                    continue
                if base == "H":
                    # Los protones solo se vinculan con una mención literal del metabolito («H[c]») cercana (±100 caracteres)
                    # al identificador de la reacción; «2 H» o «H+» no cuentan.
                    if any(rid in t[max(0, x.start() - 100):x.end() + 100] for x in re.finditer(r"(?<![\w])H\[c\]", t)):
                        out.append(m)
                    continue
                if base in CURRENCY and not allow_currency:
                    continue
                if re.search(r"(?<![\w])" + re.escape(base) + r"(\[c\])?(?![\w])", t):
                    out.append(m)
            return out
        species = []
        for rid in rx:
            fq, fh = mentioned(text, rid, True), mentioned(htext, rid, False)
            fq, fh = [x for x in fq], [x for x in fh]
            for m in fq:
                qmap.append((key, q["question_id"], g, rid, m, "especie mencionada en la pregunta", mt[m], "explícita"))
            for m in [x for x in fh if x not in fq]:
                qmap.append((key, q["question_id"], g, rid, m, "especie mencionada en la hipótesis asociada", mt[m], "explícita"))
            if not fq and not fh:
                qmap.append((key, q["question_id"], g, rid, "", "reacción listada en la pregunta; sin especie explícita", None, "explícita"))
            species = list(dict.fromkeys(species + fq + fh))
        for k2, rid, m, why in IMPLICIT:
            if k2 == key:
                qmap.append((key, q["question_id"], g, rid, m, "relación implícita por especie: " + why, mt[m], "implícita"))
        qinfo[key] = dict(g=g, rx=rx, species=species)
        rel = [f"{b}({t})" for a, b, t, _ in QREL if a == key] + [f"{a}({t})" for a, b, t, _ in QREL if b == key]
        pri = [f"{blk} ({kind})" for k2, blk, _s, _d, _t, kind in PRIOR if k2 == key]
        master.append(collections.OrderedDict(
            global_id="", question_key=key, original_question_id=q["question_id"], group=g, group_folder=folder, original_priority=f"P{q['priority']}",
            question=q["question"], associated_hypotheses=";".join([h["hypothesis_id"] for h in hyps] + [f"sin hipótesis ({r})" for r in rx if r in nohyp]),
            hypothesis_link_basis="hipótesis que comparten reacciones con la pregunta; las reacciones sin hipótesis remiten a cases_without_hypothesis.tsv",
            reactions=q["reactions"], n_reactions=len(rx), representative_reactions=";".join(f"{r}(P{rp[r]})" for r in rx if r in rp),
            species=";".join(species), problem_to_resolve=q["would_allow"], would_not_resolve=q["would_not_allow"], internal_evidence=q["internal_motivation"],
            evidence_type=q["evidence_type"], potential_sources=q["potential_sources"], research_theme=theme_of.get(key, ""),
            theme_category=THEMES[theme_of[key]][0] if key in theme_of else "", secondary_themes=";".join(SECONDARY.get(key, [])),
            implicit_reactions=";".join(f"{r} ({m})" for k2, r, m, _ in IMPLICIT if k2 == key), related_questions=";".join(rel), prior_block_links=";".join(sorted(set(pri))),
            manual_review_links=";".join(m[0] for m in MANUAL if key in m[7]),
            source_file=f"{BASE}/{folder}/selection/open_questions.tsv", source_row_key=q["question_id"]))
for i, r in enumerate(master, 1):
    r["global_id"] = f"Q{i:03d}"
    GID[r["question_key"]] = r["global_id"]

write("master_question_matrix.tsv", master)
write("question_reaction_metabolite_map.tsv", [collections.OrderedDict(
    global_id=GID[k], question_key=k, group=g, reaction_id=rid, reaction_group_in_assignment=GROUP_OF.get(rid, ""), metabolite=m, formula=(mm or {}).get("formula", ""),
    charge=(mm or {}).get("charge", ""), electron_parity=(mm or {}).get("electron_parity", ""), kegg_compound=(mm or {}).get("kegg_compound", ""), relation_type=kind, link_basis=basis,
    source_files=f"{BASE}/{FOLDER[g]}/selection/open_questions.tsv;{BASE}/{FOLDER[g]}/selection/hypotheses.tsv;{BASE}/{FOLDER[g]}/tables/metabolites.tsv")
    for k, qid, g, rid, m, basis, mm, kind in qmap])

for t in ("TX01", "TX02"):
    for k in THEMES[t][4]:
        g = qinfo[k]["g"]
        mt = {m["metabolite"]: m for m in R(os.path.join(BASE, FOLDER[g], "tables", "metabolites.tsv"))}
        if t == "TX01":
            sp, disc, needs_eq, eq_part, other = TX[k]
            addressed = "Pares fórmula-carga y estado de protonación de las especies indicadas"
            ident = "provisional (anotación KEGG del SBML; equivalencia con ChEBI por verificar)"
        else:
            sp, disc, addressed, pend, ident = TX2[k]
            needs_eq, eq_part, other = "Rhea" in pend, pend if "Rhea" in pend else "", pend if pend and "Rhea" not in pend else ""
        forms = ";".join(f"{x}={mt[x + '[c]']['formula']}({mt[x + '[c]']['charge']})" if x + "[c]" in mt else f"{x}=AUSENTE" for x in sp.split(";"))
        pending = "; ".join(x for x in (eq_part, other) if x) or "Ninguna"
        crossrows.append(collections.OrderedDict(
            transversal_theme=t, counted_in_12_transversal=t == "TX01", global_id=GID[k], question_key=k, group=g, original_priority=master[int(GID[k][1:]) - 1]["original_priority"],
            reactions=";".join(qinfo[k]["rx"]), n_reactions=len(qinfo[k]["rx"]), species_to_query=sp, internal_formula_and_charge=forms, discrepancy_type=disc,
            identity_status_D2=ident, part_addressed_by_theme=addressed, requires_curated_equation=needs_eq, curated_equation_part=eq_part or "",
            other_limitations=other or "", part_pending_after_theme=pending, fully_resolved_by_source=pending == "Ninguna",
            secondary_themes=";".join(SECONDARY.get(k, [])), relation_to_theme="pertenece al tema; la consulta aborda solo la parte indicada en part_addressed_by_theme",
            source_file=f"{BASE}/{FOLDER[g]}/selection/open_questions.tsv"))
write("cross_group_questions.tsv", crossrows)

for a, b, t, why in QREL:
    deps.append(collections.OrderedDict(from_item=a, from_global_id=GID[a], to_item=b, to_global_id=GID[b], item_type="pregunta-pregunta", relation=t, justification=why, prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
for t, v in THEMES.items():
    for q in v[4]:
        deps.append(collections.OrderedDict(from_item=q, from_global_id=GID[q], to_item=t, to_global_id="", item_type="pregunta-tema", relation="pertenece al tema (tema principal)", justification=v[2], prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
for q, ts in SECONDARY.items():
    for t in ts:
        deps.append(collections.OrderedDict(from_item=q, from_global_id=GID[q], to_item=t, to_global_id="", item_type="pregunta-tema secundario", relation="tema secundario (D4)", justification="Parte de la pregunta que requiere otro tipo de evidencia", prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
for k2, rid, m, why in IMPLICIT:
    deps.append(collections.OrderedDict(from_item=rid, from_global_id="", to_item=k2, to_global_id=GID[k2], item_type="reacción-pregunta (implícita)", relation="relación implícita por especie", justification=why, prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
deps.append(collections.OrderedDict(from_item="TD01", from_global_id="", to_item="TS02", to_global_id="", item_type="tema-tema", relation="dependencia directa", justification="TD01 compite con TS02 en SG1 de G5", prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
for q, blk, shared, doc, todo, kind in PRIOR:
    deps.append(collections.OrderedDict(from_item=q, from_global_id=GID[q], to_item=blk, to_global_id="", item_type="pregunta-antecedente", relation=kind, justification=f"Comparte {shared}", prior_block=blk, already_documented=doc, investigable_without_repeating=todo,
                                        pending_proposal="Si el resultado exige revisar una conclusión o clasificación anterior, se registra como adenda y propuesta pendiente de autorización (D3); no se reabre el bloque" if kind == "dependencia científica" else ""))
for m in MANUAL:
    for q in re.findall(r"G\d+-Q\d+", m[7]):
        deps.append(collections.OrderedDict(from_item=m[0], from_global_id="", to_item=q, to_global_id=GID[q], item_type="caso manual-pregunta", relation="relacionada" if "sin depender" in m[7] else "dependencia directa", justification=m[4], prior_block="", already_documented="", investigable_without_repeating="", pending_proposal=""))
write("research_dependencies.tsv", deps)

for mid, rx, g, g_prompt, obs, need, action, dep in MANUAL:
    manual_rows.append(collections.OrderedDict(case_id=mid, reactions=rx, group=g, group_in_request=g_prompt or "no indicado", group_matches_assignment=all(GROUP_OF.get(x) in g.split(";") for x in rx.split(";")),
                                               observed=obs, to_check=need, appropriate_action=action, related_or_dependent_questions=dep, is_external_question=False))
write("manual_review_cases.tsv", manual_rows)

for t, (cat, name, why, info, qq) in THEMES.items():
    rx = sorted({r for q in qq for r in qinfo[q]["rx"]})
    sp = sorted({s for q in qq for s in qinfo[q]["species"]})
    gr = sorted({qinfo[q]["g"] for q in qq}, key=lambda x: int(x[1:]))
    pend = sorted({c["question_key"] + ": " + c["part_pending_after_theme"] for c in crossrows if c["question_key"] in qq and c["part_pending_after_theme"] != "Ninguna"})
    sec = sorted(q for q, ts in SECONDARY.items() if t in ts)
    themes_rows.append(collections.OrderedDict(theme_id=t, category=cat, name=name, questions=";".join(qq), global_ids=";".join(GID[q] for q in qq), n_questions=len(qq),
                                               secondary_questions=";".join(sec), reactions=";".join(rx), n_reactions=len(rx), species=";".join(sp), groups=";".join(gr), grouping_rationale=why,
                                               information_to_obtain=info, pending_after=" | ".join(pend) or "Las partes no relacionadas con la carga o la forma de cada pregunta, según would_not_resolve en la matriz"))
write("research_themes.tsv", themes_rows)
TR = {r["theme_id"]: r for r in themes_rows}
for order, t, why, dependents, result, limits in PRIOS:
    prio_rows.append(collections.OrderedDict(order=order, theme_id=t, category=TR[t]["category"], name=TR[t]["name"], n_questions=TR[t]["n_questions"], n_reactions=TR[t]["n_reactions"],
                                             p1_questions=sum(1 for q in THEMES[t][4] if master[int(GID[q][1:]) - 1]["original_priority"] == "P1"),
                                             rationale=why, dependent_items=dependents, expected_result=result, limitations=limits))
write("research_priorities.tsv", prio_rows)
write("execution_sessions.tsv", [collections.OrderedDict(session_id=a, name=b, themes=c, partial_questions=d, evidence=e,
                                                         note="Vista complementaria por fuente; no cambia el orden de research_priorities.tsv") for a, b, c, d, e in SESSIONS])
print(f"preguntas {len(master)}; transversales TX01 {sum(1 for r in crossrows if r['transversal_theme'] == 'TX01')}, TX02 {sum(1 for r in crossrows if r['transversal_theme'] == 'TX02')}; "
      f"relaciones pregunta-reacción-metabolito {len(qmap)}; dependencias {len(deps)}; casos manuales {len(manual_rows)}; temas {len(themes_rows)}; prioridades {len(prio_rows)}")
