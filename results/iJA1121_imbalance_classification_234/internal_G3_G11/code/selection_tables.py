#!/usr/bin/env python3
"""Tablas redactadas de la caracterización interna de G3 a G11: subgrupos, comparación con antecedentes,
hipótesis internas, reacciones representativas y preguntas para la fase externa.

El contenido se redactó tras revisar las tablas generadas por characterize_group.py. No asigna niveles de
evidencia. Las hipótesis son pendientes de contrastación; las observaciones e inferencias se marcan como tales.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/internal_G3_G11/code/selection_tables.py --group G3 [--outdir <carpeta_vacia>]
Por defecto escribe en <carpeta del grupo>/selection/.
"""
import argparse, collections, csv, os, sys

BASE = "results/iJA1121_imbalance_classification_234"
ASSIGN = os.path.join(BASE, "internal_G3_G11", "group_assignment.tsv")

# Cada grupo: subgroups [(id, nombre, reacciones, transformación)], antecedents [(antecedente, resultado consultado,
# observación comparable, similitud, diferencia que impide transferir)], hypotheses [(id, reacciones, observación,
# explicación propuesta, apoyo, límites, evidencia externa)], no_hypothesis [(reacción, motivo)],
# representatives [(prioridad, reacción, motivo, preguntas)], questions [(id, reacciones, pregunta, motivación,
# tipo de evidencia, fuentes potenciales, prioridad, qué permitiría concluir, qué no permitiría concluir)].
DATA = {}

DATA["G3"] = dict(
    subgroups=[
        ("SG1", "Activación en dos pasos vía acil-adenilato", "bm00392;bm00391;bm00394;bm00393", "Ácido + ATP → acil-adenilato + PPI; acil-adenilato + CoA → acil-CoA + AMP (acetato y propionato)"),
        ("SG2", "Ligasas de un paso con ATP → AMP + PPI", "bm01618;bm01249;bm01251", "Palmitato a palmitoil-CoA; lipoato a proteína; biotina a biotinil-AMP"),
        ("SG3", "Especie incoherente con la ecuación", "bm00223;bm01635", "Hidratación de propenoil-CoA; reducción de trans-oct-2-enoil-CoA"),
        ("SG4", "Oxidación de 2-metilbutanoil-CoA", "bm01648;bm01647", "Deshidrogenación del acil-CoA y reoxidación con O2"),
    ],
    antecedents=[
        ("Acil-CoA y ACP", "Formas de COA, ACCOA, PMTCOA (fórmula del anión con carga -3, paridad impar) y C01033 (forma neutra, exceso H+4 q+3 frente a COA) en metabolite_evidence.tsv y species_accounting.tsv", "COA, ACCOA, PROPCOA y PMTCOA aparecen en bm00391, bm00393 y bm01618; C01033 en bm01647 y bm01648", "Mismas especies y misma paridad impar", "En bm00391 y bm00393, COA y el acil-CoA siguen la misma convención y no aportan exceso entre sí; el residuo H-2 se sitúa en el acil-adenilato. La clasificación de Acil no se transfiere"),
        ("Acil-CoA y ACP", "Pregunta Q10 y bm01621: sustituir AONA por C80COA cierra la reacción", "bm01635 contiene AONA y la misma sustitución la cierra, con gemela balanceada bm00490", "Misma especie y misma sustitución aritmética", "Es otra reacción (deshidrogenasa, no tiolasa). En Acil la sustitución quedó como inferencia; aquí tampoco demuestra la identidad"),
        ("Acil-CoA y ACP", "Exceso de C01033 frente a COA en species_accounting.tsv (H+4, q+3)", "bm01648 transforma C01033 en MCRCOA", "La diferencia C01033 − MCRCOA (H6, q3) se descompone en ese exceso más 2 H", "Que la descomposición cuadre no demuestra que esa sea la causa; falta el aceptor de electrones"),
        ("ATP → AMP + PPI", "Cargas de ATP (-3) y PPI (-2) con paridad impar; internal_comparators.tsv usa bm01618 y bm01249 como comparadores", "bm01618, bm01249 y bm01251 consumen ATP y producen PPI", "Misma química de adenilación", "En ATP, con ATP -4 y PPI -3 la carga de bm01618 y bm01249 seguía en -1. Cambiar ATP o PPI abriría 162 y 34 reacciones balanceadas; la hipótesis del bloque ATP no se transfiere"),
    ],
    hypotheses=[
        ("H1", "bm00391;bm00392;bm00393;bm00394", "[O] Cada paso tiene H±2 con carga 0, y la suma de los dos pasos está balanceada. [A] Restar 2 H al acil-adenilato (C05993, C05983) cierra los cuatro pasos y no abre ninguna reacción balanceada", "[H] El acil-adenilato tiene 2 H más que la convención del resto de especies, con la misma carga", "La pareja del acetato equivale a bm00279, balanceada. Los adenilatos solo aparecen en estos pasos", "Una diferencia de 2 H sin cambio de carga no es un cambio de protonación; puede estar en la fórmula o en la carga. La paridad es par y no discrimina", "Fórmula y carga de acetil-adenilato y propionil-adenilato en ChEBI y KEGG"),
        ("H2", "bm01618;bm01249", "[O] Ambas tienen ΔH = Δcarga (-2 y -1). [O] El ácido aparece en forma neutra (C00249 C16H32O2, 0; C16241 C8H14O2S2, 0). [A] Frente a la gemela bm01626 (balanceada en masa, Δq -1), bm01618 difiere en C00249 (ácido) frente a cpd11440 (anión) y en PMTCOA (H62) frente a cpd11441 (H33)", "[H] El ácido graso y el lipoato están en forma ácida mientras el resto de la ecuación usa aniones", "Desprotonar C16241 cerraría bm01249 sin abrir ninguna reacción balanceada", "En bm01618 un solo protón del palmitato no basta: hacen falta 2, y la otra diferencia está en PMTCOA. bm01249 tiene especies con R y no es completamente evaluable", "Formas de palmitato y lipoato en ChEBI; reacciones curadas de la acil-CoA sintetasa de cadena larga y de la lipoato-proteína ligasa"),
        ("H3", "bm00223", "[O] HPCOA tiene el nombre y la fórmula de L-glutamato 5-semialdehído (C5H9NO3), con carga -3 y paridad impar. GLUGSAL tiene la misma fórmula con carga 0. [O] El vector (C-19 H-27 N-6 O-15 P-3 S-1) equivale a perder un resto tipo CoA", "[H] HPCOA (por su identificador, un hidroxipropionil-CoA) lleva la fórmula y el nombre de otro compuesto", "La carga -3 coincide con la de los acil-CoA del modelo, no con la de GLUGSAL", "No se comprobó la anotación KEGG de HPCOA (C05668)", "Identidad de C05668 en KEGG; especie 3-hidroxipropionil-CoA en ChEBI o BiGG"),
        ("H4", "bm01635", "[A] Sustituir AONA por C80COA cierra la reacción, y la gemela tras la sustitución, bm00490, está balanceada", "[H] AONA ocupa el lugar de octanoil-CoA", "Mismo patrón que bm01621 en el bloque Acil-CoA y ACP", "La sustitución es aritmética; no demuestra que el identificador sea erróneo", "Ecuación curada de la acil-CoA deshidrogenasa de cadena media; procedencia del identificador en el modelo"),
        ("H5", "bm01648;bm01647", "[O] bm01648 (C01033 ⇌ MCRCOA) no tiene aceptor de electrones. [A] La diferencia C01033 − MCRCOA (H6, q3) es 2 H de la deshidrogenación más el exceso H+4 q+3 de C01033 frente a COA. [A] En bm01647, sustituir C01033 por FADH2 cierra la reacción", "[H] La oxidación del acil-CoA está partida en dos reacciones: una sin aceptor y otra con C01033 donde la aritmética pide FADH2", "La suma de ambas sigue desbalanceada (C+2 H-10 N+4 O-4 P-2 S-2, carga +2)", "No hay gemela balanceada; la sustitución es aritmética", "Reacciones curadas de la 2-metilbutanoil-CoA deshidrogenasa y de la acil-CoA oxidasa"),
    ],
    no_hypothesis=[
        ("bm01251", "C05921 (biotinil-5'-AMP) tiene paridad impar y solo aparece en esta reacción; el vector H+2, carga -1 no corresponde a un cambio de protonación. Sin comparador interno"),
    ],
    representatives=[
        (1, "bm00391", "Representa H1; su pareja del acetato tiene un equivalente agregado balanceado (bm00279)", "Q01"),
        (1, "bm01618", "Representa H2 y tiene una gemela balanceada en masa (bm01626) que aísla las especies que difieren", "Q02"),
        (1, "bm00223", "Única reacción con una especie cuyo nombre y fórmula contradicen su identificador", "Q04"),
        (1, "bm01635", "Puede resolver a la vez la pregunta de AONA del bloque Acil-CoA y ACP (Q10)", "Q05"),
        (1, "bm01648", "Representa H5 y conecta con la forma de C01033 ya caracterizada", "Q06"),
        (2, "bm01249", "Variante de H2 con especies con R; la desprotonación del lipoato cerraría la reacción", "Q02"),
        (2, "bm01647", "Variante de H5 con una sustitución aritmética distinta", "Q06"),
        (2, "bm01251", "Caso sin hipótesis interna; requiere la forma del biotinil-AMP", "Q03"),
    ],
    questions=[
        ("Q01", "bm00391;bm00392;bm00393;bm00394", "¿Qué fórmula y carga tienen acetil-adenilato y propionil-adenilato en las fuentes curadas?", "Restar 2 H a C05993 y C05983 cierra los cuatro pasos sin abrir reacciones balanceadas", "Fórmula química; carga formal", "ChEBI; KEGG (C05993, C05983); Rhea (acetil-CoA sintetasa)", 1, "Si la fórmula del modelo coincide con una forma neutra y la carga con un anión, H1 tendría base", "No dirá por qué el modelo usa esa forma"),
        ("Q02", "bm01618;bm01249", "¿Qué formas usan las reacciones curadas para palmitato y lipoato, y cómo difieren de C00249 y C16241?", "ΔH = Δcarga; los ácidos están en forma neutra; la gemela bm01626 usa el anión", "Estado de protonación; reacción curada", "Rhea (EC 6.2.1.3, EC 6.3.1.20); ChEBI", 1, "Confirmaría si la forma ácida explica la masa", "No resolverá la carga -1 que también tiene la gemela bm01626"),
        ("Q03", "bm01251", "¿Qué fórmula y carga tiene el biotinil-5'-AMP?", "C05921 tiene paridad impar y es la única especie no compartida", "Fórmula química; carga formal", "ChEBI; Rhea (EC 6.3.4.15)", 2, "Permitiría formular una hipótesis para bm01251", "No explicará por sí sola el vector H+2, carga -1"),
        ("Q04", "bm00223", "¿Qué especie representa HPCOA y qué fórmula le corresponde?", "Nombre y fórmula de glutamato semialdehído con un identificador de acil-CoA", "Identidad del metabolito", "KEGG C05668; ChEBI; BiGG", 1, "Confirmaría o descartaría la colisión de identificador", "No dirá cómo se introdujo en el modelo"),
        ("Q05", "bm01635", "¿Es AONA un identificador erróneo de octanoil-CoA en bm01635?", "La sustitución por C80COA cierra y tiene gemela balanceada (bm00490)", "Identidad del metabolito; reacción curada", "Rhea (EC 1.3.8.7); KEGG C01092", 1, "Resolvería también la pregunta Q10 del bloque Acil-CoA y ACP", "No demostrará la procedencia del error"),
        ("Q06", "bm01647;bm01648", "¿Cómo representan las fuentes curadas la oxidación del 2-metilbutanoil-CoA y su aceptor?", "bm01648 no tiene aceptor; bm01647 cierra con FADH2 en lugar de C01033", "Reacción curada; arquitectura de la ruta", "Rhea; KEGG; BiGG (ACOAD)", 2, "Permitiría saber si la reacción está partida o mal escrita", "No resolverá las formas de C01033 y MCRCOA"),
    ],
)

DATA["G4"] = dict(
    subgroups=[
        ("SG1", "Cardiolipina sintasas con sulfito", "bm00597;bm00598;bm00599;bm00600;bm00601;bm00602;bm00603;bm00604", "2 fosfatidilglicerol ⇌ cardiolipina + H2SO3 (ocho cadenas)"),
        ("SG2", "Citidililtransferasa de glicerol 3-fosfato", "bm01551", "GL3P + CTP ⇌ CDP-glicerol + PPI"),
        ("SG3", "Lisofosfolipasas", "bm01228;bm01229", "Acil-glicerofosfocolina + H2O → glicerofosfocolina + ácido graso (1-acil y 2-acil)"),
    ],
    antecedents=[
        ("Clasificación de las 234", "Etiqueta H2SO3_cardiolipina y sustitución aritmética H2SO3 → GL en reaction_classification_234.tsv", "Las 8 reacciones de SG1", "Mismo vector y misma sustitución", "Es un ejercicio aritmético; no demuestra que el producto sea glicerol"),
        ("Acil-CoA y ACP", "GL3P[c]: fórmula del dianión con carga -1 y paridad impar (metabolite_evidence.tsv)", "GL3P es sustrato de bm01551", "Misma especie y misma paridad impar", "En Acil explicaba +1 H frente a un LPA; aquí el producto es CDP-glicerol, otra especie con su propia representación"),
        ("CDP", "bm01551 fuera de las 19: con las cargas de ChEBI quedan H+1 y carga +1, compatible con un H+ reactivo (RHEA:13361)", "bm01551", "Misma reacción", "El examen del bloque CDP quedó incompleto y no asignó explicación a esta reacción; no se repite ni se transfiere"),
        ("CDP", "Reacciones de LTA con 24 CDPGL y vector H-24 (cdp_report.md), con hipótesis pendiente", "Restar 1 H a CDPGL cierra bm01551 y esas 9 reacciones sin abrir ninguna balanceada (h_offset_candidates.tsv)", "Misma especie con exceso aparente de 1 H por unidad", "La coincidencia aritmética entre bloques no demuestra que CDPGL sea la especie mal representada; el bloque CDP no se reabre"),
    ],
    hypotheses=[
        ("H1", "bm00597;bm00598;bm00599;bm00600;bm00601;bm00602;bm00603;bm00604", "[O] El vector (C-3 H-7 S+1, carga -1) es igual a H2SO3 (HO3S, -1) menos glicerol (C3H8O3, 0). [O] Cada reacción tiene una gemela balanceada, bm01639–bm01646, con GL[c] en lugar de H2SO3[c] y el mismo nombre, EC y GPR, salvo bm00604", "[H] H2SO3 ocupa el lugar del glicerol, y cada cardiolipina sintasa está duplicada en el modelo", "Las 8 gemelas están balanceadas; H2SO3 participa en otras 9 reacciones internas, todas del metabolismo del azufre o de sulfonatos", "La sustitución es aritmética. No se sabe cuál de las dos versiones usa el modelo en sus simulaciones", "Reacción curada de la cardiolipina sintasa (producto liberado); procedencia de las dos versiones"),
        ("H2", "bm01551", "[O] H+1, carga 0. [A] Sumar 1 H a GL3P cierra la reacción pero abriría 21 balanceadas. [A] Restar 1 H a CDPGL la cierra y cierra también 9 reacciones de LTA, sin abrir ninguna. [A] Según el bloque CDP, con las cargas de ChEBI quedan H+1 y carga +1", "[H] El residuo procede de la representación de CDPGL (1 H de más) o de la combinación de GL3P y un H+ ausente; los datos internos favorecen a CDPGL por sus efectos sobre otras reacciones, sin demostrarlo", "CDPGL tiene paridad par; GL3P, impar", "Las dos explicaciones son aritméticas; no se consultó la forma de CDP-glicerol", "Fórmula y carga de CDP-glicerol en ChEBI; ecuación de RHEA:13361"),
        ("H3", "bm01228;bm01229", "[O] H-1, carga 0, con especies con R (C04230, C04233, C00162). [A] El 1-acil-GPC del modelo (C9H20NO7PR) tiene 1 H más que glicerofosfocolina + acilo, si el ácido graso es CHO2R", "[H] Las fórmulas genéricas con R siguen convenciones distintas para el acilo y para el ácido graso", "C04230 y C04233 solo aparecen en estas reacciones", "Las especies con R no son evaluables por paridad; la identidad es de clase", "Convención de R en KEGG para acil-glicerofosfocolina y ácido graso"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm00597", "Representa a las 8 de SG1 y tiene gemela balanceada (bm01639)", "Q01"),
        (1, "bm01551", "Permite discriminar entre las dos explicaciones de H2 y conecta con las reacciones de LTA del bloque CDP", "Q02"),
        (2, "bm01228", "Representa a SG3 con especies genéricas", "Q03"),
    ],
    questions=[
        ("Q01", "bm00597;bm00598;bm00599;bm00600;bm00601;bm00602;bm00603;bm00604", "¿Qué libera la cardiolipina sintasa según las reacciones curadas, y por qué el modelo tiene una versión con sulfito y otra con glicerol?", "Gemelas balanceadas con GL y la sustitución H2SO3 → GL", "Reacción curada; procedencia de la representación", "Rhea (cardiolipina sintasa); BiGG (CLPNS); KEGG", 1, "Si el producto es glicerol, explicaría la masa y la carga de las 8", "No dirá cuál de las dos versiones debe usarse"),
        ("Q02", "bm01551", "¿Qué fórmula y carga tiene CDP-glicerol, y cómo escribe RHEA:13361 la reacción?", "Dos explicaciones aritméticas compiten (CDPGL o GL3P con H+)", "Fórmula química; carga formal; reacción curada", "ChEBI; Rhea (RHEA:13361)", 1, "Distinguiría entre las dos explicaciones de H2", "No resolverá las reacciones de LTA del bloque CDP, que no se reabren"),
        ("Q03", "bm01228;bm01229", "¿Qué convención de R usan las fuentes para acil-glicerofosfocolina y para el ácido graso?", "1 H de diferencia entre las fórmulas genéricas", "Fórmula química (convención de R)", "KEGG (C04230, C04233, C00162); ChEBI", 2, "Indicaría si el residuo es de convención", "No permitirá evaluar la carga de especies genéricas"),
    ],
)

DATA["G5"] = dict(
    subgroups=[
        ("SG1", "Unión de ácidos teicoicos al peptidoglicano", "bm01565;bm01566;bm01567", "Polímero de teicoico unido a undecaprenilo + peptidoglicano (n-1) ⇌ undecaprenil fosfato + teicoico unido al peptidoglicano"),
        ("SG2", "Ciclo del transportador undecaprenilo", "bm01570;bm01557;bm01558;bm01223", "Transferencia del lípido II al peptidoglicano; desfosforilación del undecaprenil difosfato; MraY; fosforilación del undecaprenol"),
        ("SG3", "Azúcares-nucleótido y glicosiltransferasa de teicoicos", "bm01556;bm01550", "UDP-N-acetilmanosamina + lípido; uridililtransferasa de N-acetilglucosamina 1-fosfato"),
        ("SG4", "Ruta de dTDP-glucosa", "bm01552;bm01553", "Glucosa 1-fosfato + dTTP → dTDP-glucosa; deshidratasa de dTDP-glucosa"),
    ],
    antecedents=[
        ("UDP", "UDP[c] tiene la fórmula de UDP(3-) de ChEBI con carga -2; sumarle 1 H cierra 47 reacciones (h_offset_candidates.tsv); bm01556 y bm01550 figuran como controles en udp_control_reactions.tsv", "bm01556 contiene UDP[c] y sumarle 1 H la cierra", "Misma especie y mismo sentido del residuo", "bm01556 no se investigó en el bloque UDP; que el ejercicio la cierre no transfiere la explicación"),
        ("UDP", "C05897 tiene 4 H más que la forma (4-) de ChEBI y UAAGMDA coincide con ChEBI (metabolite_contrast.tsv)", "C05897 es producto de bm01558 y UAAGMDA sustrato de bm01570", "Mismas especies", "Las ecuaciones de G5 combinan esas especies con C00348 y UDCPDP, que el bloque UDP no caracterizó"),
        ("CDP", "C04881 tiene 2 H más que la forma (2-) de ChEBI (metabolite_contrast.tsv)", "C04881 es producto de bm01556", "Misma especie", "El residuo de bm01556 (H-1) no se explica solo con C04881 sin conocer UACMAM y C01289"),
        ("Acil-CoA y ACP", "C04256: fórmula neutra de KEGG con carga -1, paridad impar; bm01555 y su gemela bm00361 con NAGA1P", "bm01550 tiene una gemela balanceada (bm00362) con NAGA1P en lugar de C04256", "Misma especie y misma relación con NAGA1P", "Es otra reacción (uridililtransferasa); la gemela difiere además en un H[c] reactivo"),
        ("UDP, CDP y ATP", "Hipótesis pendientes sobre LTA, WTA y D-alanina; cpd15661 y cpd15663 aparecen en tablas de ATP y CDP", "Las tres reacciones de SG1 usan los polímeros de teicoico", "Mismas especies poliméricas", "Esas hipótesis no están contrastadas y no se presuponen aquí"),
    ],
    hypotheses=[
        ("H1", "bm01565;bm01566;bm01567;bm01557;bm01558", "[O] C00348 (undecaprenil fosfato todo-trans, C55H91O4P, -1) tiene paridad impar. [O] UDCPP (undecaprenil fosfato di-trans,poli-cis, C55H89O4P, -2) tiene paridad par. [A] C00348 tiene 2 H más y una carga menos negativa que UDCPP: no es un cambio de protonación. [A] Restar 1 H a C00348 cierra las tres reacciones de SG1", "[H] C00348 combina una fórmula y una carga de convenciones distintas, y el modelo usa dos representaciones del undecaprenil fosfato", "C00348 aparece en 6 reacciones internas, 5 de ellas en G5, y solo 1 está balanceada", "Restar 1 H a C00348 abriría una reacción balanceada y no cierra bm01557 ni bm01558. Las dos especies difieren además en la estereoquímica anotada", "Fórmula y carga del undecaprenil fosfato en ChEBI; especies del modelo plantilla"),
        ("H2", "bm01565;bm01566;bm01567;bm01570", "[O] Las cuatro contienen el peptidoglicano genérico con R (cpd15665, cpd15666) y polímeros. [A] Sumar 1 H a cpd15666 cierra las tres de SG1 sin abrir ninguna balanceada", "[H] La unidad de peptidoglicano con R lleva un H de más o de menos respecto a las especies con las que se combina", "Compite con H1 para SG1", "Las especies con R no son evaluables por paridad; los polímeros son representaciones de clase", "Convención de las especies poliméricas en ModelSEED o en el modelo plantilla"),
        ("H3", "bm01556", "[O] H-1, carga 0. [A] Sumar 1 H a UDP[c] la cierra, igual que en el bloque UDP", "[H] El residuo procede de la representación de UDP[c] ya observada en el bloque UDP", "Mismo sentido y magnitud que el ejercicio del bloque UDP", "C04881 también difiere de ChEBI (bloque CDP); la explicación puede no ser única", "Ecuación curada de la N-acetilmanosaminil transferasa (TagA); forma de UDP"),
        ("H4", "bm01550", "[O] Gemela balanceada bm00362 con NAGA1P en lugar de C04256 y con un H[c] reactivo. [O] C04256 tiene paridad impar", "[H] El residuo procede de usar C04256 en lugar de NAGA1P", "La misma relación C04256/NAGA1P se registró en el bloque Acil-CoA y ACP (bm01555 y bm00361)", "La gemela difiere también en el H[c], así que el cambio de especie no basta por sí solo", "Forma de N-acetilglucosamina 1-fosfato en ChEBI; reacción curada de GlmU"),
        ("H5", "bm01552", "[O] H+3, carga 0. [A] C00842 (dTDP-glucosa) tiene 3 H más y una carga menos negativa que DTDP + glucosa − agua con las fórmulas del modelo", "[H] La dTDP-glucosa está en una representación distinta de la del resto de especies dTDP", "C00842 solo aparece en las dos reacciones de SG4", "G1P, DTTP y PPI tienen paridad impar y también pueden contribuir", "Fórmula y carga de dTDP-glucosa en ChEBI; RHEA de la glucosa-1-fosfato timidililtransferasa"),
        ("H6", "bm01553", "[O] El producto de la dTDP-glucosa 4,6-deshidratasa es L-alanina (ALA[c]) más agua; el vector es C-13 H-17 N-1 O-13 P-2. [O] El modelo no tiene otra especie dTDP aparte de C00842 y DTDP. [O] El GPR es rocG (glutamato deshidrogenasa)", "[H] ALA[c] ocupa el lugar de dTDP-4-ceto-6-desoxiglucosa, y el GPR no corresponde a la reacción", "No hay sustitución aritmética con especies del modelo", "Sin especie candidata en el modelo; la hipótesis no se puede comprobar internamente", "Reacción curada de la dTDP-glucosa 4,6-deshidratasa (RmlB); gen asociado"),
    ],
    no_hypothesis=[
        ("bm01223", "ΔH = Δcarga = -1; desprotonar C17558 o protonar UDCPP la cerraría sin abrir reacciones balanceadas, pero no hay datos internos que permitan elegir entre ellas ni frente a un H+ ausente"),
    ],
    representatives=[
        (1, "bm01557", "Conecta las dos representaciones del undecaprenil fosfato (H1) y forma parte del recorrido del ciclo del transportador", "Q01"),
        (1, "bm01565", "Representa a SG1, donde compiten H1 y H2", "Q01;Q02"),
        (1, "bm01550", "Tiene gemela balanceada y repite la relación C04256/NAGA1P del bloque Acil-CoA y ACP", "Q04"),
        (1, "bm01553", "Producto aparentemente erróneo y GPR incoherente", "Q06"),
        (2, "bm01556", "Puede confirmar si la representación de UDP del bloque UDP alcanza a esta reacción", "Q03"),
        (2, "bm01552", "Forma de dTDP-glucosa (H5)", "Q05"),
    ],
    questions=[
        ("Q01", "bm01565;bm01566;bm01567;bm01557;bm01558", "¿Qué fórmula y carga corresponden al undecaprenil fosfato, y son C00348 y UDCPP la misma especie?", "Dos representaciones del undecaprenil fosfato; C00348 con paridad impar", "Fórmula química; carga formal; identidad", "ChEBI; KEGG (C00348, C17556); BiGG (udcpp)", 1, "Diría si C00348 es la especie mal representada en SG1 y SG2", "No resolverá las especies poliméricas con R"),
        ("Q02", "bm01565;bm01566;bm01567;bm01570", "¿Cómo representan las fuentes la unidad repetitiva del peptidoglicano y el teicoico unido a ella?", "Especies con R cuyo cambio de 1 H cierra SG1", "Fórmula química; procedencia de la representación", "Modelo plantilla; ModelSEED; BiGG", 2, "Permitiría distinguir H1 de H2", "La representación de un polímero es convencional y puede no tener referencia curada"),
        ("Q03", "bm01556", "¿Se aplica a bm01556 la representación de UDP estudiada en el bloque UDP?", "El mismo ejercicio de +1 H en UDP la cierra", "Reacción curada; carga formal", "Rhea (TagA, EC 2.4.1.187); ChEBI", 2, "Confirmaría que comparte causa con el bloque UDP", "No reabre las conclusiones del bloque UDP"),
        ("Q04", "bm01550", "¿Qué especie de N-acetilglucosamina 1-fosfato usa la reacción curada de GlmU, y por qué el modelo tiene dos versiones (bm01550 y bm00362)?", "Gemela balanceada con NAGA1P", "Identidad; estado de protonación; procedencia", "Rhea (EC 2.7.7.23); ChEBI", 1, "Confirmaría H4 y la duplicación", "No dirá qué versión usan las simulaciones"),
        ("Q05", "bm01552;bm01553", "¿Qué fórmula y carga tiene la dTDP-glucosa en las fuentes curadas?", "C00842 tiene 3 H más que la construcción con DTDP", "Fórmula química; carga formal", "ChEBI; KEGG C00842; Rhea (EC 2.7.7.24)", 2, "Permitiría evaluar H5", "No resolverá el producto de bm01553"),
        ("Q06", "bm01553", "¿Qué producto y qué gen corresponden a la dTDP-glucosa 4,6-deshidratasa en las fuentes y en el genoma?", "ALA[c] como producto; GPR rocG", "Reacción curada; identidad del metabolito; presencia de genes", "Rhea (EC 4.2.1.46); KEGG; UniProt", 1, "Confirmaría si ALA[c] es un identificador erróneo", "No dirá cómo se introdujo el error"),
    ],
)

DATA["G6"] = dict(
    subgroups=[
        ("SG1", "Cofactor de molibdeno", "bm01240;bm01224;bm01206;bm01142;bm01225", "GTP cíclico a precursor Z; adenilación de molibdopterina; inserción de molibdato; formación de MCD y MGD"),
        ("SG2", "Queuosina", "bm01239;bm01252", "6-carboxitetrahidropterina → 7-carboxi-7-deazaguanina → preQ0"),
        ("SG3", "Pterina", "bm01175", "Oxigenación de 7,8-dihidroneopterina"),
    ],
    antecedents=[
        ("ATP → AMP + PPI y CDP", "ATP, ADP, PPI, CTP y GTP con paridad impar; su protonación abriría 162 (ATP), 141 (ADP), 34 (PPI) y 10 (CTP) reacciones balanceadas", "Estos nucleótidos participan en bm01224, bm01142, bm01225 y bm01252", "Mismas especies y misma paridad impar", "La hipótesis del bloque ATP sobre sus cargas no se transfiere; aquí el residuo se compensa a lo largo del recorrido del cofactor de molibdeno, lo que lo sitúa en los intermediarios"),
        ("Siete reacciones críticas", "bm01146 produce DHP[c] (critical_reactions_reference_7.tsv)", "DHP[c] es el sustrato de bm01175", "Relación metabólica comprobada en el SBML; bm01146 tiene también ΔH = Δcarga (-2)", "Que estén conectadas no implica la misma causa de desbalance"),
    ],
    hypotheses=[
        ("H1", "bm01224;bm01206;bm01142;bm01225;bm01240", "[O] Los intermediarios del cofactor de molibdeno (C05924, C19848, C18237, C21485, C19871, C21310) tienen carga 0, aunque varios están fosforilados; los nucleótidos del modelo son aniones. [O] bm01224, bm01206, bm01142 y bm01225 tienen ΔH = Δcarga. [A] bm01224 + bm01206 + bm01142 suma 0, y bm01224 + bm01206 + bm01225 también", "[H] Los intermediarios están en una forma sin carga, combinada con nucleótidos aniónicos; el residuo de cada paso se compensa a lo largo del recorrido", "La compensación exacta del recorrido; sumar 1 H a C18237 cerraría bm01142 y bm01225 sin abrir reacciones balanceadas", "Las especies con Mo no son evaluables por paridad. bm01240 (H-5, carga -4) no es un cambio de protonación puro: queda 1 H sin explicar", "Formas de molibdopterina, MoCo, MCD y MGD en ChEBI; reacciones curadas de MoaB, MoeA, MobA y MocA"),
        ("H2", "bm01239;bm01252", "[O] C20239, C20248 y C15996 tienen carga 0 aunque C20239 y C20248 tienen carboxilo; NH3[c] es H4N con carga +1. [O] Ambas tienen ΔH = Δcarga (+1 y -2). [A] La pareja suma H-1, carga -1", "[H] Las especies de la ruta están en forma neutra y el amonio del modelo aporta un protón que esas ecuaciones no compensan", "NH3[c] participa en 67 reacciones internas, 60 balanceadas: es una convención extendida del modelo", "La pareja no se compensa del todo (queda H-1, carga -1)", "Reacciones curadas de QueE y QueC; forma de las especies en ChEBI"),
        ("H3", "bm01175", "[O] H-1, carga -1: el formiato es anión (CHO2, -1) y las pterinas tienen carga 0. [A] Sumar 1 H al formiato cierra la reacción, pero abriría 10 reacciones balanceadas", "[H] Falta un H+ producto, o las pterinas están en una forma distinta de la del formiato", "DHP[c] tiene la misma fórmula que C21008 (7,8-dihidromonapterina), su epímero", "La protonación del formiato no es una alternativa razonable por sus efectos; no se puede elegir entre las otras internamente", "Reacción curada de la dihidroneopterina oxigenasa"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm01206", "Paso central del recorrido del cofactor de molibdeno, donde se compensan los residuos (H1)", "Q01"),
        (1, "bm01239", "Representa la pareja de la queuosina y la convención del amonio (H2)", "Q03"),
        (2, "bm01240", "Variante de H1 con 1 H sin explicar", "Q02"),
        (2, "bm01175", "Caso aislado de pterina (H3)", "Q04"),
    ],
    questions=[
        ("Q01", "bm01224;bm01206;bm01142;bm01225", "¿Con qué carga registran las fuentes curadas la molibdopterina, la molibdopterina adenilada, el MoCo, el MCD y el MGD?", "Intermediarios fosforilados con carga 0 y residuos que se compensan en el recorrido", "Carga formal; estado de protonación", "ChEBI; Rhea (EC 2.7.7.75, 2.10.1.1, 2.7.7.76, 2.7.7.77)", 1, "Confirmaría si el residuo procede de la forma de los intermediarios", "No permitirá evaluar la paridad de las especies con Mo"),
        ("Q02", "bm01240", "¿Cómo escriben las fuentes curadas la formación del precursor Z (cPMP) y con qué formas?", "H-5, carga -4: cuatro protones y un H adicional", "Reacción curada; fórmula y carga", "Rhea (EC 4.6.1.17); ChEBI", 2, "Explicaría el H adicional", "No resolverá el resto del recorrido"),
        ("Q03", "bm01239;bm01252", "¿Liberan QueE y QueC amoníaco o amonio en las reacciones curadas, y con qué forma de los carboxilos?", "Especies carboxiladas con carga 0 y NH3[c] como amonio", "Reacción curada; estado de protonación", "Rhea (EC 4.3.99.3, 6.3.4.20); ChEBI", 1, "Permitiría evaluar H2", "No dirá por qué la pareja no se compensa del todo"),
        ("Q04", "bm01175", "¿Qué productos y qué H+ incluye la reacción curada de la dihidroneopterina oxigenasa?", "H-1, carga -1 con formiato aniónico", "Reacción curada", "Rhea (EC 1.13.11.81)", 2, "Diría si falta un H+ producto", "No resolverá la relación con bm01146"),
    ],
)

DATA["G7"] = dict(
    subgroups=[
        ("SG1", "β-D-glucosa 6-fosfato (C01172)", "bm00258;bm00260;bm00296;bm01243", "Anomerización, isomerización, deshidrogenación y fosforilación con el anómero β"),
        ("SG2", "Fosfoazúcares y oligosacáridos", "bm00268;bm01141;bm01148", "Hidrólisis de celobiosa 6-fosfato; PTS de sacarosa; oligo-1,6-glucosidasa"),
        ("SG3", "Ácidos desoxiazúcar (inositol y KDG)", "bm00411;bm01166", "Isomerasa de 5-desoxiglucuronato; deshidrogenasa de KDG"),
        ("SG4", "Isocitrato vía oxalosuccinato", "bm00286;bm00285", "Isocitrato → oxalosuccinato → 2-oxoglutarato + CO2"),
        ("SG5", "D-malato", "bm01169", "Descarboxilación oxidativa de D-malato"),
    ],
    antecedents=[
        ("Acil-CoA y ACP", "Criterio de identificadores alternativos: C04256 frente a NAGA1P (anómero y protonación)", "C01172 (anómero β) frente a G6P; C00497 (D-malato) frente a MAL", "Especies con identificador KEGG que difieren de la especie general del modelo", "En el bloque Acil era una observación de una especie concreta; aquí solo se usa como hipótesis de trabajo, sin transferir su explicación"),
        ("G2", "PYR[c] coincide con la forma aniónica de ChEBI (metabolite_evidence.tsv de G2)", "PYR[c] es producto de bm01169", "Misma especie", "PYR también está en la gemela balanceada bm00370, así que no interviene en el residuo"),
    ],
    hypotheses=[
        ("H1", "bm00258;bm00260;bm00296;bm01243", "[A] C01172 (C6H13O9P, -2) tiene 2 H más que G6P (C6H11O9P, -2) con la misma carga; restarle 2 H cierra bm00258, bm00260 y bm00296 sin abrir ninguna balanceada. [O] C01172 tiene la fórmula y la carga de MNT1P (manitol 1-fosfato). [A] Frente a la gemela bm00270 (balanceada), bm01243 difiere en C01172 por G6P (+2 H) y en el H+ producto ausente (-1 H, -1 de carga), lo que suma el vector observado. [A] Frente a bm00259 (G6P ⇌ F6P, desbalanceada solo en carga, +1), bm00260 difiere solo en C01172 (H-2)", "[H] C01172 tiene una fórmula con 2 H más que la del resto de hexosas fosfato del modelo, con la carga del dianión", "C01172 solo aparece en estas 4 reacciones", "La carga +1 de bm00260 procede de F6P (-1, paridad impar), que también desbalancea bm00259; es otra representación", "Fórmula y carga de β-D-glucosa 6-fosfato en ChEBI; si el modelo necesita una especie específica del anómero"),
        ("H2", "bm00268", "[A] C04534 (celobiosa 6-fosfato, C12H23O14P, -2) tiene 2 H más que TRE6P (C12H21O14P, -2), un isómero; la gemela bm00352 con TRE6P está balanceada", "[H] Misma situación que H1: un fosfoazúcar con 2 H más y la carga del dianión", "C04534 solo aparece en esta reacción", "TRE6P es otro disacárido; la comparación es de fórmula, no de identidad", "Fórmula y carga de celobiosa 6-fosfato en ChEBI"),
        ("H3", "bm01141", "[O] ΔH = Δcarga = -2. La fosfohistidina proteica (C04261, con R) tiene carga 0 y la sacarosa 6-fosfato es dianión (-2). [A] Desprotonar 2 veces C04261 cerraría la reacción sin abrir reacciones balanceadas", "[H] El grupo fosforilo de la proteína está en forma neutra mientras el azúcar fosfato es dianión", "C04261 y C00615 solo aparecen aquí", "Las especies con R no son evaluables por paridad", "Representación del fosfohistidina-PTS en las fuentes curadas"),
        ("H4", "bm01148", "[O] DEX[c] (dextrina) tiene la fórmula de 4 unidades de glucosa (C24H40O20), pero la ecuación libera 2 GLC con 2 H2O. [A] El vector (C-12 H-20 O-10) es la mitad de esa fórmula", "[H] La estequiometría supone una cadena de otra longitud que la fórmula de la dextrina", "La clasificación de las 234 registra el vector como múltiplo de la fórmula de DEX", "Es un polímero de longitud variable; su fórmula es una convención", "Representación de la dextrina en el modelo plantilla"),
        ("H5", "bm00411;bm01166", "[O] C16737 (5-desoxiglucuronato, C6H10O6, -1) tiene paridad impar y 1 H más que su producto DEKEGLU (C6H9O6, -1) en una isomerización. [O] C04349 (C6H8O6) tiene carga 0 frente a KDG (-1); desprotonarlo cerraría bm01166 sin abrir reacciones balanceadas", "[H] C16737 y C04349 están en forma ácida, frente a los aniones del resto de la ruta", "Una isomerización debe conservar la fórmula", "C16737 combina además una fórmula neutra con carga -1", "Formas de 5-desoxi-D-glucuronato y de C04349 en ChEBI"),
        ("H6", "bm00286;bm00285", "[A] C05379 (oxalosuccinato, C6H6O7, -2) tiene 3 H más y una carga menos negativa que isocitrato (C6H5O7, -3) menos 2 H. [A] La pareja suma H+1, carga +1; no hay equivalente agregado en el modelo", "[H] El oxalosuccinato está en una forma distinta de la del isocitrato y el 2-oxoglutarato", "C05379 solo aparece en estas dos reacciones", "Las supuestas gemelas de bm00286 (bm00435, bm00439) son isómeros sin relación y no se usan", "Forma de oxalosuccinato en ChEBI; representación de la isocitrato deshidrogenasa en dos pasos"),
        ("H7", "bm01169", "[O] La gemela bm00370 (L-malato, MAL, -2, sin H+) está balanceada. [A] bm01169 difiere en C00497 (D-malato en forma ácida, C4H6O5, 0) y en un H+ producto; ambas diferencias suman el vector observado (H-1, carga -1)", "[H] El D-malato está en forma ácida, y la ecuación añade un H+", "Descomposición exacta frente a la gemela", "La gemela es del enantiómero L; la comparación es de forma, no de identidad", "Forma de D-malato en ChEBI; reacción curada de la D-malato deshidrogenasa (EC 1.1.1.83)"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm00258", "Anomerización: aísla la diferencia entre C01172 y G6P (H1)", "Q01"),
        (1, "bm00286", "Representa el paso con oxalosuccinato (H6)", "Q06"),
        (2, "bm00268", "Variante de H1 con un disacárido fosfato (H2)", "Q02"),
        (2, "bm01141", "Fosfohistidina proteica (H3)", "Q03"),
        (2, "bm01148", "Polímero con estequiometría de otra longitud (H4)", "Q04"),
        (2, "bm00411", "Isomerización que no conserva la fórmula (H5)", "Q05"),
        (2, "bm01169", "Descomposición exacta frente a una gemela (H7)", "Q07"),
    ],
    questions=[
        ("Q01", "bm00258;bm00260;bm00296;bm01243", "¿Qué fórmula y carga tiene la β-D-glucosa 6-fosfato en las fuentes curadas, y es la misma que la de G6P?", "C01172 tiene 2 H más que G6P y la fórmula de manitol 1-fosfato", "Fórmula química; identidad", "ChEBI; KEGG C01172; BiGG (g6p-B)", 1, "Resolvería las 4 reacciones de SG1", "No resolverá la carga de F6P"),
        ("Q02", "bm00268", "¿Qué fórmula y carga tiene la celobiosa 6-fosfato?", "2 H de más frente a TRE6P", "Fórmula química", "ChEBI; KEGG C04534", 2, "Permitiría evaluar H2", "No dirá por qué el modelo usa esa forma"),
        ("Q03", "bm01141", "¿Cómo representan las fuentes la transferencia del fosforilo desde la fosfohistidina del PTS?", "ΔH = Δcarga = -2 con especies proteicas neutras", "Estado de protonación; reacción curada", "Rhea (EC 2.7.1.211); KEGG", 2, "Permitiría evaluar H3", "Las especies con R siguen sin poder evaluarse por paridad"),
        ("Q04", "bm01148", "¿Qué longitud de cadena representa DEX[c] en el modelo plantilla?", "Fórmula de 4 unidades y estequiometría de 2", "Procedencia de la representación", "Modelo plantilla; BiGG", 2, "Explicaría la diferencia de estequiometría", "La longitud de un polímero es convencional"),
        ("Q05", "bm00411;bm01166", "¿Qué formas registran las fuentes para el 5-desoxiglucuronato y para C04349?", "Formas ácidas frente a aniones; isomerización que no conserva la fórmula", "Estado de protonación; fórmula química", "ChEBI; KEGG (C16737, C04349)", 2, "Permitiría evaluar H5", "No resolverá otras reacciones de la ruta del inositol"),
        ("Q06", "bm00286;bm00285", "¿Qué forma tiene el oxalosuccinato, y cómo representan las fuentes la isocitrato deshidrogenasa en dos pasos?", "C05379 con 3 H y una carga de diferencia frente al isocitrato", "Fórmula y carga; arquitectura de la ruta", "ChEBI; Rhea (EC 1.1.1.42); BiGG (ICDHyr)", 1, "Explicaría el residuo de la pareja", "No dirá si el modelo necesita los dos pasos"),
        ("Q07", "bm01169", "¿Qué forma tiene el D-malato y qué escribe la reacción curada de EC 1.1.1.83?", "Descomposición exacta frente a la gemela del L-malato", "Estado de protonación; reacción curada", "ChEBI; Rhea", 2, "Confirmaría H7", "No resolverá la identidad del enantiómero en el modelo"),
    ],
)

DATA["G8"] = dict(
    subgroups=[
        ("SG1", "Diaminopimelato", "bm01158;bm00014;bm00015;bm01221", "HTPA sintasa; HTPA reductasa (NADH y NADPH); succinildiaminopimelato transaminasa"),
        ("SG2", "Derivados de lisina y diaminobutirato", "bm01177;bm01237", "Lisina N6-monooxigenasa; diaminobutirato descarboxilasa"),
        ("SG3", "Glutamina transaminasa y ω-amidasa", "bm01152;bm01151;bm01150", "Glutamina + piruvato → 2-oxoglutaramato; ω-amidasa sobre 2-oxoglutaramato y 2-oxosuccinamato"),
        ("SG4", "5-oxoprolinasa", "bm01680", "5-oxoprolina + ATP + 2 H2O ⇌ glutamato + ADP + Pi"),
    ],
    antecedents=[
        ("ATP → AMP + PPI", "ATP y ADP con paridad impar; LYS[c] en metabolites.tsv y metabolite_forms.tsv del bloque ATP", "ATP y ADP en bm01680; LYS en bm01177", "Mismas especies", "En bm01177 y bm01680 el residuo se reproduce con la especie KEGG de cada reacción; la hipótesis del bloque ATP sobre sus cargas no se transfiere"),
        ("G2", "PYR[c] coincide con la forma aniónica de ChEBI", "PYR[c] en bm01158 y bm01152", "Misma especie", "Las transaminasas del modelo con PYR y ALA (bm00090, bm00210, bm00211) están balanceadas: PYR y ALA no explican el residuo"),
    ],
    hypotheses=[
        ("H1", "bm01158;bm00014;bm00015", "[A] Restar 2 H a C20258 (HTPA, C7H9NO5, -2) cierra bm00014 y bm00015 sin abrir reacciones balanceadas. [O] El modelo tiene una ruta paralela balanceada por DHDP: bm00113 (con H+ producto) y bm00114. [A] La ruta por HTPA (bm01158 + bm00014) da la misma transformación neta que bm00113 + bm00114, más un H+ consumido (H-1, carga -1)", "[H] C20258 tiene 2 H más que la convención del resto de especies, y bm01158 no incluye el H+ que sí tiene bm00113", "C20258 solo aparece en estas 3 reacciones; C20258 tiene la misma fórmula y carga que NAGLU", "Que la ruta paralela esté balanceada no indica cuál de las dos representa la química actual", "Forma de HTPA en ChEBI; reacciones curadas de DapA y DapB (Rhea EC 4.3.3.7 y 1.17.1.8)"),
        ("H2", "bm01221;bm01177;bm01237;bm01152;bm01151;bm01150", "[O] Las seis tienen ΔH = Δcarga. [O] La especie con identificador KEGG de cada una (C04462, C01028, C00986, C00940, C02362) tiene carga 0, mientras los aminoácidos, el 2-oxoglutarato, el oxalacetato y NH3[c] (H4N, +1) son iónicos. [A] Cambiar solo esa especie en el número de protones del residuo cierra cada reacción sin abrir ninguna balanceada. [A] bm01152 + bm01151 suma 0: C00940 se cancela", "[H] Las especies KEGG están en forma neutra y se combinan con las formas iónicas del modelo", "C04462 tiene tres carboxilos según su nombre, y su residuo es de 3 protones. Las transaminasas del modelo con PYR y ALA están balanceadas", "La coincidencia del número de protones con los grupos ionizables se deduce del nombre, no de una estructura consultada", "Carga de C04462, C01028, C00986, C00940 y C02362 en ChEBI"),
        ("H3", "bm01680", "[O] H-2, carga -2. [O] C01879 (5-oxoprolina, C5H7NO3) tiene carga 0. [A] Desprotonar 2 veces C01879 cerraría la reacción pero abriría 1 reacción balanceada", "[H] El residuo tiene dos componentes: la 5-oxoprolina en forma neutra y el H+ de la hidrólisis del ATP, ausente", "C01879 aparece en otra reacción interna, balanceada", "La descomposición en dos componentes es una inferencia; los datos internos no la distinguen de otras combinaciones", "Reacción curada de la 5-oxoprolinasa (Rhea EC 3.5.2.9); forma de 5-oxoprolina"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm00014", "Aísla la representación de C20258 (H1)", "Q01"),
        (1, "bm01151", "Su pareja con bm01152 suma 0 y aísla C00940 (H2)", "Q02"),
        (1, "bm01221", "Caso de 3 protones en H2", "Q02"),
        (2, "bm01680", "Dos componentes (H3)", "Q03"),
        (2, "bm01177", "Variante de H2 con un producto de lisina", "Q02"),
    ],
    questions=[
        ("Q01", "bm01158;bm00014;bm00015", "¿Qué forma tiene HTPA, y cómo escriben DapA y DapB las fuentes curadas (HTPA o DHDP)?", "C20258 con 2 H de más; ruta paralela balanceada por DHDP", "Fórmula y carga; reacción curada; arquitectura de la ruta", "ChEBI; Rhea (EC 4.3.3.7, 1.17.1.8); KEGG", 1, "Explicaría las 3 reacciones y diría qué ruta corresponde a la química descrita", "No dirá cuál de las dos rutas debe conservar el modelo"),
        ("Q02", "bm01221;bm01177;bm01237;bm01152;bm01151;bm01150", "¿Con qué carga registra ChEBI C04462, C01028, C00986, C00940 y C02362 a pH fisiológico?", "Especies KEGG con carga 0 cuya protonación cerraría cada reacción", "Carga formal; estado de protonación", "ChEBI", 1, "Una sola consulta por especie podría resolver las seis reacciones", "No explicará por qué el modelo combina las dos convenciones"),
        ("Q03", "bm01680", "¿Cómo escribe Rhea la reacción de la 5-oxoprolinasa, con qué forma de la 5-oxoprolina y con qué H+?", "Dos componentes posibles del residuo", "Reacción curada", "Rhea (EC 3.5.2.9); ChEBI", 2, "Distinguiría los dos componentes", "No resolverá las cargas de ATP y ADP"),
    ],
)

DATA["G9"] = dict(
    subgroups=[
        ("SG1", "Síntesis de purinas: PurK y PurE", "bm00804;bm00803", "AIR + HCO3 + ATP → N5-CAIR; N5-CAIR ⇌ CAIR"),
        ("SG2", "Degradación de ureidos", "bm00868", "Ureidoglicina + glioxilato → glicina + oxalureato"),
        ("SG3", "3'-nucleotidasas", "bm00857;bm00858", "3'-UMP y 3'-CMP → nucleósido + fosfato"),
    ],
    antecedents=[
        ("Evaluación MEMOTE (Índice de preguntas)", "Pregunta abierta sobre por qué CAIR[c] no se reconstruyó como creación neta", "CAIR[c] es producto de bm00803", "Misma especie", "La pregunta de MEMOTE trata de la reconstrucción de metabolitos, no del balance de estas reacciones; no se investiga aquí"),
        ("UDP y CDP", "URI[c] y CYTD[c] figuran en tablas de control de esos bloques", "URI y CYTD son productos de bm00857 y bm00858", "Mismas especies", "Allí eran controles; no aportan explicación"),
    ],
    hypotheses=[
        ("H1", "bm00804;bm00803", "[O] C15667 (N5-CAIR, C9H14N3O9P) tiene carga 0, entre AIR (-1) y CAIR (-3). [A] Desprotonarlo 2 veces cerraría bm00804, y 3 veces cerraría bm00803, sin abrir reacciones balanceadas. [A] La pareja suma H-1, carga -1", "[H] N5-CAIR está en forma neutra, entre especies aniónicas; la pareja deja además un protón sin compensar", "C15667 solo aparece en estas dos reacciones", "El número de protones difiere entre los dos pasos (2 y 3), lo que implica que AIR, HCO3 o el H+ de bm00804 también intervienen", "Forma de N5-CAIR en ChEBI; reacciones curadas de PurK y PurE (EC 6.3.4.18, 5.4.99.18)"),
        ("H2", "bm00868", "[O] C00802 (oxalureato) tiene carga 0 frente a glioxilato (-1); desprotonarlo cerraría la reacción sin abrir reacciones balanceadas", "[H] El oxalureato está en forma ácida", "C00802 solo aparece en esta reacción", "Sin gemela ni comparador", "Forma de oxalureato en ChEBI"),
        ("H3", "bm00857;bm00858", "[O] C01368 (3'-UMP) y C05822 (3'-CMP) tienen carga 0 y 2 H más que UMP y CMP. [O] Las gemelas bm00918 y bm00915 (5'-nucleotidasas) están balanceadas en masa con carga -1. [A] La diferencia de nucleótido, el H[c] producto de bm00857 y la carga de las gemelas suman exactamente los vectores observados", "[H] Los 3'-nucleótidos están en forma neutra, mientras UMP y CMP son aniones", "Descomposición exacta frente a las gemelas", "Protonarlos abriría las reacciones que los producen desde los nucleótidos cíclicos (bm00821, bm00822), balanceadas; la convención es coherente en esas reacciones", "Formas de 3'-UMP y 3'-CMP en ChEBI"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm00803", "Isomerización que aísla N5-CAIR frente a CAIR (H1)", "Q01"),
        (1, "bm00857", "Descomposición exacta frente a su gemela (H3)", "Q03"),
        (2, "bm00868", "Caso aislado (H2)", "Q02"),
    ],
    questions=[
        ("Q01", "bm00804;bm00803", "¿Qué forma tiene N5-CAIR y cómo escriben PurK y PurE las fuentes curadas, incluido el H+?", "Especie neutra entre aniones; la pareja deja un protón", "Carga formal; reacción curada", "ChEBI; Rhea (EC 6.3.4.18, 5.4.99.18)", 1, "Explicaría las dos reacciones y el protón restante", "No responderá a la pregunta de MEMOTE sobre la creación neta de CAIR"),
        ("Q02", "bm00868", "¿Qué carga tiene el oxalureato en ChEBI?", "Especie con carga 0 frente a glioxilato aniónico", "Carga formal", "ChEBI; KEGG C00802", 2, "Permitiría evaluar H2", "No dirá cómo se introdujo la forma"),
        ("Q03", "bm00857;bm00858", "¿Qué formas tienen 3'-UMP y 3'-CMP en ChEBI?", "2 H más y carga 0 frente a UMP y CMP", "Carga formal; estado de protonación", "ChEBI; KEGG (C01368, C05822)", 1, "Una consulta por especie resolvería las dos reacciones", "No resolverá la carga -1 de las gemelas"),
    ],
)

DATA["G10"] = dict(
    subgroups=[
        ("SG1", "Fitoeno sintasa en dos pasos", "bm01201;bm01202", "2 GGPP → prefitoeno difosfato + PPI; prefitoeno difosfato → fitoeno + PPI"),
        ("SG2", "Elongación a pentaprenil difosfato", "bm01629", "IPP + GGPP → pentaprenil difosfato + PPI"),
    ],
    antecedents=[
        ("ATP → AMP + PPI y CDP", "PPI[c] (HO7P2, -2) con paridad impar; su origen sigue abierto en esos bloques", "Las 3 reacciones liberan PPI", "Misma especie", "Las elongaciones del modelo con PPI (bm01131, bm01622) dejan carga +1 en masa balanceada: la carga de PPI es una convención extendida, que no se reinterpreta aquí"),
    ],
    hypotheses=[
        ("H1", "bm01201;bm01202", "[O] C03427 (prefitoeno difosfato, C40H68O7P2) tiene carga 0, mientras GERGDP es -3. [A] Restar 3 H a C03427 cerraría la masa de las dos reacciones sin abrir reacciones balanceadas. [A] La pareja suma masa 0 y carga +2, la misma diferencia que dejan 2 PPI (-2) frente a los difosfatos de 2 GERGDP (-3)", "[H] El prefitoeno difosfato está en forma neutra; la carga residual de la pareja procede de la representación de PPI", "C03427 solo aparece en estas dos reacciones", "La carga de PPI es una convención extendida del modelo; no se puede atribuir el residuo a una sola especie", "Forma de prefitoeno difosfato en ChEBI; reacción curada de la fitoeno sintasa (EC 2.5.1.32)"),
        ("H2", "bm01629", "[O] C04217 (pentaprenil difosfato) tiene carga 0. [O] Las elongaciones bm01131 (FRDP + IPP → GERGDP) y bm01622 (IPP + C04217 → C01230) están balanceadas en masa con carga +1. [A] Frente a bm01131, la diferencia de bm01629 es el producto neutro (+3 H, +3 de carga), que con la carga +1 de PPI suma el vector observado", "[H] El pentaprenil difosfato está en forma neutra al combinarse con GGPP aniónico", "En bm01622, C04217 se combina con otra especie neutra y la masa cierra", "El nombre de bm01629 (acil-ACP:malonil-CoA aciltransferasa) y su GPR (menH) no corresponden a la ecuación", "Forma de pentaprenil difosfato en ChEBI; reacción curada de la elongación"),
    ],
    no_hypothesis=[],
    representatives=[
        (1, "bm01202", "Aísla C03427 en un solo paso (H1)", "Q01"),
        (1, "bm01629", "Caso con comparadores que separan el producto neutro de la carga de PPI (H2)", "Q01;Q02"),
    ],
    questions=[
        ("Q01", "bm01201;bm01202;bm01629", "¿Qué forma tienen el prefitoeno difosfato y el pentaprenil difosfato en las fuentes curadas?", "Difosfatos con carga 0 junto a GGPP e IPP aniónicos", "Carga formal; estado de protonación", "ChEBI; KEGG (C03427, C04217); Rhea (EC 2.5.1.32)", 1, "Explicaría la masa de las 3 reacciones", "No resolverá la carga de PPI, que pertenece a una pregunta abierta de los bloques ATP y CDP"),
        ("Q02", "bm01629", "¿Qué reacción y qué gen corresponden a bm01629, dado que su nombre y su GPR describen otras actividades?", "Nombre de acil-ACP transferasa y GPR menH en una elongación de prenilo", "Reacción curada; presencia de genes; procedencia", "KEGG; UniProt; modelo plantilla", 2, "Diría si el identificador de reacción está mal anotado", "No afecta al balance"),
    ],
)

DATA["G11"] = dict(
    subgroups=[
        ("SG1", "Fosfonatos", "bm01248;bm01140;bm01147", "PEP mutasa; 2-aminoetilfosfonato transaminasa; fosfonoacetaldehído hidrolasa"),
        ("SG2", "Monooxigenasas con flavoproteína genérica", "bm01178;bm01179;bm01180", "Monooxigenasa inespecífica con C03024 → C03161"),
        ("SG3", "Selenio", "bm01144;bm01145", "Selenofosfato sintetasa; selenocisteinil-tRNA"),
        ("SG4", "Ecuaciones incoherentes o de composición", "bm00458;bm00656;bm01205;bm01406", "Nitrogenasa; dimetilbencimidazol sintasa; formiltransferasa de Met-tRNA; composición de lípidos"),
        ("SG5", "Especies KEGG neutras en reacciones aisladas", "bm00639;bm01156;bm01662;bm01200;bm01163;bm01226", "Tiamina fosfato sintasa; descarboxilasa; quinato deshidrogenasa; coproporfirinógeno oxidasa; aldolasa; tiosulfato sulfurtransferasa"),
        ("SG6", "Formiato", "bm01154;bm01174", "Arilformamidasa; acirreductona dioxigenasa"),
    ],
    antecedents=[
        ("Patrones de desbalance (§5 y §6)", "Hipótesis registradas: C03161 con fórmula PR y C03024 con H2R; agua insuficiente en bm00458; representaciones distintas del tRNA en bm01205; reacción de composición en bm01406; posible desfase de filas en bm01406–bm01408; bm00656 por determinar", "Las mismas reacciones de SG2 y SG4", "Mismas observaciones de partida", "Son hipótesis sin contrastar. En bm00458, añadir las 3 moléculas de agua que faltarían para hidrolizar 4 ATP deja H-6: esa hipótesis no basta por sí sola"),
        ("Clasificación de las 234 (no evaluables)", "bm01405 y bm01407 contienen especies sin fórmula (composición de lípidos y ácido lipoteicoico)", "bm01406 es otra reacción de composición, con coeficientes no enteros", "Mismo tipo de seudorreacción", "bm01406 sí es evaluable; la relación con las no evaluables es de tipo, no de causa"),
        ("G6", "bm01175: formiato aniónico junto a especies neutras", "bm01154 y bm01174 producen formiato", "Mismo producto y mismo vector (H-1, carga -1)", "Son reacciones distintas; la observación no se transfiere"),
        ("G4", "H2SO3 participa en reacciones de azufre", "bm01226 produce H2SO3", "Misma especie", "Aquí H2SO3 es un producto esperado de la reacción; no se relaciona con la hipótesis de las cardiolipina sintasas"),
    ],
    hypotheses=[
        ("H1", "bm01248;bm01140;bm01147;bm01144;bm00639;bm01156;bm01662;bm01200;bm01163", "[O] En cada reacción, la especie con identificador KEGG (C02798, C03557, C03167, C05172, C20247, C01278, C00296, C05770, C03589) tiene carga 0 junto a especies iónicas del modelo. [A] Cambiar solo esa especie en el número de protones del residuo cierra cada reacción de ΔH = Δcarga, sin abrir ninguna balanceada salvo en C03167, C00296 y C05770 (1 cada una). [A] bm01248 combina un fosfonopiruvato neutro (+3 H, +3 de carga) con PEP (C3H2O6P, -2, paridad impar). [A] Frente a bm00638 (balanceada en masa, carga +1), bm00639 difiere en C20247 menos CO2 frente a THZP y en el H[c] reactivo, y la suma reproduce el vector", "[H] Las especies KEGG están en forma neutra, combinadas con las formas iónicas del modelo", "El patrón se repite en 9 reacciones sin relación bioquímica entre sí", "Que la protonación cierre una reacción no demuestra que esa sea la forma correcta. Las especies con Se no son evaluables por paridad", "Carga de las 9 especies KEGG en ChEBI"),
        ("H2", "bm01154;bm01174", "[O] Ambas producen formiato (CHO2, -1) junto a especies con carga 0; vector H-1, carga -1. [A] Sumar 1 H al formiato las cerraría, pero abriría 10 reacciones balanceadas", "[H] Falta un H+ producto que compense el formiato aniónico", "En bm01174, protonar C08276 no es razonable porque ya está en forma ácida", "No se puede distinguir internamente entre un H+ ausente y otra forma de las especies neutras. En bm01154, desprotonar C05648 (forma neutra) también la cerraría sin abrir reacciones balanceadas, así que compite con el patrón de H1", "Reacciones curadas de la arilformamidasa (EC 3.5.1.9) y de la acirreductona dioxigenasa (EC 1.13.11.53)"),
        ("H3", "bm01178;bm01179;bm01180", "[O] C03161 (flavoproteína oxidada) tiene la fórmula PR y C03024 (reducida), H2R: difieren en un P además de en 2 H. [O] Las tres tienen P+1 con carga 0; bm01180 añade C+1 H+2 por las especies genéricas de ácido graso", "[H] La fórmula de C03161 contiene un P que no corresponde a la diferencia entre las formas oxidada y reducida", "Misma observación registrada en Patrones; el P+1 aparece en las tres", "Las especies con R no son evaluables; no se contrastó la fórmula de KEGG", "Fórmula de C03161 y C03024 en KEGG; representación de la monooxigenasa en Rhea"),
        ("H4", "bm01205", "[O] LMETTRNA tiene la fórmula C5H11NO2SX (+1) y C03294 la de KEGG con R (C21H30N6O12PSRC5H8O6PR, 0)", "[H] El tRNA está representado con dos convenciones (X frente a R con fragmentos explícitos)", "Misma hipótesis registrada en Patrones", "Las especies genéricas no son evaluables por paridad", "Representación de aminoacil-tRNA en el modelo plantilla"),
        ("H5", "bm01226", "[O] C00177 (ion cianuro) tiene fórmula CN con carga 0 y paridad impar; el tiocianato (C01755) está como CHNS con carga 0; H2SO3 es HO3S (-1)", "[H] El cianuro y el tiocianato están en formas incoherentes con su nombre o con el resto de la ecuación", "C00177 y C01755 solo aparecen en esta reacción", "La paridad impar indica una incoherencia, no qué parte de la representación está mal", "Formas de cianuro y tiocianato en ChEBI; reacción curada de la rodanasa (EC 2.8.1.1)"),
        ("H6", "bm01406", "[O] Seudorreacción de composición: cpd16488 (contenido lipídico genérico, C20H28O) → 26 lípidos con coeficientes del orden de 1e-5. [A] El residuo es casi la fórmula de cpd16488 con signo negativo", "[H] Los coeficientes de composición no están escalados para conservar los elementos, y la reacción no se diseñó para estar balanceada", "Las reacciones de composición bm01405 y bm01407 tampoco son evaluables; el nombre de bm01406 corresponde a otra enzima", "Es una convención de modelado, no una reacción química", "Procedencia de las reacciones de composición en el modelo plantilla"),
    ],
    no_hypothesis=[
        ("bm00458", "Solo O+3, con H balanceado. La hipótesis de Patrones (agua insuficiente) no basta: añadir 3 H2O deja H-6. No hay otra explicación interna"),
        ("bm00656", "Productos sin coherencia con la reacción (2 E4P y 2 N2) y coeficiente 1,5 de O2; Patrones la dejó por determinar y los datos internos no permiten más"),
        ("bm01145", "H+1, carga 0, con especies de Se no evaluables por paridad; la desprotonación de C05172 que explicaría bm01144 no cierra esta reacción"),
    ],
    representatives=[
        (1, "bm01140", "Representa H1 en la ruta de fosfonatos, conectada con bm01147", "Q01"),
        (1, "bm01200", "Caso de 4 protones en H1", "Q01"),
        (1, "bm01178", "Representa H3, que afecta a 3 reacciones", "Q02"),
        (2, "bm01154", "Representa H2", "Q03"),
        (2, "bm01226", "Especie con paridad impar y nombre incoherente (H5)", "Q04"),
        (2, "bm01205", "Representación del tRNA (H4)", "Q05"),
        (2, "bm01406", "Reacción de composición (H6)", "Q06"),
        (2, "bm00458", "Sin hipótesis interna suficiente", "Q07"),
        (2, "bm00656", "Sin hipótesis interna", "Q08"),
    ],
    questions=[
        ("Q01", "bm01248;bm01140;bm01147;bm01144;bm00639;bm01156;bm01662;bm01200;bm01163", "¿Con qué carga registra ChEBI C02798, C03557, C03167, C05172, C20247, C01278, C00296, C05770 y C03589?", "Especies KEGG con carga 0 cuya protonación cerraría cada reacción", "Carga formal; estado de protonación", "ChEBI", 1, "Una consulta por especie podría resolver 9 reacciones", "No explicará por qué el modelo combina las dos convenciones"),
        ("Q02", "bm01178;bm01179;bm01180", "¿Qué fórmulas tienen en KEGG la flavoproteína oxidada y la reducida (C03161, C03024)?", "Diferencia de un P entre las dos formas", "Fórmula química", "KEGG; Rhea (EC 1.14.14.1)", 1, "Diría si el P+1 procede de la fórmula de C03161", "No resolverá las especies genéricas de ácido graso de bm01180"),
        ("Q03", "bm01154;bm01174", "¿Incluyen un H+ producto las reacciones curadas de la arilformamidasa y de la acirreductona dioxigenasa?", "Formiato aniónico junto a especies neutras", "Reacción curada", "Rhea (EC 3.5.1.9, 1.13.11.53)", 2, "Permitiría evaluar H2", "No resolverá la forma de las especies neutras"),
        ("Q04", "bm01226", "¿Qué formas tienen el cianuro y el tiocianato en ChEBI, y cómo escribe Rhea la rodanasa?", "Cianuro con carga 0 y paridad impar", "Fórmula y carga; reacción curada", "ChEBI; Rhea (EC 2.8.1.1)", 2, "Permitiría evaluar H5", "No dirá cómo se introdujo la forma"),
        ("Q05", "bm01205", "¿Cómo representa el modelo plantilla los aminoacil-tRNA?", "Dos convenciones (X y R)", "Procedencia de la representación", "Modelo plantilla; BiGG", 2, "Confirmaría H4", "Las especies genéricas seguirán sin poder evaluarse"),
        ("Q06", "bm01406", "¿Cómo se construyeron las reacciones de composición de lípidos (bm01405, bm01406) y por qué bm01406 lleva el nombre de otra enzima?", "Coeficientes de composición y nombre incoherente", "Procedencia de la representación", "Modelo plantilla; publicación de iJA1121", 2, "Diría si el desbalance es intencional", "No afecta a reacciones enzimáticas"),
        ("Q07", "bm00458", "¿Qué estequiometría tiene la nitrogenasa dependiente de flavodoxina en las fuentes curadas?", "O+3 que no se explica solo con agua", "Reacción curada", "Rhea; KEGG; BiGG", 2, "Permitiría formular una explicación", "No resolverá la forma de ATP y ADP"),
        ("Q08", "bm00656", "¿Cómo escriben las fuentes la dimetilbencimidazol sintasa (BluB)?", "Productos incoherentes (E4P y N2)", "Reacción curada", "Rhea (EC 1.13.11.79); KEGG", 2, "Permitiría saber qué especies faltan o sobran", "No dirá cómo se construyó la ecuación"),
    ],
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True)
    ap.add_argument("--outdir")
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(ASSIGN, encoding="utf-8"), delimiter="\t") if r["group"] == a.group]
    if not rows or a.group not in DATA:
        sys.exit(f"Sin datos para {a.group}")
    ids = {r["reaction_id"] for r in rows}
    out = a.outdir or os.path.join(BASE, rows[0]["folder"], "selection")
    if os.path.isdir(out) and os.listdir(out):
        sys.exit(f"{out} ya contiene archivos; no se sobrescribe.")
    os.makedirs(out, exist_ok=True)
    d = DATA[a.group]

    def chk(field, refs):
        bad = [x for x in refs if x not in ids]
        if bad:
            sys.exit(f"{a.group} {field}: reacciones ajenas al grupo {bad}")

    sg = [x for s in d["subgroups"] for x in s[2].split(";")]
    if sorted(sg) != sorted(ids):
        sys.exit(f"{a.group}: los subgrupos no son una partición del grupo")
    for h in d["hypotheses"]:
        chk("hipótesis", h[1].split(";"))
    for q in d["questions"]:
        chk("preguntas", q[1].split(";"))
    chk("representativas", [r[1] for r in d["representatives"]])
    chk("sin hipótesis", [r[0] for r in d["no_hypothesis"]])
    qids = {q[0] for q in d["questions"]}
    for r in d["representatives"]:
        if not set(r[3].split(";")) <= qids or r[0] not in (1, 2):
            sys.exit(f"{a.group}: representativa {r[1]} con preguntas o prioridad inválidas")

    def write(name, cols, data):
        if not data:
            return
        with open(os.path.join(out, name), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            for x in data:
                w.writerow(list(x))

    write("subgroups.tsv", ["subgroup", "name", "reactions", "transformation"], d["subgroups"])
    write("antecedent_comparison.tsv", ["antecedent", "result_consulted", "comparable_observation", "similarity", "difference_preventing_transfer"], d["antecedents"])
    write("hypotheses.tsv", ["hypothesis_id", "reactions", "observation", "proposed_explanation", "supporting_data", "limiting_data", "external_evidence_to_test"], d["hypotheses"])
    write("cases_without_hypothesis.tsv", ["reaction_id", "reason"], d["no_hypothesis"])
    write("representative_reactions.tsv", ["priority", "reaction_id", "reason", "questions"], d["representatives"])
    write("open_questions.tsv", ["question_id", "reactions", "question", "internal_motivation", "evidence_type", "potential_sources", "priority", "would_allow", "would_not_allow"], d["questions"])
    print(f"{a.group}: subgrupos {len(d['subgroups'])}, hipótesis {len(d['hypotheses'])}, sin hipótesis {len(d['no_hypothesis'])}, representativas {len(d['representatives'])}, preguntas {len(d['questions'])}")


if __name__ == "__main__":
    main()
