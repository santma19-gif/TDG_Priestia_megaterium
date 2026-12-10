"""Clasificación funcional descriptiva de las 1095 proteínas candidatas NBRC 15308 / DSM 319.

Asigna a cada proteína una categoría funcional principal (y categorías secundarias) mediante
reglas explícitas sobre las anotaciones ya existentes. Las reglas están en RULES y se
exportan a tables/classification_rules.tsv. No ejecuta eggNOG-mapper, MMseqs2, tBLASTn ni el
pipeline de presencia-ausencia; no cambia ninguna clase. Es un análisis descriptivo: sin
pruebas de enriquecimiento ni integración con iJA1121.

Entradas (solo lectura):
  results/genome_comparison/functional_presence_absence/tables/integrated_proteins.tsv
  results/genome_comparison/eggnog/{NBRC_15308,DSM_319}.emapper.annotations  (vecinos)
  results/genome_comparison/eggnog/kegg_br08901.json                       (niveles KEGG)
  data/genomes/gbff_synteny/{NBRC_15308,DSM_319}.gbff                       (orden de CDS)

Salidas: results/genome_comparison/functional_differences/{tables,reports}/

Uso:
  python -I results/genome_comparison/functional_differences/scripts/classify_functions.py
"""

import argparse
import hashlib
import io
import json
import platform
import re
from collections import Counter, OrderedDict
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Categorías
# ---------------------------------------------------------------------------
CATEGORIES = OrderedDict([
    ("CARB", "Metabolismo de carbohidratos"),
    ("AA", "Metabolismo de aminoácidos"),
    ("NUC", "Metabolismo de nucleótidos"),
    ("LIP", "Metabolismo de lípidos"),
    ("COF", "Metabolismo de cofactores y vitaminas"),
    ("OMET", "Metabolismo energético, redox y de otros compuestos (C, N, P, S)"),
    ("PARED", "Pared celular y envoltura"),
    ("TRANS", "Transporte de nutrientes, metabolitos e iones"),
    ("REG", "Regulación y señalización"),
    ("ESTRES", "Estrés y respuesta ambiental"),
    ("ESPOR", "Esporulación y germinación"),
    ("MOTIL", "Motilidad, quimiotaxis y estructuras celulares"),
    ("COMP", "Competencia y comunicación celular"),
    ("DEFENSA", "Defensa, antagonismo y resistencia"),
    ("INFO", "Replicación, reparación, expresión génica y división"),
    ("MOVIL", "Elementos móviles, fagos y transferencia genética"),
    ("OTRAS", "Otras funciones (actividad general sin sustrato o proceso definido)"),
    ("DESC", "Función desconocida o insuficientemente caracterizada"),
])
NEW_CATEGORIES = {"OMET", "DEFENSA", "INFO"}   # ajustes a la estructura inicial

CLASS_ORDER = ["0", "1a", "1b", "1c", "1_indeterminado", "2", "3", "4"]
CLASS_GROUP = {"1a": "1", "1b": "1", "1c": "1", "1_indeterminado": "1",
               "2": "2", "3": "3", "4": "4", "0": "0"}
EVIDENCE_TYPE = {
    "1a": "correspondencia en el locus: gen anotado",
    "1b": "correspondencia en el locus: región no anotada en la otra cepa",
    "1c": "correspondencia en el locus: posible fragmento/pseudogén en la otra cepa",
    "1_indeterminado": "correspondencia en el locus: subtipo indeterminado",
    "2": "sin señal en el locus esperado",
    "3": "homólogo solo en otro locus",
    "4": "no concluyente",
    "0": "no evaluable (plásmido NBRC)",
}

# ---------------------------------------------------------------------------
# Reglas: (id, categoría, subcategoría, nivel, campos, patrón)
#   nivel: "esp" = función específica; "gen" = descripción genérica (confianza baja)
#   campos: d = Description eggNOG, n = Preferred_name eggNOG, p = product NCBI, f = PFAMs
# El orden define la prioridad para la categoría principal.
# ---------------------------------------------------------------------------
RULES = [
    # --- Elementos móviles, fagos y transferencia
    ("MOV01", "MOVIL", "Transposasa / secuencia de inserción", "esp", "dpf",
     r"transposase|insertion element|\bIS\d{2,4}\b|IstB|\bDDE domain|Integrase catalytic region|\btnp[AB]\b"),
    ("MOV02", "MOVIL", "Integrasa / resolvasa / recombinasa específica de sitio", "esp", "dpfn",
     r"\bintegrase\b|resolvase|\brecombinase\b|\btnpR\d?\b|\bbinR\b"),
    ("MOV03", "MOVIL", "Proteínas de fago", "esp", "dpf",
     r"phage|prophage|HK97|terminase|portal protein|capsid|tail tape|tail tube|tail protein|holin|baseplate|head-tail"),
    ("MOV04", "MOVIL", "Conjugación / movilización de plásmidos", "esp", "dpfn",
     r"VirD4|Type IV secretory|TrwB|TraM recognition|\bTra[DGM]\b|conjugal|conjugative|relaxase|mobili[sz]ation|MobA/MobL|\bMobC\b|\btraA\b"),
    ("MOV07", "MOVIL", "Proteínas de profago SPβ (genérico)", "gen", "dpf", r"YopX"),
    ("MOV05", "MOVIL", "Retroelemento / transcriptasa inversa", "esp", "dpf",
     r"reverse transcriptase|group II intron"),
    ("MOV06", "MOVIL", "Replicación y mantenimiento de plásmidos", "esp", "dpf",
     r"Replication-relaxation|Replic_Relax|plasmid stabili[sz]ation|plasmid replication|^Replication protein$|\bRepA\b"),
    # --- Esporulación y germinación
    ("ESP01", "ESPOR", "Esporulación (regulación y desarrollo)", "esp", "dpfn",
     r"sporulation|Spo0|\bspo[IV]+[A-Z]*\b|\bSpoV|Stage [0IV]+ sporulation"),
    ("ESP02", "ESPOR", "Cubierta de espora", "esp", "dpfn", r"spore coat|\bcot[A-Z]\b"),
    ("ESP03", "ESPOR", "Germinación", "esp", "dpfn", r"germination|\bger[A-Z]{1,2}\d?\b"),
    # --- Regulación (receptores REC antes de quimiotaxis)
    ("REG01", "REG", "Sistema de dos componentes", "esp", "dpf",
     r"cheY-homologous receiver|response regulator|histidine kinase|two-component (system|sensor|response|regulator)|Histidine kinase|HATPase"),
    # --- Competencia y comunicación
    ("COM01", "COMP", "Competencia", "esp", "dpfn",
     r"competence|\bcom[EGK][A-Z]?\b|\bdprA\b|DNA processing protein"),
    ("COM02", "COMP", "Pilina / peptidasa de prepilina (competencia o secreción)", "gen", "dpf",
     r"prepilin|Tfp pilus"),
    ("COM03", "COMP", "Comunicación (quorum sensing)", "esp", "dpf",
     r"quorum|\bPhr[A-Z]?\b|Rap phosphatase|autoinducer"),
    # --- Motilidad y estructuras
    ("MOT01", "MOTIL", "Flagelo", "esp", "dpfn",
     r"flagell|\bfla[A-Z]\b|\bfli[A-Z]\b|\bflg[A-Z]\b|\bmot[AB]\b"),
    ("MOT02", "MOTIL", "Quimiotaxis", "esp", "dpfn", r"chemotaxis|\bche[ABRWVDCXZ]\b|methyl-accepting"),
    ("MOT04", "MOTIL", "Motilidad (genérico)", "gen", "dpf", r"motility protein"),
    ("MOT03", "MOTIL", "Vesículas de gas", "esp", "dpfn", r"gas vesicle|\bgvp[A-Z]\b"),
    # --- Regulación transcripcional y señalización
    ("REG02", "REG", "Regulador transcripcional", "esp", "dpf",
     r"transcriptional|transcription regulator|tetR family|repressor|activator|anti-repressor|\bSinI\b|"
     r"helix.turn.helix|\bHTH\b|AraC|LysR|TetR|MarR|GntR|PadR|ArsR|MerR|LytTr|Cro/C1|\bXRE\b|"
     r"DeoR|LacI|catabolite gene activator|cAMP-binding|Winged helix|ArpU|Negative regulator"),
    ("REG03", "REG", "Factor sigma / anti-sigma", "esp", "dpf", r"sigma-54|sigma-70|Sigma-70|sigma factor|anti-sigma"),
    ("REG04", "REG", "Segundos mensajeros y dominios sensores", "esp", "dpf",
     r"diguanylate|GGDEF|\bEAL\b|ANTAR|\bcAMP\b|cyclic nucleotide|c-di-GMP"),
    ("REG05", "REG", "Unión a ADN (genérica)", "gen", "dpf", r"sequence-specific DNA binding|DNA-binding protein"),
    # --- Defensa, antagonismo y resistencia
    ("DEF01", "DEFENSA", "Restricción-modificación", "esp", "dpf", r"restriction|CRISPR"),
    ("DEF02", "DEFENSA", "Toxinas, bacteriocinas y sistemas polimórficos", "esp", "dpf",
     r"toxin|bacteriocin|lantibiotic|cytolysin|\bLXG\b|Rhs element|\bvgr\b"),
    ("DEF03", "DEFENSA", "Resistencia a antimicrobianos", "esp", "dpfn",
     r"antibiotic|multidrug|drug resistance|bacitracin|tetracycline|vancomycin|daunorubicin|"
     r"microcin|\bdrr[AB]\b|\bbcrB|\btet\d?\b|\btet[ABKLMOPQ]\b"),
    ("DEF04", "DEFENSA", "Proteínas de inmunidad (SMI1/KNR4, Imm, SUKH)", "gen", "dpf", r"SMI1|KNR4|Immunity protein|\bImm\d+|SUKH"),
    ("DEF06", "DEFENSA", "Hemolisinas", "gen", "dpfn", r"haemolysin|hemolysin|\bxhlA\b"),
    ("DEF05", "DEFENSA", "Inhibidor de lisozima", "gen", "dpf", r"Lysozyme inhibitor"),
    # --- Transporte
    ("TRA01", "TRANS", "Sistema PTS", "esp", "dpf", r"phosphotransferase system|\bPTS\b|PTS_EIIC|PTS_IIB"),
    ("TRA02", "TRANS", "Transportador ABC", "esp", "dpf",
     r"\bABC\b|ATP-binding cassette|ABC_tran|ABC-2|binding-protein-dependent|ABC-type"),
    ("TRA03", "TRANS", "Proteína de unión a soluto", "esp", "dpf",
     r"solute-binding|substrate-binding|Periplasmic binding protein|SBP_bac|NMT1"),
    ("TRA04", "TRANS", "Transportador secundario / permeasa", "esp", "dpf",
     r"transporter|permease|symporter|antiporter|uniporter|Major facilitator|\bMFS\b|"
     r"Kef-type|EamA|LysE|BCCT|AbgT|Sodium:solute|exporter|efflux|uptake|Transport permease"),
    ("TRA05", "TRANS", "Canal", "esp", "dpf", r"channel|porin"),
    ("TRA07", "TRANS", "Bomba de eflujo FUSC (genérico)", "gen", "dpf", r"Fusaric acid|FUSC"),
    ("TRA06", "TRANS", "Transporte o secreción (genérico)", "gen", "dpf",
     r"secretion effector|Transmembrane secretion"),
    ("EST06", "ESTRES", "Estrés osmótico", "esp", "dpf", r"mechanosensitive|osmoprotect|osmotic"),
    # --- Estrés
    ("EST01", "ESTRES", "Estrés oxidativo", "esp", "dpfn",
     r"catalase|\bkat[AEGX]\b|superoxide|peroxidase|peroxiredoxin|alkyl hydroperoxid|Antioxidant|rubrerythrin"),
    ("EST02", "ESTRES", "Choque térmico, frío y chaperonas", "esp", "dpfn",
     r"\bHsp\d*|heat.shock|alpha crystallin|chaperonin|molecular chaperone|cold.shock|Cold shock|\bcsp[A-Z]\b|stress protein|universal stress"),
    ("EST03", "ESTRES", "Daño en el ADN (respuesta SOS)", "esp", "dpf", r"SOS response"),
    ("EST04", "ESTRES", "Resistencia a metales", "esp", "dpfn",
     r"copper resistance|Cu resistance|CopC|chromate|tellurite|arsenate|cadmium resistance|mercuric"),
    ("EST05", "ESTRES", "Estrés (dominio genérico)", "gen", "dpf", r"DJ-1|PfpI|Redoxin|thioredoxin|chaperone-mediated"),
    # --- Metabolismo energético y otros compuestos
    ("OME01", "OMET", "Etanolamina / propanodiol / microcompartimentos BMC", "esp", "dpfn",
     r"ethanolamine|\beut[A-Z]\b|\bBMC\b|microcompartment|carboxysome|propanediol|\bpdu[A-Z]\b"),
    ("OME02", "OMET", "Fosfonatos", "esp", "dpfn", r"phosphonate|\bphn[A-Z]\b|PhnX"),
    ("OME03", "OMET", "Compuestos azufrados (taurina, sulfonatos, tiosulfato)", "esp", "dpf",
     r"taurine|TauD|sulfonate|thiosulfate|\bTQO\b|DoxD|sulfite"),
    ("OME04", "OMET", "Compuestos nitrogenados (nitrilos, amidas)", "esp", "dpfn",
     r"nitrilase|Carbon-nitrogen hydrolase|aliphatic amidase|\bami[EF]\b|nitrate|nitrite"),
    ("OME05", "OMET", "Compuestos aromáticos y xenobióticos", "esp", "dpf",
     r"aromatic (compound|ring|hydrocarbon)|ring-cleav|formaldehyde|benzoate|Fumarylacetoacetate|xenobiotic|beta-keto acid cleavage"),
    ("OME06", "OMET", "Transferencia de electrones y redox (genérico)", "gen", "dpf",
     r"ferredoxin|2Fe-2S|iron-sulfur|BFD-like|flavodoxin|Flavodoxin|cytochrome|quinone reductase|\bqor\b|"
     r"FAD dependent oxidoreductase|HI0933|FMN reductase|oxidoreductase"),
    # --- Cofactores
    ("COF01", "COF", "Cofactores y vitaminas", "esp", "dpfn",
     r"PdxA|\bpdx[A-Z]\b|thiamin\w* (transport|biosynth|synth|kinase|pyrophosphokinase)|\bthi[A-Z]\b|riboflavin|folate|biotin|cobalamin|NAD synthase|"
     r"nicotinate|pantothenate|\bcoa[A-Z]\b|\bheme\b|\bhem[A-Z]\b|molybdopterin|menaquinone|"
     r"ubiquinone|lipoate|\blar[A-E]\b|nickel-pincer"),
    # --- Pared y envoltura
    ("PAR01", "PARED", "Ácidos teicoicos / teicurónicos", "esp", "dpfn",
     r"teichoic|teichuronic|\btag[A-H]\b|\btua[A-H]\b"),
    ("PAR02", "PARED", "Peptidoglicano y autolisinas", "esp", "dpfn",
     r"peptidoglycan|murein|penicillin-binding|\bpbp[A-Z]?\b|N-acetylmuramoyl|lytic transglycosylase|"
     r"transglycosylase|LysM|\bmur[A-Z]\b|cell wall anchor|LPXTG|D-alanyl|sortase|CGP-CTERM|ErfK|YkuD|L,D-transpeptidase|Cell wall formation"),
    ("PAR03", "PARED", "Polisacáridos de superficie y azúcares-nucleótido", "esp", "dpfn",
     r"polysaccharide|capsul|mannosyltransferase|\bica[A-D]\b|lipopolysaccharide|O-antigen|undecaprenyl|GDP-mannose|GDP-fucose|"
     r"GDP-4|\bgmd\b|\bfcl\b|oligosaccharide repeat unit|cell wall biogenes|mannose-1-phosphate guanylyltransferase"),
    ("PAR04", "PARED", "Glicosiltransferasa (sustrato no definido)", "gen", "dpf",
     r"glycosyl ?transferase|Glycosyltransferase|transferring glycosyl|Glycos_transf"),
    # --- Metabolismo de carbohidratos
    ("CAR01", "CARB", "Azúcares y polioles", "esp", "dpfn",
     r"glucose|mannose|galact|fructose|xylose|xylos|arabin|\bribose\b|glucuronate|uronate|inositol|"
     r"\biol[A-Z]\b|sucrose|maltose|trehalose|lactose|cellobio|chitin|starch|glycogen|amylase|"
     r"glucosidase|galactosidase|glucanase|glycosyl hydrolase|\bsugar|carbohydrate|glycoside hydrolase|pentose|hexose|"
     r"gluconate|galactonate|\bdgo[A-Z]\b|\bman[A-Z]\b|\buxa[A-Z]\b|\bbgl[A-Z]\b|\bgat[A-Z]\b|"
     r"galactitol|sorbitol|mannitol|glycerol"),
    ("CAR03", "CARB", "Polisacárido liasas (genérico)", "gen", "dpf", r"Heparinase|polysaccharide lyase"),
    ("CAR02", "CARB", "Metabolismo central de carbono (piruvato, lactato, acetato)", "esp", "dpf",
     r"pyruvate|\blactate\b|acetate kinase|citrate|malate|fumarate|succinate"),
    # --- Metabolismo de aminoácidos
    ("AA01", "AA", "Aminoácidos", "esp", "dpfn",
     r"amino acid|amino-acid|glutamate|glutamine|aspartate|asparagin|proline|ornithine|arginine|"
     r"\blysine\b|valine|branched-chain|methionine|homoserine (dehydrogenase|kinase|O-|acetyl|succinyl)|shikimate|shikimic|chorismate|serine acetyltransferase|aminotransferase|transaminase|"
     r"serine (dehydratase|racemase|O-acetyl|hydroxymethyl)|threonine (dehydratase|synthase|aldolase)|"
     r"leucine (dehydrogenase|biosynth)|histidine (biosynth|ammonia|decarboxylase)|"
     r"cysteine (synthase|desulfurase|dioxygenase)|dihydrodipicolinate|diaminopimelate|creatinase|"
     r"prolidase|cyanophycin|dipeptidase|\bliv[A-Z]\b|\bput[A-Z]\b|urea|racemase"),
    # --- Metabolismo de nucleótidos
    ("NUC01", "NUC", "Nucleótidos", "esp", "dpfn",
     r"ribonucleotide|deoxyribonucleotide|\bnrd[A-Z]\b|purine|pyrimidine|nucleoside|nucleotidase|"
     r"cytidine|adenylate kinase|guanylate kinase|thymidyl|Ppx/GppA|exopolyphosphatase|ppGpp"),
    ("NUC02", "NUC", "Nucleótidos (genérico)", "gen", "dpf", r"Uridine kinase"),
    # --- Metabolismo de lípidos
    ("LIP01", "LIP", "Lípidos", "esp", "dpfn",
     r"fatty acid|fatty-acid|acyl-CoA|acyl carrier|Enoyl-\(Acyl|phospholipid|glycerophospholipid|"
     r"\blipase\b|phospholipase|\bfab[A-Z]\b|cardiolipin|sterol|glycerophosphodiester|Glycerophosphoryl diester"),
    ("LIP02", "LIP", "Lípidos (genérico)", "gen", "dpf", r"lipolytic|G-D-S-L|GDSL|PLDc"),
    # --- Información genética
    ("INF01", "INFO", "Traducción y ARN", "esp", "dpfn",
     r"ribosom|\btRNA\b|tRNA-binding|\brRNA\b|\brpm[A-Z]\b|\brps[A-Z]\b|\brpl[A-Z]\b|"
     r"translation elongation|elongation factor (G|Tu|Ts|P|4)\b|translation|\brrmA\b|FtsJ"),
    ("INF02", "INFO", "Replicación, recombinación y reparación del ADN", "esp", "dpfn",
     r"DNA polymerase|\bpolC\b|\bpolY|helicase|UvrD|primase|topoisomerase|gyrase|\bdnaA\b|DnaA|"
     r"DNA repair|mismatch|DEAD/DEAH|error-prone"),
    ("INF03", "INFO", "Transcripción (maquinaria)", "esp", "dpf", r"RNA polymerase|GreA|Transcription elongation"),
    ("INF04", "INFO", "División y segregación cromosómica", "esp", "dpf", r"FtsK|SpoIIIE|cell division|Cell division"),
    ("INF05", "INFO", "Unión a ADN y recombinación (genérico)", "gen", "dpf",
     r"DNA recombination|DNA binding"),
    # --- Otras funciones
    ("OTR01", "OTRAS", "Proteólisis", "gen", "dpfn",
     r"peptidase|protease|proteinase|\bclp[PX]\b|aminopeptidase|Zn peptidase|self proteolysis"),
    ("OTR02", "OTRAS", "Hidrolasas (sustrato no definido)", "gen", "dpf",
     r"hydrolase|esterase|Abhydrolase|Metallo-beta-lactamase|amidohydrolase|Amidohydrolase|\bHAD\b|phytase"),
    ("OTR03", "OTRAS", "Transferasas (sustrato no definido)", "gen", "dpf",
     r"sulfotransferase|succinyl-transferase|methyltransferase|Methyltransferase|Methyltransf|acetyltransferase|Acetyltransferase|GNAT|"
     r"nucleotidyltransferase|sulfation"),
    ("OTR04", "OTRAS", "Nucleasas (función no definida)", "gen", "dpf",
     r"nuclease|endonuclease|HNH|NucA|NucB"),
    ("OTR05", "OTRAS", "Otras enzimas o dominios con actividad general", "gen", "dpf",
     r"pirin|Pirin|cupin|Cupin|NmrA|dehydrogenase|reductase|kinase|isomerase|synthetase|"
     r"Dehydratase|dehydratase|Phosphoribulokinase|TPP enzyme"),
]
RULE_IDX = {r[0]: i for i, r in enumerate(RULES)}


def _split_top(pat):
    """Divide un patrón por «|» de primer nivel (respeta paréntesis y corchetes)."""
    parts, depth, br, cur, i = [], 0, False, "", 0
    while i < len(pat):
        ch = pat[i]
        if ch == "\\":
            cur += pat[i:i + 2]
            i += 2
            continue
        if ch == "[":
            br = True
        elif ch == "]":
            br = False
        elif not br and ch == "(":
            depth += 1
        elif not br and ch == ")":
            depth -= 1
        if ch == "|" and depth == 0 and not br:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
        i += 1
    parts.append(cur)
    return parts


# Las alternativas con forma de símbolo de gen (\bmanA, \bthiT, \bTraM…) se evalúan
# distinguiendo mayúsculas para no coincidir con palabras comunes («many», «this», «live»).
GENE_LIKE = re.compile(r"^\\b(?:[a-z]{2,4}|Tra|Mob|Rep|Phr|Sin|Spo|Hsp)(?:\[|[A-Z0-9]|\\d|\\b|$)")
# Acrónimos y nombres de familia con mayúsculas internas (AraC, TetR, LysR, PhnX, GNAT, MFS…):
# sin distinguir mayúsculas coincidirían dentro de palabras («Unch-arac-terised», «tetr-acycline»).
FAMILY_LIKE = re.compile(r"^(?:\\b)?(?:[A-Z][a-z]{1,3}[A-Z][A-Za-z0-9]*|[A-Z]{2,5})(?:\\b)?$")


def compile_rule(pat):
    branches = [f"(?-i:{b})" if (GENE_LIKE.match(b) or FAMILY_LIKE.match(b)) else b
                for b in _split_top(pat)]
    return re.compile("|".join(branches), re.I)


# Pares de categorías compatibles (una proteína puede pertenecer a ambas sin contradicción)
COMPATIBLE = {frozenset(p) for p in [
    ("TRANS", c) for c in ("CARB", "AA", "COF", "OMET", "DEFENSA", "ESTRES", "NUC", "LIP",
                           "PARED", "ESPOR", "COMP")] + [
    ("REG", c) for c in ("ESPOR", "DEFENSA", "ESTRES", "OMET", "CARB", "AA", "MOTIL", "MOVIL",
                         "COMP")] + [
    ("MOVIL", "INFO"), ("MOVIL", "OTRAS"), ("DEFENSA", "INFO"), ("DEFENSA", "OTRAS"),
    ("PARED", "CARB"), ("PARED", "OTRAS"), ("OMET", "AA"), ("OMET", "COF"), ("OMET", "CARB"),
    ("OMET", "LIP"), ("CARB", "AA"), ("COF", "AA"), ("NUC", "INFO"), ("ESTRES", "INFO"),
    ("ESTRES", "OTRAS"), ("ESTRES", "OMET"), ("LIP", "OTRAS"), ("AA", "OTRAS"),
    ("CARB", "OTRAS"), ("COF", "OTRAS"), ("NUC", "OTRAS"), ("OMET", "OTRAS"), ("INFO", "OTRAS"),
    ("MOTIL", "COMP"), ("MOTIL", "REG"), ("PARED", "ESPOR"), ("PARED", "MOVIL"),
    ("DEFENSA", "MOVIL"), ("ESPOR", "OTRAS")]}


COMPILED = {r[0]: compile_rule(r[5]) for r in RULES}

# Descripciones que indican función desconocida o insuficiente
UNKNOWN_PATTERNS = [
    ("hipotetica_o_DUF", r"hypothetical|unknown function|\bDUF\d+|Uncharacteri[sz]ed|\bUPF\d+|"
                         r"Family of unknown|Pfam:DUF|IMG reference gene|group-specific protein|"
                         r"TIGR\d+ family|-like protein$|^[A-Z][a-z]{2}[A-Z]-like|\bbh protein"),
    ("dominio_generico", r"Predicted ATPase|ATPase \(AAA|AAA domain|AAA ATPase|TPR repeat|SEL1|"
                         r"Bacterial PH domain|TIR domain|Cysteine-rich|Tiny_TM|RES domain|"
                         r"Right handed beta helix|zinc ribbon|Psort location|^membrane$|"
                         r"putative membrane protein|Predicted membrane protein|lipoprotein|"
                         r"sorting domain|Protein conserved in bacteria|conserved in bacteria"),
]

# COG → categoría (solo como último recurso, confianza baja)
COG_FALLBACK = {"G": "CARB", "E": "AA", "F": "NUC", "I": "LIP", "H": "COF", "C": "OMET",
                "Q": "OMET", "P": "TRANS", "M": "PARED", "N": "MOTIL", "K": "REG", "T": "REG",
                "L": "INFO", "J": "INFO", "D": "INFO", "V": "DEFENSA", "O": "OTRAS", "U": "TRANS"}

# Nivel B de KEGG → categoría (evidencia de apoyo derivada del KO). Se excluyen mapas
# eucariotas o poco informativos para bacterias.
KEGG_B_MAP = {
    "Carbohydrate metabolism": "CARB", "Amino acid metabolism": "AA",
    "Metabolism of other amino acids": "AA", "Nucleotide metabolism": "NUC",
    "Lipid metabolism": "LIP", "Metabolism of cofactors and vitamins": "COF",
    "Energy metabolism": "OMET", "Xenobiotics biodegradation and metabolism": "OMET",
    "Glycan biosynthesis and metabolism": "PARED", "Membrane transport": "TRANS",
    "Cell motility": "MOTIL", "Replication and repair": "INFO", "Translation": "INFO",
    "Biosynthesis of other secondary metabolites": "OMET",
    "Metabolism of terpenoids and polyketides": "OMET",
}
KEGG_EXCLUDE = {"04011", "04016", "04068", "04146", "04141", "04112",   # eucariotas / Caulobacter
                "02024", "02026", "02020"}   # quorum sensing, biofilm E. coli, dos componentes


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def nz(x):
    return "" if pd.isna(x) else str(x)


def read_emapper(path):
    lines = [l for l in open(path) if not l.startswith("##")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str) \
        .rename(columns={"#query": "protein_id"}).replace({"-": pd.NA})


def kegg_hierarchy(path):
    tree = json.loads(Path(path).read_text())
    info = {}
    for a in tree.get("children", []):
        for b in a.get("children", []):
            for c in b.get("children", []):
                m = re.match(r"^(\d{5})\s+(.*)$", c["name"])
                if m:
                    info[m.group(1)] = (m.group(2), a["name"], b["name"])
    return info


def read_gbff_cds(path):
    """Orden de las CDS (replicón, inicio, locus_tag, protein_id) sin Biopython."""
    rows, rec, feat = [], None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("VERSION"):
                rec = line.split()[1]
            elif line.startswith("     ") and line[5] != " ":
                if feat and feat.get("type") == "CDS":
                    rows.append(feat)
                key = line[5:21].strip()
                loc = line[21:].strip()
                feat = {"type": key, "replicon": rec, "loc": loc}
                nums = re.findall(r"\d+", loc)
                feat["start"] = int(nums[0]) if nums else -1
            elif line.startswith("                     /") and feat is not None:
                m = re.match(r'\s+/(\w+)="?([^"]*)', line)
                if m and m.group(1) in ("locus_tag", "protein_id", "pseudo"):
                    feat[m.group(1)] = m.group(2)
                elif line.strip() == "/pseudo":
                    feat["pseudo"] = True
            elif line.startswith("ORIGIN") or line.startswith("//"):
                if feat and feat.get("type") == "CDS":
                    rows.append(feat)
                feat = None
    df = pd.DataFrame(rows)
    df = df.sort_values(["replicon", "start"]).reset_index(drop=True)
    df["orden"] = df.groupby("replicon").cumcount()
    return df


# ---------------------------------------------------------------------------
def classify(row):
    fields = {"d": nz(row.Description), "n": nz(row.Preferred_name),
              "p": nz(row["product"]), "f": nz(row.PFAMs).replace(",", " ")}
    if "hypothetical" in fields["p"].lower():
        fields["p"] = ""   # el producto NCBI «hypothetical protein» no aporta función
    hits = []
    for rid, cat, sub, lvl, flds, pat in RULES:
        where = [k for k in flds if fields[k] and COMPILED[rid].search(fields[k])]
        if where:
            hits.append((rid, cat, sub, lvl, where))

    ko = nz(row.KEGG_ko)
    ec = nz(row.EC)
    tc = nz(row.KEGG_TC)
    cog = nz(row.COG_category)
    kegg_cats = []
    for item in nz(row.rutas_KEGG_filtradas_20oct).split("; "):
        pid = item.split(" ")[0]
        if pid and pid not in KEGG_EXCLUDE and pid in KEGG_INFO:
            c = KEGG_B_MAP.get(KEGG_INFO[pid][2])
            if c:
                kegg_cats.append(c)
    if tc:
        kegg_cats.append("TRANS")
    kegg_cats = list(dict.fromkeys(kegg_cats))

    unk = []
    text_all = " | ".join(v for v in fields.values() if v)
    for lab, pat in UNKNOWN_PATTERNS:
        if text_all and re.search(pat, text_all, re.I):
            unk.append(lab)

    res = dict(categoria_principal="", subcategoria="", categorias_secundarias="",
               reglas="", evidencia="", confianza="", notas_confianza="")
    notes = []
    # Prioridad: reglas específicas antes que genéricas; dentro de ellas, las apoyadas por la
    # descripción o el nombre eggNOG antes que las basadas solo en PFAM o en el producto NCBI.
    hits.sort(key=lambda h: (h[3] != "esp", not ({"d", "n"} & set(h[4])), RULE_IDX[h[0]]))
    discord = False
    if hits:
        top = hits[0]
        for h in hits[1:]:
            if (h[3] == "esp" and h[1] != top[1] and not (set(h[4]) & set(top[4]))
                    and frozenset((h[1], top[1])) not in COMPATIBLE):
                discord = True
                notes.append(f"discordancia entre fuentes: {top[1]}[{','.join(top[4])}] "
                             f"vs {h[1]}[{','.join(h[4])}]")
                break
    if hits:
        rid, cat, sub, lvl, where = hits[0]
        sec = list(dict.fromkeys([h[1] for h in hits[1:] if h[1] != cat] +
                                 [c for c in kegg_cats if c != cat]))
        support = []
        if ko or ec or tc:
            support.append("KO/EC/TC")
        if cat in kegg_cats:
            support.append("ruta_KEGG")
        if "d" in where and "p" in where:
            support.append("eggNOG+NCBI")
        text_src = [w for w in where if w in "dp"]
        if lvl == "esp" and text_src and support:
            conf = "alta"
        elif lvl == "esp":
            conf = "media"
        else:
            conf = "baja"
        if lvl == "esp" and not text_src:
            notes.append("solo nombre o dominio (sin descripción)")
            conf = "media" if support else "baja"
        if discord:
            conf = "baja"
        if cog and COG_FALLBACK.get(cog[0]) and all(COG_FALLBACK.get(ch) != cat for ch in cog) \
                and cat not in ("MOVIL", "ESPOR", "DEFENSA", "COMP", "ESTRES", "OTRAS"):
            notes.append(f"COG {cog} no coincide con la categoría")
        res.update(categoria_principal=cat, subcategoria=sub,
                   categorias_secundarias=";".join(sec),
                   reglas=";".join(h[0] for h in hits),
                   evidencia="; ".join(f"{h[0]}[{','.join(h[4])}]" for h in hits),
                   confianza=conf)
    elif kegg_cats:
        cat = kegg_cats[0]
        res.update(categoria_principal=cat, subcategoria="Asignada por ruta KEGG del KO",
                   categorias_secundarias=";".join(kegg_cats[1:]), reglas="KEGG",
                   evidencia=f"KEGG_Pathway/TC ({nz(row.KEGG_ko)})", confianza="media")
        notes.append("sin descripción específica; solo KO/ruta")
    elif unk:
        res.update(categoria_principal="DESC", subcategoria=unk[0], reglas="DESC",
                   evidencia="descripción: " + text_all[:80], confianza="")
    elif cog and cog not in ("S", "R") and any(ch in COG_FALLBACK for ch in cog):
        cats = [COG_FALLBACK[ch] for ch in cog if ch in COG_FALLBACK]
        res.update(categoria_principal=cats[0], subcategoria="Asignada solo por COG",
                   categorias_secundarias=";".join(dict.fromkeys(cats[1:])), reglas="COG",
                   evidencia=f"COG {cog}", confianza="baja")
        notes.append("solo categoría COG")
    else:
        if row.estado_eggnog == "sin_fila_eggnog":
            sub = "sin_fila_eggnog"
        elif row.estado_eggnog in ("fila_solo_ortologo",):
            sub = "solo_ortologo_eggnog"
        elif cog in ("S", "R"):
            sub = "COG_S_o_R"
        else:
            sub = "sin_descripcion_informativa"
        res.update(categoria_principal="DESC", subcategoria=sub, reglas="DESC",
                   evidencia=("descripción: " + text_all[:80]) if text_all else "sin anotación",
                   confianza="")
    if res["categoria_principal"] == "DESC" and (ko or ec):
        notes.append("tiene KO/EC sin ruta ni descripción específica")
    if res["categoria_principal"] != "DESC" and ("hipotetica_o_DUF" in unk):
        notes.append("también contiene términos de función desconocida")
    if row.clase_pa == "1c" or "cobertura_parcial" in nz(row.marcas):
        notes.append("posible fragmento o cobertura parcial")
    if "proteína_corta" in nz(row.marcas):
        notes.append("proteína corta")
    if res["categoria_principal"] != "DESC" and not fields["d"] and fields["p"]:
        notes.append("solo producto NCBI")
    res["notas_confianza"] = "; ".join(notes)
    return pd.Series(res)


def main():
    global KEGG_INFO
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    base = Path(ap.parse_args().base)
    gc = base / "results/genome_comparison"
    out = gc / "functional_differences"
    tdir, rdir = out / "tables", out / "reports"
    tdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)

    inputs = {
        "integrated": gc / "functional_presence_absence/tables/integrated_proteins.tsv",
        "em_NBRC": gc / "eggnog/NBRC_15308.emapper.annotations",
        "em_DSM": gc / "eggnog/DSM_319.emapper.annotations",
        "kegg": gc / "eggnog/kegg_br08901.json",
        "gbff_NBRC": base / "data/genomes/gbff_synteny/NBRC_15308.gbff",
        "gbff_DSM": base / "data/genomes/gbff_synteny/DSM_319.gbff",
    }
    md5_before = {k: md5(v) for k, v in inputs.items()}
    d = pd.read_csv(inputs["integrated"], sep="\t", dtype=str)
    em = pd.concat([read_emapper(inputs["em_NBRC"]), read_emapper(inputs["em_DSM"])])
    em_idx = em.set_index("protein_id")
    KEGG_INFO = kegg_hierarchy(inputs["kegg"])

    checks = []

    def check(name, ok, detail):
        checks.append(dict(control=name, resultado="OK" if ok else "DISCREPANCIA", detalle=detail))

    check("integrated_proteins.tsv: 1095 filas sin duplicados",
          len(d) == 1095 and not d.protein_id.duplicated().any(),
          f"{len(d)} filas; {d.protein_id.duplicated().sum()} duplicados")
    check("Clases presentes = 0,1a,1b,1c,1_indeterminado,2,3,4",
          set(d.clase_pa) == set(CLASS_ORDER), str(sorted(set(d.clase_pa))))
    # Campos de la tabla integrada = archivos eggNOG originales
    sub = em_idx.reindex(d.protein_id)
    for c in ("Description", "Preferred_name", "COG_category", "KEGG_ko", "PFAMs", "KEGG_TC"):
        n = (sub[c].fillna("").values != d[c].fillna("").values).sum()
        check(f"{c}: integrated_proteins = emapper", n == 0, f"{n} diferencias")

    # ------------------------------------------------------------ orden génico (contexto)
    cds = pd.concat([read_gbff_cds(inputs["gbff_NBRC"]).assign(cepa="NBRC"),
                     read_gbff_cds(inputs["gbff_DSM"]).assign(cepa="DSM")])
    cds_pid = cds[cds.get("protein_id").notna()] if "protein_id" in cds else cds
    pos = cds_pid.set_index("protein_id")
    miss = set(d.protein_id) - set(pos.index)
    check("Todas las candidatas tienen CDS con protein_id en el GBFF", not miss,
          f"{len(miss)} sin CDS")
    lt = pos.reindex(d.protein_id).locus_tag.fillna("").values
    n = (lt != d.locus_tag.fillna("").values).sum()
    check("locus_tag del GBFF = integrated_proteins", n == 0, f"{n} diferencias")

    # ------------------------------------------------------------ clasificación
    cl = d.apply(classify, axis=1)
    df = pd.concat([d, cl], axis=1)
    df["categoria_nombre"] = df.categoria_principal.map(CATEGORIES)
    df["grupo_clase"] = df.clase_pa.map(CLASS_GROUP)
    df["tipo_evidencia_comparativa"] = df.clase_pa.map(EVIDENCE_TYPE)
    df.loc[df.clase_pa == "2", "tipo_evidencia_comparativa"] = df.loc[
        df.clase_pa == "2", "KO_en_otra_cepa"].map({
            "ninguno_en_proteoma_otra_cepa": "sin señal en el locus; KO ausente del otro proteoma",
            "alguno_en_proteoma_otra_cepa": "sin señal en el locus; KO presente en otra proteína de la otra cepa",
            "sin_KEGG_ko": "sin señal en el locus; sin KO"})

    # Contexto: vecinos ±3 CDS y rachas de candidatas contiguas
    cand = set(d.protein_id)
    cds_pid = cds_pid.reset_index(drop=True)
    key = {(r.replicon, r.orden): r.protein_id for r in cds_pid.itertuples()}
    cat_of = dict(zip(df.protein_id, df.categoria_principal))
    ctx, racha = [], {}
    for r in df.itertuples():
        p = pos.loc[r.protein_id]
        neigh = []
        for k in (-3, -2, -1, 1, 2, 3):
            pid = key.get((p.replicon, p.orden + k))
            if pid is None:
                continue
            nm = nz(em_idx.Preferred_name.get(pid)) if pid in em_idx.index else ""
            ds = nz(em_idx.Description.get(pid)) if pid in em_idx.index else ""
            tag = "*" if pid in cand else ""
            neigh.append(f"{k:+d}{tag}:{nm or ds[:30] or '—'}")
        ctx.append(" | ".join(neigh))
    df["contexto_vecinos_pm3"] = ctx
    # rachas: candidatas adyacentes en el orden de CDS (sin genes intermedios)
    cds_pid["es_cand"] = cds_pid.protein_id.isin(cand)
    rid = 0
    for rep, g in cds_pid.groupby("replicon", sort=False):
        prev = False
        for r in g.sort_values("orden").itertuples():
            if r.es_cand:
                if not prev:
                    rid += 1
                racha[r.protein_id] = rid
            prev = r.es_cand
    df["racha_id"] = df.protein_id.map(racha)
    df["racha_n"] = df.groupby("racha_id").protein_id.transform("size")
    # Sugerencia por contexto (no se asigna): DESC en racha con ≥2 vecinas de la misma categoría
    sug = []
    for r in df.itertuples():
        if r.categoria_principal != "DESC" or r.racha_n < 3:
            sug.append("")
            continue
        others = df[(df.racha_id == r.racha_id) & (df.protein_id != r.protein_id)
                    & (df.categoria_principal != "DESC") & (df.confianza != "baja")]
        c = Counter(others.categoria_principal)
        top = c.most_common(1)
        sug.append(f"{top[0][0]} ({top[0][1]} de {r.racha_n - 1} vecinas en la racha)"
                   if top and top[0][1] >= 2 else "")
    df["categoria_sugerida_por_contexto"] = sug

    # ------------------------------------------------------------ tabla a nivel de proteína
    cols = ["protein_id", "cepa_origen", "grupo", "replicon", "locus_tag", "longitud_aa",
            "clase_pa", "grupo_clase", "tipo_evidencia_comparativa", "categoria_principal",
            "categoria_nombre", "subcategoria", "categorias_secundarias", "confianza",
            "notas_confianza", "reglas", "evidencia", "categoria_sugerida_por_contexto",
            "racha_id", "racha_n", "product", "Preferred_name", "Description", "COG_category",
            "EC", "KEGG_ko", "KEGG_TC", "PFAMs", "rutas_KEGG_filtradas_20oct", "KO_en_otra_cepa",
            "EC_en_otra_cepa", "estado_eggnog", "marcas", "en_cola_revision",
            "id_grupo_duplicado", "contexto_vecinos_pm3"]
    df["clase_pa"] = pd.Categorical(df.clase_pa, CLASS_ORDER, ordered=True)
    df["categoria_principal"] = pd.Categorical(df.categoria_principal, list(CATEGORIES),
                                               ordered=True)
    df = df.sort_values(["cepa_origen", "replicon", "locus_tag"])
    df[cols].to_csv(tdir / "functional_classification.tsv", sep="\t", index=False)

    # ------------------------------------------------------------ reglas
    pd.DataFrame([dict(regla=r[0], categoria=r[1], subcategoria=r[2], nivel=r[3],
                       campos=r[4], patron=r[5]) for r in RULES]) \
        .to_csv(tdir / "classification_rules.tsv", sep="\t", index=False)
    pd.DataFrame([dict(codigo=k, categoria=v, nueva_respecto_a_estructura_inicial=k in NEW_CATEGORIES)
                  for k, v in CATEGORIES.items()]).to_csv(tdir / "categories.tsv", sep="\t", index=False)

    # ------------------------------------------------------------ resúmenes
    cats = list(CATEGORIES)
    # (a) por categoría y cepa: principal (proteínas únicas) y cualquier asignación
    rows = []
    for c in cats:
        r = {"categoria": c, "nombre": CATEGORIES[c]}
        for cepa in ("NBRC", "DSM"):
            g = df[df.cepa_origen == cepa]
            prim = g.categoria_principal == c
            anyc = prim | g.categorias_secundarias.fillna("").str.split(";").apply(lambda s: c in s)
            r[f"{cepa}_principal"] = int(prim.sum())
            r[f"{cepa}_pct_principal"] = round(100 * prim.sum() / len(g), 1)
            r[f"{cepa}_principal_alta_media"] = int((prim & g.confianza.isin(["alta", "media"])).sum())
            r[f"{cepa}_cualquier_asignacion"] = int(anyc.sum())
            if cepa == "NBRC":
                gc_ = g[g.grupo == "cand_NBRC_cromosoma"]
                r["NBRC_cromosoma_principal"] = int((gc_.categoria_principal == c).sum())
                r["NBRC_plasmidos_principal"] = int(((g.grupo == "cand_NBRC_plasmido")
                                                     & prim).sum())
        rows.append(r)
    t = pd.DataFrame(rows)
    tot = {"categoria": "TOTAL", "nombre": "proteínas"}
    for c in t.columns[2:]:
        tot[c] = t[c].sum() if "pct" not in c and "cualquier" not in c else ""
    t = pd.concat([t, pd.DataFrame([tot])])
    t.to_csv(tdir / "category_by_strain.tsv", sep="\t", index=False)

    # (b) categoría × clase (categoría principal; proteínas)
    cc = (df.groupby(["cepa_origen", "categoria_principal", "clase_pa"], observed=False)
          .size().rename("n_proteinas").reset_index())
    cc = cc[cc.n_proteinas > 0]
    cc.to_csv(tdir / "category_by_class_long.tsv", sep="\t", index=False)
    for cepa in ("NBRC", "DSM"):
        w = (df[df.cepa_origen == cepa].pivot_table(index="categoria_principal", columns="clase_pa",
                                                    values="protein_id", aggfunc="count",
                                                    fill_value=0, observed=False))
        w = w.loc[:, w.sum() > 0]
        w["total"] = w.sum(axis=1)
        w.loc["TOTAL"] = w.sum()
        w.insert(0, "nombre", [CATEGORIES.get(i, "") for i in w.index])
        w.to_csv(tdir / f"category_by_class_{cepa}.tsv", sep="\t")

    # (c) tipo de evidencia comparativa × categoría (responde «contenido vs anotación»)
    ev = (df.groupby(["cepa_origen", "categoria_principal", "tipo_evidencia_comparativa"],
                     observed=True).size().rename("n_proteinas").reset_index())
    ev.to_csv(tdir / "category_by_comparative_evidence.tsv", sep="\t", index=False)

    # (d) subcategorías por cepa y grupo de clase
    sc = (df[df.categoria_principal != "DESC"]
          .groupby(["categoria_principal", "subcategoria", "cepa_origen", "grupo_clase"],
                   observed=True).protein_id.nunique().unstack(["cepa_origen", "grupo_clase"],
                                                               fill_value=0))
    sc.columns = [f"{a}_clase{b}" for a, b in sc.columns]
    sc = sc.reindex(sorted(sc.columns), axis=1)
    sc["NBRC_total"] = sc.filter(like="NBRC_").sum(axis=1)
    sc["DSM_total"] = sc.filter(like="DSM_").sum(axis=1)
    sc["representacion"] = sc.apply(lambda r: "ambas" if r.NBRC_total and r.DSM_total
                                    else "solo_NBRC" if r.NBRC_total else "solo_DSM", axis=1)
    sc.reset_index().to_csv(tdir / "subcategory_by_strain_class.tsv", sep="\t", index=False)

    # (e) funciones (KO y OG de eggNOG) compartidas y diferenciales
    def og_at(cell, level):
        m = re.search(rf"([^,]+)@{level}\|", nz(cell))
        return m.group(1) if m else ""
    df["OG_Bacilli"] = df.protein_id.map(lambda p: og_at(em_idx.eggNOG_OGs.get(p), "91061")
                                         if p in em_idx.index else "")
    em["OG_Bacilli"] = em.eggNOG_OGs.map(lambda s: og_at(s, "91061"))
    em["cepa"] = em.protein_id.str[:3].map({"QCY": "NBRC", "ADF": "DSM"})
    og_prot = {c: set(em[(em.cepa == c) & (em.OG_Bacilli != "")].OG_Bacilli) for c in ("NBRC", "DSM")}
    ko_prot = {c: set(x for s in em[em.cepa == c].KEGG_ko.dropna() for x in s.replace("ko:", "").split(","))
               for c in ("NBRC", "DSM")}
    recs = []
    for kind, getter, prot in (
            ("KO", lambda r: [x for x in nz(r.KEGG_ko).replace("ko:", "").split(",") if x], ko_prot),
            ("OG_Bacilli", lambda r: [r.OG_Bacilli] if r.OG_Bacilli else [], og_prot)):
        tmp = []
        for r in df.itertuples():
            for x in getter(r):
                tmp.append(dict(id=x, cepa=r.cepa_origen, clase=r.clase_pa, cat=r.categoria_principal,
                                pid=r.protein_id, nm=nz(r.Preferred_name), ds=nz(r.Description)))
        tmp = pd.DataFrame(tmp)
        for x, g in tmp.groupby("id"):
            row = dict(tipo=kind, id=x, categorias=";".join(sorted(set(map(str, g.cat)))),
                       nombres="; ".join(sorted({n for n in g.nm if n})),
                       descripcion=next((s for s in g.ds if s), "")[:100])
            for cepa in ("NBRC", "DSM"):
                gc_ = g[g.cepa == cepa]
                row[f"n_{cepa}"] = gc_.pid.nunique()
                row[f"clases_{cepa}"] = "; ".join(f"{k}:{v}" for k, v in
                                                  Counter(map(str, gc_.clase)).most_common())
                row[f"en_proteoma_{cepa}"] = x in prot[cepa]
            row["en_candidatas"] = ("ambas" if row["n_NBRC"] and row["n_DSM"] else
                                    "solo_NBRC" if row["n_NBRC"] else "solo_DSM")
            o = "DSM" if row["en_candidatas"] == "solo_NBRC" else "NBRC"
            row["en_proteoma_de_la_otra_cepa"] = (row[f"en_proteoma_{o}"]
                                                  if row["en_candidatas"] != "ambas" else "")
            recs.append(row)
    sd = pd.DataFrame(recs)
    sd.to_csv(tdir / "shared_vs_strain_specific_functions.tsv", sep="\t", index=False)

    # (f) grupos funcionales contiguos (rachas ≥ 3 candidatas con ≥ 2 asignadas)
    blk = []
    for bid, g in df.groupby("racha_id"):
        if len(g) < 3:
            continue
        a = g[g.categoria_principal != "DESC"]
        if len(a) < 2:
            continue
        blk.append(dict(
            racha_id=int(bid), cepa=g.cepa_origen.iloc[0], replicon=g.replicon.iloc[0],
            primer_locus=g.locus_tag.min(), ultimo_locus=g.locus_tag.max(), n_proteinas=len(g),
            n_asignadas=len(a),
            clases="; ".join(f"{k}:{v}" for k, v in Counter(map(str, g.clase_pa)).most_common()),
            categorias="; ".join(f"{k}:{v}" for k, v in
                                 Counter(map(str, a.categoria_principal)).most_common()),
            subcategorias="; ".join(f"{k}:{v}" for k, v in Counter(a.subcategoria).most_common(4)),
            nombres=", ".join(n for n in g.Preferred_name.fillna("") if n)))
    pd.DataFrame(blk).sort_values(["cepa", "n_asignadas"], ascending=[True, False]) \
        .to_csv(tdir / "contiguous_functional_groups.tsv", sep="\t", index=False)

    # (g) proteínas sin función suficientemente definida
    und = df[(df.categoria_principal == "DESC") | (df.confianza == "baja")].copy()
    und["motivo"] = und.apply(lambda r: f"DESC:{r.subcategoria}" if r.categoria_principal == "DESC"
                              else f"confianza baja ({r.subcategoria})", axis=1)
    und[["protein_id", "cepa_origen", "grupo", "locus_tag", "clase_pa", "motivo",
         "categoria_principal", "categoria_sugerida_por_contexto", "product", "Preferred_name",
         "Description", "COG_category", "PFAMs", "estado_eggnog", "longitud_aa", "marcas"]] \
        .to_csv(tdir / "undefined_function_proteins.tsv", sep="\t", index=False)

    # (h) confianza por categoría
    cf = (df.assign(confianza=df.confianza.replace("", "no_aplica_DESC"))
          .groupby(["categoria_principal", "confianza"], observed=True).size()
          .unstack(fill_value=0)[["alta", "media", "baja", "no_aplica_DESC"]])
    cf.to_csv(tdir / "confidence_by_category.tsv", sep="\t")

    # ------------------------------------------------------------ controles finales
    check("Cada proteína tiene exactamente una categoría principal",
          df.categoria_principal.notna().all(), f"{df.categoria_principal.isna().sum()} sin categoría")
    check("Suma de categorías principales = 1095 proteínas",
          int(t[t.categoria == "TOTAL"].NBRC_principal.iloc[0]
              + t[t.categoria == "TOTAL"].DSM_principal.iloc[0]) == 1095, "")
    check("Las DESC no llevan confianza; las asignadas sí",
          (df[df.categoria_principal == "DESC"].confianza == "").all()
          and (df[df.categoria_principal != "DESC"].confianza != "").all(), "")
    md5_after = {k: md5(v) for k, v in inputs.items()}
    for k in inputs:
        check(f"md5 sin cambios: {inputs[k].relative_to(base)}", md5_before[k] == md5_after[k],
              md5_after[k])
    ck = pd.DataFrame(checks)
    ck.to_csv(tdir / "consistency_checks.tsv", sep="\t", index=False)
    with open(rdir / "run_log.txt", "w") as fh:
        fh.write(f"python {platform.python_version()}; pandas {pd.__version__}\n")
        for k, v in inputs.items():
            fh.write(f"input {v.relative_to(base)} md5={md5_before[k]}\n")
        fh.write("\n" + ck.to_string(index=False) + "\n")
    print(ck.to_string(index=False))
    print(t.to_string(index=False))


KEGG_INFO = {}

if __name__ == "__main__":
    main()
