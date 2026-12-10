"""P6: emparejamiento de reacciones entre iJA1121 y gapseq DSM 319.

Diseño presentado el 2026-12-09 y aprobado por el usuario el 2026-12-10 (hora local), con estas cuatro decisiones:
  1. Las diferencias de cofactor (capa 2) cuentan como compartidas, con la diferencia anotada.
  2. La "agrupación distinta" (capa 4) es una categoría propia: ni compartida ni exclusiva.
  3. La clasificación es automática; la revisión manual cubre el metabolismo central y una muestra.
  4. El periplasmo de gapseq (p0) se trata como exterior (iJA1121 no tiene periplasmo).

Paso 0. Traducción de metabolitos de iJA1121 a gapseq, por metabolito base (sin compartimento).
Se prueban estas rutas en orden y se usa la primera que da resultado:
  0. traducción manual (MANUAL_MET), aprobada por el usuario el 2026-12-10 tras la revisión de candidatos de
     code/p6b_untranslated_candidates.py: misma fórmula sin H y mismo compuesto según el nombre;
  a. el identificador de iJA1121 ya es un identificador de ModelSEED (cpdNNNNN);
  b. KEGG (de la anotación, o del identificador si tiene forma CNNNNN) igual al KEGG de un metabolito de gapseq;
  c. el identificador en minúsculas es igual al identificador BiGG anotado en gapseq;
     se exige la misma fórmula sin contar H;
  d. el nombre normalizado es igual al de gapseq; se exige la misma fórmula sin contar H.
Si un metabolito de iJA1121 corresponde a varios de gapseq (duplicados de ModelSEED, por ejemplo anómeros),
esos metabolitos de gapseq se unen en una sola clase de equivalencia.

Firma de una reacción: suma de coeficientes por (clase de metabolito, compartimento). Los compartimentos se
igualan así: c0 -> c, e0 y p0 -> e. El H2O se ignora siempre. El H+ se ignora en las reacciones de un solo
compartimento y se conserva en los transportes, para distinguir el simporte de protones del uniporte.
La firma se escala y se orienta, de modo que la comparación no depende del sentido.

Capas (cada reacción recibe la clase de la capa más estricta que la empareja):
  1  misma firma                                                     -> compartida
  2  misma firma después de igualar cofactores (NAD/NADP, quinonas, ATP/GTP, ADP/GDP, ferredoxina/flavodoxina)
     o sin H+ en los transportes                                     -> compartida_dif_cofactor
  3  comparten un gen o un EC completo, y el índice de Jaccard de los metabolitos principales
     (sin moneda metabólica, con compartimento) es >= 0.5           -> probable
  4  comparten un gen Y un EC completo, Jaccard < 0.5 pero > 0 (al menos un metabolito principal en común),
     y NINGUNA de las dos reacciones tiene pareja en las capas 1 a 3  -> agrupacion_distinta
     (criterio corregido el 2026-12-10 por decisión del usuario; ver más abajo)
  -  comparten un gen Y un EC completo sin cumplir la capa 4         -> pareja de tipo "enzima": no cuenta
     para la clase; la reacción queda como exclusiva con la marca enzima_compartida = si
  -  ninguna                                                         -> solo_iJA1121 o solo_gapseq
Las capas 3 y 4 solo se evalúan cuando al menos una de las dos reacciones no tiene pareja en las capas 1 y 2.

Corrección de la capa 4 (2026-12-10, aprobada por el usuario). En la primera ejecución, la capa 4 exigía solo gen
y EC compartidos. Dio 2968 parejas, sobre todo de enzimas promiscuas (mismo gen y EC, distinto sustrato: por
ejemplo BMD_0697, EC 2.3.1.179, con 427 parejas), y 1910 de ellas no tenían ningún metabolito principal en común.
Resultado de esa ejecución: agrupacion_distinta 91 en iJA1121 y 604 en gapseq.
Intercambios, demandas y sumideros se comparan por la clase del metabolito que intercambian. Las reacciones
de biomasa quedan fuera. Una reacción cuya firma queda vacía (transporte de agua, difusión entre e0 y p0, o
interconversión de metabolitos unidos en una misma clase, como dos anómeros) se clasifica como sin_firma.

Cambios aprobados por el usuario tras revisar las parejas centrales de la capa 3 (2026-12-10):
  A. Estereoisómeros y anómeros: los metabolitos de gapseq cuyo KEGG está en un mismo grupo de STEREO_GROUPS se unen
     en una clase. La lista es explícita (no hay regla general): glucosa, G6P, F6P, FBP, R5P e isocitrato.
  B. Variantes con otro donador de fosfato (CTP, UTP, ITP, dATP): se quedan en la capa 3 (probable). Sin cambio.
  C. Capa 2: FAD/FADH2 se tratan como equivalentes a quinona/quinol. La columna "diferencia" da los tokens y los
     nombres de los metabolitos que difieren.
  D. Parejas rechazadas a mano (EXCEPCIONES): quedan en p6_reaction_pairs.tsv con capa "rechazada" y su
     justificación, y no cuentan para la clase. Una pareja se fuerza a la capa 4.

Capa 4s, «suma de dos reacciones» (2026-12-10, aprobada por el usuario). Se aplica a las reacciones internas o de
transporte que siguen sin pareja después de las capas 1-4 y de las excepciones. Una reacción X sin pareja queda
como agrupacion_distinta si:
  (i)  X = ±Y ± Z, con Y y Z del otro modelo (X agrupa dos pasos que el otro modelo escribe por separado), o
  (ii) X ± Y = W, con Y del mismo modelo y W del otro (X es uno de dos pasos que el otro modelo agrupa en W).
Condiciones: la igualdad es exacta en la firma (como en la capa 1), salvo escala; Y y Z (o Y y W) comparten al
menos un metabolito principal con X; y lo que se cancela incluye al menos un metabolito principal (el
intermedio). Así no cuentan las combinaciones con reacciones solo de cofactores, como una transhidrogenasa. Si la
igualdad exacta falla, se prueba con los cofactores igualados (tokens de la capa 2) y se anota. Las parejas se
registran con capa "4s" y la columna "diferencia" da la descomposición.
Condición añadida tras la primera ejecución (2026-12-10): las tres reacciones de la descomposición (X, Y y Z, o
X, Y y W) deben compartir al menos un gen. Sin esa condición, la capa encontró 125 reacciones (53 de tipo i y 72
de tipo ii; 108 exactas y 17 con cofactor), muchas de ellas rutas alternativas con la misma conversión neta
(por ejemplo, oxalacetato descarboxilasa = piruvato quinasa + PEP carboxiquinasa) o ciclos de nucleótidos
(quinasa con ITP - otra reacción = nucleósido difosfato quinasa). Eso no es la misma enzima escrita en otro
número de pasos.

Control: se comprueba que P6 recupere las parejas de las 16 conversiones de V1, tomadas de la propuesta aprobada
(tables/v0_13C_reaction_mapping_proposal.tsv, decision_propuesta = incluir).

No ejecuta FBA ni modifica los modelos.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python results/model_comparison_DSM319/code/p6_reaction_matching.py
"""
import csv
import random
import re
from collections import Counter, defaultdict

from common import (GAPSEQ_SBML, IJA_SBML, TABLES, VALID_IJA_GENE, Logger, base_metabolite_id, load_models,
                    reaction_category, write_tsv)

GENE_MAP = TABLES / "p01_gene_mapping.tsv"
INVENTORY = TABLES / "p01_reaction_inventory.tsv"
V1_PROPOSAL = TABLES / "v0_13C_reaction_mapping_proposal.tsv"
JACCARD_MIN = 0.5
SAMPLE_N = 20
SEED = 1

COMP = {"c": "c", "e": "e", "c0": "c", "e0": "e", "p0": "e"}
K_H, K_W = "C00080", "C00001"
# cofactores intercambiables en la capa 2 (KEGG -> token)
COF_KEGG = {"C00003": "NAD(P)+", "C00006": "NAD(P)+", "C00004": "NAD(P)H", "C00005": "NAD(P)H",
            "C00002": "ATP/GTP", "C00044": "ATP/GTP", "C00008": "ADP/GDP", "C00035": "ADP/GDP",
            "C00399": "quinona", "C00828": "quinona", "C15602": "quinona", "C17569": "quinona", "C05818": "quinona",
            "C00390": "quinol", "C05819": "quinol", "C15603": "quinol", "C17570": "quinol", "C05817": "quinol",
            "C00139": "Fd_ox", "C00138": "Fd_red"}
COF_NAME = [(re.compile(r"ubiquinol|menaquinol|hydroquinone"), "quinol"),
            (re.compile(r"ubiquinone|menaquinone|^quinone"), "quinona"),
            (re.compile(r"reduced.?(ferredoxin|flavodoxin)|(ferredoxin|flavodoxin).?reduced|flavodoxinsemiquinone"), "Fd_red"),
            (re.compile(r"oxidized.?(ferredoxin|flavodoxin)|(ferredoxin|flavodoxin).?oxidized"), "Fd_ox")]
COF_KEGG.update({"C00016": "quinona", "C01352": "quinol"})  # cambio C: FAD/FADH2 ~ quinona/quinol
# cambio A: grupos de estereoisómeros y anómeros (KEGG) que se tratan como un solo metabolito
STEREO_GROUPS = [{"C00031", "C00267", "C00221"},  # glucosa, alfa y beta
                 {"C00092", "C00668", "C01172"},  # G6P, alfa y beta
                 {"C00085", "C05345"},            # F6P y beta-F6P
                 {"C00354", "C05378"},            # FBP y beta-FBP
                 {"C00117", "C03736"},            # R5P y alfa-R5P
                 {"C00311", "C00451", "C04617"}]  # isocitrato, D-treo y D-eritro
# traducciones manuales de metabolitos (aprobadas el 2026-12-10; ver p6b_untranslated_candidates.tsv).
# Se excluyó COPR5A (cobalto-precorrina 5A): el candidato cpd08371 tiene KEGG C11541, que KEGG llama
# "Cobalt-precorrin 5" sin distinguir 5A de 5B, así que la equivalencia no se pudo confirmar.
MANUAL_MET = {
    "THME": ("cpd00305", "Thiamine = Thiamin"),
    "cpd11573": ("cpd15268", "Octodecanoyl-ACP = Octadecanoyl-ACP"),
    "ALAGLU": ("cpd15388", "ala-L-glu-L = L-alanine-L-glutamate"),
    "COB2DIDE": ("cpd03914", "Cob(II)yrinate a,c-diamide"),
    "COB1DIDE": ("cpd03915", "Cob(I)yrinate a,c-diamide"),
    "ADCODIE": ("cpd03916", "Adenosylcobyrinate a,c-diamide"),
    "MBCOA": ("cpd00760", "(S)-2-Methylbutanoyl-CoA = 2-Methylbutyryl-CoA (cpd00760 ya traduce C01033)"),
    "NAGA1P": ("cpd02611", "N-Acetyl-alpha-D-glucosamine 1-phosphate (cpd02611 ya traduce C04256)"),
    "AHHMD": ("cpd02920", "6-hidroximetil-7,8-dihidropterina difosfato"),
    "NO": ("cpd00418", "óxido nítrico"),
    "SAICAR": ("cpd02921", "SAICAR"),
    "FGAM": ("cpd02826", "5'-fosforribosilformilglicinamidina (FGAM)"),
    "ABUT": ("cpd00498", "2-aceto-2-hidroxibutanoato"),
    "AHMP": ("cpd02775", "4-amino-2-metil-5-fosfometilpirimidina"),
    "D6RP5P": ("cpd00957", "2,5-diamino-6-(5-fosforribosilamino)pirimidinona"),
    "THFGLU3": ("cpd02555", "tetrahidropteroiltri-L-glutamato (cpd02555 ya traduce THPTGLU)"),
    "S": ("cpd00074", "azufre"),
    "C15974": ("cpd14698", "3-metil-1-hidroxibutil-TPP"),
    "C15976": ("cpd14700", "2-metil-1-hidroxipropil-TPP"),
    "C15978": ("cpd14702", "2-metil-1-hidroxibutil-TPP"),
}
# cambio D: parejas revisadas a mano -> (capa nueva, justificación)
EXCEPCIONES = {
    ("bm00109", "rxn00678_c0"): ("rechazada", "propionil-CoA carboxilasa frente a metilmalonil-CoA carboxiltransferasa"),
    ("bm00261", "rxn00551_c0"): ("rechazada", "PFK con ATP frente a PFK con PPi (EC 2.7.1.90), otra enzima"),
    ("bm00281", "rxn00162_c0"): ("rechazada", "piruvato carboxilasa frente a oxalacetato descarboxilasa"),
    ("bm00281", "rxn00678_c0"): ("rechazada", "piruvato carboxilasa frente a metilmalonil-CoA carboxiltransferasa"),
    ("bm00293", "rxn08168_c0"): ("rechazada", "succinato deshidrogenasa frente a L-aspartato oxidasa con fumarato"),
    ("bm00316", "rxn00783_c0"): ("rechazada", "KDPG aldolasa (C04442) frente a KDPGal aldolasa (C01286)"),
    ("bm00501", "rxn00989_c0"): ("rechazada", "succinil-CoA:acetoacetato CoA-transferasa frente a acetoacetil-CoA hidrolasa"),
    ("bm00501", "rxn00285_c0"): ("rechazada", "succinil-CoA:acetoacetato CoA-transferasa frente a succinil-CoA sintetasa"),
    ("Rt_bm00989", "rxn08535_c0"): ("rechazada", "PTS de fructosa a F1P frente a PTS de fructosa a F6P"),
    ("bm00780", "rxn04675_c0"): ("4", "MenD frente a MenD + MenH en una sola reacción (agrupación distinta)"),
    # capa 4s: descomposiciones de enzimas promiscuas, rechazadas por el usuario (2026-12-10)
    ("bm00006", "rxn01270_c0"): ("rechazada", "4s: diferencia de dos transaminaciones con pretirosina, no es la aspartato aminotransferasa en dos pasos"),
    ("bm00006", "rxn05036_c0"): ("rechazada", "4s: diferencia de dos transaminaciones con pretirosina, no es la aspartato aminotransferasa en dos pasos"),
    ("bm00212", "rxn11208_c0"): ("rechazada", "4s: tirosina:MTOB aminotransferasa, combinación de transaminaciones"),
    ("bm00052", "rxn03374_c0"): ("rechazada", "4s: variante de cistationina gamma-sintasa/liasa con selenocistationina"),
    ("bm00230", "rxn03374_c0"): ("rechazada", "4s: variante de cistationina gamma-sintasa/liasa con selenocistationina"),
    ("bm00052", "rxn09948_c0"): ("rechazada", "4s: variante de cistationina gamma-sintasa con otro sustrato"),
}
# moneda metabólica: se excluye del Jaccard de la capa 3
CURRENCY_KEGG = {"C00001", "C00080", "C00002", "C00008", "C00020", "C00044", "C00035", "C00144", "C00075", "C00015",
                 "C00105", "C00063", "C00112", "C00055", "C00009", "C00013", "C00003", "C00004", "C00005", "C00006",
                 "C00011", "C00288", "C00010", "C00014", "C00007", "C00027", "C00016", "C01352", "C00061", "C01847",
                 "C00229", "C01330", "C00238", "C00076", "C00305", "C14818", "C00059", "C00283", "C00704"}
CURRENCY_TOKENS = {"quinona", "quinol", "Fd_ox", "Fd_red"}
# metabolismo central (KEGG): glucólisis, pentosas fosfato, ciclo de Krebs, glioxilato, anaplerosis
CENTRAL_KEGG = {"C00031", "C00267", "C00221", "C00092", "C00668", "C01172", "C00085", "C05345", "C00354", "C05378",
                "C00118", "C00111", "C00236", "C00197", "C00631", "C00074", "C00022", "C00279", "C00231", "C00117",
                "C05382", "C00199", "C00345", "C01236", "C00024", "C00033", "C00227", "C00036", "C00158", "C00311",
                "C00026", "C00091", "C00042", "C00122", "C00149", "C00048", "C00417"}


def kegg_of(met):
    k = met.annotation.get("kegg.compound", [])
    ks = {k} if isinstance(k, str) else set(k)
    if re.fullmatch(r"C\d{5}", base_metabolite_id(met.id)):
        ks.add(base_metabolite_id(met.id))
    return ks


def as_set(v):
    return {v} if isinstance(v, str) else set(v or [])


def norm_name(name):
    name = re.sub(r"(-[cep]0|_[ce])$", "", name or "")
    return re.sub(r"[^a-z0-9]", "", name.lower())


def formula_no_h(f):
    if not f:
        return None
    counts = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        if el != "H":
            counts[el] += int(n) if n else 1
    return tuple(sorted(counts.items()))


def parse_ec(rxn):
    out = set()
    for e in as_set(rxn.annotation.get("ec-code")):
        for x in re.split(r"[,;\s]+", e):
            if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", x.strip()):
                out.add(x.strip())
    return out


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def main():
    log = Logger("p6_reaction_matching", [GAPSEQ_SBML, IJA_SBML, GENE_MAP, INVENTORY, V1_PROPOSAL])
    g, i = load_models()
    rnd = random.Random(SEED)

    # ---------- paso 0: traducción de metabolitos ----------
    g_base = defaultdict(list)
    for m in g.metabolites:
        g_base[base_metabolite_id(m.id)].append(m)
    idx_kegg, idx_bigg, idx_name = defaultdict(set), defaultdict(set), defaultdict(set)
    g_info = {}
    for b, ms in g_base.items():
        m = ms[0]
        g_info[b] = {"name": re.sub(r"-[cep]0$", "", m.name), "formula": m.formula, "kegg": set().union(*[kegg_of(x) for x in ms])}
        for k in g_info[b]["kegg"]:
            idx_kegg[k].add(b)
        for x in ms:
            for bg in as_set(x.annotation.get("bigg.metabolite")):
                idx_bigg[bg.lower()].add(b)
        idx_name[norm_name(m.name)].add(b)

    uf = UnionFind()
    for b in g_base:
        uf.find("g:" + b)
    i_base = defaultdict(list)
    for m in i.metabolites:
        i_base[base_metabolite_id(m.id)].append(m)
    met_rows, i_key = [], {}
    for b, ms in sorted(i_base.items()):
        m = ms[0]
        kg = set().union(*[kegg_of(x) for x in ms])
        fh = formula_no_h(m.formula)
        cands, route = set(), "sin_traduccion"
        if b in MANUAL_MET:
            assert MANUAL_MET[b][0] in g_base, b
            cands, route = {MANUAL_MET[b][0]}, "manual"
        if not cands and re.fullmatch(r"cpd\d{5}", b) and b in g_base:
            cands, route = {b}, "id_modelseed"
        if not cands:
            cands = set().union(*[idx_kegg.get(k, set()) for k in kg]) if kg else set()
            route = "kegg" if cands else route
        if not cands:
            c = {x for x in idx_bigg.get(b.lower(), set()) if formula_no_h(g_info[x]["formula"]) == fh}
            cands, route = (c, "bigg+formula") if c else (cands, route)
        if not cands:
            c = {x for x in idx_name.get(norm_name(m.name), set()) if fh is None or formula_no_h(g_info[x]["formula"]) == fh}
            cands, route = (c, "nombre+formula") if c else (cands, route)
        if cands:
            first = sorted(cands)[0]
            for x in cands:
                uf.union("g:" + first, "g:" + x)
            i_key[b] = "g:" + first
        else:
            i_key[b] = "i:" + b
        met_rows.append({"met_iJA1121": b, "nombre_iJA1121": re.sub(r"_[ce]$", "", m.name), "formula_iJA1121": m.formula,
                         "kegg_iJA1121": ";".join(sorted(kg)), "ruta": route, "candidatos_gapseq": ";".join(sorted(cands)),
                         "nombres_gapseq": " | ".join(g_info[x]["name"] for x in sorted(cands)),
                         "formula_sin_H_coincide": ("" if not cands else
                                                    "si" if all(formula_no_h(g_info[x]["formula"]) == fh for x in cands) else "no")})

    for grp in STEREO_GROUPS:  # cambio A
        members = sorted(set().union(*[idx_kegg.get(k, set()) for k in grp]))
        for x in members[1:]:
            uf.union("g:" + members[0], "g:" + x)
        log(f"   grupo estéreo {sorted(grp)}: {members}")

    def key_i(m):
        k = i_key[base_metabolite_id(m.id)]
        return uf.find(k) if k.startswith("g:") else k

    def key_g(m):
        return uf.find("g:" + base_metabolite_id(m.id))

    for r in met_rows:
        r["clase"] = key_i(i_base[r["met_iJA1121"]][0])
    cls_size = Counter(uf.find("g:" + b) for b in g_base)
    big = {k: v for k, v in cls_size.items() if v > 1}
    log(f"paso 0: {len(met_rows)} metabolitos base en iJA1121 | rutas: {dict(Counter(r['ruta'] for r in met_rows))}")
    log(f"   traducidos con fórmula sin H distinta: {sum(1 for r in met_rows if r['formula_sin_H_coincide'] == 'no')}")
    log(f"   clases de gapseq con más de un metabolito (unidas por iJA1121): {len(big)}; máximo {max(big.values()) if big else 0}")

    # información por clase, para tokens de cofactor y moneda metabólica
    cls_kegg, cls_names = defaultdict(set), defaultdict(set)
    for b, info in g_info.items():
        c = uf.find("g:" + b)
        cls_kegg[c] |= info["kegg"]
        cls_names[c].add(norm_name(info["name"]))
    for b, ms in i_base.items():
        c = key_i(ms[0])
        cls_kegg[c] |= set().union(*[kegg_of(x) for x in ms])
        cls_names[c].add(norm_name(ms[0].name))

    def token(c):
        for k in cls_kegg[c]:
            if k in COF_KEGG:
                return COF_KEGG[k]
        for n in cls_names[c]:
            for pat, tok in COF_NAME:
                if pat.search(n):
                    return tok
        return None

    tok = {c: token(c) for c in set(cls_kegg) | set(cls_names)}
    cname = {}
    for b, info in g_info.items():
        cname.setdefault(uf.find("g:" + b), info["name"])
    for b, ms in i_base.items():
        cname.setdefault(key_i(ms[0]), re.sub(r"_[ce]$", "", ms[0].name))
    is_h = {c for c in cls_kegg if K_H in cls_kegg[c]}
    is_w = {c for c in cls_kegg if K_W in cls_kegg[c]}
    currency = {c for c in cls_kegg if cls_kegg[c] & CURRENCY_KEGG} | {c for c, t in tok.items() if t in CURRENCY_TOKENS}
    central = {c for c in cls_kegg if cls_kegg[c] & CENTRAL_KEGG}

    # ---------- firmas ----------
    def raw(rxn, keyf):
        acc = defaultdict(float)
        for m, coef in rxn.metabolites.items():
            acc[(keyf(m), COMP[m.compartment])] += coef
        acc = {k: v for k, v in acc.items() if abs(v) > 1e-9 and k[0] not in is_w}
        if len({c for _, c in acc}) <= 1:
            acc = {k: v for k, v in acc.items() if k[0] not in is_h}
        return acc

    def normalize(acc):
        if not acc:
            return None
        items = sorted(acc.items())
        s = items[0][1]
        return tuple((k, round(v / s, 4)) for k, v in items)

    def cof_sig(acc):
        acc2 = defaultdict(float)
        for (c, comp), v in acc.items():
            if c in is_h:
                continue
            acc2[(tok.get(c) or c, comp)] += v
        acc2 = {k: v for k, v in acc2.items() if abs(v) > 1e-9}
        if len(acc2) != len([1 for (c, _) in acc if c not in is_h]):
            return None  # hubo cancelación (por ejemplo, ATP + GDP <-> ADP + GTP): no se usa la capa 2
        return normalize(acc2)

    def main_mets(acc):
        return {(c, comp) for (c, comp) in acc if c not in currency}

    models = {"iJA1121": (i, key_i), "gapseq": (g, key_g)}
    inv = {(r["modelo"], r["reaccion"]): r for r in csv.DictReader(open(INVENTORY, encoding="utf-8"), delimiter="\t")}
    tr = {r["gen_gapseq"]: r["locus_tag"] for r in csv.DictReader(open(GENE_MAP, encoding="utf-8"), delimiter="\t") if r["locus_tag"]}
    genes_model = {"iJA1121": {x.id for x in i.genes if VALID_IJA_GENE.match(x.id)}, "gapseq": set(tr.values())}

    R = {}  # (modelo, id) -> info
    for mn, (m, keyf) in models.items():
        boundary = set(m.boundary)
        for r in m.reactions:
            cat = reaction_category(m, r) if r in boundary or r.objective_coefficient or r.id in ("bio1", "biomass") \
                else ("transporte" if len({x.compartment for x in r.metabolites}) > 1 else "interna")
            if cat == "biomasa":
                continue
            acc = raw(r, keyf) if cat in ("interna", "transporte") else {}
            genes = ({x.id for x in r.genes if VALID_IJA_GENE.match(x.id)} if mn == "iJA1121"
                     else {tr[x.id] for x in r.genes if x.id in tr})
            info = {"modelo": mn, "id": r.id, "rxn": r, "cat": cat, "acc": acc, "genes": genes, "ec": parse_ec(r),
                    "sig": normalize(acc), "cof": cof_sig(acc) if acc else None, "main": main_mets(acc),
                    "central": len({c for c, _ in main_mets(acc) if c in central}) >= 2}
            if cat in ("intercambio", "demanda", "sumidero"):
                info["exmet"] = keyf(list(r.metabolites)[0])
            R[(mn, r.id)] = info
    log(f"reacciones consideradas (sin biomasa): iJA1121 {sum(1 for k in R if k[0] == 'iJA1121')}, "
        f"gapseq {sum(1 for k in R if k[0] == 'gapseq')}")

    pairs = []

    def add_pair(a, b, layer, extra=""):
        sg = sorted(a["genes"] & b["genes"])
        se = sorted(a["ec"] & b["ec"])
        ma, mb = a["main"], b["main"]
        jac = len(ma & mb) / len(ma | mb) if ma | mb else ""
        pairs.append({"capa": layer, "iJA1121": a["id"], "gapseq": b["id"], "categoria": a["cat"],
                      "genes_compartidos": ";".join(sg), "ec_compartidos": ";".join(se),
                      "jaccard_principales": round(jac, 3) if jac != "" else "", "diferencia": extra,
                      "central": "si" if a["central"] or b["central"] else "no",
                      "subsistema_iJA1121": a["rxn"].subsystem, "ruta_gapseq": b["rxn"].subsystem,
                      "ecuacion_iJA1121": a["rxn"].build_reaction_string(use_metabolite_names=True),
                      "ecuacion_gapseq": b["rxn"].build_reaction_string(use_metabolite_names=True)})

    I = [v for k, v in R.items() if k[0] == "iJA1121"]
    G = [v for k, v in R.items() if k[0] == "gapseq"]

    # intercambios, demandas y sumideros: por metabolito
    gx = defaultdict(list)
    for b in G:
        if "exmet" in b:
            gx[b["exmet"]].append(b)
    for a in I:
        if "exmet" in a:
            for b in gx.get(a["exmet"], []):
                add_pair(a, b, "intercambio")

    # capas 1 y 2
    by_sig, by_cof = defaultdict(list), defaultdict(list)
    for b in G:
        if b["sig"]:
            by_sig[b["sig"]].append(b)
        if b["cof"]:
            by_cof[b["cof"]].append(b)
    matched12 = set()
    for a in I:
        if not a["sig"]:
            continue
        hit1 = by_sig.get(a["sig"], [])
        for b in hit1:
            add_pair(a, b, "1")
            matched12 |= {("iJA1121", a["id"]), ("gapseq", b["id"])}
        if a["cof"]:
            for b in by_cof.get(a["cof"], []):
                if b in hit1:
                    continue
                ka = {k for k in a["acc"]}
                kb = {k for k in b["acc"]}
                diff = sorted({tok.get(c) or ("H+" if c in is_h else c) for c, _ in ka ^ kb})
                names = sorted({cname.get(c, c) for c, _ in ka ^ kb})
                add_pair(a, b, "2", (";".join(diff) + " | " + ";".join(names)) if diff else "coeficiente_H+")
                matched12 |= {("iJA1121", a["id"]), ("gapseq", b["id"])}

    # capas 3 y 4: candidatos por gen o EC
    g_by_gene, g_by_ec = defaultdict(set), defaultdict(set)
    for b in G:
        if b["sig"]:
            for x in b["genes"]:
                g_by_gene[x].add(b["id"])
            for e in b["ec"]:
                g_by_ec[e].add(b["id"])
    cand4 = []
    for a in I:
        if not a["sig"]:
            continue
        cand = set().union(*[g_by_gene[x] for x in a["genes"]], *[g_by_ec[e] for e in a["ec"]]) if (a["genes"] or a["ec"]) else set()
        for gid in cand:
            b = R[("gapseq", gid)]
            if ("iJA1121", a["id"]) in matched12 and ("gapseq", gid) in matched12:
                continue
            if b["sig"] in (a["sig"],) or (a["cof"] and b["cof"] == a["cof"]):
                continue
            ma, mb = a["main"], b["main"]
            jac = len(ma & mb) / len(ma | mb) if ma | mb else 0.0
            share_g, share_e = bool(a["genes"] & b["genes"]), bool(a["ec"] & b["ec"])
            if jac >= JACCARD_MIN and (share_g or share_e):
                add_pair(a, b, "3")
            elif share_g and share_e:
                cand4.append((a, b, jac))
    matched123 = matched12 | {(s, p[s]) for p in pairs if p["capa"] == "3" for s in ("iJA1121", "gapseq")}
    for a, b, jac in cand4:
        if jac > 0 and ("iJA1121", a["id"]) not in matched123 and ("gapseq", b["id"]) not in matched123:
            add_pair(a, b, "4")
        else:
            add_pair(a, b, "enzima")

    # cambio D: excepciones manuales (se aplican antes y después de la capa 4s)
    seen, done = set(), set()

    def apply_exceptions():
        # se aplica a cada fila (una misma pareja puede aparecer en varias capas), salvo a las de tipo enzima
        for p in pairs:
            k = (p["iJA1121"], p["gapseq"])
            if k in EXCEPCIONES and id(p) not in done and p["capa"] != "enzima":
                new, why = EXCEPCIONES[k]
                p["diferencia"] = f"capa original {p['capa']}; {why}" + (f" [{p['diferencia']}]" if p["diferencia"] else "")
                p["capa"] = new
                seen.add(k)
                done.add(id(p))

    apply_exceptions()

    # ---------- capa 4s: suma de dos reacciones ----------
    def finalize(acc):
        acc = {k: v for k, v in acc.items() if abs(v) > 1e-9 and k[0] not in is_w}
        if len({c for _, c in acc}) <= 1:
            acc = {k: v for k, v in acc.items() if k[0] not in is_h}
        return acc

    def tok_acc(acc):
        acc2 = defaultdict(float)
        for (c, comp), v in acc.items():
            if c not in is_h:
                acc2[(tok.get(c) or c, comp)] += v
        acc2 = {k: v for k, v in acc2.items() if abs(v) > 1e-9}
        return acc2 if len(acc2) == len([1 for (c, _) in acc if c not in is_h]) else None

    def comb(a, b, s):
        out = defaultdict(float, a)
        for k, v in b.items():
            out[k] += s * v
        return finalize(out)

    def main_of(acc, conv):
        return {(c, comp) for (c, comp) in acc if (conv.get(c, c) if conv else c) not in currency}

    paired = {(s, p[s]) for p in pairs if p["capa"] not in ("enzima", "rechazada") for s in ("iJA1121", "gapseq")}
    views = {}
    for mode in ("exacta", "cofactor"):
        acc_of, idx_sig, idx_main = {}, defaultdict(set), defaultdict(set)
        inv_tok = {}
        for k, v in R.items():
            if v["cat"] not in ("interna", "transporte") or not v["sig"]:
                continue
            acc = v["acc"] if mode == "exacta" else tok_acc(v["acc"])
            if not acc:
                continue
            acc_of[k] = acc
            idx_sig[(k[0], normalize(finalize(acc)))].add(k)
            for mm in v["main"]:
                idx_main[(k[0], mm)].add(k)
        views[mode] = (acc_of, idx_sig, idx_main)
    found = {}
    for k, v in R.items():
        if k in paired or v["cat"] not in ("interna", "transporte") or not v["sig"]:
            continue
        me, other = k[0], ("gapseq" if k[0] == "iJA1121" else "iJA1121")
        for mode in ("exacta", "cofactor"):
            acc_of, idx_sig, idx_main = views[mode]
            X = acc_of.get(k)
            if not X:
                continue
            hit = None
            for side, target in ((other, other), (me, other)):  # (i) Y en el otro modelo; (ii) Y en el mismo
                cands = set().union(*[idx_main[(side, mm)] for mm in v["main"]]) - {k} if v["main"] else set()
                for y in sorted(cands):
                    Y = acc_of.get(y)
                    if not Y:
                        continue
                    for s in (1, -1):
                        res = comb(X, Y, -s) if side == other else comb(X, Y, s)
                        if not res:
                            continue
                        cancelled = {mm for mm in set(X) | set(Y) if mm not in res} - set(res)
                        if not any(c not in currency for c, _ in cancelled):
                            continue
                        for z in sorted(idx_sig.get((target, normalize(res)), set()) - {y}):
                            if not (R[z]["main"] & v["main"]):
                                continue
                            if not (v["genes"] & R[y]["genes"] & R[z]["genes"]):
                                continue  # las tres reacciones deben compartir un gen
                            hit = (side == other, y, z, s)
                            break
                        if hit:
                            break
                    if hit:
                        break
                if hit:
                    break
            if hit:
                found[k] = (mode,) + hit
                break
    n_i = n_ii = 0
    for k, (mode, is_i, y, z, s) in sorted(found.items()):
        X = R[k]
        sign = "+" if s == 1 else "-"
        if is_i:
            n_i += 1
            desc = f"suma ({mode}): {X['id']} = {y[1]} {sign} {z[1]}"
            partners_other = [y, z]
        else:
            n_ii += 1
            desc = f"suma ({mode}): {X['id']} {sign} {y[1]} = {z[1]}"
            partners_other = [z]
        for o in partners_other:
            a, b = (X, R[o]) if X["modelo"] == "iJA1121" else (R[o], X)
            add_pair(a, b, "4s", desc)
    apply_exceptions()
    for k in EXCEPCIONES:
        if k not in seen:
            log(f"   AVISO: la excepción {k} no corresponde a ninguna pareja")
    log(f"excepciones aplicadas: {len(seen)} de {len(EXCEPCIONES)}")
    log(f"capa 4s: {len(found)} reacciones sin pareja explicadas como suma de dos ({n_i} tipo i, {n_ii} tipo ii); "
        f"modos {dict(Counter(f[0] for f in found.values()))}")
    for k, f in sorted(found.items()):
        log(f"   {k[0]} {k[1]}: {f[0]} {'X=Y±Z' if f[1] else 'X±Y=W'} Y={f[2][1]} {'Z' if f[1] else 'W'}={f[3][1]}")

    # ---------- clasificación por reacción ----------
    rank = {"1": 0, "2": 1, "intercambio": 0, "3": 2, "4": 3, "4s": 3}
    best = {}
    partners = defaultdict(set)
    enzyme_only = set()
    for p in pairs:
        if p["capa"] == "rechazada":
            continue
        if p["capa"] == "enzima":
            enzyme_only |= {("iJA1121", p["iJA1121"]), ("gapseq", p["gapseq"])}
            continue
        for side, other in (("iJA1121", "gapseq"), ("gapseq", "iJA1121")):
            k = (side, p[side])
            partners[k].add(p[other])
            if k not in best or rank[p["capa"]] < rank[best[k]]:
                best[k] = p["capa"]
    label = {"4s": "agrupacion_distinta", "1": "compartida", "intercambio": "compartida", "2": "compartida_dif_cofactor", "3": "probable",
             "4": "agrupacion_distinta"}
    cls_rows = []
    for (mn, rid), v in R.items():
        k = (mn, rid)
        if v["cat"] in ("interna", "transporte") and not v["sig"]:
            clase = "sin_firma"
        elif k in best:
            clase = label[best[k]]
        else:
            clase = "solo_iJA1121" if mn == "iJA1121" else "solo_gapseq"
        other = "gapseq" if mn == "iJA1121" else "iJA1121"
        cls_rows.append({"modelo": mn, "reaccion": rid, "nombre": v["rxn"].name, "categoria": v["cat"], "clase": clase,
                         "capa": best.get(k, ""), "parejas": ";".join(sorted(partners[k])[:10]),
                         "n_parejas": len(partners[k]),
                         "enzima_compartida": "si" if clase.startswith("solo_") and k in enzyme_only else "", "central": "si" if v["central"] else "no",
                         "subsistema": v["rxn"].subsystem, "ec": ";".join(sorted(v["ec"])),
                         "gapfill": inv.get(("gapseq_DSM319", rid), {}).get("gapfill", "") if mn == "gapseq" else "",
                         "n_genes": len(v["genes"]), "genes_en_otro_modelo": len(v["genes"] & genes_model[other]),
                         "ecuacion": v["rxn"].build_reaction_string(use_metabolite_names=True)})

    # ---------- resúmenes ----------
    summary = []
    for mn in ("iJA1121", "gapseq"):
        for cat in ("interna", "transporte", "intercambio", "demanda", "sumidero"):
            c = Counter(r["clase"] for r in cls_rows if r["modelo"] == mn and r["categoria"] == cat)
            for clase, n in sorted(c.items()):
                summary.append({"modelo": mn, "categoria": cat, "clase": clase, "n": n})
        c = Counter(r["clase"] for r in cls_rows if r["modelo"] == mn)
        for clase, n in sorted(c.items()):
            summary.append({"modelo": mn, "categoria": "TOTAL", "clase": clase, "n": n})
            log(f"{mn:8s} {clase:26s} {n}")
    for layer, n in sorted(Counter(p["capa"] for p in pairs).items()):
        summary.append({"modelo": "parejas", "categoria": "capa", "clase": layer, "n": n})
        log(f"parejas capa {layer}: {n}")
    # exclusivas de gapseq: gap-filling y genes
    go = [r for r in cls_rows if r["modelo"] == "gapseq" and r["clase"] == "solo_gapseq"]
    io = [r for r in cls_rows if r["modelo"] == "iJA1121" and r["clase"] == "solo_iJA1121"]
    for name, rows in (("solo_gapseq", go), ("solo_iJA1121", io)):
        d = {"sin_genes": sum(1 for r in rows if r["n_genes"] == 0),
             "enzima_compartida": sum(1 for r in rows if r["enzima_compartida"] == "si"),
             "con_gen_presente_en_otro_modelo": sum(1 for r in rows if r["genes_en_otro_modelo"] > 0),
             "gapfill": sum(1 for r in rows if r["gapfill"] == "si")}
        for kk, n in d.items():
            summary.append({"modelo": name, "categoria": "descripcion", "clase": kk, "n": n})
        log(f"{name}: {len(rows)} | {d}")

    # por subsistema (iJA1121: subsistema del autor; gapseq: ruta MetaCyc, '' si no tiene)
    bysub = Counter((r["modelo"], r["subsistema"] or "(sin subsistema)", r["clase"]) for r in cls_rows)
    sub_rows = [{"modelo": a, "subsistema": b, "clase": c, "n": n} for (a, b, c), n in sorted(bysub.items())]

    # ---------- control con V1 ----------
    incl = defaultdict(lambda: {"iJA1121": set(), "gapseq": set()})
    for r in csv.DictReader(open(V1_PROPOSAL, encoding="utf-8"), delimiter="\t"):
        if r["decision_propuesta"] == "incluir" and not r["reaccion"].startswith(("Re_", "EX_")):
            incl[r["n_tabla3"]]["iJA1121" if r["modelo"] == "iJA1121" else "gapseq"].add(r["reaccion"])
    pairset = {(p["iJA1121"], p["gapseq"]): p["capa"] for p in pairs}
    ctrl_rows, n_ok, n_tot = [], 0, 0
    for n, d in sorted(incl.items(), key=lambda x: int(x[0])):
        for a in sorted(d["iJA1121"]):
            hits = sorted((b, pairset[(a, b)]) for b in d["gapseq"] if (a, b) in pairset)
            others = sorted(partners[("iJA1121", a)] - d["gapseq"])
            ok = any(c in ("1", "2", "3") for _, c in hits)
            n_tot += 1
            n_ok += ok
            ctrl_rows.append({"n_tabla3": n, "iJA1121": a, "recuperada": "si" if ok else "no",
                              "parejas_en_V1": ";".join(f"{b}(capa {c})" for b, c in hits),
                              "gapseq_V1": ";".join(sorted(d["gapseq"])), "otras_parejas_P6": ";".join(others[:8]),
                              "clase_P6": next((r["clase"] for r in cls_rows if r["modelo"] == "iJA1121" and r["reaccion"] == a), "")})
    log(f"control V1: {n_ok}/{n_tot} reacciones de iJA1121 incluidas en V1 tienen pareja (capas 1-3) con una reacción "
        f"de gapseq incluida en la misma conversión")
    for r in ctrl_rows:
        if r["recuperada"] == "no":
            log(f"   no recuperada: conversión {r['n_tabla3']} {r['iJA1121']} | V1 gapseq {r['gapseq_V1']} | P6 {r['otras_parejas_P6']}")

    # ---------- revisión ----------
    review = []
    for layer in ("1", "2", "3"):
        lp = [p for p in pairs if p["capa"] == layer]
        for p in rnd.sample(lp, min(SAMPLE_N, len(lp))):
            review.append({"motivo": f"muestra_capa{layer}", **p})
    review += [{"motivo": "capa4", **p} for p in pairs if p["capa"] == "4"]
    review += [{"motivo": "capa4s", **p} for p in pairs if p["capa"] == "4s"]
    review += [{"motivo": "central_pareja", **p} for p in pairs if p["central"] == "si" and p["capa"] in ("1", "2", "3")]
    review_unp = [r for r in cls_rows if r["central"] == "si" and r["clase"].startswith("solo_")]
    log(f"revisión: {len(review)} filas de parejas + {len(review_unp)} reacciones centrales sin pareja")

    pfields = ["capa", "iJA1121", "gapseq", "categoria", "central", "genes_compartidos", "ec_compartidos",
               "jaccard_principales", "diferencia", "subsistema_iJA1121", "ruta_gapseq", "ecuacion_iJA1121", "ecuacion_gapseq"]
    write_tsv(TABLES / "p6_metabolite_mapping.tsv", met_rows, list(met_rows[0].keys()))
    write_tsv(TABLES / "p6_reaction_pairs.tsv", pairs, pfields)
    write_tsv(TABLES / "p6_reaction_classification.tsv", cls_rows, list(cls_rows[0].keys()))
    write_tsv(TABLES / "p6_summary.tsv", summary, ["modelo", "categoria", "clase", "n"])
    write_tsv(TABLES / "p6_by_subsystem.tsv", sub_rows, ["modelo", "subsistema", "clase", "n"])
    write_tsv(TABLES / "p6_control_V1.tsv", ctrl_rows, list(ctrl_rows[0].keys()))
    write_tsv(TABLES / "p6_review_pairs.tsv", review, ["motivo"] + pfields)
    write_tsv(TABLES / "p6_review_central_unpaired.tsv", review_unp, list(cls_rows[0].keys()))
    log.save()


if __name__ == "__main__":
    main()
