#!/usr/bin/env python3
"""Fase de verificación del protocolo de presencia/ausencia: cadenas, loci, evidencias E1-E5 y clases.

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I -B \
        results/genome_comparison/presence_absence_verification/scripts/03_classify.py

Reutiliza sin cambios, por importación, las funciones de lectura del piloto
(pilot_presence_absence/scripts/03_analyze.py): load_features, read_hsps, load_blastn, overlap,
union_len. No escribe nada en el directorio del piloto (sys.dont_write_bytecode = True).

Reglas acordadas (resumen; detalle en reports/verification_protocol.md)
---------------------------------------------------------------------
Coordenadas 1-based inclusivas. "Sentido de transcripción": en la hebra -, se invierten las coordenadas.
E1  Ruido de HSP = máximo bitscore de un HSP de las 10 permutaciones de la proteína.
    Ruido de cadena = máxima suma de cadena obtenida con el MISMO constructor sobre los HSP de las 10
    permutaciones. Cadena "sobre_ruido" si suma > ruido_cadena + MARGIN (P3 = 10 bits, fijado);
    "banda" si ruido_cadena < suma <= ruido_cadena + MARGIN; "bajo_ruido" si suma <= ruido_cadena.
E2  Cadenas: por replicón y hebra; todos los HSP (E <= 10) son elegibles. i -> j compatibles si
    qstart_i < qstart_j, qend_i < qend_j, solape de consulta <= 20 % del HSP más corto (P6),
    j empieza y termina después de i en el sentido de transcripción y hueco genómico <= 3 x qlen nt (P5).
    Programación dinámica hacia delante y hacia atrás; para cada HSP, la mejor cadena que lo contiene.
    Empates: predecesor/sucesor de menor índice en el orden total. Solo se eliminan cadenas idénticas.
    Huella = unión de los intervalos genómicos alineados de sus HSP (sin huecos entre HSP).
    d = G_s - 3 G_q en cada unión: descriptor, no criterio.
E3  Intervalo entre anclas: socios de las CDS RBH más próximas a cada lado del gen de origen, en el mismo
    replicón destino y a <= 100 kb (P9); intervalo entre ambos socios, sin incluirlos.
    Proyección BLASTn: piezas proyectadas contiguas por replicón y hebra esperada (hebra del gen de origen
    x orientación del HSP megablast).
    Cadena en el locus correspondiente si |I_cadena ∩ I| / min(|I_cadena|, |I|) > 0.5 con el intervalo
    entre anclas o con alguna pieza de proyección (mismo replicón y, para la proyección, hebra coherente).
E4  Todas las features solapadas con la huella; cuenta si solape >= 20 % de la huella (P7).
E5  Loci no transitivos con cadenas fundadoras (solape > 50 % del más corto con la fundadora);
    P11: patrón_multicopia si >= 3 loci con fundadora sobre_ruido y suma >= 80 % de la fundadora principal;
    duplicados exactos en el origen.
Clase 3: todas las fundadoras sobre el ruido fuera del locus en CDS de socios RBH de otras proteínas; si no, 4.
Marcas de revisión añadidas el 2026-11-07: mejor_cadena_global_fuera_del_locus (clase 1) y
homólogo_fuera_no_ocupado (clase 2: fundadora sobre el ruido fuera del intervalo, no ocupada por otro socio RBH).
Clases: 0 no evaluable; 1 correspondencia en el locus (1a/1b/1c); 2 sin señal detectable en el locus;
3 homólogo solo en otro locus; 4 no concluyente.
"""
import csv
import hashlib
import importlib.util
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
from Bio import SeqIO  # noqa: E402

V = Path("results/genome_comparison/presence_absence_verification")
T = V / "tables"
PILOT = Path("results/genome_comparison/pilot_presence_absence")
_spec = importlib.util.spec_from_file_location("pilot_analyze", PILOT / "scripts/03_analyze.py")
pilot = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pilot)

# ------------------------------------------------------------------ parámetros (acordados)
NPERM = 10            # P1
MARGIN = 10.0         # P3: bits sobre el ruido de cadena (fijado el 2026-11-07 tras la sensibilidad de la verificación)
GAP_FACTOR = 3        # P5: hueco genómico <= 3 x qlen nt entre HSP consecutivos
QOV_MAX = 0.20        # P6: solape de consulta <= 20 % del HSP más corto
FEAT_MIN = 0.20       # P7: una feature cuenta si cubre >= 20 % de la huella alineada
CDS_1A_MIN = 0.50     # P8: la CDS de 1a cubre >= 50 % de la huella
MAJORITY = 0.5        # solape > 50 % del intervalo más corto (proyección, anclas, loci)
FLANK_MAX = 100_000   # P9
MULTI_MIN = 3         # P11: número mínimo de loci
MULTI_REL = 0.80      # P11: suma de la fundadora >= 80 % de la del locus principal (umbral operativo)
COV_PARTIAL = 50.0    # P12
SHORT = 100           # P13
MARGINS_SENS = (0.0, 5.0, 10.0, 15.0, 20.0)  # solo para evaluar P3; no cambia la clasificación
CHROM_NBRC = "CP035094.1"
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
FAA = {"NBRC": "data/genomes/NBRC_15308/protein.faa",
       "DSM": "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/protein.faa"}
OUTFILES = ["hsp.tsv", "chains.tsv", "chain_features.tsv", "noise.tsv", "proteins.tsv", "controls_check.tsv",
            "known_cases_check.tsv", "pilot_comparison.tsv", "margin_sensitivity.tsv", "summary.tsv",
            "regression_hsp_vs_pilot.tsv"]

# Casos documentados del piloto y expectativa registrada antes de la ejecución (revisión del protocolo).
KNOWN = {
    "QCY26928.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "QCY26362.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "ADF38047.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "ADF40243.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "ADF40127.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "ADF39721.1": ("1b", "", "ORF no anotado en posición sinténica"),
    "ADF38315.1": ("1b", "solo_CDS_hebra_opuesta", "regla de solape P7 (roza CDS en hebra opuesta)"),
    "QCY28252.1": ("1c", "", "pseudogén BMD_2946 con cambio de marco"),
    "QCY25294.1": ("1c", "", "dos CDS (BMD_2310/BMD_2309) en una cadena"),
    "ADF39703.1": ("1c", "", "pseudogén EQG57_15225 sin cambio de marco (regla pseudo -> 1c)"),
    "ADF40603.1": ("1c", "", "probable 1c (marcos 1/3); antes dependiente de SEG"),
    "QCY26563.1": ("1a", "", "control con dos copias; el socio debe estar entre las cadenas del locus"),
    "ADF38613.1": ("1a", "", "control con anclas incoherentes; rescate por proyección"),
    "QCY24790.1": ("3|2", "", "homólogo en otro locus; nunca 1"),
    "QCY25951.1": ("2", "homólogos_en_otros_loci", "contexto conservado sin señal; copias en otro lugar"),
    "QCY25762.1": ("2", "", "intervalo coherente sin señal"),
    "QCY28593.1": ("0", "", "GerKB, plásmido NBRC frente a DSM (control plasmídico)"),
    "ADF38603.1": ("1a", "patrón_multicopia", "GerKB, lado DSM (socio en plásmido NBRC)"),
    "QCY24758.1": ("", "duplicado_en_origen", "idéntica a QCY28565.1 (cromosoma)"),
    "QCY28565.1": ("0", "duplicado_en_origen", "idéntica a QCY24758.1 (plásmido)"),
}


# ------------------------------------------------------------------ utilidades
def merge(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def ivl_len(ivs):
    return sum(b - a + 1 for a, b in ivs)


def ivl_overlap(A, B):
    return sum(pilot.overlap(a0, a1, b0, b1) for a0, a1 in A for b0, b1 in B)


def tkey(h):
    """Inicio y fin en el sentido de la transcripción."""
    return (h["slo"], h["shi"]) if h["strand"] == 1 else (-h["shi"], -h["slo"])


def tpos(x, strand, slen):
    return x if strand == 1 else slen - x + 1


# ------------------------------------------------------------------ E2: cadenas por programación dinámica
def build_chains(hsps, qlen):
    """Devuelve cadenas (listas de HSP en orden de transcripción) únicas; cada HSP está en >= 1 cadena."""
    chains = []
    by = defaultdict(list)
    for h in hsps:
        by[(h["acc"], h["strand"])].append(h)
    for key in sorted(by):
        hs = sorted(by[key], key=lambda h: (tkey(h)[0], h["qstart"], h["qend"], -h["bitscore"], h["idx"]))
        n = len(hs)
        ok = [[False] * n for _ in range(n)]
        for i in range(n):
            a = hs[i]
            la = a["qend"] - a["qstart"] + 1
            sa, ea = tkey(a)
            for j in range(i + 1, n):
                b = hs[j]
                if not (a["qstart"] < b["qstart"] and a["qend"] < b["qend"]):
                    continue
                lb = b["qend"] - b["qstart"] + 1
                if max(0, a["qend"] - b["qstart"] + 1) > QOV_MAX * min(la, lb):
                    continue
                sb, eb = tkey(b)
                if not (sb > sa and eb > ea):
                    continue
                if sb - ea - 1 > GAP_FACTOR * qlen:
                    continue
                ok[i][j] = True
        F, pred = [h["bitscore"] for h in hs], [-1] * n
        for j in range(n):
            for i in range(j):  # orden ascendente: en empate se conserva el de menor índice
                if ok[i][j] and F[i] + hs[j]["bitscore"] > F[j]:
                    F[j], pred[j] = F[i] + hs[j]["bitscore"], i
        B, succ = [h["bitscore"] for h in hs], [-1] * n
        for i in range(n - 1, -1, -1):
            for j in range(i + 1, n):
                if ok[i][j] and B[j] + hs[i]["bitscore"] > B[i]:
                    B[i], succ[i] = B[j] + hs[i]["bitscore"], j
        seen = set()
        for h in range(n):
            path, k = [], h
            while k != -1:
                path.append(k)
                k = pred[k]
            path.reverse()
            k = succ[h]
            while k != -1:
                path.append(k)
                k = succ[k]
            tup = tuple(hs[k]["idx"] for k in path)
            if tup in seen:
                continue
            seen.add(tup)
            chains.append([hs[k] for k in path])
    return chains


def chain_record(ch, qlen, slen):
    ids = {h["idx"] for h in ch}
    if len(ids) != len(ch):
        sys.exit("ERROR: HSP repetido dentro de una cadena")
    aligned = merge([(h["slo"], h["shi"]) for h in ch])
    entre = solape = 0
    juncs = []
    for a, b in zip(ch, ch[1:]):
        g = tkey(b)[0] - tkey(a)[1] - 1
        if g >= 0:
            entre += g
        else:
            solape += -g
        gq = b["qstart"] - a["qend"] - 1
        gs = tpos(b["sstart"], b["strand"], slen) - tpos(a["send"], a["strand"], slen) - 1
        juncs.append(f"d={gs - 3 * gq}(Gs={gs};Gq={gq};marcos {a['sframe']}>{b['sframe']})")
    return dict(hsps=ch, ids=sorted(ids), rep=ch[0]["acc"], strand=ch[0]["strand"],
                score=round(sum(h["bitscore"] for h in ch), 1), best_hsp=max(h["bitscore"] for h in ch),
                best_pident=max(ch, key=lambda h: h["bitscore"])["pident"],
                aligned=aligned, aligned_len=ivl_len(aligned), nt_entre=entre, nt_solape=solape,
                lo=min(h["slo"] for h in ch), hi=max(h["shi"] for h in ch),
                qcov=round(100 * pilot.union_len([(h["qstart"], h["qend"]) for h in ch]) / qlen, 1),
                frames=sorted({h["sframe"] for h in ch}), stops=sum(h["stops"] for h in ch),
                junctions="; ".join(juncs))


def max_chain_score(hsps):
    if not hsps:
        return 0.0
    return max(round(sum(h["bitscore"] for h in ch), 1) for ch in build_chains(hsps, hsps[0]["qlen"]))


# ------------------------------------------------------------------ E3: contexto
def anchor_interval(order, genes_tgt, v3, strain, gene):
    lst = order[gene["replicon"]]
    idx = next(i for i, g in enumerate(lst) if g["protein_id"] == gene["protein_id"])

    def find(step):
        i = idx + step
        while 0 <= i < len(lst):
            r = v3.get((strain, lst[i]["protein_id"]))
            if r and r["socio_RBH_A_forward"]:
                return lst[i], r["socio_RBH_A_forward"]
            i += step
        return None, None
    left, lp = find(-1)
    right, rp = find(1)
    info = dict(izq=f"{left['protein_id']}->{lp}" if left else "", der=f"{right['protein_id']}->{rp}" if right else "",
                interval=None, motivo="")
    if not (left and right):
        info["motivo"] = "falta un ancla RBH en el replicón de origen"
        return info
    a, b = genes_tgt.get(lp), genes_tgt.get(rp)
    if a is None or b is None:
        info["motivo"] = "socio de ancla sin CDS en el GBFF destino"
        return info
    if a["replicon"] != b["replicon"]:
        info["motivo"] = "anclas en replicones distintos"
        return info
    span = max(a["end"], b["end"]) - min(a["start"], b["start"]) + 1
    if span > FLANK_MAX:
        info["motivo"] = f"anclas separadas {span} nt (> {FLANK_MAX})"
        return info
    first, second = sorted((a, b), key=lambda g: (g["start"], g["end"]))
    info["interval"] = (a["replicon"], first["end"] + 1, second["start"] - 1)  # entre anclas, sin incluirlas
    info["span"] = span
    return info


def projection_pieces(rows, gene):
    rep, g0, g1 = gene["replicon"], gene["start"], gene["end"]
    cov, raw = [], defaultdict(list)
    for r in rows:
        if r["q"] != rep:
            continue
        a, b = max(g0, r["qs"]), min(g1, r["qe"])
        if a > b:
            continue
        cov.append((a, b))
        if r["ss"] <= r["se"]:
            t0, t1, ori = r["ss"] + (a - r["qs"]), r["ss"] + (b - r["qs"]), 1
        else:
            t0, t1, ori = r["ss"] - (b - r["qs"]), r["ss"] - (a - r["qs"]), -1
        raw[(r["s"], gene["strand"] * ori)].append((min(t0, t1), max(t0, t1)))
    pieces = [(rep_t, st, iv) for (rep_t, st), ivs in sorted(raw.items()) for iv in merge(ivs)]
    frac = 100 * pilot.union_len(cov) / (g1 - g0 + 1) if cov else 0.0
    return frac, pieces


def majority(aligned, aligned_len, iv):
    L = iv[1] - iv[0] + 1
    if L <= 0 or aligned_len <= 0:
        return 0.0, 0.0, False
    ov = ivl_overlap(aligned, [iv])
    return ov / aligned_len, ov / L, ov / min(aligned_len, L) > MAJORITY


# ------------------------------------------------------------------ E4: features
def chain_features(c, feats_t):
    out = []
    for f in feats_t.get(c["rep"], []):
        if f["end"] < c["lo"] or f["start"] > c["hi"]:
            continue
        ov = ivl_overlap(c["aligned"], f["parts"])
        if ov == 0:
            continue
        flen = sum(e - s + 1 for s, e in f["parts"])
        out.append(dict(f=f, ov=ov, frac_chain=ov / c["aligned_len"], frac_feat=ov / flen,
                        same=(f["strand"] == c["strand"]), counted=ov / c["aligned_len"] >= FEAT_MIN))
    return out


# ------------------------------------------------------------------ clasificación
def label(clase, sub):
    """Etiqueta combinada: el subtipo (1a/1b/1c/1_indeterminado) para la clase 1; la clase en los demás casos."""
    return sub if clase == "1" else clase


def status(score, noise, margin):
    return "sobre_ruido" if score > noise + margin else ("banda" if score > noise else "bajo_ruido")


def assign_loci(chains):
    """Loci no transitivos: fundadora = cadena de mayor suma aún no asignada (empate: menor coordenada, id)."""
    loci = []
    for c in sorted(chains, key=lambda c: (-c["score"], c["lo"], c["id"])):
        best, bo = None, 0.0
        for L in loci:
            fd = L["founder"]
            if fd["rep"] != c["rep"] or fd["strand"] != c["strand"]:
                continue
            ov = ivl_overlap(fd["aligned"], c["aligned"])
            r = ov / min(fd["aligned_len"], c["aligned_len"])
            if r > MAJORITY and r > bo:
                best, bo = L, r
        if best is None:
            best = dict(id=len(loci) + 1, founder=c, members=[])
            loci.append(best)
        best["members"].append(c)
        c["locus"] = best["id"]
    return loci


def classify(p, chains, loci, margin):
    """Devuelve (clase, subtipo, motivo, principal) para un margen dado."""
    for c in chains:
        c["_st"] = status(c["score"], p["noise_chain"], margin)
    if p["clase0"]:
        return "0", "", "sin replicón comparable: ensamblaje de DSM 319 solo cromosómico", None
    inloc = [c for c in chains if c["in_locus"]]
    sobre = [c for c in inloc if c["_st"] == "sobre_ruido"]
    if sobre:
        pr = min(sobre, key=lambda c: c["id"])
        return "1", subtype(pr), "cadena sobre el ruido en el locus correspondiente", pr
    if any(c["_st"] == "banda" for c in inloc):
        return "4", "", "solo señal cercana al ruido en el locus correspondiente", None
    if p["interval"]:
        return "2", "", "intervalo entre anclas sin cadena por encima del ruido", None
    if p["pieces"]:
        return "4", "", "proyección BLASTn sin cadena por encima del ruido", None
    # Clase 3 (revisión 2026-11-07): TODAS las fundadoras sobre el ruido fuera del locus deben estar en CDS que son
    # socios RBH de otras proteínas; si alguna no lo está, clase 4.
    sig_out = [L["founder"] for L in loci if L["founder"]["_st"] == "sobre_ruido" and not L["founder"]["in_locus"]]
    if sig_out and all(f["occupied_other"] for f in sig_out):
        return "3", "", "locus no evaluable; todas las fundadoras significativas fuera del locus en CDS de socios RBH de otras proteínas", None
    if sig_out:
        return "4", "", "locus no evaluable; alguna fundadora significativa fuera del locus no está en CDS de socio RBH de otra proteína", None
    return "4", "", "sin intervalo, sin proyección y sin homólogos significativos", None


def subtype(c):
    same = [x for x in c["feats"] if x["counted"] and x["same"]]
    cds = [x for x in same if x["f"]["label"] == "CDS"]
    pseudo = [x for x in same if x["f"]["label"].endswith("_pseudo")]
    if len(c["frames"]) > 1 or c["stops"] > 0 or len(cds) >= 2 or pseudo:
        return "1c"
    if len(cds) == 1 and cds[0]["frac_chain"] >= CDS_1A_MIN:
        return "1a"
    if not same:
        return "1b"
    return "1_indeterminado"


def signals_1c(c):
    same = [x for x in c["feats"] if x["counted"] and x["same"]]
    s = []
    if len(c["frames"]) > 1:
        s.append("cambio_de_marco")
    if c["stops"] > 0:
        s.append("parada_interna")
    if sum(x["f"]["label"] == "CDS" for x in same) >= 2:
        s.append("dos_o_más_CDS")
    if any(x["f"]["label"].endswith("_pseudo") for x in same):
        s.append("feature_pseudo")
    return s


def weak_only_1c(c, noise_hsp):
    """True si 1c procede solo de cambio de marco y/o parada en HSP con bitscore <= ruido de HSP."""
    sig = signals_1c(c)
    if not sig or any(x in sig for x in ("dos_o_más_CDS", "feature_pseudo")):
        return False
    strong = [h for h in c["hsps"] if h["bitscore"] > noise_hsp]
    frame_strong = len({h["sframe"] for h in strong}) > 1
    stop_strong = sum(h["stops"] for h in strong) > 0
    return not frame_strong and not stop_strong


# ------------------------------------------------------------------ principal
def main():
    for f in OUTFILES:
        if (T / f).exists():
            sys.exit(f"ERROR: {T / f} ya existe; no se sobrescribe.")
    ctx = {"feats": {}, "genes": {}, "order": {}, "blastn": {}}
    for s in ("NBRC", "DSM"):
        ctx["feats"][s], ctx["genes"][s], ctx["order"][s] = pilot.load_features(s)
        ctx["blastn"][s] = pilot.load_blastn(s)
    v3 = {}
    with open(pilot.V3) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            v3[(r["cepa"], r["protein_id"])] = r
    meta = {}
    with open(V / "inputs/verification_set.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["protein_id"]] = r
    # duplicados exactos en el proteoma de origen completo
    dup = {}
    for s in ("NBRC", "DSM"):
        byh = defaultdict(list)
        for rec in SeqIO.parse(FAA[s], "fasta"):
            byh[hashlib.md5(str(rec.seq).rstrip("*").encode()).hexdigest()].append(rec.id)
        for h, ids in byh.items():
            for pid in ids:
                dup[(s, pid)] = (h, sorted(ids))

    hs_real, hs_perm = {}, {}
    for s in ("NBRC", "DSM"):
        d = f"{s}_to_{OTHER[s]}"
        hs_real[s] = pilot.read_hsps(V / f"alignments/tblastn_{d}.tsv")
        raw = pilot.read_hsps(V / f"alignments/perm_{d}.tsv")
        grp = defaultdict(lambda: defaultdict(list))
        for qid, v in raw.items():
            pid, k = qid.rsplit("__perm", 1)
            grp[pid][k] = v
        hs_perm[s] = grp
        extra = set(hs_real[s]) - set(meta)
        if extra:
            sys.exit(f"ERROR: consultas desconocidas en {d}: {extra}")

    # regresión: HSP de las proteínas del piloto frente a la salida -seg no del piloto
    reg = []
    for s in ("NBRC", "DSM"):
        d = f"{s}_to_{OTHER[s]}"
        old = pilot.read_hsps(PILOT / f"alignments/tblastn_{d}_seg_no.tsv")
        for pid, m in meta.items():
            if m["conjunto"] != "piloto" or m["cepa_origen"] != s:
                continue
            key = lambda h: (h["acc"], h["sstart"], h["send"], h["qstart"], h["qend"], h["bitscore"])
            a, b = sorted(map(key, old.get(pid, []))), sorted(map(key, hs_real[s].get(pid, [])))
            reg.append([pid, s, len(a), len(b), a == b])

    hsp_rows, chain_rows, feat_rows, noise_rows, prot_rows = [], [], [], [], []
    sens = Counter()
    store = {}
    for pid, m in meta.items():
        s, tgt = m["cepa_origen"], OTHER[m["cepa_origen"]]
        qlen = int(m["longitud_aa"])
        gene = ctx["genes"][s][pid]
        hsps = hs_real[s].get(pid, [])
        for i, h in enumerate(hsps):
            h["idx"] = i
        perms = hs_perm[s].get(pid, {})
        per_chain, per_hsp = [], []
        for k in range(NPERM):
            v = perms.get(f"{k:02d}", [])
            for i, h in enumerate(v):
                h["idx"] = i
            per_chain.append(max_chain_score(v))
            per_hsp.append(max((h["bitscore"] for h in v), default=0.0))
        p = dict(noise_chain=max(per_chain), noise_hsp=max(per_hsp),
                 clase0=(s == "NBRC" and m["replicon"] != CHROM_NBRC))
        noise_rows.append([pid, s, m["grupo"], qlen, m["clase_longitud"], p["noise_hsp"], p["noise_chain"],
                           round(p["noise_chain"] - p["noise_hsp"], 1), statistics.median(per_chain),
                           ",".join(f"{x:g}" for x in per_chain), ",".join(f"{x:g}" for x in per_hsp)])
        anc = anchor_interval(ctx["order"][s], ctx["genes"][tgt], v3, s, gene)
        p["interval"] = anc["interval"]
        pfrac, pieces = projection_pieces(ctx["blastn"][s], gene)
        p["pieces"] = pieces
        slen = hsps[0]["slen"] if hsps else 0
        chains = []
        for ch in build_chains(hsps, qlen):
            chains.append(chain_record(ch, qlen, ch[0]["slen"]))
        # id_cadena: suma descendente; empate por el primer índice de HSP de la cadena y luego por la tupla completa
        chains.sort(key=lambda c: (-c["score"], c["hsps"][0]["idx"], tuple(h["idx"] for h in c["hsps"])))
        for i, c in enumerate(chains, 1):
            c["id"] = i
            # E3
            c["in_interval"], c["int_frac_chain"] = False, ""
            if p["interval"] and p["interval"][0] == c["rep"]:
                fc, fi, okk = majority(c["aligned"], c["aligned_len"], p["interval"][1:])
                c["in_interval"], c["int_frac_chain"] = okk, round(fc, 3)
            # pieza de proyección con mayor solape relativo (mismo replicón y hebra coherente)
            c["in_proj"], c["proj_fc"], c["proj_fp"] = False, "", ""
            cand = []
            for rep_t, st, iv in pieces:
                if rep_t != c["rep"] or st != c["strand"]:
                    continue
                fc, fp, okk = majority(c["aligned"], c["aligned_len"], iv)
                cand.append((max(fc, fp), okk, fc, fp))
            if cand:
                _, okk, fc, fp = max(cand)
                c["in_proj"], c["proj_fc"], c["proj_fp"] = okk, round(fc, 3), round(fp, 3)
            c["in_locus"] = c["in_interval"] or c["in_proj"]
            # E4
            c["feats"] = chain_features(c, ctx["feats"][tgt])
            same_cds = [x for x in c["feats"] if x["counted"] and x["same"] and x["f"]["label"] == "CDS"]
            c["occupied_other"] = []
            for x in same_cds:
                r3 = v3.get((tgt, x["f"]["protein_id"]))
                if r3 and r3["socio_RBH_A_forward"] and r3["socio_RBH_A_forward"] != pid:
                    c["occupied_other"].append(f"{x['f']['locus_tag']}({x['f']['protein_id']}<-RBH {r3['socio_RBH_A_forward']})")
            c["cds_ids"] = [x["f"]["protein_id"] for x in same_cds]
        loci = assign_loci(chains)
        hid = defaultdict(list)
        for c in chains:
            for h in c["hsps"]:
                hid[h["idx"]].append(c["id"])
        # descriptor comparte_ADN (>= 1 nt alineado, mismo replicón y hebra)
        for c in chains:
            c["shares"] = [o["id"] for o in chains if o is not c and o["rep"] == c["rep"] and o["strand"] == c["strand"]
                           and ivl_overlap(c["aligned"], o["aligned"]) > 0]
        # sensibilidad del margen (solo evaluación)
        for mg in MARGINS_SENS:
            cl, st, _, _ = classify(p, chains, loci, mg)
            sens[(mg, m["grupo"], label(cl, st))] += 1
        clase, sub, motivo, pr = classify(p, chains, loci, MARGIN)
        for c in chains:
            c["status"] = c["_st"]
        loci_sobre = [L for L in loci if L["founder"]["status"] == "sobre_ruido"]
        flags = []
        n_otros = sum(1 for L in loci_sobre if not L["founder"]["in_locus"])
        if n_otros:
            flags.append("homólogos_en_otros_loci")
        # P11 (revisión 2026-11-07): loci con fundadora sobre el ruido y suma >= 80 % de la fundadora del locus
        # principal (la de mayor suma). Umbral operativo, no biológico.
        top = max((L["founder"]["score"] for L in loci_sobre), default=0.0)
        n_rel = sum(1 for L in loci_sobre if L["founder"]["score"] >= MULTI_REL * top)
        if n_rel >= MULTI_MIN:
            flags.append("patrón_multicopia")
        if clase == "2" and any(not L["founder"]["in_locus"] and not L["founder"]["occupied_other"] for L in loci_sobre):
            flags.append("homólogo_fuera_no_ocupado")
        if clase == "1" and chains and not chains[0]["in_locus"]:
            flags.append("mejor_cadena_global_fuera_del_locus")
        if pr is not None:
            if len(next(L for L in loci if L["id"] == pr["locus"])["members"]) > 1:
                flags.append("varias_cadenas_en_locus")
            if pr["qcov"] < COV_PARTIAL:
                flags.append("cobertura_parcial")
            same = [x for x in pr["feats"] if x["counted"] and x["same"]]
            opp = [x for x in pr["feats"] if x["counted"] and not x["same"] and x["f"]["label"].startswith("CDS")]
            if not same and opp:
                flags.append("solo_CDS_hebra_opuesta")
            if sub == "1c" and weak_only_1c(pr, p["noise_hsp"]):
                flags.append("señal_1c_en_HSP_débil")
        dh, dids = dup[(s, pid)]
        if len(dids) > 1:
            flags.append("duplicado_en_origen")
        if qlen < SHORT:
            flags.append("proteína_corta")
        rev = []
        if sub == "1c":
            rev.append("subtipo_1c")
        if sub == "1_indeterminado":
            rev.append("subtipo_indeterminado")
        if clase == "4":
            rev.append("clase_4")
        if clase == "1":
            rev += [f for f in ("patrón_multicopia", "varias_cadenas_en_locus", "cobertura_parcial",
                                "mejor_cadena_global_fuera_del_locus") if f in flags]
        if "señal_1c_en_HSP_débil" in flags:
            rev.append("señal_1c_en_HSP_débil")
        if "homólogo_fuera_no_ocupado" in flags:
            rev.append("homólogo_fuera_no_ocupado")
        best = chains[0] if chains else None
        row = {k: m[k] for k in ("protein_id", "cepa_origen", "genoma_destino", "replicon", "tipo_replicon", "longitud_aa",
                                 "clase_longitud", "grupo", "conjunto", "categoria_v3", "locus_tag", "product",
                                 "socio_RBH_A_forward")}
        row.update(ruido_hsp=p["noise_hsp"], ruido_cadena=p["noise_chain"], margen=MARGIN, n_hsp=len(hsps),
                   n_cadenas=len(chains), n_cadenas_sobre_ruido=sum(c["status"] == "sobre_ruido" for c in chains),
                   n_loci=len(loci), n_loci_sobre_ruido=len(loci_sobre), n_loci_sobre_ruido_ge80_principal=n_rel,
                   n_loci_sobre_ruido_fuera_del_locus=n_otros,
                   anclas_izq=anc["izq"], anclas_der=anc["der"],
                   intervalo_anclas=f"{p['interval'][0]}:{p['interval'][1]}-{p['interval'][2]}" if p["interval"] else anc["motivo"],
                   proyeccion_frac_gen_pct=round(pfrac, 1),
                   proyeccion_piezas=";".join(f"{r}:{a}-{b}({'+' if st == 1 else '-'})" for r, st, (a, b) in pieces[:6])
                   + (f";(+{len(pieces) - 6})" if len(pieces) > 6 else ""),
                   estado_contexto=("no_evaluable" if p["clase0"] else "intervalo_anclas" if p["interval"]
                                    else "solo_proyeccion" if pieces else "no_identificable"),
                   clase=clase, subtipo=sub, motivo_clase=motivo,
                   cadena_principal=pr["id"] if pr else "", principal_suma=pr["score"] if pr else "",
                   principal_qcov=pr["qcov"] if pr else "", principal_marcos=",".join(map(str, pr["frames"])) if pr else "",
                   principal_paradas=pr["stops"] if pr else "", principal_senales_1c=",".join(signals_1c(pr)) if pr else "",
                   principal_CDS_misma_hebra=",".join(pr["cds_ids"]) if pr else "",
                   mejor_cadena_global=best["id"] if best else "", mejor_cadena_global_suma=best["score"] if best else "",
                   mejor_cadena_global_en_locus=best["in_locus"] if best else "",
                   mejor_cadena_global_estado=best["status"] if best else "",
                   mejor_cadena_global_ocupada_por_otro_RBH=";".join(best["occupied_other"]) if best else "",
                   marcas=",".join(flags), motivo_revision=",".join(rev),
                   id_grupo_duplicado=dh[:12] if len(dids) > 1 else "", duplicados=",".join(x for x in dids if x != pid))
        prot_rows.append(row)
        store[pid] = (p, chains, loci, row)
        for c in chains:
            chain_rows.append([pid, s, m["grupo"], c["id"], c["locus"], c["id"] == next(L for L in loci if L["id"] == c["locus"])["founder"]["id"],
                               c["rep"], "+" if c["strand"] == 1 else "-", c["lo"], c["hi"],
                               ";".join(f"{a}-{b}" for a, b in c["aligned"]), c["aligned_len"], c["nt_entre"], c["nt_solape"],
                               len(c["hsps"]), ",".join(map(str, [h["idx"] for h in c["hsps"]])), c["score"], c["best_hsp"],
                               c["best_pident"], c["status"], sum(h["bitscore"] <= p["noise_hsp"] for h in c["hsps"]),
                               c["qcov"], ",".join(map(str, c["frames"])), c["stops"], c["junctions"],
                               c["in_interval"], c["int_frac_chain"], c["in_proj"], c["proj_fc"], c["proj_fp"], c["in_locus"],
                               ",".join(signals_1c(c)), ",".join(c["cds_ids"]), ";".join(c["occupied_other"]),
                               ",".join(map(str, c["shares"]))])
            for x in c["feats"]:
                f = x["f"]
                r3 = v3.get((tgt, f["protein_id"])) if f["protein_id"] else None
                feat_rows.append([pid, c["id"], f["label"] + ("(compuesta)" if f["compound"] else ""), f["locus_tag"],
                                  f["protein_id"], "+" if f["strand"] == 1 else "-", x["same"], x["ov"],
                                  round(100 * x["frac_chain"], 1), round(100 * x["frac_feat"], 1), x["counted"],
                                  r3["categoria"] if r3 else "", r3["socio_RBH_A_forward"] if r3 else "", f["product"]])
        for h in hsps:
            hsp_rows.append([pid, s, m["grupo"], h["idx"]] + [h[k] for k in pilot.FIELDS] +
                            [h["acc"], "+" if h["strand"] == 1 else "-", h["slo"], h["shi"], h["stops"],
                             "sobre_ruido_hsp" if h["bitscore"] > p["noise_hsp"] else "bajo_ruido_hsp",
                             ",".join(map(str, sorted(hid[h["idx"]])))])

    # ------------------------------------------------------------------ escritura de tablas
    def wtsv(name, header, rows):
        with open(T / name, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(header)
            w.writerows(rows)
    wtsv("regression_hsp_vs_pilot.tsv", ["protein_id", "cepa_origen", "n_hsp_piloto_seg_no", "n_hsp_verificacion", "identicos"], reg)
    wtsv("hsp.tsv", ["protein_id", "cepa_origen", "grupo", "hsp_idx"] + pilot.FIELDS +
         ["replicon_destino", "hebra", "s_inicio", "s_fin", "stops_en_sseq", "estado_hsp", "cadenas"], hsp_rows)
    wtsv("chains.tsv", ["protein_id", "cepa_origen", "grupo", "id_cadena", "id_locus", "fundadora", "replicon", "hebra",
                        "envolvente_inicio", "envolvente_fin", "intervalos_alineados", "nt_alineados", "nt_entre_HSP",
                        "nt_solape_entre_HSP", "n_hsp", "hsp_idx", "suma_bitscore", "mejor_hsp_bitscore", "mejor_hsp_pident",
                        "estado_E1", "n_hsp_bajo_ruido_hsp", "cobertura_consulta_pct", "marcos", "paradas_internas",
                        "uniones_d", "en_intervalo_anclas", "frac_cadena_en_intervalo", "en_proyeccion",
                        "frac_cadena_en_proyeccion", "frac_proyeccion_cubierta", "en_locus_correspondiente",
                        "senales_1c", "CDS_misma_hebra_contadas", "CDS_ocupada_por_socio_RBH_de_otra", "comparte_ADN_con"], chain_rows)
    wtsv("chain_features.tsv", ["protein_id", "id_cadena", "feature_tipo", "locus_tag", "protein_id_feature", "hebra_feature",
                                "misma_hebra", "solape_nt", "pct_huella_cadena", "pct_feature", "cuenta_P7",
                                "categoria_v3_feature", "socio_RBH_feature", "producto"], feat_rows)
    wtsv("noise.tsv", ["protein_id", "cepa_origen", "grupo", "longitud_aa", "clase_longitud", "ruido_hsp", "ruido_cadena",
                       "ruido_cadena_menos_hsp", "mediana_max_cadena_perm", "max_cadena_por_perm", "max_hsp_por_perm"], noise_rows)
    with open(T / "proteins.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prot_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(prot_rows)

    # controles RBH
    ctrl = []
    for pid, (p, chains, loci, row) in store.items():
        m = meta[pid]
        if not m["grupo"].startswith("control_RBH"):
            continue
        partner = m["socio_RBH_A_forward"]
        plasmid_pair = m["replicon"] != CHROM_NBRC and m["cepa_origen"] == "NBRC" or \
            (m["cepa_origen"] == "DSM" and ctx["genes"]["NBRC"][partner]["replicon"] != CHROM_NBRC)
        hit_loc = [c for c in chains if c["status"] == "sobre_ruido" and c["in_locus"] and partner in c["cds_ids"]]
        hit_any = [c for c in chains if c["status"] == "sobre_ruido" and partner in c["cds_ids"]]
        if plasmid_pair:
            ok = bool(hit_any)
            crit = "par plasmídico: socio en alguna cadena sobre el ruido (solo E1/E2)"
        else:
            ok = row["clase"] == "1" and bool(hit_loc)
            crit = "clase 1 con el socio en una cadena del locus correspondiente"
        disc = []
        if not plasmid_pair and ok and row["subtipo"] != "1a":
            disc.append(f"subtipo {row['subtipo']} (esperado 1a)")
        if not plasmid_pair and ok and row["cadena_principal"] != "" and partner not in next(
                c for c in chains if c["id"] == row["cadena_principal"])["cds_ids"]:
            disc.append("la cadena principal no está sobre el socio")
        ctrl.append([pid, m["cepa_origen"], m["grupo"], m["par_RBH_id"], partner, plasmid_pair, crit, row["clase"],
                     row["subtipo"], row["estado_contexto"], ok, "; ".join(disc), row["marcas"],
                     row["principal_suma"], row["ruido_cadena"]])
    wtsv("controls_check.tsv", ["protein_id", "cepa_origen", "grupo", "par_RBH_id", "socio", "par_plasmidico", "criterio",
                                "clase", "subtipo", "estado_contexto", "exito", "discrepancias", "marcas",
                                "suma_principal", "ruido_cadena"], ctrl)

    # casos conocidos
    kn = []
    for pid, (exp_c, exp_f, why) in KNOWN.items():
        row = store[pid][3]
        got = label(row["clase"], row["subtipo"])
        exp_opts = exp_c.split("|") if exp_c else []
        okc = (not exp_opts) or got in exp_opts
        okf = (not exp_f) or exp_f in row["marcas"].split(",")
        kn.append([pid, row["grupo"], why, exp_c or "(sin expectativa de clase)", exp_f, got, row["marcas"],
                   okc and okf, row["motivo_clase"]])
    wtsv("known_cases_check.tsv", ["protein_id", "grupo", "caso", "clase_esperada", "marca_esperada", "clase_obtenida",
                                   "marcas", "coincide", "motivo_clase"], kn)

    # comparación con los patrones A-D del piloto (-seg no)
    comp = []
    with open(PILOT / "tables/protein_summary_seg_no.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["n_loci"] in ("", "0"):
                pat = "D"
            elif r["supera_max_bitscore_barajado"] != "True":
                pat = "C"
            elif "True" in (r["locus_en_proyeccion_blastn"], r["locus_en_intervalo_flanqueo"]):
                pat = "A"
            else:
                pat = "B"
            new = store[r["protein_id"]][3]
            comp.append([r["protein_id"], r["grupo"], r["clase_longitud"], pat, r["anot_clase"],
                         label(new["clase"], new["subtipo"]), new["marcas"], new["motivo_clase"]])
    wtsv("pilot_comparison.tsv", ["protein_id", "grupo", "clase_longitud", "patron_piloto", "anot_clase_piloto",
                                  "clase_nueva", "marcas", "motivo_clase"], comp)

    wtsv("margin_sensitivity.tsv", ["margen_bits", "grupo", "clase", "n"],
         [[mg, g, c, n] for (mg, g, c), n in sorted(sens.items())])

    # resumen
    summ = []
    for g in sorted({r["grupo"] for r in prot_rows}):
        rs = [r for r in prot_rows if r["grupo"] == g]
        for k, n in sorted(Counter(label(r["clase"], r["subtipo"]) for r in rs).items()):
            summ.append(["clase_bruto", g, k, n])
        uniq = {}
        for r in rs:
            uniq.setdefault(r["id_grupo_duplicado"] or r["protein_id"], r)
        for k, n in sorted(Counter(label(r["clase"], r["subtipo"]) for r in uniq.values()).items()):
            summ.append(["clase_secuencia_unica", g, k, n])
        for k, n in sorted(Counter(f for r in rs for f in r["marcas"].split(",") if f).items()):
            summ.append(["marca", g, k, n])
        for k, n in sorted(Counter(f for r in rs for f in r["motivo_revision"].split(",") if f).items()):
            summ.append(["motivo_revision", g, k, n])
        summ.append(["proteinas_en_revision", g, "total", sum(bool(r["motivo_revision"]) for r in rs)])
    wtsv("summary.tsv", ["tipo", "grupo", "valor", "n"], summ)
    print("proteínas:", len(prot_rows), "| cadenas:", len(chain_rows), "| HSP:", len(hsp_rows))
    print("regresión HSP idénticos al piloto:", sum(r[4] for r in reg), "/", len(reg))
    print("controles con éxito:", sum(r[10] for r in ctrl), "/", len(ctrl))
    print("casos conocidos coincidentes:", sum(r[7] for r in kn), "/", len(kn))


if __name__ == "__main__":
    main()
