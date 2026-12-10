#!/usr/bin/env python3
"""Análisis del piloto tBLASTn: anotación de HSP, consolidación por proteína y comparaciones.

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I \
        results/genome_comparison/pilot_presence_absence/scripts/03_analyze.py

Convenciones
------------
- Coordenadas 1-based inclusivas. En tBLASTn, sstart > send indica hebra (-).
- Ningún umbral de identidad, cobertura ni E-value se usa para filtrar HSP. Los cortes de
  E-value que aparecen (1e-10, 1e-3) son solo intervalos descriptivos.

Agrupación de HSP en loci (criterio exploratorio, documentado)
- Mismo replicón de destino y misma hebra.
- Ordenados por coordenada; un HSP se une al locus si su inicio está a <= 3 x qlen nt
  (longitud codificante de la consulta) del final del locus en curso Y si aporta una parte
  distinta de la consulta (solape en coordenadas de consulta <= 20 % de su longitud).
- Locus principal: el que contiene el HSP de mayor bitscore (desempate: menor E-value).
- Cobertura de la consulta en un locus = residuos de la consulta cubiertos por la unión de
  los intervalos qstart-qend de sus HSP (sin sumar solapes).

Anotación (GBFF con Biopython; GFF solo para verificación cruzada de recuentos)
- Features considerados: CDS (funcional o /pseudo), gene con /pseudo sin CDS asociada,
  rRNA, tRNA, ncRNA, tmRNA. Se usa la feature con mayor solapamiento (nt) con el locus.
- Clase: CDS_anotada (misma hebra), CDS_anotada_hebra_opuesta, pseudogen, RNA,
  region_no_anotada (sin solapamiento con ninguna de esas features). Si menos del 50 % del
  locus cae dentro de la feature de mayor solape, se añade el sufijo '_solape_parcial'.

Evidencia complementaria (no interviene en ninguna clase)
- Proyección BLASTn: HSP megablast existentes (identidad >= 80 %, E <= 1e-10) que cubren el
  gen de origen, proyectados linealmente sobre el genoma destino.
- Flancos: CDS vecinas más próximas a cada lado con categoría RBH_compartido; si sus socios
  están en el mismo replicón destino a <= 100 kb entre sí, definen un intervalo de flanqueo.
"""
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

P = Path("results/genome_comparison/pilot_presence_absence")
T = P / "tables"
GBFF = {"NBRC": "data/genomes/NBRC_15308/genomic.gbff",
        "DSM": "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gbff"}
GFF = {"NBRC": "data/genomes/NBRC_15308/genomic.gff",
       "DSM": "data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/genomic.gff"}
V3 = "results/genome_comparison/mmseqs/gene_categories_v3.tsv"
BLASTN = {"NBRC": "results/genome_comparison/synteny/NBRC_vs_DSM_blastn.tsv",
          "DSM": "results/genome_comparison/synteny/DSM_vs_NBRC_blastn.tsv"}
UNIQUE = {"NBRC": "results/genome_comparison/unique_genes/unique_NBRC_15308.faa",
          "DSM": "results/genome_comparison/unique_genes/unique_DSM_319.faa"}
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp sframe qseq sseq".split()
RUNS = ("yes", "no")
FLANK_MAX = 100_000
RNA_TYPES = {"rRNA", "tRNA", "ncRNA", "tmRNA"}

OUTFILES = ["hsp_annotated.tsv", "hsp_controls_shuffled.tsv", "protein_summary_seg_yes.tsv",
            "protein_summary_seg_no.tsv", "controls_shuffled_summary.tsv", "seg_comparison.tsv",
            "group_summary.tsv", "annotation_crosscheck.tsv"]


# ---------------------------------------------------------------- anotaciones
def load_features(strain):
    feats = defaultdict(list)
    genes = {}  # protein_id -> coordenadas del gen de origen
    order = defaultdict(list)
    cds_tags = set()
    pseudo_genes = []
    for rec in SeqIO.parse(GBFF[strain], "genbank"):
        for f in rec.features:
            q = f.qualifiers
            if f.type not in {"CDS", "gene"} | RNA_TYPES:
                continue
            parts = sorted((int(p.start) + 1, int(p.end)) for p in f.location.parts)
            d = dict(replicon=rec.id, start=min(s for s, _ in parts), end=max(e for _, e in parts),
                     parts=parts, strand=f.location.strand, compound=len(parts) > 1,
                     locus_tag=q.get("locus_tag", [""])[0], protein_id=q.get("protein_id", [""])[0],
                     product=q.get("product", q.get("note", [""]))[0][:120],
                     codon_start=int(q.get("codon_start", ["1"])[0]),
                     pseudo=("pseudo" in q or "pseudogene" in q))
            if f.type == "CDS":
                d["label"] = "CDS_pseudo" if d["pseudo"] else "CDS"
                cds_tags.add(d["locus_tag"])
                feats[rec.id].append(d)
                if d["protein_id"]:
                    genes[d["protein_id"]] = d
                    order[rec.id].append(d)
            elif f.type == "gene":
                if d["pseudo"]:
                    pseudo_genes.append(d)
            else:
                d["label"] = f.type + ("_pseudo" if d["pseudo"] else "")
                feats[rec.id].append(d)
    for d in pseudo_genes:  # pseudogenes sin CDS (p. ej. tRNA pseudo de DSM)
        if d["locus_tag"] not in cds_tags and not any(x["locus_tag"] == d["locus_tag"] for x in feats[d["replicon"]]):
            d["label"] = "gene_pseudo"
            feats[d["replicon"]].append(d)
    for r in order:
        order[r].sort(key=lambda x: x["start"])
    return feats, genes, order


def gff_counts(strain):
    """Cuenta features únicas (por ID): una CDS con ubicación compuesta ocupa varias líneas en el GFF."""
    c, seen = Counter(), set()
    for line in open(GFF[strain]):
        if line.startswith("#") or not line.strip():
            continue
        x = line.rstrip("\n").split("\t")
        fid = next((a[3:] for a in x[8].split(";") if a.startswith("ID=")), None)
        if (x[2], fid) in seen:
            continue
        seen.add((x[2], fid))
        if x[2] == "CDS":
            c["CDS_pseudo" if "pseudo=true" in x[8] else "CDS_funcional"] += 1
        elif x[2] in ("pseudogene", "rRNA", "tRNA", "pseudogenic_tRNA", "ncRNA", "tmRNA"):
            c[x[2]] += 1
    return c


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def feat_overlap(f, lo, hi):
    return sum(overlap(s, e, lo, hi) for s, e in f["parts"])


def best_feature(feats, rep, lo, hi):
    best, bo = None, 0
    for f in feats.get(rep, []):
        if f["end"] < lo or f["start"] > hi:
            continue
        o = feat_overlap(f, lo, hi)
        if o > bo:
            best, bo = f, o
    return best, bo


def in_frame(f, sstart, strand):
    """True si el HSP comienza en el mismo marco de lectura que la CDS (misma hebra)."""
    if f is None or f["compound"] or not f["label"].startswith("CDS") or f["strand"] != strand:
        return "NA"
    if strand == 1:
        return str((sstart - (f["start"] + f["codon_start"] - 1)) % 3 == 0)
    return str(((f["end"] - (f["codon_start"] - 1)) - sstart) % 3 == 0)


LOCUS_IN_FEATURE_MIN = 50.0  # % del locus dentro de la feature; regla exploratoria de etiquetado


def annot_class(f, strand, frac_locus=100.0):
    """Etiqueta de correspondencia con la anotación (no es una categoría biológica).
    Si < LOCUS_IN_FEATURE_MIN % del locus cae dentro de la feature, se añade '_solape_parcial'."""
    if f is None:
        return "region_no_anotada"
    if f["label"].endswith("_pseudo"):
        c = "pseudogen"
    elif f["label"] == "CDS":
        c = "CDS_anotada" if f["strand"] == strand else "CDS_anotada_hebra_opuesta"
    else:
        c = "RNA"
    return c + ("_solape_parcial" if frac_locus < LOCUS_IN_FEATURE_MIN else "")


# ---------------------------------------------------------------- HSP y loci
def read_hsps(path):
    out = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if len(x) != len(FIELDS):
                sys.exit(f"ERROR: {path} tiene una fila con {len(x)} columnas")
            h = dict(zip(FIELDS, x))
            for k in ("length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "qlen", "slen", "qcovhsp", "sframe"):
                h[k] = int(h[k])
            for k in ("pident", "evalue", "bitscore"):
                h[k] = float(h[k])
            # Con -parse_seqids, tblastn escribe sseqid como "gb|CP035094.1|"; se normaliza a la
            # accesión para cruzar con GBFF y BLASTn (el valor original se conserva en sseqid).
            h["acc"] = h["sseqid"].split("|")[1] if "|" in h["sseqid"] else h["sseqid"]
            h["strand"] = 1 if h["sstart"] <= h["send"] else -1
            h["slo"], h["shi"] = min(h["sstart"], h["send"]), max(h["sstart"], h["send"])
            h["stops"] = h["sseq"].count("*")
            out[h["qseqid"]].append(h)
    return out


def union_len(intervals):
    tot, cur = 0, None
    for a, b in sorted(intervals):
        if cur is None or a > cur[1] + 1:
            if cur:
                tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    if cur:
        tot += cur[1] - cur[0] + 1
    return tot


QUERY_OVERLAP_MAX = 0.20  # fracción máxima del HSP que puede solapar en la consulta con el locus


def q_overlap(h, hs):
    """Residuos de la consulta de h ya cubiertos por los HSP hs."""
    cov = set()
    for x in hs:
        cov.update(range(x["qstart"], x["qend"] + 1))
    return sum(1 for i in range(h["qstart"], h["qend"] + 1) if i in cov)


def group_loci(hsps, qlen):
    """Un HSP se une al locus en curso si (1) mismo replicón y hebra, (2) su inicio está a
    <= 3 x qlen nt del final del locus y (3) aporta una parte distinta de la consulta: su solape
    en coordenadas de consulta con los HSP del locus es <= QUERY_OVERLAP_MAX de su longitud.
    (3) agrupa fragmentos de un mismo gen y separa copias repetidas (tándem) y HSP redundantes."""
    gap = 3 * qlen
    loci = []
    by = defaultdict(list)
    for h in hsps:
        by[(h["acc"], h["strand"])].append(h)
    for (rep, strand), hs in by.items():
        hs.sort(key=lambda h: h["slo"])
        cur = None
        for h in hs:
            hq = h["qend"] - h["qstart"] + 1
            if cur and h["slo"] - cur["hi"] <= gap and q_overlap(h, cur["hsps"]) <= QUERY_OVERLAP_MAX * hq:
                cur["hsps"].append(h)
                cur["hi"] = max(cur["hi"], h["shi"])
            else:
                cur = dict(rep=rep, strand=strand, lo=h["slo"], hi=h["shi"], hsps=[h])
                loci.append(cur)
    for i, L in enumerate(loci):
        L["best"] = max(L["hsps"], key=lambda h: (h["bitscore"], -h["evalue"]))
        L["qcov"] = 100 * union_len([(h["qstart"], h["qend"]) for h in L["hsps"]]) / qlen
        hs = sorted(L["hsps"], key=lambda h: h["slo"] * L["strand"])
        qs = [h["qstart"] for h in hs]
        L["colinear"] = qs == sorted(qs)
        L["frames"] = sorted({h["sframe"] for h in L["hsps"]})
        L["stops"] = sum(h["stops"] for h in L["hsps"])
    loci.sort(key=lambda L: (-L["best"]["bitscore"], L["best"]["evalue"]))
    for i, L in enumerate(loci, 1):
        L["id"] = i
    return loci


# ---------------------------------------------------------------- evidencia complementaria
def load_blastn(strain):
    rows = []
    with open(BLASTN[strain]) as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            rows.append(dict(q=x[0], qs=int(x[1]), qe=int(x[2]), s=x[3], ss=int(x[4]), se=int(x[5]), pid=float(x[6])))
    return rows


def blastn_projection(rows, gene):
    rep, g0, g1 = gene["replicon"], gene["start"], gene["end"]
    cov, proj = [], []
    for r in rows:
        if r["q"] != rep:
            continue
        a, b = max(g0, r["qs"]), min(g1, r["qe"])
        if a > b:
            continue
        cov.append((a, b))
        if r["ss"] <= r["se"]:
            t0, t1 = r["ss"] + (a - r["qs"]), r["ss"] + (b - r["qs"])
        else:
            t0, t1 = r["ss"] - (b - r["qs"]), r["ss"] - (a - r["qs"])
        proj.append((r["s"], min(t0, t1), max(t0, t1)))
    frac = 100 * union_len(cov) / (g1 - g0 + 1) if cov else 0.0
    return frac, proj


def flanks(order, genes_tgt, v3, strain, gene):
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
    info = dict(flanco_izq=f"{left['protein_id']}->{lp}" if left else "",
                flanco_der=f"{right['protein_id']}->{rp}" if right else "", intervalo=None, motivo="")
    if not (left and right):
        info["motivo"] = "falta un flanco RBH en el replicón"
        return info
    a, b = genes_tgt[lp], genes_tgt[rp]
    if a["replicon"] != b["replicon"]:
        info["motivo"] = "socios de flanco en replicones distintos"
        return info
    lo, hi = min(a["start"], b["start"]), max(a["end"], b["end"])
    if hi - lo > FLANK_MAX:
        info["motivo"] = f"socios de flanco separados {hi - lo} nt (> {FLANK_MAX})"
        return info
    info["intervalo"] = (a["replicon"], lo, hi)
    return info


# ---------------------------------------------------------------- consolidación
def summarize(meta, hsps, ctx, noise_max):
    s, pid = meta["cepa_origen"], meta["protein_id"]
    tgt = OTHER[s]
    feats_t, genes_t = ctx["feats"][tgt], ctx["genes"][tgt]
    qlen = int(meta["longitud_aa"])
    row = {k: meta[k] for k in ("protein_id", "cepa_origen", "grupo", "categoria_v3", "replicon", "tipo_replicon",
                                "longitud_aa", "clase_longitud", "locus_tag", "product")}
    row["genoma_destino"] = tgt
    row["n_hsp"] = len(hsps)
    row["n_hsp_E_le_1e-3_descr"] = sum(h["evalue"] <= 1e-3 for h in hsps)
    obs = []
    gene = ctx["genes"][s][pid]
    frac, proj = blastn_projection(ctx["blastn"][s], gene)
    row["blastn_frac_gen_cubierto_pct"] = round(frac, 1)
    row["blastn_proyeccion"] = ";".join(f"{r}:{a}-{b}" for r, a, b in proj[:5]) + (f";(+{len(proj) - 5})" if len(proj) > 5 else "")
    fl = flanks(ctx["order"][s], genes_t, ctx["v3"], s, gene)
    row["flanco_izq_RBH"], row["flanco_der_RBH"] = fl["flanco_izq"], fl["flanco_der"]
    if fl["intervalo"]:
        r, a, b = fl["intervalo"]
        row["intervalo_flanqueo_destino"] = f"{r}:{a}-{b}"
        inside = [f for f in feats_t.get(r, []) if f["label"] in ("CDS", "CDS_pseudo") and f["start"] >= a and f["end"] <= b]
        row["n_CDS_funcionales_en_intervalo"] = sum(f["label"] == "CDS" for f in inside)
        row["n_CDS_pseudo_en_intervalo"] = sum(f["label"] == "CDS_pseudo" for f in inside)
    else:
        row["intervalo_flanqueo_destino"] = fl["motivo"]
        row["n_CDS_funcionales_en_intervalo"] = row["n_CDS_pseudo_en_intervalo"] = ""
    partner = meta["socio_RBH_A_forward"]
    row["socio_RBH_esperado"] = partner

    keys_empty = ["n_loci", "mejor_pident", "mejor_evalue", "mejor_bitscore", "mejor_length", "mejor_qcovhsp_pct",
                  "mejor_qstart", "mejor_qend", "mejor_sseqid", "mejor_sstart", "mejor_send", "mejor_sframe",
                  "locus_sseqid", "locus_inicio", "locus_fin", "locus_hebra", "locus_n_hsp", "locus_marcos",
                  "locus_qcov_union_pct", "locus_stops_internos", "locus_colineal", "qcov_union_todos_hsp_pct",
                  "segundo_locus_bitscore", "ratio_segundo_locus", "anot_clase", "anot_tipo_feature",
                  "anot_locus_tag", "anot_protein_id", "anot_product", "anot_frac_locus_en_feature_pct",
                  "anot_frac_feature_cubierta_pct", "mejor_hsp_en_marco_con_feature", "anot_categoria_v3_destino",
                  "anot_socio_RBH_de_feature", "locus_coincide_socio_RBH", "locus_en_proyeccion_blastn",
                  "locus_en_intervalo_flanqueo", "supera_max_bitscore_barajado"]
    if not hsps:
        row.update({k: "" for k in keys_empty})
        row["n_loci"] = 0
        row["anot_clase"] = "sin_HSP"
        obs.append("sin HSP con E <= 10")
        if partner:
            row["locus_coincide_socio_RBH"] = "False"
        if fl["intervalo"]:
            obs.append("flancos RBH conservados en destino: revisar hueco")
        row["observaciones"] = "; ".join(obs)
        return row
    loci = group_loci(hsps, qlen)
    L = loci[0]
    b = L["best"]
    row.update(n_loci=len(loci), mejor_pident=b["pident"], mejor_evalue=b["evalue"], mejor_bitscore=b["bitscore"],
               mejor_length=b["length"], mejor_qcovhsp_pct=b["qcovhsp"], mejor_qstart=b["qstart"], mejor_qend=b["qend"],
               mejor_sseqid=b["sseqid"], mejor_sstart=b["sstart"], mejor_send=b["send"], mejor_sframe=b["sframe"],
               locus_sseqid=L["rep"], locus_inicio=L["lo"], locus_fin=L["hi"], locus_hebra="+" if L["strand"] == 1 else "-",
               locus_n_hsp=len(L["hsps"]), locus_marcos=",".join(map(str, L["frames"])),
               locus_qcov_union_pct=round(L["qcov"], 1), locus_stops_internos=L["stops"], locus_colineal=L["colinear"],
               qcov_union_todos_hsp_pct=round(100 * union_len([(h["qstart"], h["qend"]) for h in hsps]) / qlen, 1))
    if len(loci) > 1:
        row["segundo_locus_bitscore"] = loci[1]["best"]["bitscore"]
        row["ratio_segundo_locus"] = round(loci[1]["best"]["bitscore"] / b["bitscore"], 3)
    else:
        row["segundo_locus_bitscore"] = row["ratio_segundo_locus"] = ""
    f, o = best_feature(feats_t, L["rep"], L["lo"], L["hi"])
    row["anot_clase"] = annot_class(f, L["strand"], 100 * o / (L["hi"] - L["lo"] + 1))
    if f:
        span = L["hi"] - L["lo"] + 1
        flen = sum(e - s0 + 1 for s0, e in f["parts"])
        row.update(anot_tipo_feature=f["label"] + ("(compuesta)" if f["compound"] else ""), anot_locus_tag=f["locus_tag"],
                   anot_protein_id=f["protein_id"], anot_product=f["product"],
                   anot_frac_locus_en_feature_pct=round(100 * o / span, 1), anot_frac_feature_cubierta_pct=round(100 * o / flen, 1),
                   mejor_hsp_en_marco_con_feature=in_frame(f, b["sstart"], b["strand"]))
        r3 = ctx["v3"].get((tgt, f["protein_id"])) if f["protein_id"] else None
        row["anot_categoria_v3_destino"] = r3["categoria"] if r3 else ""
        row["anot_socio_RBH_de_feature"] = r3["socio_RBH_A_forward"] if r3 else ""
    else:
        row.update({k: "" for k in ("anot_tipo_feature", "anot_locus_tag", "anot_protein_id", "anot_product",
                                    "anot_frac_locus_en_feature_pct", "anot_frac_feature_cubierta_pct",
                                    "mejor_hsp_en_marco_con_feature", "anot_categoria_v3_destino", "anot_socio_RBH_de_feature")})
    if partner:
        g = genes_t[partner]
        row["locus_coincide_socio_RBH"] = str(g["replicon"] == L["rep"] and overlap(g["start"], g["end"], L["lo"], L["hi"]) > 0)
    else:
        row["locus_coincide_socio_RBH"] = ""
    row["locus_en_proyeccion_blastn"] = str(any(r == L["rep"] and overlap(a, c, L["lo"], L["hi"]) > 0 for r, a, c in proj)) if proj else "sin_proyeccion"
    if fl["intervalo"]:
        r, a, c = fl["intervalo"]
        row["locus_en_intervalo_flanqueo"] = str(r == L["rep"] and overlap(a, c, L["lo"], L["hi"]) > 0)
    else:
        row["locus_en_intervalo_flanqueo"] = "sin_intervalo"
    row["supera_max_bitscore_barajado"] = str(b["bitscore"] > noise_max)

    # observaciones factuales
    if len(L["frames"]) > 1:
        obs.append(f"locus principal con HSP en marcos {row['locus_marcos']} (posible desplazamiento de marco)")
    if L["stops"]:
        obs.append(f"{L['stops']} codón(es) de parada en sseq del locus principal")
    if not L["colinear"]:
        obs.append("HSP del locus principal no colineales")
    if row["anot_clase"].startswith("CDS_anotada_hebra_opuesta"):
        obs.append("locus principal solapa CDS en hebra opuesta")
    if row["anot_clase"].endswith("_solape_parcial"):
        obs.append("locus principal mayormente fuera de features anotadas")
    if row["anot_socio_RBH_de_feature"] and row["anot_socio_RBH_de_feature"] != pid:
        obs.append(f"la CDS solapada es RBH_compartido con {row['anot_socio_RBH_de_feature']} (otra proteína de origen)")
    if row["ratio_segundo_locus"] != "" and row["ratio_segundo_locus"] >= 0.8:
        obs.append("otro locus con bitscore >= 80 % del principal (posible familia/parálogo)")
    if row["supera_max_bitscore_barajado"] == "False":
        obs.append("mejor bitscore no supera el máximo de los controles barajados")
    if fl["intervalo"] and row["locus_en_intervalo_flanqueo"] == "False":
        obs.append("locus principal fuera del intervalo de flanqueo RBH")
    if proj and row["locus_en_proyeccion_blastn"] == "False":
        obs.append("locus principal fuera de la proyección BLASTn del gen")
    row["observaciones"] = "; ".join(obs)
    return row, hsps, loci, L


def main():
    for f in OUTFILES:
        if (T / f).exists():
            sys.exit(f"ERROR: {T / f} ya existe; no se sobrescribe.")
    ctx = {"feats": {}, "genes": {}, "order": {}, "blastn": {}}
    cross = []
    for s in ("NBRC", "DSM"):
        ctx["feats"][s], ctx["genes"][s], ctx["order"][s] = load_features(s)
        ctx["blastn"][s] = load_blastn(s)
        gb = Counter(f["label"] for fs in ctx["feats"][s].values() for f in fs)
        gf = gff_counts(s)
        cross += [(s, "CDS funcionales", gb["CDS"], gf["CDS_funcional"]), (s, "CDS pseudo", gb["CDS_pseudo"], gf["CDS_pseudo"]),
                  (s, "gene pseudo sin CDS", gb["gene_pseudo"], ""), (s, "pseudogene (GFF)", "", gf["pseudogene"]),
                  (s, "rRNA", gb["rRNA"], gf["rRNA"]), (s, "tRNA funcional", gb["tRNA"], gf["tRNA"]),
                  (s, "tRNA pseudo", gb["tRNA_pseudo"], gf["pseudogenic_tRNA"]),
                  (s, "CDS compuestas (join)", sum(f["compound"] for fs in ctx["feats"][s].values() for f in fs if f["label"].startswith("CDS")), "")]
    ctx["v3"] = {}
    with open(V3) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ctx["v3"][(r["cepa"], r["protein_id"])] = r
    with open(T / "annotation_crosscheck.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["cepa", "elemento", "GBFF_Biopython", "GFF"])
        w.writerows(cross)

    meta = {}
    with open(P / "inputs/pilot_set.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["protein_id"]] = r
    uniq = {s: {r.id for r in SeqIO.parse(UNIQUE[s], "fasta")} for s in UNIQUE}
    for pid, m in meta.items():
        if (m["categoria_v3"] == "sin_correspondencia_detectable") != (pid in uniq[m["cepa_origen"]]):
            sys.exit(f"ERROR: {pid} inconsistente entre v3 y {UNIQUE[m['cepa_origen']]}")
    shuf = {}
    with open(P / "inputs/controls_shuffled.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            shuf[r["control_id"]] = r

    hsp_cols = ["run_seg", "direccion", "grupo", "clase_longitud", "locus_id"] + FIELDS + [
        "replicon_destino", "hebra", "s_inicio", "s_fin", "stops_en_sseq", "feature_tipo", "feature_locus_tag", "feature_protein_id",
        "feature_product", "feature_misma_hebra", "solape_nt", "frac_hsp_en_feature_pct", "hsp_en_marco_con_feature"]
    summaries = {}
    noise = {}
    hsp_rows, ctrl_hsp_rows, ctrl_rows = [], [], []
    for run in RUNS:
        # controles barajados primero: definen el máximo de bitscore por dirección
        for s in ("NBRC", "DSM"):
            d = f"{s}_to_{OTHER[s]}"
            hs = read_hsps(P / f"alignments/controls_shuffled_{d}_seg_{run}.tsv")
            noise[(run, OTHER[s])] = max((h["bitscore"] for v in hs.values() for h in v), default=0.0)
            for cid, c in shuf.items():
                if c["cepa_origen"] != s:
                    continue
                v = hs.get(cid, [])
                b = max(v, key=lambda h: h["bitscore"]) if v else None
                ctrl_rows.append([run, d, cid, c["proteina_original"], c["longitud_aa"], c["clase_longitud"], len(v),
                                  b["evalue"] if b else "", b["bitscore"] if b else "", b["pident"] if b else "",
                                  b["length"] if b else "", b["qcovhsp"] if b else "",
                                  sum(h["evalue"] <= 1e-3 for h in v)])
                for h in v:
                    ctrl_hsp_rows.append([run, d, cid] + [h[k] for k in FIELDS])
        rows = []
        for s in ("NBRC", "DSM"):
            d = f"{s}_to_{OTHER[s]}"
            hs = read_hsps(P / f"alignments/tblastn_{d}_seg_{run}.tsv")
            extra = set(hs) - set(meta)
            if extra:
                sys.exit(f"ERROR: consultas desconocidas en {d}: {extra}")
            for pid, m in meta.items():
                if m["cepa_origen"] != s:
                    continue
                res = summarize(m, hs.get(pid, []), ctx, noise[(run, OTHER[s])])
                if isinstance(res, dict):
                    rows.append(res)
                    continue
                row, v, loci, L = res
                rows.append(row)
                lid = {id(h): Lx["id"] for Lx in loci for h in Lx["hsps"]}
                for h in v:
                    f, o = best_feature(ctx["feats"][OTHER[s]], h["acc"], h["slo"], h["shi"])
                    hsp_rows.append([run, d, m["grupo"], m["clase_longitud"], lid[id(h)]] + [h[k] for k in FIELDS] + [h["acc"],
                        "+" if h["strand"] == 1 else "-", h["slo"], h["shi"], h["stops"],
                        f["label"] if f else "ninguna", f["locus_tag"] if f else "", f["protein_id"] if f else "",
                        f["product"] if f else "", (f["strand"] == h["strand"]) if f else "", o,
                        round(100 * o / (h["shi"] - h["slo"] + 1), 1), in_frame(f, h["sstart"], h["strand"])])
        summaries[run] = rows
        with open(T / f"protein_summary_seg_{run}.tsv", "w", newline="") as fh:
            cols = list(next(r for r in rows if r["n_loci"]).keys())
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    with open(T / "hsp_annotated.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(hsp_cols)
        w.writerows(hsp_rows)
    with open(T / "hsp_controls_shuffled.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["run_seg", "direccion", "control_id"] + FIELDS)
        w.writerows(ctrl_hsp_rows)
    with open(T / "controls_shuffled_summary.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["run_seg", "direccion", "control_id", "proteina_original", "longitud_aa", "clase_longitud", "n_hsp",
                    "mejor_evalue", "mejor_bitscore", "mejor_pident", "mejor_length", "mejor_qcovhsp_pct", "n_hsp_E_le_1e-3_descr"])
        w.writerows(ctrl_rows)

    # comparación SEG sí / no
    yes = {r["protein_id"]: r for r in summaries["yes"]}
    no = {r["protein_id"]: r for r in summaries["no"]}
    with open(T / "seg_comparison.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protein_id", "cepa_origen", "grupo", "longitud_aa", "clase_longitud", "n_hsp_seg_yes", "n_hsp_seg_no",
                    "bitscore_seg_yes", "bitscore_seg_no", "evalue_seg_yes", "evalue_seg_no", "qcov_locus_seg_yes",
                    "qcov_locus_seg_no", "anot_clase_seg_yes", "anot_clase_seg_no", "mismo_locus_principal", "cambio"])
        for pid in yes:
            a, b = yes[pid], no[pid]
            same = (a["locus_sseqid"] == b["locus_sseqid"] and a["locus_inicio"] != "" and b["locus_inicio"] != ""
                    and overlap(a["locus_inicio"], a["locus_fin"], b["locus_inicio"], b["locus_fin"]) > 0)
            ch = []
            if a["anot_clase"] != b["anot_clase"]:
                ch.append("clase_anotacion")
            if a["locus_inicio"] != "" and b["locus_inicio"] != "" and not same:
                ch.append("locus_principal")
            if a["mejor_bitscore"] != b["mejor_bitscore"]:
                ch.append("bitscore")
            if a["n_hsp"] != b["n_hsp"]:
                ch.append("n_hsp")
            w.writerow([pid, a["cepa_origen"], a["grupo"], a["longitud_aa"], a["clase_longitud"], a["n_hsp"], b["n_hsp"],
                        a["mejor_bitscore"], b["mejor_bitscore"], a["mejor_evalue"], b["mejor_evalue"],
                        a["locus_qcov_union_pct"], b["locus_qcov_union_pct"], a["anot_clase"], b["anot_clase"],
                        same, ",".join(ch) or "ninguno"])

    # resumen descriptivo por grupo
    def ebin(e):
        if e == "":
            return "sin_HSP"
        return "E<=1e-10" if e <= 1e-10 else ("1e-10<E<=1e-3" if e <= 1e-3 else "1e-3<E<=10")
    with open(T / "group_summary.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["run_seg", "grupo", "clase_longitud", "variable", "valor", "n"])
        for run in RUNS:
            for var, fn in (("intervalo_mejor_E_descr", lambda r: ebin(r["mejor_evalue"])),
                            ("anot_clase", lambda r: r["anot_clase"]),
                            ("supera_max_bitscore_barajado", lambda r: r["supera_max_bitscore_barajado"]),
                            ("locus_coincide_socio_RBH", lambda r: r["locus_coincide_socio_RBH"]),
                            ("locus_en_intervalo_flanqueo", lambda r: r["locus_en_intervalo_flanqueo"]),
                            ("locus_en_proyeccion_blastn", lambda r: r["locus_en_proyeccion_blastn"])):
                c = Counter((r["grupo"], r["clase_longitud"], fn(r)) for r in summaries[run])
                for (g, lc, v), n in sorted(c.items()):
                    w.writerow([run, g, lc, var, v, n])
    print("max bitscore barajado:", {f"{k[0]}->{k[1]}": v for k, v in noise.items()})
    print("HSP biológicos:", len(hsp_rows), "| HSP controles:", len(ctrl_hsp_rows))


if __name__ == "__main__":
    main()
