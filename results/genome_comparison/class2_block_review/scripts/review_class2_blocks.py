"""Revisión dirigida de 11 bloques funcionales de clase 2 (NBRC 15308 / DSM 319).

Asigna un veredicto en dos niveles:
  1. por proteína: qué evidencia existe para cada gen del bloque;
  2. por bloque: qué tan respaldada está la diferencia funcional del conjunto.

Solo usa datos existentes; no ejecuta eggNOG-mapper, MMseqs2 ni tBLASTn y no cambia ninguna
clase. Decisión: Obsidian «Decisiones/2026-11-08 Categorías funcionales descriptivas y revisión
de bloques de clase 2».

Entradas (solo lectura, relativas a la raíz del repositorio):
  results/genome_comparison/functional_differences/tables/functional_classification.tsv
  results/genome_comparison/presence_absence_full/tables/{proteins,chains,chain_features,noise}.tsv
  results/genome_comparison/mmseqs/{RBH_A_forward,NBRC_vs_DSM,DSM_vs_NBRC,gene_categories_v3}.tsv
  results/genome_comparison/mmseqs/{NBRC_15308,DSM_319}_recuperado.faa      (longitudes)
  results/genome_comparison/eggnog/{NBRC_15308,DSM_319}.emapper.annotations
  data/genomes/gbff_synteny/{NBRC_15308,DSM_319}.gbff                       (orden de CDS)

Salidas: results/genome_comparison/class2_block_review/{tables,reports}/

Uso:
  python -I results/genome_comparison/class2_block_review/scripts/review_class2_blocks.py
"""

import argparse
import hashlib
import io
import platform
import re
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Bloques aprobados (primera fase). Rango inclusivo de locus_tag en la cepa de origen.
# ---------------------------------------------------------------------------
BLOCKS = [
    ("B01", "DSM", "Etanolamina / microcompartimentos BMC (eut)", "BMD", 3655, 3672),
    ("B02", "DSM", "Fosfonatos (phnW, phnX)", "BMD", 3229, 3231),
    ("B03", "DSM", "lar y glucuronato (larB, larC, uxaC)", "BMD", 3417, 3425),
    ("B04", "DSM", "Inositol (iol)", "BMD", 3457, 3469),
    # B05 ampliado a BMD_2938 en la revisión: las ATPasas del operón (BMD_2938–2939) no son
    # candidatas, pero pertenecen a la misma unidad funcional.
    ("B05", "DSM", "Transportador ABC de aminoácidos ramificados (liv)", "BMD", 2938, 2942),
    ("B06", "DSM", "ycn / ycg (CopC, permeasas, ATPasa de metales)", "BMD", 1807, 1819),
    ("B07", "DSM", "Polisacárido y transporte multidroga (hetA, asnB)", "BMD", 1109, 1121),
    ("B08", "NBRC", "Azúcares de superficie y ácidos teicoicos", "EQG57", 5640, 5825),
    ("B09", "NBRC", "PTS de galactitol (gat)", "EQG57", 16905, 16925),
    ("B10", "NBRC", "pdxA y genes vecinos", "EQG57", 1355, 1370),
    ("B11", "NBRC", "racD, MFS y reguladores", "EQG57", 18700, 18725),
]
OTHER = {"NBRC": "DSM", "DSM": "NBRC"}
PREFIX = {"QCY": "NBRC", "ADF": "DSM"}
P3 = 10.0                 # bits sobre el ruido de cadena (protocolo de presencia-ausencia)
MM_EVALUE, MM_QCOV = 1e-5, 50.0   # hit proteico «relevante» para la revisión
MAX_INTERVAL_CDS = 150    # anclas colineales: intervalo de destino ≤ 150 CDS
FRAC_RESPALDADA = 0.75    # fracción del núcleo sin correspondencia para «respaldada»
FRAC_PARCIAL = 0.25
# KO/EC de familias demasiado amplias para indicar la misma función
BROAD = {"2.7.13.3",   # histidina quinasa (cualquier sistema de dos componentes)
         "K03406"}     # proteína aceptora de metilos (MCP), cualquier quimiorreceptor


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def nz(x):
    return "" if pd.isna(x) else str(x)


def read_gbff_cds(path, cepa):
    rows, rec, feat = [], None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("VERSION"):
                rec = line.split()[1]
            elif line.startswith("     ") and line[5] != " ":
                if feat and feat.get("type") == "CDS":
                    rows.append(feat)
                loc = line[21:].strip()
                nums = [int(n) for n in re.findall(r"\d+", loc)]
                feat = {"type": line[5:21].strip(), "replicon": rec, "loc": loc,
                        "start": nums[0] if nums else -1, "end": max(nums) if nums else -1,
                        "strand": "-" if "complement" in loc else "+"}
            elif line.startswith("                     /") and feat is not None:
                m = re.match(r'\s+/(\w+)="?([^"]*)', line)
                if m and m.group(1) in ("locus_tag", "protein_id", "product"):
                    feat[m.group(1)] = m.group(2)
            elif line.startswith("ORIGIN") or line.startswith("//"):
                if feat and feat.get("type") == "CDS":
                    rows.append(feat)
                feat = None
    df = pd.DataFrame(rows)
    df = df[df.protein_id.notna()].sort_values(["replicon", "start"]).reset_index(drop=True)
    df["orden"] = df.groupby("replicon").cumcount()
    df["cepa"] = cepa
    return df


def read_emapper(path):
    lines = [l for l in open(path) if not l.startswith("##")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str) \
        .rename(columns={"#query": "protein_id"}).replace({"-": pd.NA})


def faa_lengths(path):
    L, pid, n = {}, None, 0
    for line in open(path):
        if line.startswith(">"):
            if pid:
                L[pid] = n
            pid, n = line[1:].split()[0], 0
        else:
            n += len(line.strip())
    if pid:
        L[pid] = n
    return L


def split_ids(cell, prefix=""):
    return [x.strip().replace(prefix, "") for x in nz(cell).split(",") if x.strip()]


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/Volumes/TDG_SSD/TDG_Priestia_megaterium")
    base = Path(ap.parse_args().base)
    gc = base / "results/genome_comparison"
    out = gc / "class2_block_review"
    tdir, rdir = out / "tables", out / "reports"
    tdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)

    pa = gc / "presence_absence_full/tables"
    mm = gc / "mmseqs"
    inputs = {
        "functional": gc / "functional_differences/tables/functional_classification.tsv",
        "proteins": pa / "proteins.tsv", "chains": pa / "chains.tsv",
        "chain_features": pa / "chain_features.tsv", "noise": pa / "noise.tsv",
        "rbh": mm / "RBH_A_forward.tsv", "v3": mm / "gene_categories_v3.tsv",
        "mm_NBRC": mm / "NBRC_vs_DSM.tsv", "mm_DSM": mm / "DSM_vs_NBRC.tsv",
        "faa_NBRC": mm / "NBRC_15308_recuperado.faa", "faa_DSM": mm / "DSM_319_recuperado.faa",
        "em_NBRC": gc / "eggnog/NBRC_15308.emapper.annotations",
        "em_DSM": gc / "eggnog/DSM_319.emapper.annotations",
        "gbff_NBRC": base / "data/genomes/gbff_synteny/NBRC_15308.gbff",
        "gbff_DSM": base / "data/genomes/gbff_synteny/DSM_319.gbff",
    }
    md5_before = {k: md5(v) for k, v in inputs.items()}

    fc = pd.read_csv(inputs["functional"], sep="\t", dtype=str).set_index("protein_id")
    prot = pd.read_csv(inputs["proteins"], sep="\t", dtype=str).set_index("protein_id")
    chains = pd.read_csv(inputs["chains"], sep="\t", dtype=str)
    cfeat = pd.read_csv(inputs["chain_features"], sep="\t", dtype=str)
    noise = pd.read_csv(inputs["noise"], sep="\t", dtype=str).set_index("protein_id")
    rbh = pd.read_csv(inputs["rbh"], sep="\t", dtype=str)
    v3 = pd.read_csv(inputs["v3"], sep="\t", dtype=str).set_index("protein_id")
    cols = ["query", "target", "pident", "alnlen", "qstart", "qend", "tstart", "tend",
            "evalue", "bits"]
    mmh = pd.concat([pd.read_csv(inputs["mm_NBRC"], sep="\t", header=None, names=cols),
                     pd.read_csv(inputs["mm_DSM"], sep="\t", header=None, names=cols)])
    L = {**faa_lengths(inputs["faa_NBRC"]), **faa_lengths(inputs["faa_DSM"])}
    em = pd.concat([read_emapper(inputs["em_NBRC"]), read_emapper(inputs["em_DSM"])])
    em["cepa"] = em.protein_id.str[:3].map(PREFIX)
    emi = em.set_index("protein_id")
    cds = pd.concat([read_gbff_cds(inputs["gbff_NBRC"], "NBRC"),
                     read_gbff_cds(inputs["gbff_DSM"], "DSM")])
    cds_lt = cds.set_index("locus_tag")
    cds_pid = cds.set_index("protein_id")
    pos_key = {(r.replicon, r.orden): r.protein_id for r in cds.itertuples()}

    partner = dict(zip(rbh.NBRC_protein, rbh.DSM_protein))
    partner.update(dict(zip(rbh.DSM_protein, rbh.NBRC_protein)))

    # KO/EC -> proteínas por cepa
    def index_by(col, prefix=""):
        idx = {}
        for r in em[em[col].notna()].itertuples():
            for x in split_ids(getattr(r, col), prefix):
                idx.setdefault((r.cepa, x), []).append(r.protein_id)
        return idx
    ko_idx = index_by("KEGG_ko", "ko:")
    ec_idx = index_by("EC")

    checks = []

    def check(name, ok, detail=""):
        checks.append(dict(control=name, resultado="OK" if ok else "DISCREPANCIA", detalle=detail))

    check("functional_classification: 1095 proteínas", len(fc) == 1095, str(len(fc)))
    check("RBH_A_forward: 4500 pares", len(rbh) == 4500, str(len(rbh)))
    check("gene_categories_v3: 5596 + 5100", len(v3) == 10696, str(len(v3)))

    # -------------------------------------------------------------- evidencia por proteína
    def chain_summary(pid):
        c = chains[chains.protein_id == pid].copy()
        if c.empty:
            return {}
        rn = float(noise.loc[pid, "ruido_cadena"]) if pid in noise.index else float("nan")
        c["suma"] = c.suma_bitscore.astype(float)
        c["sobre"] = c.suma > rn + P3
        res = {"ruido_cadena": rn}
        inloc = c[c.en_locus_correspondiente == "True"]
        if not inloc.empty:
            b = inloc.sort_values("suma", ascending=False).iloc[0]
            res.update(locus_mejor_suma=b.suma, locus_sobre_ruido=bool(b.sobre),
                       locus_qcov=b.cobertura_consulta_pct)
        out_ = c[(c.en_locus_correspondiente != "True") & c.sobre]
        res["n_cadenas_fuera_sobre_ruido"] = int(len(out_))
        if not out_.empty:
            b = out_.sort_values("suma", ascending=False).iloc[0]
            f = cfeat[(cfeat.protein_id == pid) & (cfeat.id_cadena == b.id_cadena)
                      & (cfeat.feature_tipo == "CDS")]
            f = f.sort_values("solape_nt", key=lambda s: s.astype(float), ascending=False)
            tgt = f.iloc[0] if not f.empty else None
            res.update(
                fuera_mejor=f"{b.replicon}:{b.envolvente_inicio}-{b.envolvente_fin}({b.hebra})",
                fuera_suma=b.suma, fuera_pident=b.mejor_hsp_pident,
                fuera_qcov=b.cobertura_consulta_pct,
                fuera_CDS=(f"{tgt.locus_tag} {nz(tgt.producto)[:50]}" if tgt is not None else "sin CDS"),
                fuera_CDS_socio_RBH=(nz(tgt.socio_RBH_feature) if tgt is not None else ""))
        return res

    def mm_best(pid):
        h = mmh[mmh["query"] == pid]
        if h.empty:
            return {}
        h = h.sort_values("bits", ascending=False)
        b = h.iloc[0]
        q = L.get(pid, float("nan"))
        t = L.get(b.target, float("nan"))
        ann = emi.loc[b.target] if b.target in emi.index else None
        return dict(mm_target=b.target,
                    mm_target_locus=(cds_pid.loc[b.target, "locus_tag"] if b.target in cds_pid.index else ""),
                    mm_pident=b.pident, mm_qcov=round(100 * (b.qend - b.qstart + 1) / q, 1),
                    mm_tcov=round(100 * (b.tend - b.tstart + 1) / t, 1), mm_evalue=b.evalue,
                    mm_bits=b.bits,
                    mm_target_anot=(f"{nz(ann.Preferred_name)} {nz(ann.Description)[:45]}".strip()
                                    if ann is not None else ""))

    def homologous(pid, holder):
        """¿Hay similitud detectable entre la candidata y la proteína de la otra cepa?"""
        h = mmh[(mmh["query"] == pid) & (mmh.target == holder) & (mmh.evalue <= MM_EVALUE)]
        if not h.empty:
            return True
        hl = cds_pid.loc[holder, "locus_tag"] if holder in cds_pid.index else ""
        c = chains[chains.protein_id == pid]
        if c.empty or not hl:
            return False
        rn = float(noise.loc[pid, "ruido_cadena"]) if pid in noise.index else float("inf")
        over = set(c[c.suma_bitscore.astype(float) > rn + P3].id_cadena)
        f = cfeat[(cfeat.protein_id == pid) & (cfeat.locus_tag == hl) & cfeat.id_cadena.isin(over)]
        return not f.empty

    def func_elsewhere(pid, cepa):
        o = OTHER[cepa]
        if pid not in emi.index:
            return {}
        holders, broad = [], []
        for col, idx, pre in (("KEGG_ko", ko_idx, "ko:"), ("EC", ec_idx, "")):
            for x in split_ids(emi.loc[pid, col], pre):
                if x in BROAD:
                    broad.append(x)
                    continue
                for h in idx.get((o, x), []):
                    holders.append((col.replace("KEGG_ko", "KO"), x, h))
        has_ids = bool(nz(emi.loc[pid, "KEGG_ko"]) or nz(emi.loc[pid, "EC"]))
        note = f" (excluidos por familia amplia: {', '.join(sorted(set(broad)))})" if broad else ""
        if not holders:
            return dict(funcion_en_otra_cepa=("no (ningún KO/EC específico en el otro proteoma)" + note)
                        if has_ids else "sin KO/EC")
        desc, kinds = [], set()
        for kind, x, h in dict.fromkeys(holders):
            lt = cds_pid.loc[h, "locus_tag"] if h in cds_pid.index else h
            p = partner.get(h, "")
            plt = cds_pid.loc[p, "locus_tag"] if p in cds_pid.index else ""
            hom = homologous(pid, h)
            kinds.add((hom, bool(p)))
            desc.append(f"{kind} {x}: {lt} {nz(emi.loc[h, 'Preferred_name'])}"
                        + (" [homóloga]" if hom else " [sin similitud detectable]")
                        + (f" (RBH con {plt})" if p else " (sin RBH)"))
        # Prioridad: homóloga con RBH > homóloga sin RBH > no homóloga con RBH > no homóloga sin RBH
        if (True, True) in kinds:
            s = "sí, homóloga; copia adicional (la proteína de la otra cepa tiene RBH en la de origen)"
        elif (True, False) in kinds:
            s = "sí, homóloga sin RBH (posible sustitución por un homólogo)"
        elif (False, True) in kinds:
            s = "sí, no homóloga; la actividad está en ambas cepas en otra familia"
        else:
            s = "sí, no homóloga sin RBH (posible sustitución no ortóloga)"
        return dict(funcion_en_otra_cepa=s + note, funcion_otra_cepa_detalle=" | ".join(desc[:6]))

    def annotation_reliability(r):
        if r is None:
            return ""
        if r.categoria_principal == "DESC":
            return "función desconocida"
        return "función definida" if r.confianza in ("alta", "media") else "función imprecisa (confianza baja)"

    rows, block_rows = [], []
    for bid, cepa, name, pfx, a, b in BLOCKS:
        g = cds[(cds.cepa == cepa) & cds.locus_tag.str.startswith(pfx + "_")].copy()
        g["n"] = g.locus_tag.str.split("_").str[-1].astype(int)
        blk = g[g.n.between(a, b)].sort_values("orden")
        check(f"{bid}: CDS del bloque en un solo replicón", blk.replicon.nunique() == 1,
              str(blk.replicon.unique()))
        rep = blk.replicon.iloc[0]
        for r in blk.itertuples():
            pid = r.protein_id
            isc = pid in fc.index
            f = fc.loc[pid] if isc else None
            row = dict(bloque=bid, nombre_bloque=name, cepa=cepa, locus_tag=r.locus_tag,
                       protein_id=pid, inicio=r.start, fin=r.end, hebra=r.strand,
                       es_candidata=isc, categoria_v3=nz(v3.loc[pid, "categoria"]) if pid in v3.index else "",
                       socio_RBH=partner.get(pid, ""),
                       clase_pa=nz(f.clase_pa) if isc else "",
                       categoria_funcional=nz(f.categoria_principal) if isc else "",
                       subcategoria=nz(f.subcategoria) if isc else "",
                       confianza=nz(f.confianza) if isc else "",
                       fiabilidad_anotacion=annotation_reliability(f) if isc else "",
                       Preferred_name=nz(emi.loc[pid, "Preferred_name"]) if pid in emi.index else "",
                       Description=(nz(emi.loc[pid, "Description"])[:80] if pid in emi.index else ""),
                       product=nz(r.product),
                       KO=nz(emi.loc[pid, "KEGG_ko"]) if pid in emi.index else "",
                       EC=nz(emi.loc[pid, "EC"]) if pid in emi.index else "",
                       KEGG_Module=nz(emi.loc[pid, "KEGG_Module"]) if pid in emi.index else "")
            if isc:
                pr = prot.loc[pid]
                row.update(estado_contexto=nz(pr.estado_contexto), motivo_clase=nz(pr.motivo_clase),
                           marcas=nz(pr.marcas), en_cola_revision=nz(f.en_cola_revision))
                row.update(chain_summary(pid))
            row.update(mm_best(pid))
            row.update(func_elsewhere(pid, cepa))
            # ---- veredicto por proteína
            if not isc:
                vp = ("conservada (RBH)" if row["categoria_v3"] == "RBH_compartido" else
                      f"conservada ({row['categoria_v3']})")
            elif row["clase_pa"] in ("1a", "1b", "1c", "1_indeterminado"):
                vp = f"correspondencia en el locus ({row['clase_pa']})"
            elif row["clase_pa"] == "3":
                vp = "homólogo en otro locus (clase 3)"
            elif row["clase_pa"] == "4":
                vp = "no concluyente (clase 4)"
            else:
                fe = row.get("funcion_en_otra_cepa", "")
                mm_rel = (pd.notna(row.get("mm_evalue")) and row.get("mm_evalue", 1) <= MM_EVALUE
                          and row.get("mm_qcov", 0) >= MM_QCOV)
                if fe.startswith("sí, homóloga; copia adicional"):
                    vp = "función presente en ambas cepas (copia adicional)"
                elif fe.startswith("sí, homóloga sin RBH"):
                    vp = "función presente en la otra cepa con otra proteína"
                elif fe.startswith("sí, no homóloga; la actividad"):
                    vp = "actividad presente en ambas cepas (otra familia)"
                elif fe.startswith("sí, no homóloga sin RBH"):
                    vp = "actividad presente en la otra cepa (otra familia)"
                elif row.get("n_cadenas_fuera_sobre_ruido", 0) > 0 or mm_rel:
                    vp = "homólogo distante en otro locus"
                elif row.get("estado_contexto") != "intervalo_anclas":
                    vp = "sin señal; contexto limitado"
                else:
                    vp = "sin correspondencia detectada"
            row["veredicto_proteina"] = vp
            row["en_nucleo_funcional"] = bool(isc and row["fiabilidad_anotacion"] == "función definida")
            rows.append(row)

        # ---- contexto del bloque en la otra cepa (anclas RBH que flanquean el bloque)
        repg = cds[(cds.cepa == cepa) & (cds.replicon == rep)].sort_values("orden")
        o_min, o_max = blk.orden.min(), blk.orden.max()
        left = repg[(repg.orden < o_min) & repg.protein_id.isin(partner)].tail(1)
        right = repg[(repg.orden > o_max) & repg.protein_id.isin(partner)].head(1)
        ctx = dict(ancla_izq="", ancla_der="", intervalo_destino="", n_CDS_destino="",
                   CDS_destino="", estado_contexto_bloque="sin anclas a ambos lados")
        # CDS de la cepa de origen entre las anclas y los bordes del bloque (no incluidas en él)
        lo_o = left.orden.iloc[0] if not left.empty else o_min
        hi_o = right.orden.iloc[0] if not right.empty else o_max
        flank = repg[((repg.orden > lo_o) & (repg.orden < o_min)) |
                     ((repg.orden > o_max) & (repg.orden < hi_o))]
        ctx["n_CDS_flanco_origen"] = len(flank)
        ctx["CDS_flanco_origen"] = " | ".join(
            f"{d.locus_tag} {nz(emi.Preferred_name.get(d.protein_id)) or nz(d.product)[:35]}"
            f" [{nz(v3.categoria.get(d.protein_id))[:12]}"
            + (f";{fc.clase_pa.get(d.protein_id)}" if d.protein_id in fc.index else "") + "]"
            for d in flank.itertuples())
        if not left.empty and not right.empty:
            la, ra = left.iloc[0], right.iloc[0]
            pl, pr_ = cds_pid.loc[partner[la.protein_id]], cds_pid.loc[partner[ra.protein_id]]
            ctx["ancla_izq"] = f"{la.locus_tag}↔{pl.locus_tag}"
            ctx["ancla_der"] = f"{ra.locus_tag}↔{pr_.locus_tag}"
            if pl.replicon == pr_.replicon and abs(pl.orden - pr_.orden) <= MAX_INTERVAL_CDS:
                lo, hi = sorted([pl.orden, pr_.orden])
                dest = cds[(cds.cepa == OTHER[cepa]) & (cds.replicon == pl.replicon)
                           & (cds.orden > lo) & (cds.orden < hi)].sort_values("orden")
                s0 = min(pl.end, pr_.end) if pl.orden < pr_.orden else min(pl.end, pr_.end)
                ctx["intervalo_destino"] = (f"{pl.replicon}:{min(pl.end, pr_.end)}-"
                                            f"{max(pl.start, pr_.start)}")
                ctx["n_CDS_destino"] = len(dest)
                ctx["CDS_destino"] = " | ".join(
                    f"{d.locus_tag} {nz(emi.Preferred_name.get(d.protein_id)) or nz(d.product)[:35]}"
                    f" [{nz(v3.categoria.get(d.protein_id))[:12]}"
                    + (f";{fc.clase_pa.get(d.protein_id)}" if d.protein_id in fc.index else "") + "]"
                    for d in dest.itertuples())
                ctx["estado_contexto_bloque"] = ("anclas colineales; intervalo vacío" if len(dest) == 0
                                                 else "anclas colineales; intervalo con CDS")
                ctx["n_CDS_destino_candidatas"] = int(dest.protein_id.isin(fc.index).sum())
            else:
                ctx["estado_contexto_bloque"] = "anclas no colineales"
        block_rows.append(dict(bloque=bid, cepa=cepa, nombre_bloque=name, replicon=rep,
                               primer_locus=blk.locus_tag.iloc[0], ultimo_locus=blk.locus_tag.iloc[-1],
                               **ctx))

    P = pd.DataFrame(rows)
    B = pd.DataFrame(block_rows).set_index("bloque")

    # -------------------------------------------------------------- veredicto por bloque
    out_rows = []
    for bid, g in P.groupby("bloque", sort=False):
        core = g[g.en_nucleo_funcional]
        vc = core.veredicto_proteina.value_counts()
        n_core = len(core)
        n_abs = int(vc.get("sin correspondencia detectada", 0))
        n_lim = int(vc.get("sin señal; contexto limitado", 0))
        n_sub = int(vc.get("función presente en la otra cepa con otra proteína", 0)
                    + vc.get("actividad presente en la otra cepa (otra familia)", 0))
        n_cop = int(vc.get("función presente en ambas cepas (copia adicional)", 0)
                    + vc.get("actividad presente en ambas cepas (otra familia)", 0))
        n_hom = int(vc.get("homólogo distante en otro locus", 0))
        n_cons = int(g.veredicto_proteina.str.startswith(("conservada", "correspondencia")).sum())
        ctxs = B.loc[bid, "estado_contexto_bloque"]
        frac = (n_abs + n_lim) / n_core if n_core else 0
        if not ctxs.startswith("anclas colineales"):
            v = "no resuelta"
            why = f"contexto del bloque: {ctxs}"
        elif n_core < 2:
            v = "dudosa"
            why = f"núcleo funcional insuficiente ({n_core} proteína con función definida)"
        elif frac >= FRAC_RESPALDADA:
            v = "respaldada"
            why = f"{n_abs + n_lim} de {n_core} proteínas del núcleo sin correspondencia ni función en la otra cepa"
        elif frac >= FRAC_PARCIAL:
            v = "parcial"
            why = (f"{n_abs + n_lim} de {n_core} del núcleo sin correspondencia; "
                   f"{n_sub + n_cop} con función en la otra cepa, {n_hom} con homólogo distante")
        else:
            v = "parcial (función mayoritariamente presente)"
            why = (f"solo {n_abs + n_lim} de {n_core} del núcleo sin correspondencia; "
                   f"{n_sub + n_cop} con función en la otra cepa, {n_hom} con homólogo distante")
        out_rows.append(dict(
            bloque=bid, cepa=g.cepa.iloc[0], nombre_bloque=g.nombre_bloque.iloc[0],
            primer_locus=B.loc[bid, "primer_locus"], ultimo_locus=B.loc[bid, "ultimo_locus"],
            n_CDS=len(g), n_candidatas=int(g.es_candidata.sum()),
            n_clase2=int((g.clase_pa == "2").sum()), n_conservadas_o_clase1=n_cons,
            n_clase3_4=int(g.clase_pa.isin(["3", "4"]).sum()),
            n_nucleo_funcional=n_core, nucleo_sin_correspondencia=n_abs,
            nucleo_sin_senal_contexto_limitado=n_lim, nucleo_funcion_con_otra_proteina=n_sub,
            nucleo_copia_adicional=n_cop, nucleo_homologo_distante=n_hom,
            n_funcion_imprecisa=int((g.fiabilidad_anotacion == "función imprecisa (confianza baja)").sum()),
            n_funcion_desconocida=int((g.fiabilidad_anotacion == "función desconocida").sum()),
            estado_contexto_bloque=ctxs, ancla_izq=B.loc[bid, "ancla_izq"],
            ancla_der=B.loc[bid, "ancla_der"], n_CDS_destino=B.loc[bid, "n_CDS_destino"],
            veredicto_bloque=v, fundamento=why))
    V = pd.DataFrame(out_rows)

    # -------------------------------------------------------------- salidas
    pcols = ["bloque", "nombre_bloque", "cepa", "locus_tag", "protein_id", "inicio", "fin", "hebra",
             "es_candidata", "categoria_v3", "socio_RBH", "clase_pa", "veredicto_proteina",
             "en_nucleo_funcional", "fiabilidad_anotacion", "categoria_funcional", "subcategoria",
             "confianza", "Preferred_name", "Description", "product", "KO", "EC", "KEGG_Module",
             "funcion_en_otra_cepa", "funcion_otra_cepa_detalle", "estado_contexto", "motivo_clase",
             "ruido_cadena", "locus_mejor_suma", "locus_sobre_ruido", "locus_qcov",
             "n_cadenas_fuera_sobre_ruido", "fuera_mejor", "fuera_suma", "fuera_pident",
             "fuera_qcov", "fuera_CDS", "fuera_CDS_socio_RBH", "mm_target", "mm_target_locus",
             "mm_pident", "mm_qcov", "mm_tcov", "mm_evalue", "mm_bits", "mm_target_anot",
             "marcas", "en_cola_revision"]
    P = P.reindex(columns=pcols)
    P.to_csv(tdir / "block_proteins.tsv", sep="\t", index=False)
    V.to_csv(tdir / "block_verdicts.tsv", sep="\t", index=False)
    B.reset_index().to_csv(tdir / "block_context.tsv", sep="\t", index=False)
    (P.groupby(["bloque", "veredicto_proteina"]).size().rename("n_proteinas").reset_index()
     .to_csv(tdir / "protein_verdicts_by_block.tsv", sep="\t", index=False))
    pd.DataFrame([dict(parametro=k, valor=v) for k, v in dict(
        P3_bits_sobre_ruido=P3, mmseqs_evalue_max=MM_EVALUE, mmseqs_qcov_min=MM_QCOV,
        max_CDS_intervalo_colineal=MAX_INTERVAL_CDS, frac_nucleo_respaldada=FRAC_RESPALDADA,
        frac_nucleo_parcial=FRAC_PARCIAL,
        KO_EC_familia_amplia=", ".join(sorted(BROAD))).items()]).to_csv(tdir / "parameters.tsv", sep="\t", index=False)

    n_c2 = int((P.clase_pa == "2").sum())
    check("Todas las proteínas de los bloques tienen veredicto", P.veredicto_proteina.notna().all())
    check("Las candidatas de los bloques conservan su clase de functional_classification",
          all(P[P.es_candidata].apply(lambda r: r.clase_pa == fc.loc[r.protein_id, "clase_pa"], axis=1)),
          f"{n_c2} proteínas de clase 2 en los bloques")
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
    print(ck[ck.resultado != "OK"].to_string(index=False) if (ck.resultado != "OK").any() else
          f"{len(ck)} controles OK")
    print(V[["bloque", "cepa", "n_CDS", "n_clase2", "n_nucleo_funcional", "nucleo_sin_correspondencia",
             "nucleo_sin_senal_contexto_limitado", "nucleo_funcion_con_otra_proteina",
             "nucleo_copia_adicional", "nucleo_homologo_distante", "estado_contexto_bloque",
             "n_CDS_destino", "veredicto_bloque"]].to_string(index=False))


if __name__ == "__main__":
    main()
