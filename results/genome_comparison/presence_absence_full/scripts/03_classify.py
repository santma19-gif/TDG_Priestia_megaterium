#!/usr/bin/env python3
"""Análisis completo de presencia/ausencia (1095 candidatas): cadenas, loci, E1-E5, clases y marcas.

Ejecutar desde la raíz del repositorio con Python del entorno `sintenia`:
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python3 -I -B \
        results/genome_comparison/presence_absence_full/scripts/03_classify.py

Mismo protocolo que la segunda ejecución de verificación. Todas las funciones y parámetros (cadenas,
loci, contexto, features, clases, subtipos, P1-P13, P3 = 10 bits, P11 con 80 %) se IMPORTAN sin cambios de
presence_absence_verification/scripts/03_classify.py. Este script solo reproduce el bucle por proteína de
ese archivo (sin la tabla de sensibilidad del margen y sin las comprobaciones propias de la verificación)
y escribe las tablas del análisis completo. La equivalencia se comprueba al final con las proteínas comunes
con la verificación (tables/comparison_with_verification.tsv).
Reglas: presence_absence_verification/reports/verification_protocol.md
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

F = Path("results/genome_comparison/presence_absence_full")
T = F / "tables"
VER = Path("results/genome_comparison/presence_absence_verification")
_spec = importlib.util.spec_from_file_location("verif_classify", VER / "scripts/03_classify.py")
verif = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(verif)
pilot = verif.pilot

# parámetros y funciones del protocolo verificado (importados, no redefinidos)
NPERM, MARGIN, MULTI_REL, MULTI_MIN = verif.NPERM, verif.MARGIN, verif.MULTI_REL, verif.MULTI_MIN
COV_PARTIAL, SHORT, CHROM_NBRC, OTHER, FAA = verif.COV_PARTIAL, verif.SHORT, verif.CHROM_NBRC, verif.OTHER, verif.FAA
build_chains, chain_record, max_chain_score = verif.build_chains, verif.chain_record, verif.max_chain_score
anchor_interval, projection_pieces, majority = verif.anchor_interval, verif.projection_pieces, verif.majority
chain_features, assign_loci, classify, label = verif.chain_features, verif.assign_loci, verif.classify, verif.label
signals_1c, weak_only_1c, ivl_overlap = verif.signals_1c, verif.weak_only_1c, verif.ivl_overlap

EXPECTED_PARAMS = dict(NPERM=10, MARGIN=10.0, GAP_FACTOR=3, QOV_MAX=0.20, FEAT_MIN=0.20, CDS_1A_MIN=0.50,
                       MAJORITY=0.5, FLANK_MAX=100_000, MULTI_MIN=3, MULTI_REL=0.80, COV_PARTIAL=50.0, SHORT=100)
OUTFILES = ["hsp.tsv", "chains.tsv", "chain_features.tsv", "noise.tsv", "proteins.tsv", "summary.tsv",
            "review_queue.tsv", "duplicates.tsv", "comparison_with_verification.tsv"]


def main():
    for k, v in EXPECTED_PARAMS.items():
        if getattr(verif, k) != v:
            sys.exit(f"ERROR: parámetro {k} = {getattr(verif, k)} distinto del aprobado ({v})")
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
    with open(F / "inputs/full_set.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["protein_id"]] = r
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
        hs_real[s] = pilot.read_hsps(F / f"alignments/tblastn_{d}.tsv")
        raw = pilot.read_hsps(F / f"alignments/perm_{d}.tsv")
        grp = defaultdict(lambda: defaultdict(list))
        for qid, v in raw.items():
            pid, k = qid.rsplit("__perm", 1)
            grp[pid][k] = v
        hs_perm[s] = grp
        extra = set(hs_real[s]) - set(meta)
        if extra:
            sys.exit(f"ERROR: consultas desconocidas en {d}: {extra}")

    hsp_rows, chain_rows, feat_rows, noise_rows, prot_rows = [], [], [], [], []
    # ---------------- bucle por proteína: reproducido de presence_absence_verification/scripts/03_classify.py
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
        chains = [chain_record(ch, qlen, ch[0]["slen"]) for ch in build_chains(hsps, qlen)]
        chains.sort(key=lambda c: (-c["score"], c["hsps"][0]["idx"], tuple(h["idx"] for h in c["hsps"])))
        for i, c in enumerate(chains, 1):
            c["id"] = i
            c["in_interval"], c["int_frac_chain"] = False, ""
            if p["interval"] and p["interval"][0] == c["rep"]:
                fc, fi, okk = majority(c["aligned"], c["aligned_len"], p["interval"][1:])
                c["in_interval"], c["int_frac_chain"] = okk, round(fc, 3)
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
        for c in chains:
            c["shares"] = [o["id"] for o in chains if o is not c and o["rep"] == c["rep"] and o["strand"] == c["strand"]
                           and ivl_overlap(c["aligned"], o["aligned"]) > 0]
        clase, sub, motivo, pr = classify(p, chains, loci, MARGIN)
        for c in chains:
            c["status"] = c["_st"]
        loci_sobre = [L for L in loci if L["founder"]["status"] == "sobre_ruido"]   # suma > ruido_cadena + 10
        flags = []
        n_otros = sum(1 for L in loci_sobre if not L["founder"]["in_locus"])
        if n_otros:
            flags.append("homólogos_en_otros_loci")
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
    # ---------------- fin del bucle reproducido

    def wtsv(name, header, rows):
        with open(T / name, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(header)
            w.writerows(rows)
    CH_HDR = ["protein_id", "cepa_origen", "grupo", "id_cadena", "id_locus", "fundadora", "replicon", "hebra",
              "envolvente_inicio", "envolvente_fin", "intervalos_alineados", "nt_alineados", "nt_entre_HSP",
              "nt_solape_entre_HSP", "n_hsp", "hsp_idx", "suma_bitscore", "mejor_hsp_bitscore", "mejor_hsp_pident",
              "estado_E1", "n_hsp_bajo_ruido_hsp", "cobertura_consulta_pct", "marcos", "paradas_internas",
              "uniones_d", "en_intervalo_anclas", "frac_cadena_en_intervalo", "en_proyeccion",
              "frac_cadena_en_proyeccion", "frac_proyeccion_cubierta", "en_locus_correspondiente",
              "senales_1c", "CDS_misma_hebra_contadas", "CDS_ocupada_por_socio_RBH_de_otra", "comparte_ADN_con"]
    wtsv("hsp.tsv", ["protein_id", "cepa_origen", "grupo", "hsp_idx"] + pilot.FIELDS +
         ["replicon_destino", "hebra", "s_inicio", "s_fin", "stops_en_sseq", "estado_hsp", "cadenas"], hsp_rows)
    wtsv("chains.tsv", CH_HDR, chain_rows)
    wtsv("chain_features.tsv", ["protein_id", "id_cadena", "feature_tipo", "locus_tag", "protein_id_feature", "hebra_feature",
                                "misma_hebra", "solape_nt", "pct_huella_cadena", "pct_feature", "cuenta_P7",
                                "categoria_v3_feature", "socio_RBH_feature", "producto"], feat_rows)
    wtsv("noise.tsv", ["protein_id", "cepa_origen", "grupo", "longitud_aa", "clase_longitud", "ruido_hsp", "ruido_cadena",
                       "ruido_cadena_menos_hsp", "mediana_max_cadena_perm", "max_cadena_por_perm", "max_hsp_por_perm"], noise_rows)
    with open(T / "proteins.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prot_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(prot_rows)

    # cola de revisión dirigida
    rq = [[r["protein_id"], r["cepa_origen"], r["replicon"], r["grupo"], r["longitud_aa"], label(r["clase"], r["subtipo"]),
           r["motivo_revision"], r["marcas"], r["motivo_clase"], r["product"]] for r in prot_rows if r["motivo_revision"]]
    wtsv("review_queue.tsv", ["protein_id", "cepa_origen", "replicon", "grupo", "longitud_aa", "clase", "motivo_revision",
                              "marcas", "motivo_clase", "product"], rq)

    # duplicados en el origen dentro de las 1095 (por secuencia única)
    byg = defaultdict(list)
    for r in prot_rows:
        byg[r["id_grupo_duplicado"] or r["protein_id"]].append(r)
    dups = []
    for g, rs in sorted(byg.items()):
        if len(rs) < 2 and not rs[0]["id_grupo_duplicado"]:
            continue
        labs = sorted({label(r["clase"], r["subtipo"]) for r in rs})
        dups.append([g, len(rs), ",".join(r["protein_id"] for r in rs), ",".join(sorted({r["grupo"] for r in rs})),
                     ",".join(labs), len(labs) == 1, ",".join(sorted({x for r in rs for x in r["duplicados"].split(",") if x}
                                                                     - {r["protein_id"] for r in rs}))])
    wtsv("duplicates.tsv", ["id_grupo_duplicado", "n_en_1095", "proteinas_en_1095", "grupos", "clases", "clase_concordante",
                            "copias_fuera_de_las_1095"], dups)

    def unique_label(rs):
        labs = sorted({label(r["clase"], r["subtipo"]) for r in rs})
        return labs[0] if len(labs) == 1 else "discordante(" + "|".join(labs) + ")"

    summ = []
    for (s, rep), n in sorted(Counter((r["cepa_origen"], r["replicon"]) for r in prot_rows).items()):
        summ.append(["procesadas_por_replicon", f"{s}:{rep}", "n", n])
    groups = sorted({r["grupo"] for r in prot_rows}) + ["TOTAL"]
    for g in groups:
        rs = [r for r in prot_rows if g == "TOTAL" or r["grupo"] == g]
        summ.append(["procesadas", g, "n", len(rs)])
        for k, n in sorted(Counter(label(r["clase"], r["subtipo"]) for r in rs).items()):
            summ.append(["clase_bruto", g, k, n])
        u = defaultdict(list)
        for r in rs:
            u[r["id_grupo_duplicado"] or r["protein_id"]].append(r)
        summ.append(["secuencias_unicas", g, "n", len(u)])
        for k, n in sorted(Counter(unique_label(v) for v in u.values()).items()):
            summ.append(["clase_secuencia_unica", g, k, n])
        for lc in ("corta", "intermedia", "larga"):
            for k, n in sorted(Counter(label(r["clase"], r["subtipo"]) for r in rs if r["clase_longitud"] == lc).items()):
                summ.append([f"clase_bruto_{lc}", g, k, n])
        for k, n in sorted(Counter(f for r in rs for f in r["marcas"].split(",") if f).items()):
            summ.append(["marca", g, k, n])
        for k, n in sorted(Counter(f for r in rs for f in r["motivo_revision"].split(",") if f).items()):
            summ.append(["motivo_revision", g, k, n])
        summ.append(["proteinas_en_revision", g, "total", sum(bool(r["motivo_revision"]) for r in rs)])
    wtsv("summary.tsv", ["tipo", "grupo", "valor", "n"], summ)

    # equivalencia con la segunda ejecución de verificación (proteínas comunes)
    vp = {r["protein_id"]: r for r in csv.DictReader(open(VER / "tables/proteins.tsv"), delimiter="\t")}
    vc = defaultdict(list)
    for r in csv.DictReader(open(VER / "tables/chains.tsv"), delimiter="\t"):
        vc[r["protein_id"]].append([r[k] for k in CH_HDR if k != "grupo"])
    fc = defaultdict(list)
    for row in chain_rows:
        fc[row[0]].append([str(x) for i, x in enumerate(row) if CH_HDR[i] != "grupo"])
    comp = []
    for r in prot_rows:
        pid = r["protein_id"]
        if pid not in vp:
            continue
        diff = [k for k in r if k not in ("conjunto",) and str(r[k]) != vp[pid].get(k, "")]
        same_chains = fc[pid] == vc[pid]
        comp.append([pid, r["grupo"], label(r["clase"], r["subtipo"]), label(vp[pid]["clase"], vp[pid]["subtipo"]),
                     not diff and same_chains, ",".join(diff), same_chains])
    wtsv("comparison_with_verification.tsv", ["protein_id", "grupo", "clase_completo", "clase_verificacion",
                                              "identico", "columnas_distintas", "cadenas_identicas"], comp)
    print("proteínas:", len(prot_rows), "| cadenas:", len(chain_rows), "| HSP:", len(hsp_rows))
    print("comunes con la verificación:", len(comp), "| idénticas:", sum(c[4] for c in comp))
    print("en revisión:", len(rq))


if __name__ == "__main__":
    main()
