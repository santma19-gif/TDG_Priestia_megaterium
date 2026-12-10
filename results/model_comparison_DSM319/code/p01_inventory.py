"""P0.1 Inventario estructural de gapseq DSM 319 e iJA1121.

Cuenta reacciones por categoría (misma definición en ambos modelos),
metabolitos, genes y compartimentos; separa en gapseq las reacciones del
borrador (homología) de las añadidas en el gap-filling (presentes en el modelo
final y ausentes del borrador); traduce los genes de gapseq (ORF de pyrodigal)
a locus tags de NCBI por coordenadas y mide el solapamiento de genes con
iJA1121.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/p01_inventory.py
"""
import re
from collections import Counter, defaultdict

from common import (GAPSEQ_DRAFT, GAPSEQ_SBML, IJA_SBML, NCBI_GFF, PYRODIGAL_GFF,
                    TABLES, Logger, base_metabolite_id, load, reaction_category,
                    write_tsv)

CATS = ["interna", "transporte", "intercambio", "demanda", "sumidero", "biomasa"]


def parse_gff_cds(path, key):
    """Devuelve {id: (seq, start, end, strand)} para los CDS de un GFF."""
    out = {}
    for line in open(path, encoding="utf-8"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].strip(";").split(";") if "=" in kv)
        if key in attrs:
            out[attrs[key]] = (f[0], int(f[3]), int(f[4]), f[6])
    return out


def stop_key(seq, start, end, strand):
    return (seq, strand, end if strand == "+" else start)


def main():
    log = Logger("p01_inventory", [GAPSEQ_SBML, GAPSEQ_DRAFT, IJA_SBML, NCBI_GFF, PYRODIGAL_GFF])
    g = load(GAPSEQ_SBML)
    draft_ids = {r.id for r in load(GAPSEQ_DRAFT).reactions}
    i = load(IJA_SBML)

    # ---------------- reacciones ----------------
    rows = []
    summary = []
    for name, m in [("gapseq_DSM319", g), ("iJA1121", i)]:
        cnt = Counter()
        cnt_gf = Counter()
        no_gpr = Counter()
        for r in m.reactions:
            cat = reaction_category(m, r)
            cnt[cat] += 1
            gf = ""
            if name == "gapseq_DSM319":
                gf = "si" if r.id not in draft_ids else "no"
                if gf == "si":
                    cnt_gf[cat] += 1
            if not r.gene_reaction_rule.strip():
                no_gpr[cat] += 1
            ec = r.annotation.get("ec-code", "")
            rows.append({
                "modelo": name, "reaccion": r.id, "nombre": r.name, "categoria": cat,
                "gapfill": gf, "subsistema_autor": r.subsystem,
                "ec": ";".join(ec) if isinstance(ec, list) else ec,
                "n_genes": len(r.genes), "gpr": r.gene_reaction_rule,
                "limites": f"{r.lower_bound}|{r.upper_bound}",
            })
        log(f"== {name}: {len(m.reactions)} reacciones")
        for c in CATS:
            extra = f" (gap-filling: {cnt_gf[c]})" if name == "gapseq_DSM319" else ""
            log(f"   {c:12s} {cnt[c]:5d}  sin GPR {no_gpr[c]:5d}{extra}")
            summary.append({"modelo": name, "metrica": f"reacciones_{c}", "valor": cnt[c]})
            summary.append({"modelo": name, "metrica": f"reacciones_{c}_sin_gpr", "valor": no_gpr[c]})
            if name == "gapseq_DSM319":
                summary.append({"modelo": name, "metrica": f"reacciones_{c}_gapfill", "valor": cnt_gf[c]})
        summary.append({"modelo": name, "metrica": "reacciones_total", "valor": len(m.reactions)})

        # metabolitos
        comp = Counter(met.compartment for met in m.metabolites)
        bases = {base_metabolite_id(met.id) for met in m.metabolites}
        log(f"   metabolitos {len(m.metabolites)} | por compartimento {dict(comp)} | únicos sin compartimento {len(bases)}")
        summary.append({"modelo": name, "metrica": "metabolitos_total", "valor": len(m.metabolites)})
        summary.append({"modelo": name, "metrica": "metabolitos_unicos_sin_compartimento", "valor": len(bases)})
        for c, n in sorted(comp.items(), key=lambda x: str(x[0])):
            summary.append({"modelo": name, "metrica": f"metabolitos_{c}", "valor": n})
        summary.append({"modelo": name, "metrica": "compartimentos", "valor": ";".join(f"{k}={v}" for k, v in m.compartments.items())})
        summary.append({"modelo": name, "metrica": "genes_declarados", "valor": len(m.genes)})
        log(f"   genes declarados {len(m.genes)} | compartimentos {m.compartments}")

    # categoría propia vs subsistema del autor en iJA1121
    cross = Counter((row["categoria"], row["subsistema_autor"]) for row in rows
                    if row["modelo"] == "iJA1121" and row["subsistema_autor"] in ("Exchange reaction", "Transporting system")
                    or (row["modelo"] == "iJA1121" and row["categoria"] in ("intercambio", "transporte", "demanda")))
    log("\n== iJA1121: categoría propia vs subsistema del autor (intercambio/transporte)")
    for (c, s), n in sorted(cross.items()):
        log(f"   {c:12s} | {s:25s} | {n}")
    write_tsv(TABLES / "p01_reaction_inventory.tsv", rows,
              ["modelo", "reaccion", "nombre", "categoria", "gapfill", "subsistema_autor", "ec", "n_genes", "gpr", "limites"])

    # ---------------- genes ----------------
    ncbi = parse_gff_cds(NCBI_GFF, "locus_tag")
    pyro = parse_gff_cds(PYRODIGAL_GFF, "ID")
    by_stop = defaultdict(list)
    for lt, (s, a, b, st) in ncbi.items():
        by_stop[stop_key(s, a, b, st)].append((lt, a, b))
    ija_genes = {x.id for x in i.genes}
    ncbi_tags = set(ncbi)
    ija_valid = ija_genes & ncbi_tags
    ija_invalid = sorted(ija_genes - ncbi_tags)
    log(f"\n== genes iJA1121: declarados {len(ija_genes)} | con locus tag NCBI válido {len(ija_valid)} | "
        f"identificadores no válidos {len(ija_invalid)}: {ija_invalid}")

    grows = []
    match = Counter()
    g2lt = {}
    for gene in g.genes:
        pid = re.sub(r"^(\w+?)_(\d)_(\d+)$", r"\1.\2_\3", gene.id)  # CP001982_1_53 -> CP001982.1_53
        if pid not in pyro:
            match["sin_coordenadas"] += 1
            grows.append({"gen_gapseq": gene.id, "tipo": "sin_coordenadas"})
            continue
        s, a, b, st = pyro[pid]
        hits = by_stop.get(stop_key(s, a, b, st), [])
        if not hits:
            tipo, lt = "sin_cds_ncbi", ""
        else:
            lt, na, nb = hits[0]
            tipo = "exacta" if (na, nb) == (a, b) else "mismo_stop"
            if len(hits) > 1:
                tipo += "_multiple"
            g2lt[gene.id] = lt
        match[tipo] += 1
        grows.append({"gen_gapseq": gene.id, "inicio": a, "fin": b, "hebra": st,
                      "locus_tag": lt, "tipo": tipo, "en_iJA1121": "si" if lt in ija_valid else "no",
                      "n_reacciones_gapseq": len(gene.reactions)})
    write_tsv(TABLES / "p01_gene_mapping.tsv", grows,
              ["gen_gapseq", "inicio", "fin", "hebra", "locus_tag", "tipo", "en_iJA1121", "n_reacciones_gapseq"])
    g_lts = set(g2lt.values())
    both = g_lts & ija_valid
    log(f"== genes gapseq: {len(g.genes)} | traducción a locus tag: {dict(match)}")
    log(f"   locus tags distintos en gapseq {len(g_lts)} | iJA1121 válidos {len(ija_valid)}")
    log(f"   en ambos {len(both)} | solo gapseq {len(g_lts - ija_valid)} | solo iJA1121 {len(ija_valid - g_lts)}")
    for k, v in [("genes_ija_locus_validos", len(ija_valid)), ("genes_ija_identificadores_no_validos", len(ija_invalid)),
                 ("genes_gapseq_con_locus_tag", len(g_lts)), ("genes_en_ambos", len(both)),
                 ("genes_solo_gapseq", len(g_lts - ija_valid)), ("genes_solo_iJA1121", len(ija_valid - g_lts))]:
        summary.append({"modelo": "comparacion", "metrica": k, "valor": v})
    for k, v in match.items():
        summary.append({"modelo": "gapseq_DSM319", "metrica": f"traduccion_gen_{k}", "valor": v})
    write_tsv(TABLES / "p01_summary.tsv", summary, ["modelo", "metrica", "valor"])
    log.save()


if __name__ == "__main__":
    main()
