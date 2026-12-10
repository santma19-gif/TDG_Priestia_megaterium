"""P0.2 Mapeo del medio de iJA1121 a identificadores ModelSEED de gapseq.

1. Busca candidatos automáticamente (KEGG compound y nombre) para cada
   intercambio abierto (límite inferior < 0) de iJA1121.
2. Aplica un mapeo curado (MAPEO_CURADO, con su evidencia) y verifica en el
   SBML de gapseq que el metabolito existe, que tiene reacción de intercambio y
   que la fórmula coincide.
3. Evalúa en iJA1121 el papel de metanol (METHOL), formamida (FORMIE) y
   shikimato-3-fosfato (SME3P): crecimiento con su entrada cerrada y rango de
   flujo (FVA) en el óptimo.
4. Lista los compuestos del medio propio de gapseq que no están en el de
   iJA1121 (candidatos para el escenario B de P1).

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/p02_medium_mapping.py
"""
from cobra.flux_analysis import flux_variability_analysis

from common import (GAPSEQ_MEDIUM_CSV, GAPSEQ_SBML, IJA_SBML, TABLES, Logger,
                    load_models, write_tsv)

# Intercambio iJA1121 -> metabolito extracelular de gapseq (None = sin equivalente).
MAPEO_CURADO = {
    "Re_bm01273": ("cpd00027_e0", "D-glucosa; KEGG C00031 en ambos"),
    "Re_bm01276": ("cpd00048_e0", "sulfato; KEGG C00059 en ambos"),
    "Re_bm01286": ("cpd00971_e0", "Na+; KEGG C01330 en ambos"),
    "Re_bm01294": ("cpd00063_e0", "Ca2+; KEGG C00076 en ambos"),
    "Re_bm01301": ("cpd00001_e0", "H2O; KEGG C00001 en ambos"),
    "Re_bm01302": ("cpd00007_e0", "O2; KEGG C00007 en ambos"),
    "Re_bm01304": ("cpd00013_e0", "amonio: iJA1121 anota KEGG C00014 (amoníaco) pero su fórmula es H4N con carga +1, "
                                  "igual que cpd00013 (KEGG C01342, NH4+); mismo compuesto, distinta anotación"),
    "Re_bm01306": ("cpd00205_e0", "K+; KEGG C00238 en ambos"),
    "Re_bm01307": ("cpd00254_e0", "Mg2+; KEGG C00305 en ambos"),
    "Re_bm01308": ("cpd10515_e0", "Fe2+; KEGG C14818 en ambos"),
    "Re_bm01309": ("cpd00067_e0", "H+; KEGG C00080 en ambos"),
    "Re_bm01313": ("cpd00009_e0", "fosfato; KEGG C00009 en ambos"),
    "Re_bm01675": ("cpd00116_e0", "metanol: iJA1121 no anota KEGG; nombre 'methanol' y fórmula CH4O iguales a cpd00116 (KEGG C00132)"),
    "Re_bm01683": (None, "formamida (KEGG C00488): gapseq solo la tiene en el citosol (cpd00378_c0), sin intercambio ni transporte"),
    "Re_bm01686": (None, "shikimato-3-fosfato (sin KEGG en iJA1121): gapseq solo tiene 3-fosfoshikimato citosólico (cpd02030_c0), "
                         "sin intercambio ni transporte"),
}
ESPECIALES = {"Re_bm01675": "METHOL", "Re_bm01683": "FORMIE", "Re_bm01686": "SME3P"}


def kegg(m):
    k = m.annotation.get("kegg.compound", [])
    return [k] if isinstance(k, str) else list(k)


def main():
    log = Logger("p02_medium_mapping", [GAPSEQ_SBML, IJA_SBML, GAPSEQ_MEDIUM_CSV])
    g, i = load_models()
    g_ex = {list(r.metabolites)[0].id: r for r in g.exchanges}

    # 1. candidatos automáticos
    cand_rows = []
    for rid in i.medium:
        m = list(i.reactions.get_by_id(rid).metabolites)[0]
        ks = set(kegg(m))
        nm = m.name.replace("_e", "").lower()
        for x in g.metabolites:
            if x.compartment != "e0":
                continue
            by_kegg = bool(ks & set(kegg(x)))
            by_name = x.name.lower().replace("-e0", "") == nm
            if by_kegg or by_name:
                cand_rows.append({"intercambio_iJA1121": rid, "met_iJA1121": m.id, "nombre_iJA1121": m.name,
                                  "candidato_gapseq": x.id, "nombre_gapseq": x.name,
                                  "criterio": "+".join(c for c, v in [("kegg", by_kegg), ("nombre", by_name)] if v)})
    write_tsv(TABLES / "p02_medium_candidates.tsv", cand_rows,
              ["intercambio_iJA1121", "met_iJA1121", "nombre_iJA1121", "candidato_gapseq", "nombre_gapseq", "criterio"])
    log(f"candidatos automáticos: {len(cand_rows)} (tables/p02_medium_candidates.tsv)")

    # 2. mapeo curado verificado
    assert set(MAPEO_CURADO) == set(i.medium), "el mapeo curado no cubre exactamente el medio de iJA1121"
    rows = []
    log("\n== mapeo curado")
    for rid, (gid, evid) in MAPEO_CURADO.items():
        r = i.reactions.get_by_id(rid)
        m = list(r.metabolites)[0]
        row = {"intercambio_iJA1121": rid, "met_iJA1121": m.id, "nombre_iJA1121": m.name,
               "formula_iJA1121": m.formula, "kegg_iJA1121": ";".join(kegg(m)),
               "toma_max_iJA1121": -r.lower_bound, "met_gapseq": gid or "", "evidencia": evid}
        if gid:
            x = g.metabolites.get_by_id(gid)
            ex = g_ex.get(gid)
            row.update({"nombre_gapseq": x.name, "formula_gapseq": x.formula, "kegg_gapseq": ";".join(kegg(x)),
                        "intercambio_gapseq": ex.id if ex else "",
                        "formula_igual": "si" if x.formula == m.formula else "no"})
            assert ex is not None, f"{gid} no tiene intercambio en gapseq"
            row["estado"] = "mapeado"
        else:
            row["estado"] = "sin_equivalente"
        rows.append(row)
        log(f"   {rid:11s} {m.id:10s} -> {gid or '—':12s} {row['estado']:15s} fórmula igual: {row.get('formula_igual', '—')}")
    write_tsv(TABLES / "p02_medium_mapping.tsv", rows,
              ["intercambio_iJA1121", "met_iJA1121", "nombre_iJA1121", "formula_iJA1121", "kegg_iJA1121",
               "toma_max_iJA1121", "met_gapseq", "nombre_gapseq", "formula_gapseq", "kegg_gapseq",
               "intercambio_gapseq", "formula_igual", "estado", "evidencia"])

    # 3. papel de METHOL, FORMIE y SME3P en iJA1121
    log("\n== iJA1121: metanol, formamida y shikimato-3-fosfato")
    base = i.slim_optimize()
    log(f"   crecimiento en su medio: {base:.6f}")
    role = []
    fva = flux_variability_analysis(i, list(ESPECIALES), fraction_of_optimum=1.0)
    for rid, short in ESPECIALES.items():
        r = i.reactions.get_by_id(rid)
        others = [(x.id, x.reaction) for x in list(r.metabolites)[0].reactions if x.id != rid]
        with i:
            r.lower_bound = 0.0
            mu = i.slim_optimize()
        role.append({"intercambio": rid, "metabolito": short, "fva_min": fva.loc[rid, "minimum"],
                     "fva_max": fva.loc[rid, "maximum"], "crecimiento_sin_entrada": mu,
                     "otras_reacciones": " | ".join(f"{a}: {b}" for a, b in others)})
        log(f"   {short:7s} FVA en el óptimo [{fva.loc[rid, 'minimum']:.4g}, {fva.loc[rid, 'maximum']:.4g}] | "
            f"crecimiento sin entrada {mu:.6f} | {others}")
    with i:
        for rid in ESPECIALES:
            i.reactions.get_by_id(rid).lower_bound = 0.0
        mu3 = i.slim_optimize()
    log(f"   crecimiento con las tres entradas cerradas: {mu3:.6f}")
    role.append({"intercambio": "las_tres", "metabolito": "METHOL+FORMIE+SME3P", "crecimiento_sin_entrada": mu3})
    write_tsv(TABLES / "p02_ija1121_special_exchanges.tsv", role,
              ["intercambio", "metabolito", "fva_min", "fva_max", "crecimiento_sin_entrada", "otras_reacciones"])

    # 4. medio propio de gapseq frente al medio de iJA1121 mapeado
    mapped = {gid for gid, _ in MAPEO_CURADO.values() if gid}
    csv_medium = {}
    for line in open(GAPSEQ_MEDIUM_CSV, encoding="utf-8").read().splitlines()[1:]:
        cpd, name, flux = line.split(",")
        csv_medium[f"{cpd}_e0"] = (name, float(flux))
    model_medium = {list(g.reactions.get_by_id(k).metabolites)[0].id: v for k, v in g.medium.items()}
    same = {k: v[1] for k, v in csv_medium.items()} == model_medium
    log(f"\n== medio de gapseq: medium.csv coincide con model.medium del SBML: {same}")
    extra = []
    for mid, (name, flux) in sorted(csv_medium.items()):
        if mid not in mapped:
            extra.append({"met_gapseq": mid, "nombre": name, "toma_max_gapseq": flux,
                          "en_biomasa_gapseq": "si" if g.metabolites.get_by_id(mid.replace("_e0", "_c0")) in
                          g.reactions.bio1.metabolites else "no"
                          if mid.replace("_e0", "_c0") in g.metabolites else "sin_c0"})
    for e in extra:
        log(f"   solo en medio gapseq: {e['met_gapseq']:12s} {e['nombre']:10s} toma {e['toma_max_gapseq']:6g} | en biomasa: {e['en_biomasa_gapseq']}")
    write_tsv(TABLES / "p02_gapseq_only_medium.tsv", extra, ["met_gapseq", "nombre", "toma_max_gapseq", "en_biomasa_gapseq"])
    log.save()


if __name__ == "__main__":
    main()
