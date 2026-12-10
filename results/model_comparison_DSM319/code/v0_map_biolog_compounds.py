"""Fase 1 de la validación, V2: traducción de las 69 fuentes de carbono de Biolog
(Fig. 3 de Aminian-Dehkordi et al. 2019) a metabolitos extracelulares de iJA1121 y
de gapseq DSM 319.

Para cada fuente se buscan, por nombre normalizado (SINONIMOS, escritos a mano):
  - metabolitos extracelulares de iJA1121 (compartimento e) y si tienen intercambio;
  - metabolitos extracelulares de gapseq (e0) y si tienen intercambio;
  - compuestos de la base ModelSEED de la misma versión de gapseq (6dd10631), para
    saber si el compuesto existe en ModelSEED aunque el modelo no lo tenga.
Vías adicionales: el identificador ModelSEED hallado en la base se busca directamente
en gapseq (cubre nombres abreviados como TRHL o CELB) y su KEGG se busca en los
metabolitos extracelulares de iJA1121 (cubre nombres con espacios o abreviados).
La propuesta automática marca el estado de cada fuente; el usuario revisa la tabla
antes de usarla. No ejecuta FBA ni modifica los modelos.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/v0_map_biolog_compounds.py
"""
import csv
import re
from pathlib import Path

from common import GAPSEQ_SBML, IJA_SBML, ROOT, TABLES, Logger, load_models, write_tsv

DATA = ROOT / "data/experimental/iJA1121_Aminian-Dehkordi_2019/fig3_biolog_69_carbon_sources.tsv"
SEED_DB = Path("/Users/mattew/Desktop/Propuesta_TDG/Modelos/gapseq/gapseq/dat/seed_metabolites_edited.tsv")

POLIMEROS = {"Dextrin", "Gelatin", "Pectin"}

# Coincidencias descartadas a mano: (fuente, modelo) -> metabolitos a quitar, con motivo.
EXCLUSIONES = {
    ("Mucic Acid", "iJA1121"): ({"GLUCARATE[e]"}, "ModelSEED anota cpd01246 (Mucic acid) con KEGG C00818 (glucarato); el ácido "
                                "múcico es galactarato (C00879), que no existe en iJA1121 ni en gapseq"),
}
# Notas de curación para casos resueltos con sinónimos no evidentes.
NOTAS = {
    "D-Raffinose": "ModelSEED llama 'Melitose' a la rafinosa (cpd00382, KEGG C00492)",
    "D-Cellobiose": "en gapseq el metabolito extracelular se llama 'CELB' (cpd00158, D-Cellobiose)",
    "myo-Inositol": "ModelSEED llama 'L-Inositol' a cpd00121, cuyo KEGG es C00137 (myo-inositol)",
    "D-Arabitol": "la única coincidencia en ModelSEED, cpd00417 'L-Arabinol' (KEGG C00532), es L-arabitol: no es el mismo compuesto",
    "Mucic Acid": "ver exclusión: ModelSEED asigna a cpd01246 el KEGG del glucarato",
    "D-Saccharic Acid": "ácido D-sacárico = D-glucarato (KEGG C00818)",
    "L-Pyroglutamic Acid": "iJA1121 nombra al metabolito por su KEGG (C01879[e], 5-oxoprolina)",
    "Quinic Acid": "iJA1121 nombra al metabolito por su KEGG (C00296[e], quinato)",
    "D-Malic Acid": "iJA1121 nombra al metabolito por su KEGG (C00497[e], (R)-malato)",
    "Dextrin": "polímero: iJA1121 lo representa con una fórmula fija (DEX[e]); gapseq no lo tiene",
}

SINONIMOS = {
    "Dextrin": ["dextrin"],
    "D-Maltose": ["maltose", "dmaltose"],
    "D-Trehalose": ["trehalose", "alphaalphatrehalose"],
    "D-Cellobiose": ["cellobiose", "dcellobiose"],
    "Gentiobiose": ["gentiobiose"],
    "Sucrose": ["sucrose"],
    "D-Turanose": ["turanose"],
    "Stachyose": ["stachyose"],
    "D-Raffinose": ["raffinose", "melitose"],
    "alpha-D-Lactose": ["lactose", "alphalactose", "alphadlactose"],
    "D-Melibiose": ["melibiose"],
    "beta-Methyl-D-Glucoside": ["methylbetadglucoside", "betamethyldglucoside", "methylbetadglucopyranoside"],
    "D-Salicin": ["salicin"],
    "N-Acetyl-D-Glucosamine": ["nacetyldglucosamine"],
    "N-Acetyl-beta-D-Mannosamine": ["nacetyldmannosamine", "nacetylbetadmannosamine"],
    "N-Acetyl-D-Galactosamine": ["nacetyldgalactosamine", "nacetyldchondrosamine"],
    "N-Acetyl Neuraminic Acid": ["nacetylneuraminate", "nacetylneuraminicacid"],
    "alpha-D-Glucose": ["dglucose", "glucose", "alphadglucose"],
    "D-Mannose": ["dmannose"],
    "D-Fructose": ["dfructose"],
    "D-Galactose": ["dgalactose", "galactose"],
    "3-Methyl Glucose": ["3omethyldglucose", "3methylglucose", "3omethylglucose"],
    "D-Fucose": ["dfucose"],
    "L-Fucose": ["lfucose"],
    "L-Rhamnose": ["lrhamnose", "rhamnose"],
    "Inosine": ["inosine"],
    "D-Sorbitol": ["dsorbitol", "sorbitol", "dglucitol"],
    "D-Mannitol": ["dmannitol", "mannitol"],
    "D-Arabitol": ["darabitol", "darabinitol"],
    "myo-Inositol": ["myoinositol", "linositol"],
    "Glycerol": ["glycerol"],
    "D-Glucose-6-PO4": ["dglucose6phosphate", "glucose6phosphate"],
    "D-Fructose-6-PO4": ["dfructose6phosphate", "fructose6phosphate"],
    "D-Aspartic Acid": ["daspartate", "dasparticacid"],
    "D-Serine": ["dserine"],
    "Gelatin": ["gelatin"],
    "Glycyl-L-Proline": ["glycylproline", "glypro", "glycyllproline"],
    "L-Alanine": ["lalanine"],
    "L-Arginine": ["larginine"],
    "L-Aspartic Acid": ["laspartate"],
    "L-Glutamic Acid": ["lglutamate"],
    "L-Histidine": ["lhistidine"],
    "L-Pyroglutamic Acid": ["5oxoproline", "5oxolproline", "lpyroglutamate", "pyroglutamate", "lpyroglutamicacid", "pyroglutamicacid"],
    "L-Serine": ["lserine"],
    "Pectin": ["pectin"],
    "D-Galacturonic Acid": ["dgalacturonate", "galacturonate"],
    "L-Galactonic Acid Lactone": ["lgalactono14lactone", "lgalactonolactone", "lgalactonicacidgammalactone", "lgalactono14lactone"],
    "D-Gluconic Acid": ["dgluconate", "gluconate"],
    "D-Glucuronic Acid": ["dglucuronate", "glucuronate"],
    "Mucic Acid": ["galactarate", "dgalactarate", "mucicacid", "mucate"],
    "Quinic Acid": ["quinate", "dquinate", "lquinate"],
    "D-Saccharic Acid": ["dglucarate", "glucarate", "saccharate"],
    "p-Hydroxy-Phenylacetic Acid": ["4hydroxyphenylacetate", "phydroxyphenylacetate"],
    "Methyl Pyruvate": ["methylpyruvate"],
    "D-Lactic Acid Methyl Ester": ["methyldlactate", "dlacticacidmethylester"],
    "L-Lactic Acid": ["llactate"],
    "Citric Acid": ["citrate"],
    "alpha-Keto-Glutaric Acid": ["2oxoglutarate", "alphaketoglutarate", "2ketoglutarate"],
    "D-Malic Acid": ["dmalate"],
    "L-Malic Acid": ["lmalate", "smalate"],
    "Bromo-Succinic Acid": ["bromosuccinate", "bromosuccinicacid"],
    "gamma-Amino-Butyric Acid": ["4aminobutanoate", "gaba", "gammaaminobutyrate", "4aminobutyrate"],
    "alpha-Hydroxy-Butyric Acid": ["2hydroxybutyrate", "2hydroxybutanoate", "alphahydroxybutyrate"],
    "beta-Hydroxy-D,L-Butyric Acid": ["3hydroxybutanoate", "3hydroxybutyrate", "r3hydroxybutanoate", "s3hydroxybutanoate",
                                      "rhydroxybutyrate", "betahydroxybutyrate"],
    "alpha-Keto-Butyric Acid": ["2oxobutanoate", "2ketobutyrate", "alphaketobutyrate", "2oxobutyrate"],
    "Acetoacetic Acid": ["acetoacetate"],
    "Propionic Acid": ["propionate", "propanoate"],
    "Acetic Acid": ["acetate"],
    "Formic Acid": ["formate"],
}


def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def kegg(m):
    k = m.annotation.get("kegg.compound", [])
    return ";".join([k] if isinstance(k, str) else k)


def main():
    log = Logger("v0_map_biolog_compounds", [GAPSEQ_SBML, IJA_SBML, DATA, SEED_DB])
    g, i = load_models()
    fuentes = [r for r in csv.DictReader((l for l in open(DATA, encoding="utf-8") if not l.startswith("#")), delimiter="\t")]
    assert set(SINONIMOS) == {f["fuente_carbono"] for f in fuentes}, "los sinónimos no cubren exactamente las 69 fuentes"

    ija_ex = {list(r.metabolites)[0].id for r in i.exchanges}
    g_ex = {list(r.metabolites)[0].id for r in g.exchanges}
    ija_e = {}
    for m in i.metabolites:
        if m.compartment == "e":
            for key in {norm(m.name.strip().removesuffix("_e").strip()), norm(m.id.removesuffix("[e]"))}:
                ija_e.setdefault(key, []).append(m)
    ija_ext = [m for m in i.metabolites if m.compartment == "e"]
    g_e = {}
    for m in g.metabolites:
        if m.compartment == "e0":
            g_e.setdefault(norm(m.name.strip().removesuffix("-e0")), []).append(m)
    seed = {}
    for row in csv.DictReader(open(SEED_DB, encoding="utf-8"), delimiter="\t"):
        if row["is_obsolete"] == "1":
            continue
        names = {row["name"], row["abbreviation"]}
        al = row.get("aliases") or ""
        for part in al.split("|"):
            if part.startswith("Name:"):
                names |= set(part[5:].split(";"))
        for nm in names:
            seed.setdefault(norm(nm), []).append(row)

    out = []
    for f in fuentes:
        src = f["fuente_carbono"]
        keys = [norm(s) for s in SINONIMOS[src]]
        mi = {m.id: m for k in keys for m in ija_e.get(k, [])}
        mg = {m.id: m for k in keys for m in g_e.get(k, [])}
        ms = {r["id"]: r for k in keys for r in seed.get(k, [])}
        # vía 2: identificador ModelSEED de la base buscado directamente en gapseq (cubre nombres abreviados)
        for cpd in ms:
            if f"{cpd}_e0" in g.metabolites:
                mg.setdefault(f"{cpd}_e0", g.metabolites.get_by_id(f"{cpd}_e0"))
        # vía 3: KEGG de la base buscado en los metabolitos extracelulares de iJA1121
        seed_kegg = {k for r in ms.values() for k in (r.get("keggID") or "").split(";") if k and k != "null"}
        for m in ija_ext:
            if seed_kegg & set(kegg(m).split(";")):
                mi.setdefault(m.id, m)
        excl, _ = EXCLUSIONES.get((src, "iJA1121"), (set(), ""))
        mi = {k: v for k, v in mi.items() if k not in excl}
        excl, _ = EXCLUSIONES.get((src, "gapseq_DSM319"), (set(), ""))
        mg = {k: v for k, v in mg.items() if k not in excl}
        ija_ok = [x for x in mi if x in ija_ex]
        g_ok = [x for x in mg if x in g_ex]
        if src in POLIMEROS:
            estado = "polimero"
        elif ija_ok and g_ok:
            estado = "intercambio_en_ambos"
        elif ija_ok:
            estado = "intercambio_solo_iJA1121"
        elif g_ok:
            estado = "intercambio_solo_gapseq"
        else:
            estado = "sin_intercambio_en_ninguno"
        out.append({
            "fuente_carbono": src, "in_vivo": f["in_vivo"], "iJA1121_fig3": f["iJA1121"],
            "iJA1121_met_e": ";".join(mi), "iJA1121_nombre": ";".join(m.name for m in mi.values()),
            "iJA1121_kegg": ";".join(kegg(m) for m in mi.values()),
            "iJA1121_con_intercambio": ";".join(ija_ok),
            "gapseq_met_e0": ";".join(mg), "gapseq_nombre": ";".join(m.name for m in mg.values()),
            "gapseq_kegg": ";".join(kegg(m) for m in mg.values()),
            "gapseq_con_intercambio": ";".join(g_ok),
            "modelseed_db": ";".join(f"{k}:{v['name']}" for k, v in ms.items()),
            "estado_automatico": estado,
            "intercambio_iJA1121_propuesto": ija_ok[0] if ija_ok else "",
            "intercambio_gapseq_propuesto": g_ok[0] if g_ok else "",
            "nota_curacion": NOTAS.get(src, ""),
        })
    from collections import Counter
    c = Counter(x["estado_automatico"] for x in out)
    log("estados automáticos:", dict(c))
    for x in out:
        log(f"   {x['fuente_carbono']:30s} {x['estado_automatico']:27s} iJA[{x['iJA1121_con_intercambio'] or x['iJA1121_met_e'] or '-'}] "
            f"gapseq[{x['gapseq_con_intercambio'] or x['gapseq_met_e0'] or '-'}] seed[{x['modelseed_db'][:70] or '-'}]")
    write_tsv(TABLES / "v0_biolog_compound_mapping_candidates.tsv", out, list(out[0].keys()))
    log.save()


if __name__ == "__main__":
    main()
