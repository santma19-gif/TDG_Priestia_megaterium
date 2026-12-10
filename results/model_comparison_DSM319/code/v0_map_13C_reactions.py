"""Fase 1 de la validación, V1: traducción de las 16 reacciones de la Fig. 10/Tabla 3
de Aminian-Dehkordi et al. (2019) a reacciones de iJA1121 y de gapseq DSM 319.

Cada reacción experimental se define como una conversión neta entre clases de
compuestos KEGG (lado A -> lado B). Una reacción del modelo es candidata si tiene
todos los compuestos de A en un lado y todos los de B en el otro, en cualquier
compartimento. Se registra su orientación respecto de A -> B (+1 o -1) y una
propuesta automática:
  incluir  el EC anotado coincide con alguno de los esperados para la conversión;
  revisar  todo lo demás (sin EC, EC distinto, rutas alternativas como el PTS).
La propuesta NO es la traducción final: el usuario revisa la tabla antes de usarla.

No ejecuta FBA ni modifica los modelos.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/v0_map_13C_reactions.py
"""
import csv

from common import (GAPSEQ_SBML, IJA_SBML, ROOT, TABLES, Logger, load_models,
                    write_tsv)

DATA = ROOT / "data/experimental/iJA1121_Aminian-Dehkordi_2019/fig10_13C_fluxes_fva.tsv"

# Clases de compuestos (KEGG). Incluyen los anómeros que usa ModelSEED.
K = {
    "glc": {"C00031", "C00267", "C00221"},
    "g6p": {"C00092", "C00668", "C01172"},
    "f6p": {"C00085", "C05345"},
    "fdp": {"C00354", "C05378"},
    "gap": {"C00118"},
    "dhap": {"C00111"},
    "3pg": {"C00197"},
    "2pg": {"C00631"},
    "pep": {"C00074"},
    "pyr": {"C00022"},
    "e4p": {"C00279"},
    "x5p": {"C00231"},
    "r5p": {"C00117"},
    "s7p": {"C05382"},
    "accoa": {"C00024"},
    "acdhlam": {"C16255"},  # S-acetildihidrolipoamida (paso E1 de la PDH en varias bases)
    "ac": {"C00033"},
    "actp": {"C00227"},
    "oaa": {"C00036"},
    "cit": {"C00158"},
    "fum": {"C00122"},
    "mal": {"C00149"},
}

# n de la Tabla 3 -> (nombre, alternativas [(A, B)], EC esperados)
CONV = {
    1: ("G6P <-> F6P (fosfoglucosa isomerasa)", [({"g6p"}, {"f6p"})], {"5.3.1.9"}),
    2: ("Glucosa -> G6P (hexoquinasa / PTS)", [({"glc"}, {"g6p"})], {"2.7.1.1", "2.7.1.2", "2.7.1.199", "2.7.1.69"}),
    3: ("2PG <-> PEP (enolasa)", [({"2pg"}, {"pep"})], {"4.2.1.11"}),
    4: ("PEP -> piruvato (piruvato quinasa)", [({"pep"}, {"pyr"})], {"2.7.1.40"}),
    5: ("E4P + X5P <-> GAP + F6P (transcetolasa)", [({"e4p", "x5p"}, {"gap", "f6p"})], {"2.2.1.1"}),
    6: ("GAP + S7P <-> E4P + F6P (transaldolasa)", [({"gap", "s7p"}, {"e4p", "f6p"})], {"2.2.1.2"}),
    7: ("3PG <-> 2PG (fosfoglicerato mutasa)", [({"3pg"}, {"2pg"})], {"5.4.2.11", "5.4.2.12", "5.4.2.1"}),
    8: ("FDP <-> DHAP + GAP (aldolasa)", [({"fdp"}, {"dhap", "gap"})], {"4.1.2.13"}),
    9: ("X5P + R5P <-> GAP + S7P (transcetolasa)", [({"x5p", "r5p"}, {"gap", "s7p"})], {"2.2.1.1"}),
    # Ampliada el 2026-12-10 por decisión del usuario: incluye la descarboxilación oxidativa de piruvato
    # a acetil-fosfato o acetato (piruvato oxidasas), porque en iJA1121 el piruvato pasa a acetil-CoA por
    # piruvato oxidasa + fosfotransacetilasa. Versión anterior: tablas *_traduccion_original.
    10: ("Piruvato -> acetil-CoA + CO2 (piruvato deshidrogenasa y piruvato oxidasas)",
         [({"pyr"}, {"accoa"}), ({"pyr"}, {"acdhlam"}), ({"pyr"}, {"actp"}), ({"pyr"}, {"ac"})],
         {"1.2.4.1", "2.3.1.12", "1.2.7.1", "1.2.1.104", "1.2.3.3", "1.2.5.1"}),
    11: ("Acetato <-> acetil-CoA (acetil-CoA sintetasa / acetato quinasa)",
         [({"ac"}, {"accoa"}), ({"ac"}, {"actp"})], {"6.2.1.1", "6.2.1.13", "2.7.2.1"}),
    12: ("Piruvato -> OAA (piruvato carboxilasa)", [({"pyr"}, {"oaa"})], {"6.4.1.1"}),
    13: ("OAA + acetil-CoA -> citrato (citrato sintasa)", [({"oaa", "accoa"}, {"cit"})], {"2.3.3.1", "2.3.3.3", "2.3.3.16", "4.1.3.7"}),
    14: ("Fumarato <-> malato (fumarasa)", [({"fum"}, {"mal"})], {"4.2.1.2"}),
    15: ("Malato -> piruvato + CO2 (enzima málica)", [({"mal"}, {"pyr"})], {"1.1.1.38", "1.1.1.39", "1.1.1.40"}),
    16: ("OAA -> PEP + CO2 (PEP carboxiquinasa)", [({"oaa"}, {"pep"})], {"4.1.1.49", "4.1.1.32"}),
}


def kegg_set(met):
    k = met.annotation.get("kegg.compound", [])
    return {k} if isinstance(k, str) else set(k)


def side_classes(rxn, sign):
    """Clases KEGG presentes en un lado de la reacción (sign -1 sustratos, +1 productos)."""
    out = set()
    for met, coef in rxn.metabolites.items():
        if (coef < 0) == (sign < 0):
            ks = kegg_set(met)
            out |= {c for c, ids in K.items() if ks & ids}
    return out


def ecs(rxn):
    e = rxn.annotation.get("ec-code", [])
    return {e} if isinstance(e, str) else set(e)


def main():
    log = Logger("v0_map_13C_reactions", [GAPSEQ_SBML, IJA_SBML, DATA])
    g, i = load_models()
    exp = {int(r["n_tabla3"]): r for r in csv.DictReader(
        (l for l in open(DATA, encoding="utf-8") if not l.startswith("#")), delimiter="\t")}
    rows = []
    for name, m in [("iJA1121", i), ("gapseq_DSM319", g)]:
        log(f"== {name}")
        # categorías y clases KEGG por lado, calculadas una sola vez por reacción
        candidates = []
        boundary = set(m.boundary)  # intercambios, demandas y sumideros (misma definición que common)
        for r in m.reactions:
            if r in boundary or r.objective_coefficient != 0 or r.id in ("bio1", "biomass"):
                continue
            candidates.append((r, side_classes(r, -1), side_classes(r, +1)))
        for n, (label, alts, exp_ec) in CONV.items():
            found = []
            for r, subs, prods in candidates:
                for a, b in alts:
                    if a <= subs and b <= prods:
                        found.append((r, +1, a, b))
                        break
                    if a <= prods and b <= subs:
                        found.append((r, -1, a, b))
                        break
            for r, orient, a, b in found:
                rec = ecs(r)
                pts = any(ks & K["glc"] for met in r.metabolites for ks in [kegg_set(met)]) and n == 4
                if rec & exp_ec and not pts:
                    prop = "incluir"
                    why = "EC esperado"
                else:
                    prop = "revisar"
                    why = ("contiene glucosa (PTS)" if pts else
                           "sin EC" if not rec else f"EC distinto de {sorted(exp_ec)}")
                kr = r.annotation.get("kegg.reaction", "")
                rows.append({
                    "n_tabla3": n, "conversion": label, "exp_13C_pct": exp[n]["exp_13C_pct"],
                    "modelo": name, "reaccion": r.id, "nombre": r.name,
                    "ecuacion": r.build_reaction_string(use_metabolite_names=True),
                    "compartimentos": ",".join(sorted({x.compartment for x in r.metabolites})),
                    "ec": ";".join(sorted(rec)), "kegg_reaction": ";".join(kr) if isinstance(kr, list) else kr,
                    "limites": f"{r.lower_bound}|{r.upper_bound}", "gpr": r.gene_reaction_rule,
                    "orientacion": orient, "propuesta": prop, "motivo": why,
                })
            inc = sum(1 for x in rows if x["modelo"] == name and x["n_tabla3"] == n and x["propuesta"] == "incluir")
            log(f"   {n:2d} {label:62s} candidatas {len(found):2d} | propuesta incluir {inc}")
    write_tsv(TABLES / "v0_13C_reaction_mapping_candidates.tsv", rows,
              ["n_tabla3", "conversion", "exp_13C_pct", "modelo", "reaccion", "nombre", "ecuacion",
               "compartimentos", "ec", "kegg_reaction", "limites", "gpr", "orientacion", "propuesta", "motivo"])
    log.save()


if __name__ == "__main__":
    main()
