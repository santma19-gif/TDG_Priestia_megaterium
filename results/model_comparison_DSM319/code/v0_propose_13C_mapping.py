"""Fase 1 de la validación, V1: propuesta curada de traducción de las 16 reacciones ¹³C.

Lee las candidatas de v0_map_13C_reactions.py y aplica las reglas de curación
escritas abajo (REGLAS y EXCEPCIONES). Cada fila lleva su justificación. La tabla
resultante es una PROPUESTA para revisión del usuario; no se usa en ninguna
simulación hasta que el usuario la apruebe.

Criterio general: el flujo de cada reacción experimental se compara con la suma
(con orientación) de las reacciones incluidas del modelo, es decir, con la
conversión neta entre los compuestos que definen la reacción.

Uso (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/memote/bin/python \
        results/model_comparison_DSM319/code/v0_propose_13C_mapping.py
"""
import csv

from common import TABLES, Logger, write_tsv

CAND = TABLES / "v0_13C_reaction_mapping_candidates.tsv"

# Decisiones por reacción del modelo: (decisión, justificación). Prevalecen sobre la propuesta automática.
EXCEPCIONES = {
    # 4 PEP -> piruvato: conversión neta, incluye el PTS (ver nota de la reacción 4)
    "Re_bm00986": ("incluir", "PTS de glucosa: produce piruvato a partir de PEP; el dato ¹³C de 155 % solo cuadra si se suma"),
    "rxn05226_c0": ("incluir", "PTS de glucosa: produce piruvato a partir de PEP; el dato ¹³C de 155 % solo cuadra si se suma"),
    "bm00373": ("incluir", "PEP sintetasa (sentido gluconeogénico); entra con orientación −1 en la conversión neta"),
    "rxn00147_c0": ("incluir", "PEP sintetasa (sentido gluconeogénico); entra con orientación −1 en la conversión neta"),
    # 2 glucosa -> G6P: pasos del PTS de gapseq sin EC anotado o con otro EC
    "rxn06231_c0": ("incluir", "paso del PTS (EIIB de glucosa, EC 2.7.1.191) que produce G6P"),
    "rxn15363_c0": ("incluir", "paso del PTS (EIIB de glucosa, EC 2.7.1.191) con alfa-D-glucosa"),
    # 7 fosfoglicerato mutasa de iJA1121: EC guardado como una sola cadena con coma
    "bm00275": ("incluir", "fosfoglicerato mutasa; el EC '5.4.2.11,5.4.2.12' es correcto (se guardó como un solo texto)"),
    # 10 piruvato -> acetil-CoA: todas las variantes de PDH/PFOR
    "bm01198": ("incluir", "reacción de la Tabla 3 (piruvato:ferredoxina oxidorreductasa)"),
    "bm01693": ("incluir", "PDH dependiente de NAD, sin EC anotado; misma conversión neta"),
    "rxn00154_c0": ("incluir", "PDH dependiente de NAD agrupada; EC anotado 1.8.1.4 (componente E3)"),
    # 11 acetato: la propuesta principal usa el intercambio de acetato (ver nota); estas filas son la alternativa
    "bm00377": ("alternativa_11", "acilfosfatasa: única ruta de iJA1121 que produce acetato (ACS y ACK son irreversibles hacia consumo)"),
    "bm00279": ("alternativa_11", "acetil-CoA sintetasa; irreversible (solo consume acetato)"),
    "bm00376": ("alternativa_11", "acetato quinasa; irreversible (solo consume acetato)"),
    "rxn00175_c0": ("alternativa_11", "acetil-CoA sintetasa; irreversible (solo consume acetato)"),
    "rxn00225_c0": ("alternativa_11", "acetato quinasa reversible: ruta de producción de acetato (con fosfotransacetilasa)"),
}

# Reglas por defecto para las candidatas sin excepción.
def regla(row):
    n = int(row["n_tabla3"])
    if n == 4 and row["motivo"].startswith(("sin EC", "EC distinto")) and "Phosphoenolpyruvate" in row["ecuacion"] and "_e" in row["ecuacion"].replace("-e0", "_e"):
        return "incluir", "PTS de otro azúcar: convierte PEP en piruvato; sin flujo esperado en glucosa"
    if n == 11:
        return "excluir", "CoA-transferasa con otro grupo acilo: no es formación neta de acetato desde acetil-CoA"
    if n == 12 and row["propuesta"] == "revisar":
        return "excluir", "otra enzima (oxalacetato descarboxilasa o transcarboxilasa); la Fig. 10 representa la piruvato carboxilasa por separado"
    if n == 16 and row["propuesta"] == "revisar":
        return "excluir", "PEP carboxilasa: otra enzima; la Fig. 10 representa la PEP carboxiquinasa por separado"
    if row["propuesta"] == "incluir":
        return "incluir", "EC esperado"
    return "revisar", row["motivo"]

# Sentido del dato experimental respecto de la orientación A -> B usada en la búsqueda.
SENTIDO_EXP = {11: -1}  # la Fig. 10 da acetil-CoA -> acetato; la búsqueda define acetato -> acetil-CoA

NOTAS = {
    4: "Conversión neta PEP -> piruvato, incluido el PTS. Enolasa 159 % y PEP -> piruvato 155 % implican que el dato ¹³C suma el PTS.",
    11: "PROPUESTA PRINCIPAL: usar el intercambio de acetato (secreción) como medida. Las filas 'alternativa_11' permiten calcularlo por reacciones.",
    12: "Solo piruvato carboxilasa: la Fig. 10 separa las tres reacciones anapleróticas.",
    16: "Solo PEP carboxiquinasa: la Fig. 10 separa las tres reacciones anapleróticas.",
}


def main():
    log = Logger("v0_propose_13C_mapping", [CAND])
    rows = list(csv.DictReader(open(CAND, encoding="utf-8"), delimiter="\t"))
    out = []
    for r in rows:
        if r["reaccion"] in EXCEPCIONES:
            dec, why = EXCEPCIONES[r["reaccion"]]
            if r["reaccion"] in ("Re_bm00986", "rxn05226_c0") and r["n_tabla3"] == "2":
                dec, why = "incluir", "PTS de glucosa: produce G6P"
        else:
            dec, why = regla(r)
        n = int(r["n_tabla3"])
        out.append({**r, "decision_propuesta": dec, "justificacion": why,
                    "sentido_exp": SENTIDO_EXP.get(n, 1), "nota_conversion": NOTAS.get(n, "")})
    # acetato: fila sintética con el intercambio
    for model, ex in [("iJA1121", "Re_bm01320"), ("gapseq_DSM319", "EX_cpd00029_e0")]:
        out.append({"n_tabla3": 11, "conversion": "Acetil-CoA -> acetato (medido como secreción de acetato)",
                    "exp_13C_pct": "10", "modelo": model, "reaccion": ex, "nombre": "intercambio de acetato",
                    "ecuacion": "acetato[e] <=>", "orientacion": 1, "decision_propuesta": "incluir",
                    "justificacion": "secreción de acetato = flujo positivo del intercambio; propuesta principal para la reacción 11",
                    "sentido_exp": 1, "nota_conversion": NOTAS[11]})
    pend = [x for x in out if x["decision_propuesta"] == "revisar"]
    for model in ("iJA1121", "gapseq_DSM319"):
        log(f"== {model}")
        for n in range(1, 17):
            sel = [x for x in out if x["modelo"] == model and int(x["n_tabla3"]) == n]
            inc = [x["reaccion"] for x in sel if x["decision_propuesta"] == "incluir"]
            log(f"   {n:2d} incluir {len(inc):2d}: {', '.join(inc)}")
    log(f"\nfilas sin decidir (revisar): {len(pend)} {[x['reaccion'] for x in pend]}")
    write_tsv(TABLES / "v0_13C_reaction_mapping_proposal.tsv", out,
              ["n_tabla3", "conversion", "exp_13C_pct", "sentido_exp", "modelo", "reaccion", "nombre", "ecuacion",
               "ec", "limites", "gpr", "orientacion", "decision_propuesta", "justificacion", "nota_conversion"])
    log.save()


if __name__ == "__main__":
    main()
