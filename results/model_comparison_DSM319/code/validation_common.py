"""Utilidades de la validación (fase 2): escenario común A2 (iJA1121) vs B2 (gapseq).

Decisión del usuario del 2026-12-09
(vault: Decisiones/2026-12-09 Escenario común A2 vs B2 para comparar gapseq DSM 319 e iJA1121):
las pruebas se hacen con iJA1121 en A2 y gapseq en B2. Los medios se leen de
tables/p1_media.tsv, generada por p1_growth.py, para usar exactamente las mismas entradas.
"""
import csv

from common import ROOT, TABLES

MEDIA = TABLES / "p1_media.tsv"
EXPDIR = ROOT / "data/experimental/iJA1121_Aminian-Dehkordi_2019"

SCENARIO = {"iJA1121": "A2", "gapseq_DSM319": "B2"}
GLUCOSE_EX = {"iJA1121": "Re_bm01273", "gapseq_DSM319": "EX_cpd00027_e0"}
BIOMASS = {"iJA1121": "biomass", "gapseq_DSM319": "bio1"}
UNBOUNDED = 999.0  # |flujo| >= este valor (mmol/gDW/h) se considera no acotado


def scenario_medium(model_name):
    scen = SCENARIO[model_name]
    with open(MEDIA, encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["escenario"] == scen and r["modelo"] == model_name]
    assert rows, f"sin medio {scen} para {model_name} en {MEDIA}"
    return {r["intercambio"]: float(r["toma_max"]) for r in rows}


def set_conditions(model, model_name, glucose_uptake, fixed=True):
    """Aplica el medio del escenario y fija (o limita) el consumo de glucosa.

    Debe llamarse dentro de un bloque `with model:` para no alterar el modelo.
    fixed=True fija el consumo exactamente (límites inferior y superior iguales).
    """
    medium = scenario_medium(model_name)
    medium[GLUCOSE_EX[model_name]] = glucose_uptake
    model.medium = medium
    ex = model.reactions.get_by_id(GLUCOSE_EX[model_name])
    if fixed:
        ex.bounds = (-glucose_uptake, -glucose_uptake)


def read_tsv(path, skip_comments=True):
    with open(path, encoding="utf-8") as fh:
        lines = [l for l in fh if not (skip_comments and l.startswith("#"))]
    return list(csv.DictReader(lines, delimiter="\t"))
