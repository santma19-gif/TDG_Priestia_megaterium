#!/usr/bin/env python3
"""Consultas complementarias a BiGG. Escribe solo en --raw (carpeta distinta de raw/)."""
import argparse, csv, datetime as dt, hashlib, os, re, sys, time
import urllib.parse as P, urllib.request as U
ITEMS = [("bigg_universal_met", m, f"http://bigg.ucsd.edu/api/v2/universal/metabolites/{m}") for m in ("tcam",)] + \
        [("bigg_universal_rxn", r, f"http://bigg.ucsd.edu/api/v2/universal/reactions/{r}") for r in ("UGT_BS", "UGT1_BS", "UGT2_BS", "TEICH45")] + \
        [("bigg_search", q, "http://bigg.ucsd.edu/api/v2/search?" + P.urlencode({"query": q, "search_type": "reactions"})) for q in ("lipoteichoic", "Teichoic acid")]
ap = argparse.ArgumentParser(); ap.add_argument("--raw", required=True); a = ap.parse_args()
os.makedirs(a.raw, exist_ok=True)
mp = os.path.join(a.raw, "manifest.tsv")
if os.path.exists(mp): sys.exit("manifest ya existe")
rows = []
for s, i, u in ITEMS:
    try:
        with U.urlopen(U.Request(u, headers={"User-Agent": "Mozilla/5.0 (research script)"}), timeout=45) as f: st, b = f.status, f.read()
    except Exception as e: st, b = getattr(e, "code", 0) or 0, repr(e).encode()
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{s}__{i}") + ".json"
    open(os.path.join(a.raw, name), "wb").write(b)
    rows.append([s, i, u, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), st, hashlib.sha256(b).hexdigest(), name]); time.sleep(.35)
with open(mp, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file"]); w.writerows(rows)
print([(r[1], r[4]) for r in rows])
