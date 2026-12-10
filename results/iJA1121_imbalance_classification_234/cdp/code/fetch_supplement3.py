#!/usr/bin/env python3
"""Consulta Rhea para la fosfatidilserina descarboxilasa (EC 4.1.1.65) y los ChEBI de esa reacción que no estén archivados.

Uso: python3 -I -B fetch_supplement3.py --raw <carpeta_nueva> --archived <carpeta_raw_existente>
No sobrescribe un manifiesto existente. Registra errores y respuestas vacías.
"""
import argparse, csv, datetime as dt, hashlib, os, re, sys, time
import urllib.parse as P, urllib.request as U
ap = argparse.ArgumentParser(); ap.add_argument("--raw", required=True); ap.add_argument("--archived", required=True); a = ap.parse_args()
os.makedirs(a.raw, exist_ok=True); mp = os.path.join(a.raw, "manifest.tsv")
if os.path.exists(mp): sys.exit("manifest.tsv ya existe; no se sobrescribe.")
rows = []
def get(src, ident, url, ext, acc=None):
    h = {"User-Agent": "Mozilla/5.0 (research script)"}
    if acc: h["Accept"] = acc
    try:
        with U.urlopen(U.Request(url, headers=h), timeout=45) as f: st, b = f.status, f.read()
    except Exception as e: st, b = getattr(e, "code", 0) or 0, repr(e).encode()
    n = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{src}__{ident}") + "." + ext
    open(os.path.join(a.raw, n), "wb").write(b)
    rows.append([src, ident, url, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), st, hashlib.sha256(b).hexdigest(), n]); time.sleep(.35)
    return st, b.decode("utf-8", "replace")
s, t = get("rhea", "ec_4.1.1.65", "https://www.rhea-db.org/rhea?" + P.urlencode({"query": "ec:4.1.1.65", "columns": "rhea-id,equation,chebi-id,ec,uniprot,pubmed", "format": "tsv", "limit": 50}), "tsv")
ids = sorted(set(re.findall(r"CHEBI:(\d+)", t)), key=int)
skipped = [c for c in ids if os.path.exists(os.path.join(a.archived, f"chebi__{c}.json"))]
for c in ids:
    if c not in skipped: get("chebi", c, f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/CHEBI:{c}/", "json", "application/json")
with open(mp, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file"]); w.writerows(rows)
print("consultas", [(r[0], r[1], r[4]) for r in rows]); print("ChEBI ya archivados, no consultados:", skipped); print(t)
