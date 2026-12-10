#!/usr/bin/env python3
"""Consultas complementarias a BiGG del bloque CDP: reacciones concretas y los metabolitos que contienen.
Uso: python3 -I -B fetch_supplement.py --raw <carpeta_nueva>
"""
import argparse, csv, datetime as dt, hashlib, json, os, re, sys, time
import urllib.parse as P, urllib.request as U
RX = "PSSA_BS PSSA1_BS PSDC_BS CGPT LTAS LTAF LIPO1S24_BS LIPO2S24_BS LIPO3S24_BS LIPO4S24_BS TECA1S TECA2S TECA3S".split()
ap = argparse.ArgumentParser(); ap.add_argument("--raw", required=True); a = ap.parse_args()
os.makedirs(a.raw, exist_ok=True)
mp = os.path.join(a.raw, "manifest.tsv")
if os.path.exists(mp): sys.exit("manifest.tsv ya existe; no se sobrescribe.")
rows = []
def get(src, ident, url):
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{src}__{ident}") + ".json"
    try:
        with U.urlopen(U.Request(url, headers={"User-Agent": "Mozilla/5.0 (research script)"}), timeout=45) as f: st, b = f.status, f.read()
    except Exception as e: st, b = getattr(e, "code", 0) or 0, repr(e).encode()
    open(os.path.join(a.raw, name), "wb").write(b)
    rows.append([src, ident, url, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), st, hashlib.sha256(b).hexdigest(), name]); time.sleep(.35)
    return st, b.decode("utf-8", "replace")
mets = set()
for r in RX:
    s, t = get("bigg_universal_rxn", r, f"http://bigg.ucsd.edu/api/v2/universal/reactions/{r}")
    if s == 200:
        for m in json.loads(t).get("metabolites", []): mets.add(m["bigg_id"])
for m in sorted(mets): get("bigg_universal_met", m, f"http://bigg.ucsd.edu/api/v2/universal/metabolites/{m}")
get("bigg_search", "phosphatidylserine synthase", "http://bigg.ucsd.edu/api/v2/search?" + P.urlencode({"query": "phosphatidylserine synthase", "search_type": "reactions"}))
with open(mp, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file"]); w.writerows(rows)
print("consultas", len(rows), "no_200", [(r[0], r[1], r[4]) for r in rows if r[4] != 200])
