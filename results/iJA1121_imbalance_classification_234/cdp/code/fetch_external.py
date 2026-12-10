#!/usr/bin/env python3
"""Archiva las consultas externas del bloque CDP. Solo escribe en --raw; no sobrescribe un manifiesto existente.
Uso: python3 -I -B fetch_external.py --raw <carpeta_nueva>
Cada respuesta queda con URL, fecha, estado HTTP y SHA-256 en manifest.tsv.
"""
import argparse, csv, datetime as dt, hashlib, os, re, sys, time
import urllib.parse as P, urllib.request as U

UA = {"User-Agent": "Mozilla/5.0 (research script)"}
CHEBI = """60377 17361 58311 17156 33384 17115 57262 58332 37563 17677 58069 17239 57597 15978 33019 132210 132224 15378 15377""".split()
KEGG_C = "C00055 C00513 C00065 C04881 C00269 C02737 C00063 C00112 C00093 C00013".split()
EC = ["2.7.8.8", "2.7.8.12", "2.7.8.33", "2.7.8.35", "2.7.8.44", "2.7.8.45", "2.7.8.20", "2.7.7.39", "2.7.8.5"]
RHEA_X = {"cdpgly_cmp": "chebi:58311 AND chebi:60377", "cdpdag_cmp": "chebi:58332 AND chebi:60377"}
BIGG_M = "cmp cdp ctp ser__L cdpglyc glyc3p ppi".split()
BIGG_S = ["phosphatidylserine", "CDP-glycerol", "glycerophosphotransferase", "lipoteichoic", "Teichoic acid synthesis", "CDP-diacylglycerol serine"]
METACYC = ["https://metacyc.org/META/NEW-IMAGE?type=REACTION&object=PHOSPHASERSYN-RXN"]

ap = argparse.ArgumentParser(); ap.add_argument("--raw", required=True); a = ap.parse_args()
os.makedirs(a.raw, exist_ok=True)
mp = os.path.join(a.raw, "manifest.tsv")
if os.path.exists(mp): sys.exit("manifest.tsv ya existe; no se sobrescribe.")
rows = []
def get(src, ident, url, ext, accept=None, tries=3, timeout=45):
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{src}__{ident}") + "." + ext
    h = dict(UA)
    if accept: h["Accept"] = accept
    st, b = 0, b""
    for _ in range(tries):
        try:
            with U.urlopen(U.Request(url, headers=h), timeout=timeout) as f: st, b = f.status, f.read()
            break
        except Exception as e:
            st, b = getattr(e, "code", 0) or 0, repr(e).encode()
            if st in (403, 404): break
            time.sleep(2)
    open(os.path.join(a.raw, name), "wb").write(b)
    rows.append([src, ident, url, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), st, hashlib.sha256(b).hexdigest(), name])
    time.sleep(.35)
    return st, b.decode("utf-8", "replace")
cols = "rhea-id,equation,chebi-id,ec,uniprot,pubmed"
collected = set(CHEBI)
def rhea(i, q, harvest):
    s, t = get("rhea", i, "https://www.rhea-db.org/rhea?" + P.urlencode({"query": q, "columns": cols, "format": "tsv", "limit": 400}), "tsv")
    if s == 200 and harvest:
        for l in t.strip().split("\n")[1:]: collected.update(re.findall(r"CHEBI:(\d+)", l))
for e in EC: rhea("ec_" + e, "ec:" + e, True)
for k, q in RHEA_X.items(): rhea(k, q, False)
for c in sorted(collected, key=int): get("chebi", c, f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/CHEBI:{c}/", "json", "application/json")
for c in KEGG_C: get("kegg_compound", c, f"https://rest.kegg.jp/get/{c}", "txt")
for e in EC:
    s, t = get("kegg_ec_link", e, f"https://rest.kegg.jp/link/reaction/ec:{e}", "txt")
    for r in sorted(set(re.findall(r"rn:(R\d+)", t))): get("kegg_reaction", r, f"https://rest.kegg.jp/get/{r}", "txt")
for m in BIGG_M:
    get("bigg_iYO844_met", m, f"http://bigg.ucsd.edu/api/v2/models/iYO844/metabolites/{m}_c", "json")
    get("bigg_universal_met", m, f"http://bigg.ucsd.edu/api/v2/universal/metabolites/{m}", "json")
for q in BIGG_S: get("bigg_search", q, "http://bigg.ucsd.edu/api/v2/search?" + P.urlencode({"query": q, "search_type": "reactions"}), "json")
for i, u in enumerate(METACYC): get("metacyc", str(i), u, "html", tries=1, timeout=30)
with open(mp, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file"]); w.writerows(rows)
print("consultas", len(rows), "no_200", [(r[0], r[1], r[4]) for r in rows if r[4] != 200])
