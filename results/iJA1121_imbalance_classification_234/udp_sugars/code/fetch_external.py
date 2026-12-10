#!/usr/bin/env python3
"""Descarga y conserva las respuestas externas usadas en el contraste de UDP-azúcares.

Solo escribe en --raw. Cada respuesta queda con su URL, fecha y SHA-256 en manifest.tsv.
Las respuestas son datos: no se ejecuta ni interpreta su contenido como instrucciones.
"""
import argparse, csv, datetime as dt, hashlib, json, os, re, sys, time
import urllib.parse as P, urllib.request as U

UA = {"User-Agent": "Mozilla/5.0 (research script)"}
CHEBI_FIXED = """58223 17659 58885 18066 57705 16264 67138 57865 16695 15378 15377
                 46398 15713""".split()
KEGG_COMPOUNDS = "C00015 C00029 C00043 C00105 C00203 C05897 C05898 C00075".split()
EC_LIST = ["2.4.1.315", "2.4.1.227", "2.4.1.52", "2.4.1.187", "2.4.1.336", "2.4.1.337"]
RHEA_EXTRA = {"udpglc_udp": "chebi:58885 AND chebi:58223", "udpglcnac_udp": "chebi:57705 AND chebi:58223"}
BIGG_METS = "udp udpg uacgam ump udpacgal".split()
BIGG_RXNS = "UAGPT3 TECA4S".split()
BIGG_SEARCH = ["teichoic", "glucosyltransferase", "diglucosyl", "UDP-N-acetylglucosamine-N-acetylmuramyl"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    a = ap.parse_args()
    os.makedirs(a.raw, exist_ok=True)
    man_path = os.path.join(a.raw, "manifest.tsv")
    if os.path.exists(man_path):
        sys.exit("manifest.tsv ya existe; no se sobrescriben consultas previas.")
    rows = []

    def get(source, ident, url, ext, accept=None):
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{source}__{ident}") + "." + ext
        h = dict(UA)
        if accept:
            h["Accept"] = accept
        status, body = 0, b""
        for attempt in range(3):
            try:
                with U.urlopen(U.Request(url, headers=h), timeout=45) as f:
                    status, body = f.status, f.read()
                break
            except Exception as e:
                status, body = getattr(e, "code", 0) or 0, repr(e).encode()
                if status in (404, 403):
                    break
                time.sleep(2)
        with open(os.path.join(a.raw, name), "wb") as f:
            f.write(body)
        rows.append([source, ident, url, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), status, hashlib.sha256(body).hexdigest(), name])
        time.sleep(0.35)
        return status, body.decode("utf-8", "replace")

    rhea_cols = "rhea-id,equation,chebi-id,ec,uniprot,pubmed"
    collected = set(CHEBI_FIXED)

    def rhea(ident, q, harvest):
        s, t = get("rhea", ident, "https://www.rhea-db.org/rhea?" + P.urlencode({"query": q, "columns": rhea_cols, "format": "tsv", "limit": 400}), "tsv")
        if s == 200 and harvest:
            for line in t.strip().split("\n")[1:]:
                collected.update(re.findall(r"CHEBI:(\d+)", line))

    for ec in EC_LIST:
        rhea("ec_" + ec, "ec:" + ec, True)
    for k, q in RHEA_EXTRA.items():
        rhea(k, q, False)
    for c in sorted(collected, key=int):
        get("chebi", c, f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/CHEBI:{c}/", "json", "application/json")
    for c in KEGG_COMPOUNDS:
        get("kegg_compound", c, f"https://rest.kegg.jp/get/{c}", "txt")
    for ec in EC_LIST:
        s, t = get("kegg_ec_link", ec, f"https://rest.kegg.jp/link/reaction/ec:{ec}", "txt")
        for r in sorted(set(re.findall(r"rn:(R\d+)", t))):
            get("kegg_reaction", r, f"https://rest.kegg.jp/get/{r}", "txt")
    for m in BIGG_METS:
        get("bigg_universal_met", m, f"http://bigg.ucsd.edu/api/v2/universal/metabolites/{m}", "json")
        get("bigg_iYO844_met", m, f"http://bigg.ucsd.edu/api/v2/models/iYO844/metabolites/{m}_c", "json")
    for r in BIGG_RXNS:
        get("bigg_universal_rxn", r, f"http://bigg.ucsd.edu/api/v2/universal/reactions/{r}", "json")
    for q in BIGG_SEARCH:
        get("bigg_search", q, "http://bigg.ucsd.edu/api/v2/search?" + P.urlencode({"query": q, "search_type": "reactions"}), "json")
    with open(man_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file"])
        w.writerows(rows)
    print("consultas", len(rows), "fallidas", [(r[0], r[1], r[4]) for r in rows if r[4] != 200])


if __name__ == "__main__":
    main()
