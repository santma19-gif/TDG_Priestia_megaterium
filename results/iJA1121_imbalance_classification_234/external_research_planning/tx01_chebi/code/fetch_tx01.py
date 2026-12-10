#!/usr/bin/env python3
"""Descarga de registros para TX01: KEGG COMPOUND (texto y mol) y ChEBI (API pública), con registro de consultas.

Inventario: las especies de TX01 en ../../cross_group_questions.tsv (columna species_to_query).
Para cada especie: registro KEGG y su mol; entradas ChEBI enlazadas por KEGG (DBLINKS); sus formas
relacionadas en ChEBI (is conjugate acid of, is conjugate base of, is tautomer of) hasta 3 pasos; y, si KEGG
no enlaza ninguna entrada, una búsqueda en ChEBI por el nombre de KEGG.
Reanudable: no repite consultas ya archivadas con éxito. Usa curl con tiempo máximo; tras 3 fallos
seguidos de un servidor, sus consultas restantes se registran como omitidas.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/fetch_tx01.py
"""
import csv, datetime as dt, hashlib, json, os, re, subprocess, sys, time
import urllib.parse as P

sys.dont_write_bytecode = True
H = "results/iJA1121_imbalance_classification_234/external_research_planning"
T = os.path.join(H, "tx01_chebi")
RAW = os.path.join(T, "raw")
os.makedirs(RAW, exist_ok=True)
REG = os.path.join(RAW, "query_register.tsv")
UA = "TDG-Priestia-iJA1121-audit/1.0 (academic, non-commercial)"
CHEBI = "https://www.ebi.ac.uk/chebi/backend/api/public/"
FAILS, rows = {}, []
if os.path.exists(REG):
    rows = [r for r in csv.reader(open(REG, encoding="utf-8"), delimiter="\t")][1:]


def get(src, ident, url, ext, timeout=60):
    safe = re.sub(r"[^\w.\-]+", "_", ident)
    path = os.path.join(RAW, f"{src}__{safe}.{ext}")
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return 200, open(path, encoding="utf-8", errors="replace").read()
    host = P.urlsplit(url).netloc
    if FAILS.get(host, 0) >= 3:
        rows.append([src, ident, url, dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "omitida", "", "", 0])
        return None, ""
    st, body = 0, b""
    for attempt in range(2):
        tmp = path + ".part"
        p = subprocess.run(["curl", "-sS", "-L", "--max-time", str(timeout), "-o", tmp, "-w", "%{http_code}", "-H", f"User-Agent: {UA}", "-H", "Accept: application/json" if ext == "json" else "Accept: */*", url], capture_output=True, text=True)
        st = int(p.stdout or 0) if p.returncode == 0 else 0
        body = open(tmp, "rb").read() if os.path.exists(tmp) else f"curl_error {p.returncode}: {p.stderr.strip()}".encode()
        if os.path.exists(tmp):
            os.remove(tmp)
        if st == 200 and body:
            break
        time.sleep(2)
    now = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    if st == 200 and body:
        open(path, "wb").write(body)
        FAILS[host] = 0
        rows.append([src, ident, url, now, st, hashlib.sha256(body).hexdigest(), os.path.basename(path), len(body)])
        time.sleep(0.4)
        return 200, body.decode("utf-8", errors="replace")
    FAILS[host] = FAILS.get(host, 0) + 1
    rows.append([src, ident, url, now, st, hashlib.sha256(body).hexdigest(), "", len(body)])
    return st, ""


species = []
for r in csv.DictReader(open(os.path.join(H, "cross_group_questions.tsv"), encoding="utf-8"), delimiter="\t"):
    if r["transversal_theme"] == "TX01":
        species += [s for s in r["species_to_query"].split(";") if s not in species]
seeds = {}
for c in species:
    st, t = get("kegg_compound", c, f"https://rest.kegg.jp/get/{c}", "txt")
    get("kegg_mol", c, f"https://rest.kegg.jp/get/{c}/mol", "mol")
    ids = []
    for grp in re.findall(r"ChEBI:\s*([\d ]+)", t):
        ids += grp.split()
    seeds[c] = ids
    if not ids and t:
        name = re.search(r"^NAME\s+(.+?);?$", t, re.M)
        if name:
            q = name.group(1).strip().rstrip(";")
            get("chebi_search", c, CHEBI + "es_search/?" + P.urlencode({"term": q, "size": 10}), "json")
# Búsquedas adicionales con términos sin paréntesis para las proteínas genéricas con R (la API devolvió 404 con paréntesis).
EXTRA = {"C04261": ["phospho-L-histidine residue", "phosphohistidine"], "C00615": ["L-histidine residue"]}
for c, terms in EXTRA.items():
    for q in terms:
        get("chebi_search", f"{c}_{q}", CHEBI + "es_search/?" + P.urlencode({"term": q, "size": 10}), "json")
# Candidatos de búsqueda: todos los resultados devueltos (no solo el primero).
search_hits = {}
for c in species:
    for f in sorted(os.listdir(RAW)):
        if f.startswith(f"chebi_search__{c}") and f.endswith(".json"):
            try:
                hits = json.load(open(os.path.join(RAW, f), encoding="utf-8")).get("results", [])
            except Exception:
                hits = []
            search_hits.setdefault(c, [])
            search_hits[c] += [h["_source"]["chebi_accession"].split(":")[1] for h in hits[:10]]
seen, queue = set(), [(i, 0) for ids in seeds.values() for i in ids] + [(i, 0) for ids in search_hits.values() for i in ids]
REL = {"is conjugate acid of", "is conjugate base of", "is tautomer of"}
while queue:
    i, d = queue.pop(0)
    if i in seen:
        continue
    seen.add(i)
    st, t = get("chebi", i, CHEBI + f"compound/CHEBI:{i}/", "json")
    if st != 200 or d >= 3:
        continue
    try:
        j = json.loads(t)
    except Exception:
        continue
    for side in ("incoming_relations", "outgoing_relations"):
        for rel in (j.get("ontology_relations") or {}).get(side, []):
            if rel.get("relation_type") in REL:
                for k in ("init_id", "final_id"):
                    x = str(rel.get(k))
                    if x and x not in seen:
                        queue.append((x, d + 1))
with open(REG, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["source", "identifier", "url", "retrieved_utc", "http_status", "sha256", "file", "bytes"])
    seen_rows = {}
    for r in rows:
        seen_rows[(r[0], r[1])] = r
    for r in seen_rows.values():
        w.writerow(r)
print(f"especies {len(species)}; ChEBI consultados {len(seen)}; consultas registradas {len(seen_rows)}; fallidas {sum(1 for r in seen_rows.values() if str(r[4]) != '200')}")
