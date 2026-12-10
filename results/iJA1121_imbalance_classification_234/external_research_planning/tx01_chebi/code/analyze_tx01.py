#!/usr/bin/env python3
"""Análisis de correspondencias KEGG → ChEBI para las especies de TX01 (sin consultas de red).

Lee los registros archivados en raw/ por fetch_tx01.py y las tablas de planificación. Para cada especie:
candidatos ChEBI (enlazados desde KEGG o, si no hay enlace, todos los resultados de búsqueda), comparación de la
constitución (grafo de átomos pesados del mol de KEGG frente al SMILES de ChEBI, sin órdenes de enlace ni H),
especificación estereoquímica, reciprocidad de las referencias cruzadas, formas conjugadas y comparación del par
fórmula-carga del SBML con el de cada forma. Asigna el estado D2 (planning_methodological_decisions.md).
No asigna niveles de evidencia a reacciones.

Uso, desde la raíz del repositorio:
    python3 -I -B results/iJA1121_imbalance_classification_234/external_research_planning/tx01_chebi/code/analyze_tx01.py [--outdir <carpeta>]
"""
import argparse, collections, csv, json, os, re, sys

sys.dont_write_bytecode = True
BASE = "results/iJA1121_imbalance_classification_234"
H = os.path.join(BASE, "external_research_planning")
T = os.path.join(H, "tx01_chebi")
RAW = os.path.join(T, "raw")
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=T)
OUT = ap.parse_args().outdir
os.makedirs(OUT, exist_ok=True)
CHEBI_URL = "https://www.ebi.ac.uk/chebi/backend/api/public/compound/CHEBI:{}/"
KEGG_URL = "https://rest.kegg.jp/get/{}"


def R(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow(["" if v is None else v for v in r.values()])


def elements(formula):
    c = collections.Counter()
    for e, n in re.findall(r"([A-Z][a-z]?|R)(\d*)", formula or ""):
        c[e] += int(n or 1)
    return c


# ---------------------------------------------------------------- estructuras
def parse_mol(text):
    lines = text.splitlines()
    try:
        na, nb = int(lines[3][:3]), int(lines[3][3:6])
    except Exception:
        return None
    atoms, keep = [], {}
    for i in range(na):
        sym = lines[4 + i][31:34].strip()
        sym = "R" if sym.startswith("R") or sym in ("*", "A", "Q") else sym
        if sym != "H":
            keep[i + 1] = len(atoms)
            atoms.append(sym)
    edges, wedges = set(), 0
    for j in range(nb):
        l = lines[4 + na + j]
        a, b, st = int(l[:3]), int(l[3:6]), int(l[9:12] or 0)
        if st in (1, 6):
            wedges += 1
        if a in keep and b in keep:
            edges.add(frozenset((keep[a], keep[b])))
    return atoms, edges, wedges


SMI_ATOM = re.compile(r"\[[^\]]+\]|Br|Cl|B|C|N|O|P|S|F|I|b|c|n|o|p|s|\*")


def parse_smiles(smi):
    atoms, edges, ring, stack, prev, i = [], set(), {}, [], None, 0
    while i < len(smi):
        ch = smi[i]
        if ch == "(":
            stack.append(prev); i += 1; continue
        if ch == ")":
            prev = stack.pop(); i += 1; continue
        if ch in "-=#$:/\\":
            i += 1; continue
        if ch == ".":
            prev = None; i += 1; continue
        if ch.isdigit() or ch == "%":
            k = smi[i + 1:i + 3] if ch == "%" else ch
            i += 3 if ch == "%" else 1
            if k in ring:
                if prev is not None and ring[k] is not None:
                    edges.add(frozenset((prev, ring.pop(k))))
                else:
                    ring.pop(k)
            else:
                ring[k] = prev
            continue
        m = SMI_ATOM.match(smi, i)
        if not m:
            return None
        tok = m.group(0)
        i = m.end()
        if tok.startswith("["):
            body = re.sub(r"^\d+", "", tok[1:-1])
            mm = re.match(r"(\*|[A-Z][a-z]?|[a-z][a-z]?)", body)
            sym = mm.group(1) if mm else "?"
            if sym in ("se", "as", "te"):
                sym = sym.capitalize()
            elif sym.islower():
                sym = sym.upper()
        else:
            sym = tok.upper() if len(tok) == 1 and tok.islower() else tok
        if sym == "*":
            sym = "R"
        if sym == "H":
            prev = None if prev is None else prev  # hidrógeno explícito: no es átomo pesado
            continue
        atoms.append(sym)
        idx = len(atoms) - 1
        if prev is not None:
            edges.add(frozenset((prev, idx)))
        prev = idx
    return atoms, edges


def isomorphic(g1, g2):
    (a1, e1), (a2, e2) = g1, g2
    if sorted(a1) != sorted(a2) or len(e1) != len(e2):
        return False
    n = len(a1)
    adj1 = [set() for _ in range(n)]
    adj2 = [set() for _ in range(n)]
    for e in e1:
        x, y = tuple(e); adj1[x].add(y); adj1[y].add(x)
    for e in e2:
        x, y = tuple(e); adj2[x].add(y); adj2[y].add(x)

    def wl(atoms, adj):
        col = [f"{atoms[i]}{len(adj[i])}" for i in range(len(atoms))]
        for _ in range(4):
            col = [col[i] + "|" + ",".join(sorted(col[j] for j in adj[i])) for i in range(len(atoms))]
            uniq = {c: str(k) for k, c in enumerate(sorted(set(col)))}
            col = [uniq[c] + atoms[i] for i, c in enumerate(col)]
        return col
    c1, c2 = wl(a1, adj1), wl(a2, adj2)
    if sorted(c1) != sorted(c2):
        return False
    order = sorted(range(n), key=lambda i: (sum(1 for x in c1 if x == c1[i]), i))
    m12, used = {}, set()

    def bt(k):
        if k == n:
            return True
        u = order[k]
        for v in range(n):
            if v in used or c2[v] != c1[u]:
                continue
            if all((m12[w] in adj2[v]) == (w in adj1[u]) for w in m12):
                m12[u] = v; used.add(v)
                if bt(k + 1):
                    return True
                del m12[u]; used.discard(v)
        return False
    sys.setrecursionlimit(10000)
    return bt(0)


def stereo_layers(inchi):
    return {l[0] for l in (inchi or "").split("/")[1:] if l and l[0] in "tbm"} & {"t", "b"}


# ---------------------------------------------------------------- datos
A = R(os.path.join(BASE, "internal_G3_G11", "group_assignment.tsv"))
FOLD = {r["group"]: r["folder"] for r in A}
TX = [r for r in R(os.path.join(H, "cross_group_questions.tsv")) if r["transversal_theme"] == "TX01"]
MASTER = {r["question_key"]: r for r in R(os.path.join(H, "master_question_matrix.tsv"))}
species, q_of = [], collections.defaultdict(list)
for r in TX:
    for s in r["species_to_query"].split(";"):
        if s not in species:
            species.append(s)
        q_of[s].append(r["question_key"])
sbml = {}
for r in TX:
    mt = {m["metabolite"]: m for m in R(os.path.join(BASE, FOLD[r["group"]], "tables", "metabolites.tsv"))}
    for s in r["species_to_query"].split(";"):
        sbml[s] = mt[s + "[c]"]
reg = {(x["source"], x["identifier"]): x for x in R(os.path.join(RAW, "query_register.tsv"))}


def raw(src, ident, ext):
    safe = re.sub(r"[^\w.\-]+", "_", ident)
    p = os.path.join(RAW, f"{src}__{safe}.{ext}")
    return open(p, encoding="utf-8", errors="replace").read() if os.path.exists(p) else None


def chebi(i):
    t = raw("chebi", str(i), "json")
    if not t:
        return None
    try:
        d = json.loads(t)
    except Exception:
        return None
    cd, ds = d.get("chemical_data") or {}, d.get("default_structure") or {}
    acc = d.get("database_accessions") or {}
    kegg = sorted({a["accession_number"] for v in acc.values() for a in v if a.get("source_name", "").startswith("KEGG")})
    rel = collections.defaultdict(set)
    for side in ("incoming_relations", "outgoing_relations"):
        for x in (d.get("ontology_relations") or {}).get(side, []):
            if x.get("relation_type") in ("is conjugate acid of", "is conjugate base of", "is tautomer of"):
                other = x["final_id"] if side == "outgoing_relations" else x["init_id"]
                rel[x["relation_type"] + (" (saliente)" if side == "outgoing_relations" else " (entrante)")].add(str(other))
    return dict(id=str(i), name=d.get("name", ""), stars=d.get("stars", ""), formula=cd.get("formula") or "", charge=cd.get("charge"),
                smiles=ds.get("smiles") or "", inchi=ds.get("standard_inchi") or "", inchikey=ds.get("standard_inchi_key") or "",
                r_group=bool(ds.get("is_r_group")), kegg=kegg, rel=rel, definition=d.get("definition") or "")


def forms_of(start):
    seen, q = set(), [str(x) for x in start]
    while q:
        x = q.pop()
        if x in seen:
            continue
        seen.add(x)
        c = chebi(x)
        if c:
            for v in c["rel"].values():
                q += [y for y in v if y not in seen]
    return sorted((x for x in seen if chebi(x)), key=int)


def kegg_info(c):
    t = raw("kegg_compound", c, "txt") or ""
    name = re.search(r"^NAME\s+(.+?)$", t, re.M)
    form = re.search(r"^FORMULA\s+(\S+)", t, re.M)
    links = [x for g in re.findall(r"ChEBI:\s*([\d ]+)", t) for x in g.split()]
    return dict(name=(name.group(1).rstrip(";") if name else ""), formula=form.group(1) if form else "", chebi=links, mol=raw("kegg_mol", c, "mol"))


def search_hits(c):
    out = []
    for f in sorted(os.listdir(RAW)):
        if f.startswith(f"chebi_search__{c}") and f.endswith(".json"):
            try:
                out += [h["_source"]["chebi_accession"].split(":")[1] for h in json.load(open(os.path.join(RAW, f), encoding="utf-8")).get("results", [])[:10]]
            except Exception:
                pass
    return list(dict.fromkeys(out))


# ---------------------------------------------------------------- análisis
mapping, forms_rows, spec_summary = [], [], {}
for s in species:
    sb, kg = sbml[s], kegg_info(s)
    sb_f, sb_q = sb["formula"], int(sb["charge"])
    has_ann = sb["kegg_compound"] == s
    kmol = parse_mol(kg["mol"]) if kg["mol"] else None
    cands = [(i, "enlazado desde KEGG (DBLINKS)") for i in kg["chebi"]] or [(i, "resultado de búsqueda en ChEBI por el nombre de KEGG") for i in search_hits(s)]
    special = "Mo" if "Mo" in elements(sb_f) else ("Se" if "Se" in elements(sb_f) else ("R" if "R" in elements(sb_f) else ""))
    best = None
    for i, how in cands:
        c = chebi(i)
        if not c:
            mapping.append(collections.OrderedDict(species=s + "[c]", kegg_id=s if has_ann else "", sbml_kegg_annotation=has_ann, kegg_formula=kg["formula"], kegg_formula_equals_sbml=bool(kg["formula"]) and elements(kg["formula"]) == elements(sb_f), chebi_id=f"CHEBI:{i}", candidate_origin=how, chebi_name="", stars="",
                                                   sbml_formula=sb_f, sbml_charge=sb_q, chebi_formula="", chebi_charge="", smiles="", inchi="", inchikey="", stereochemistry="registro no disponible",
                                                   constitution_vs_kegg="no evaluable", reciprocal_kegg_xref="", protonation_vs_sbml="", representation_relation="información insuficiente", d2_state="No establecida",
                                                   justification="El registro ChEBI no se pudo obtener", ambiguity="", special_species=special, source=CHEBI_URL.format(i)))
            continue
        g = parse_smiles(c["smiles"]) if c["smiles"] else None
        if kmol and g:
            cons = "idéntica (mismo grafo de átomos pesados)" if isomorphic((kmol[0], kmol[1]), g) else "distinta"
        else:
            cons = "no evaluable (sin estructura en una de las fuentes)"
        st = stereo_layers(c["inchi"])
        kw = kmol[2] if kmol else 0
        if not st and kw == 0:
            stereo = "sin estereoquímica especificada en ambas fuentes"
        elif st == {"b"} and kw == 0:
            stereo = "geometría de dobles enlaces especificada en ChEBI; en KEGG solo implícita en las coordenadas 2D; no comparada"
        elif "t" in st and kw > 0:
            stereo = "estereocentros especificados en ambas fuentes; configuración no comparada"
        else:
            stereo = f"especificación discordante (ChEBI: {''.join(sorted(st)) or 'ninguna'}; KEGG: {kw} enlaces en cuña)"
        recip = s in c["kegg"]
        dq = (c["charge"] - sb_q) if c["charge"] is not None else None
        dh = elements(c["formula"]).get("H", 0) - elements(sb_f).get("H", 0)
        same_f = bool(c["formula"]) and elements(c["formula"]) == elements(sb_f)
        same_pair = same_f and c["charge"] == sb_q
        prot = "mismo par fórmula-carga que el SBML" if same_pair else (f"misma fórmula, otra carga ({c['charge']})" if same_f else f"otra forma: ΔH {dh:+d}, Δcarga {dq:+d} respecto al SBML" if dq is not None else "sin carga registrada")
        if special == "R" or c["r_group"]:
            rel_txt, d2 = "entidad genérica (R): no se fuerza la equivalencia con una molécula pequeña", "Provisional"
            just = "La especie del SBML y el candidato representan un residuo o una proteína genérica; la equivalencia es de clase (D4)"
        elif cons.startswith("idéntica"):
            rel_txt = "misma identidad química y misma representación" if same_pair else "misma identidad química, distinto estado de protonación"
            if how.startswith("enlazado") and recip and stereo.startswith("sin estereoquímica"):
                d2, just = "Documentada", "Referencia cruzada recíproca KEGG↔ChEBI, constitución idéntica y ninguna fuente especifica estereoquímica"
            elif how.startswith("enlazado"):
                d2 = "Inferida"
                just = "Referencia cruzada desde KEGG" + (" y desde ChEBI" if recip else " (ChEBI no enlaza de vuelta)") + " y constitución idéntica; " + ("la estereoquímica no se pudo comparar" if not stereo.startswith("sin") else "sin reciprocidad")
            else:
                d2 = "Inferida"
                just = "Candidato por búsqueda de nombre con constitución idéntica al mol de KEGG" + ("; ChEBI enlaza a este KEGG" if recip else "; sin referencia cruzada en ninguna dirección, por lo que no puede ser Documentada") + "; " + ("estereoquímica no comparada" if not stereo.startswith("sin") else "sin estereoquímica especificada")
        elif cons == "distinta":
            rel_txt, d2, just = "candidato estructuralmente diferente", "No establecida", "La constitución del candidato no coincide con el mol de KEGG"
            if same_f:
                rel_txt = "fórmula coincidente, identidad no demostrada"
        else:
            rel_txt, d2, just = ("fórmula coincidente, identidad no demostrada" if same_f else "información insuficiente"), "Provisional" if how.startswith("enlazado") else "No establecida", "No se pudo comparar la estructura"
        row = collections.OrderedDict(
            species=s + "[c]", kegg_id=s if has_ann else "", sbml_kegg_annotation=has_ann, kegg_formula=kg["formula"], kegg_formula_equals_sbml=bool(kg["formula"]) and elements(kg["formula"]) == elements(sb_f), chebi_id=f"CHEBI:{i}", candidate_origin=how, chebi_name=c["name"], stars=c["stars"],
            sbml_formula=sb_f, sbml_charge=sb_q, chebi_formula=c["formula"], chebi_charge=c["charge"], smiles=c["smiles"], inchi=c["inchi"], inchikey=c["inchikey"],
            stereochemistry=stereo, constitution_vs_kegg=cons, reciprocal_kegg_xref=recip, protonation_vs_sbml=prot, representation_relation=rel_txt, d2_state=d2,
            justification=just, ambiguity="", special_species=special, source=f"{CHEBI_URL.format(i)}; {KEGG_URL.format(s)}; {KEGG_URL.format(s)}/mol")
        mapping.append(row)
        rank = {"Documentada": 3, "Inferida": 2, "Provisional": 1, "No establecida": 0}
        key = (rank[d2], same_pair)
        if best is None or key > (rank[best["d2_state"]], best["protonation_vs_sbml"] == "mismo par fórmula-carga que el SBML"):
            best = row
    # Ambigüedad: varios candidatos con la misma constitución y nombres distintos que no son formas conjugadas entre sí
    mine = [m for m in mapping if m["species"] == s + "[c]" and m["constitution_vs_kegg"].startswith("idéntica")]
    for m in mine:
        others = [o for o in mine if o is not m]
        conj = set()
        cm = chebi(m["chebi_id"].split(":")[1])
        for v in (cm["rel"].values() if cm else []):
            conj |= {"CHEBI:" + x for x in v}
        unrel = [o["chebi_id"] for o in others if o["chebi_id"] not in conj]
        if unrel:
            m["ambiguity"] = "Otros candidatos con la misma constitución de átomos pesados sin relación de conjugación registrada: " + ",".join(unrel) + ". El grafo de átomos pesados no distingue la posición de los H ni los órdenes de enlace (posibles tautómeros o isómeros)"
    # Formas conjugadas y tautómeras de los candidatos
    fids = forms_of([i for i, _ in cands])
    for f in fids:
        c = chebi(f)
        same_f = bool(c["formula"]) and elements(c["formula"]) == elements(sb_f)
        same = same_f and c["charge"] == sb_q
        forms_rows.append(collections.OrderedDict(
            species=s + "[c]", chebi_id=f"CHEBI:{f}", chebi_name=c["name"], formula=c["formula"], charge=c["charge"], inchikey=c["inchikey"],
            is_candidate=f in [i for i, _ in cands], relations="; ".join(f"{k}: " + ",".join("CHEBI:" + x for x in sorted(v, key=int)) for k, v in sorted(c["rel"].items())),
            sbml_formula=sb_f, sbml_charge=sb_q, pair_matches_sbml=same,
            comparison="mismo par fórmula-carga que el SBML" if same else ("misma fórmula, otra carga" if same_f else ("misma carga, otra fórmula" if c["charge"] == sb_q else "otra fórmula y otra carga")),
            source=CHEBI_URL.format(f)))
    pair_doc = [r["chebi_id"] for r in forms_rows if r["species"] == s + "[c]" and r["pair_matches_sbml"]]
    spec_summary[s] = dict(best=best, cands=len(cands), forms=len(fids), pair=pair_doc, special=special, ann=has_ann, kegg_formula=kg["formula"], kegg_formula_eq=kg["formula"] == sb_f)
write("species_chebi_mapping.tsv", mapping)
write("species_forms.tsv", forms_rows)

# ---------------------------------------------------------------- preguntas
qa = []
for r in TX:
    k = r["question_key"]
    sp = r["species_to_query"].split(";")
    lines, refs = [], []
    for s in sp:
        x = spec_summary[s]
        b = x["best"]
        st = b["d2_state"] if b else "No establecida"
        ref = b["chebi_id"] if b else "sin candidato"
        refs.append(f"{s}→{ref}")
        pair = f"par del SBML registrado en {','.join(x['pair'])}" if x["pair"] else "par del SBML no registrado en ChEBI"
        lines.append(f"{s}: {st} ({ref}); {pair}")
    addressed = "Correspondencia y pares fórmula-carga de las especies; la comparación muestra en qué forma registra ChEBI cada especie del SBML"
    pend = r["part_pending_after_theme"]
    lim = []
    specials = {spec_summary[s]["special"] for s in sp} - {""}
    if "Mo" in specials:
        lim.append("Mo: la paridad no se interpreta (D4)")
    if "Se" in specials:
        lim.append("Se: la paridad no se interpreta (D4)")
    if "R" in specials:
        lim.append("R: entidades genéricas; equivalencia de clase (D4)")
    if "NH3" in pend or "NH4" in pend:
        lim.append("Convención NH3/NH4+")
    if "PPI" in pend:
        lim.append("Carga de PPI (dependencia científica)")
    qa.append(collections.OrderedDict(
        question_key=k, global_id=r["global_id"], group=r["group"], species_investigated=";".join(sp), n_species=len(sp),
        d2_states=";".join(f"{s}:{(spec_summary[s]['best'] or {}).get('d2_state', 'No establecida')}" for s in sp),
        sbml_pairs_documented=sum(1 for s in sp if spec_summary[s]["pair"]), part_addressable_by_chebi=addressed, findings=" | ".join(lines),
        part_pending=pend, requires_rhea=r["requires_curated_equation"], other_source_needed=r["curated_equation_part"] or ("" if pend == "Ninguna" else "Véase part_pending"),
        methodological_limitations="; ".join(lim) or "ninguna específica", note_D1="Que cada forma esté documentada no demuestra que su combinación represente la reacción (D1)",
        records=";".join(refs)))
write("question_assessment.tsv", qa)

# ---------------------------------------------------------------- fuentes
use = collections.defaultdict(lambda: dict(species=set(), questions=set(), data=set()))
for m in mapping:
    i = m["chebi_id"].split(":")[1]
    use[("chebi", i)]["species"].add(m["species"]); use[("chebi", i)]["questions"].update(q_of[m["species"][:-3]]); use[("chebi", i)]["data"].add("candidato: fórmula, carga, estructura, referencias cruzadas")
for f in forms_rows:
    i = f["chebi_id"].split(":")[1]
    use[("chebi", i)]["species"].add(f["species"]); use[("chebi", i)]["questions"].update(q_of[f["species"][:-3]]); use[("chebi", i)]["data"].add("forma conjugada o tautómera: fórmula y carga")
for s in species:
    for src, d in (("kegg_compound", "enlaces ChEBI (DBLINKS), nombre y fórmula"), ("kegg_mol", "estructura (mol) para la comparación de constitución")):
        use[(src, s)]["species"].add(s + "[c]"); use[(src, s)]["questions"].update(q_of[s]); use[(src, s)]["data"].add(d)
reg_rows = []
for (src, ident), x in sorted(reg.items()):
    key = (src, ident) if src != "chebi_search" else None
    u = use.get(key) if key else None
    if src == "chebi_search":
        c = ident.split("_")[0]
        u = dict(species={c + "[c]"}, questions=set(q_of.get(c, [])), data={"búsqueda por nombre cuando KEGG no enlaza ChEBI"})
    reg_rows.append(collections.OrderedDict(
        source={"chebi": "ChEBI (API pública)", "chebi_search": "ChEBI (búsqueda)", "kegg_compound": "KEGG COMPOUND", "kegg_mol": "KEGG COMPOUND (mol)"}.get(src, src),
        record=ident, url=x["url"], retrieved_utc=x["retrieved_utc"], http_status=x["http_status"], sha256=x["sha256"], raw_file=x["file"],
        data_used="; ".join(sorted(u["data"])) if u else "registro descargado al recorrer relaciones; no usado en la evaluación",
        species=";".join(sorted(u["species"])) if u else "", questions=";".join(sorted(u["questions"])) if u else "",
        limitation="" if str(x["http_status"]) == "200" else ("sin resultados (HTTP 404)" if str(x["http_status"]) == "404" else f"fallo HTTP {x['http_status']}")))
write("source_registry.tsv", reg_rows)
cnt = collections.Counter((spec_summary[s]["best"] or {}).get("d2_state", "No establecida") for s in species)
print(f"especies {len(species)}; filas de candidatos {len(mapping)}; formas {len(forms_rows)}; D2 {dict(cnt)}; pares del SBML registrados {sum(1 for s in species if spec_summary[s]['pair'])}")
