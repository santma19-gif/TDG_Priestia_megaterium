#!/usr/bin/env python
"""Recuperación y consolidación de anotaciones originales de las 1095 proteínas
`sin_correspondencia_detectable` (NBRC 15308 y DSM 319).

Fase 1 (2026-11-24): solo recupera y consolida. No crea categorías funcionales,
no asigna etiquetas de completitud, no hace consultas externas ni repite análisis.

Ejecución (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
        results/genome_comparison/annotation_recovery/scripts/recover_annotations.py

Dependencias: Python 3.11 (biblioteca estándar) y Biopython 1.88, que solo se usa
como control independiente del lector propio del GBFF.

Entradas (solo lectura): ver INPUTS. Salidas: tables/ y reports/ dentro de
annotation_recovery/. El script se detiene si alguna salida ya existe.
"""
import csv, hashlib, os, re, sys, platform, collections, urllib.parse, datetime

ROOT = os.getcwd()
GC = 'results/genome_comparison'
OUT = os.path.join(GC, 'annotation_recovery')
DSMD = 'data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1'
INPUTS = {
    'pa_proteins': f'{GC}/presence_absence_full/tables/proteins.tsv',
    'v3': f'{GC}/mmseqs/gene_categories_v3.tsv',
    'NBRC_gbff': 'data/genomes/NBRC_15308/genomic.gbff',
    'NBRC_gff': 'data/genomes/NBRC_15308/genomic.gff',
    'NBRC_faa': 'data/genomes/NBRC_15308/protein.faa',
    'DSM_gbff': f'{DSMD}/genomic.gbff',
    'DSM_gff': f'{DSMD}/genomic.gff',
    'DSM_faa': f'{DSMD}/protein.faa',
    'NBRC_eggnog': f'{GC}/eggnog/NBRC_15308.emapper.annotations',
    'DSM_eggnog': f'{GC}/eggnog/DSM_319.emapper.annotations',
    'integrated_prev': f'{GC}/functional_presence_absence/tables/integrated_proteins.tsv',
}
STRAINS = ('NBRC', 'DSM')

# Valores explícitos para información no disponible (constantes documentadas)
NA_FIELD = 'No disponible: campo ausente en el registro'
NA_NOROW = 'No disponible: sin fila en el archivo eggNOG'
NA_NOREC = 'No disponible: sin registro en la fuente'
SEP = ' | '   # separador de valores múltiples en la tabla maestra

PA_COLS = ['protein_id', 'cepa_origen', 'grupo', 'replicon', 'tipo_replicon', 'locus_tag',
           'longitud_aa', 'clase_longitud', 'categoria_v3', 'clase', 'subtipo', 'motivo_clase',
           'estado_contexto', 'marcas', 'motivo_revision', 'id_grupo_duplicado', 'duplicados',
           'socio_RBH_A_forward', 'product']
GBFF_MAIN = ['product', 'gene', 'EC_number', 'inference', 'note', 'locus_tag', 'protein_id',
             'codon_start', 'transl_table']
GFF_MAIN = ['ID', 'Parent', 'Dbxref', 'Name', 'gbkey', 'locus_tag', 'protein_id', 'product',
            'gene', 'inference', 'Note', 'exception', 'transl_table']

LEXICAL = ['hypothetical', 'uncharacterized', 'uncharacterised', 'unknown function', 'putative',
           'probable', 'predicted', 'possible', 'conserved', '-like', 'like protein', 'DUF',
           'domain-containing', 'domain protein', 'family', 'superfamily', 'repeat',
           'related', 'homolog']


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_tsv(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(p, rows, cols):
    if os.path.exists(p):
        sys.exit(f'ERROR: {p} ya existe; no se sobrescribe')
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n',
                           quoting=csv.QUOTE_MINIMAL)
        w.writeheader()
        for r in rows:
            w.writerow(r)


# ------------------------------------------------------------------ GBFF
def parse_gbff(path):
    """Lector literal del GBFF. Devuelve una lista de features con:
    seqid (VERSION), type, location (texto literal, líneas unidas sin espacios),
    quals = lista ordenada de (clave, valor) con el valor sin comillas externas.
    Líneas de continuación: se unen con un espacio, salvo /translation (sin espacio),
    que es la convención INSDC. Calificadores sin '=' (p. ej. /pseudo) -> valor ''.
    """
    feats = []
    seqid = None
    infeat = False
    cur = None

    def close():
        if cur is None:
            return
        q = []
        for k, v, quoted in cur['_raw']:
            if quoted and v.startswith('"') and v.endswith('"') and len(v) >= 2:
                v = v[1:-1]
            v = v.replace('""', '"') if quoted else v
            q.append((k, v))
        cur['quals'] = q
        del cur['_raw']
        feats.append(cur)

    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('VERSION'):
                seqid = line.split()[1]
            if line.startswith('FEATURES'):
                infeat = True
                continue
            if not infeat:
                continue
            if line.startswith('ORIGIN') or line.startswith('CONTIG') or line.startswith('//'):
                close(); cur = None; infeat = False
                continue
            if len(line) > 5 and line[:5] == '     ' and line[5] != ' ':
                close()
                cur = {'seqid': seqid, 'type': line[5:21].strip(), 'location': line[21:].strip(),
                       '_raw': [], '_inloc': True}
                continue
            t = line[21:]
            if cur is None:
                continue
            if t.startswith('/'):
                cur['_inloc'] = False
                m = re.match(r'/([^=]+)(=(.*))?$', t)
                k = m.group(1)
                v = m.group(3) if m.group(2) else ''
                cur['_raw'].append([k, v, v.startswith('"')])
            elif cur['_inloc']:
                cur['location'] += t.strip()
            else:
                k, v, quoted = cur['_raw'][-1]
                sep = '' if k == 'translation' else ' '
                cur['_raw'][-1][1] = v + sep + t.strip()
    close()
    for ft in feats:
        ft.pop('_inloc', None)
    return feats


def biopython_check(path, cds_by_pid):
    """Control independiente: compara los calificadores leídos con Biopython."""
    from Bio import SeqIO
    diffs = []
    n = 0
    for rec in SeqIO.parse(path, 'genbank'):
        for f in rec.features:
            if f.type != 'CDS':
                continue
            pid = f.qualifiers.get('protein_id', [None])[0]
            if pid not in cds_by_pid:
                continue
            n += 1
            mine = collections.defaultdict(list)
            for k, v in cds_by_pid[pid]['quals']:
                mine[k].append(v)
            for k, vals in f.qualifiers.items():
                if list(vals) != mine.get(k, []):
                    diffs.append((pid, k, vals, mine.get(k)))
            for k in mine:
                if k not in f.qualifiers:
                    diffs.append((pid, k, None, mine[k]))
    return n, diffs


# ------------------------------------------------------------------ GFF
def parse_gff(path):
    rows = []
    with open(path) as f:
        for i, line in enumerate(f, 1):
            if line.startswith('#') or not line.strip():
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            attrs = []
            for kv in c[8].split(';'):
                if '=' in kv:
                    k, v = kv.split('=', 1)
                    attrs.append((k, v))
            rows.append({'line': i, 'seqid': c[0], 'source': c[1], 'type': c[2], 'start': c[3],
                         'end': c[4], 'score': c[5], 'strand': c[6], 'phase': c[7], 'attrs': attrs})
    return rows


def dec(v):
    """Decodificación GFF3 (escape por porcentaje). Solo para comparar."""
    return urllib.parse.unquote(v)


# ------------------------------------------------------------------ FAA / eggNOG
def parse_faa(path):
    seqs, heads, order = {}, {}, []
    cur = None
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                cur = line[1:].split()[0]
                heads[cur] = line[1:]
                seqs[cur] = []
                order.append(cur)
            else:
                seqs[cur].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}, heads, order


def parse_eggnog(path):
    meta, cols, rows = [], None, collections.OrderedDict()
    dup = 0
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('#query'):
                cols = line[1:].split('\t')
            elif line.startswith('##'):
                meta.append(line)
            elif line and not line.startswith('#'):
                d = dict(zip(cols, line.split('\t')))
                if d['query'] in rows:
                    dup += 1
                rows[d['query']] = d
    return meta, cols, rows, dup


def faa_description(header, pid):
    d = header[len(pid):].strip()
    m = re.match(r'^(.*?)\s*\[([^\[\]]*)\]$', d)
    if m:
        return m.group(1), m.group(2)
    return d, ''


def inference_parts(v):
    """Transformación documentada: separa el texto de inference en
    método (antes del primer identificador) e identificadores 'Base:ID'."""
    refseq = re.findall(r'RefSeq:([^,\s]+)', v)
    hmm = re.findall(r'HMM:([^,\s]+)', v)
    other = [x for x in re.findall(r'\b([A-Za-z][A-Za-z0-9_-]*):([^,\s]+)', v)
             if x[0] not in ('RefSeq', 'HMM', 'COORDINATES', 'sequence', 'motif', 'prediction')]
    meth = re.sub(r'(RefSeq|HMM):[^,\s]+', '<ID>', v)
    return meth, refseq, hmm, other


# ------------------------------------------------------------------ main
def main():
    for d in ('tables', 'reports'):
        p = os.path.join(OUT, d)
        if os.path.exists(p) and os.listdir(p):
            sys.exit(f'ERROR: {p} no está vacío; no se sobrescribe')
        os.makedirs(p, exist_ok=True)
    log = []
    L = log.append
    L(f'fecha_ejecucion\t{datetime.datetime.now().isoformat(timespec="seconds")}')
    L(f'python\t{sys.version.split()[0]} ({sys.executable})')
    import Bio
    L(f'biopython\t{Bio.__version__} (solo control del lector GBFF)')
    L(f'plataforma\t{platform.platform()}')
    L(f'comando\t{sys.executable} -I {" ".join(sys.argv)}  (cwd={ROOT})')

    md5_before = {k: md5(p) for k, p in INPUTS.items()}

    pa = read_tsv(INPUTS['pa_proteins'])
    v3 = {r['protein_id']: r for r in read_tsv(INPUTS['v3'])}
    checks = []  # (control, resultado, detalle)
    C = lambda name, ok, det: checks.append({'control': name, 'resultado': 'OK' if ok else 'DISCREPANCIA', 'detalle': det})

    ids = [r['protein_id'] for r in pa]
    C('proteins.tsv: 1095 filas sin duplicados', len(ids) == 1095 and len(set(ids)) == 1095, f'{len(ids)} filas; {len(set(ids))} únicas')
    sin = {k for k, r in v3.items() if r['categoria'] == 'sin_correspondencia_detectable'}
    C('Conjunto = sin_correspondencia_detectable de gene_categories_v3.tsv', set(ids) == sin,
      f'solo PA: {len(set(ids)-sin)}; solo v3: {len(sin-set(ids))}')
    C('categoria_v3 = sin_correspondencia_detectable en las 1095', all(r['categoria_v3'] == 'sin_correspondencia_detectable' for r in pa), '')
    pref = {'NBRC': 'QCY', 'DSM': 'ADF'}
    bad = [r['protein_id'] for r in pa if not r['protein_id'].startswith(pref[r['cepa_origen']])]
    C('Prefijo de protein_id coherente con la cepa', not bad, f'{len(bad)} incoherentes')

    src = {}
    for s in STRAINS:
        feats = parse_gbff(INPUTS[f'{s}_gbff'])
        cds_all = [f for f in feats if f['type'] == 'CDS']
        cds_by_pid = collections.defaultdict(list)
        for f in cds_all:
            for k, v in f['quals']:
                if k == 'protein_id':
                    cds_by_pid[v].append(f)
        multi = [p for p, l in cds_by_pid.items() if len(l) > 1]
        genes_by_lt = collections.defaultdict(list)
        for f in feats:
            if f['type'] == 'gene':
                for k, v in f['quals']:
                    if k == 'locus_tag':
                        genes_by_lt[v].append(f)
        gff = parse_gff(INPUTS[f'{s}_gff'])
        gff_cds = collections.defaultdict(list)
        gff_by_id = collections.defaultdict(list)
        for r in gff:
            a = dict(r['attrs'])
            if 'ID' in a:
                gff_by_id[a['ID']].append(r)
            if r['type'] == 'CDS' and 'protein_id' in a:
                gff_cds[a['protein_id']].append(r)
        seqs, heads, order = parse_faa(INPUTS[f'{s}_faa'])
        meta, ecols, erows, edup = parse_eggnog(INPUTS[f'{s}_eggnog'])
        src[s] = dict(cds=cds_by_pid, genes=genes_by_lt, gff_cds=gff_cds, gff_by_id=gff_by_id,
                      seqs=seqs, heads=heads, emeta=meta, ecols=ecols, erows=erows)
        L(f'{s}_GBFF\tfeatures={len(feats)}; CDS={len(cds_all)}; CDS_con_protein_id={len(cds_by_pid)}; '
          f'CDS_pseudo={sum(1 for f in cds_all if any(k=="pseudo" for k,_ in f["quals"]))}')
        L(f'{s}_GFF\tfilas={len(gff)}; protein_id_en_CDS={len(gff_cds)}')
        L(f'{s}_FAA\tsecuencias={len(seqs)}')
        L(f'{s}_eggNOG\tfilas={len(erows)}; duplicadas={edup}; cabecera={" || ".join(meta)}')
        C(f'{s}: protein_id sin duplicados en GBFF (CDS)', not multi, f'{len(multi)} con varias CDS')
        C(f'{s}: eggNOG sin query duplicadas', edup == 0, f'{edup}')
        allv3 = {k for k, r in v3.items() if r['cepa'] == s}
        C(f'{s}: mismos protein_id en v3, FAA, GBFF y GFF', allv3 == set(seqs) == set(cds_by_pid) == set(gff_cds),
          f'v3={len(allv3)}; FAA={len(seqs)}; GBFF={len(cds_by_pid)}; GFF={len(gff_cds)}')
        C(f'{s}: query de eggNOG ⊂ protein_id de v3', set(erows) <= allv3, f'{len(set(erows)-allv3)} fuera de v3')
        # control con Biopython solo para las candidatas
        cand = {r['protein_id']: cds_by_pid[r['protein_id']][0] for r in pa if r['cepa_origen'] == s}
        n, diffs = biopython_check(INPUTS[f'{s}_gbff'], cand)
        C(f'{s}: calificadores GBFF del lector propio = Biopython (candidatas)', not diffs and n == len(cand),
          f'{n} CDS comparadas; {len(diffs)} diferencias' + (f'; ej.: {diffs[:2]}' if diffs else ''))

    master, records, obs_rows = [], [], []
    ecols_ref = src['NBRC']['ecols']
    EGG = [c for c in ecols_ref if c != 'query']
    assert src['DSM']['ecols'] == ecols_ref
    gbff_other_keys = collections.Counter()
    gff_other_keys = collections.Counter()

    def rec(pid, cepa, fuente, archivo, registro, campo, idx, valor, valor_dec=''):
        records.append({'protein_id': pid, 'cepa': cepa, 'fuente': fuente, 'archivo': archivo,
                        'registro': registro, 'campo': campo, 'indice_valor': idx,
                        'valor_original': valor, 'valor_decodificado': valor_dec})

    for r in pa:
        pid, s = r['protein_id'], r['cepa_origen']
        S = src[s]
        row = {('pa_' + c if c not in ('protein_id',) else c): r[c] for c in PA_COLS}
        row['cepa'] = {'NBRC': 'NBRC 15308', 'DSM': 'DSM 319'}[s]
        obs = []

        # --- GBFF CDS
        cds = S['cds'][pid][0]
        q = collections.defaultdict(list)
        for k, v in cds['quals']:
            q[k].append(v)
        reg = f'{cds["seqid"]}:{cds["location"]}'
        rec(pid, s, 'GBFF_CDS', INPUTS[f'{s}_gbff'], reg, '[location]', 1, cds['location'])
        rec(pid, s, 'GBFF_CDS', INPUTS[f'{s}_gbff'], reg, '[seqid]', 1, cds['seqid'])
        for k, vals in q.items():
            if k == 'translation':
                continue
            for i, v in enumerate(vals, 1):
                rec(pid, s, 'GBFF_CDS', INPUTS[f'{s}_gbff'], reg, k, i, v)
        row['gbff_seqid'] = cds['seqid']
        row['gbff_location'] = cds['location']
        for k in GBFF_MAIN:
            row['gbff_' + k] = SEP.join(q[k]) if k in q else NA_FIELD
        others = [k for k in q if k not in GBFF_MAIN and k != 'translation']
        for k in others:
            gbff_other_keys[k] += 1
        row['gbff_otros_calificadores'] = SEP.join(f'{k}={v}' if v else k for k in others for v in q[k]) or NA_FIELD
        tr = q.get('translation', [''])[0]
        row['gbff_translation_longitud'] = len(tr) if tr else NA_FIELD
        # gene feature
        lt = q.get('locus_tag', [''])[0]
        gfs = S['genes'].get(lt, [])
        if len(gfs) != 1:
            obs.append(f'{len(gfs)} features gene con el locus_tag')
        gq = []
        for gf in gfs:
            greg = f'{gf["seqid"]}:{gf["location"]}'
            rec(pid, s, 'GBFF_gene', INPUTS[f'{s}_gbff'], greg, '[location]', 1, gf['location'])
            for i, (k, v) in enumerate(gf['quals'], 1):
                rec(pid, s, 'GBFF_gene', INPUTS[f'{s}_gbff'], greg, k, i, v)
                if k != 'locus_tag':
                    gq.append(f'{k}={v}' if v else k)
        row['gbff_gene_feature_calificadores'] = SEP.join(gq) if gq else NA_FIELD

        # --- derivado de inference (transformación documentada)
        meths, refs, hmms, oth = [], [], [], []
        for v in q.get('inference', []):
            m, a, b, c = inference_parts(v)
            meths.append(m); refs += a; hmms += b; oth += [f'{x}:{y}' for x, y in c]
        row['deriv_inference_metodo'] = SEP.join(meths) if meths else NA_FIELD
        row['deriv_ids_RefSeq'] = SEP.join(refs) if refs else NA_FIELD
        row['deriv_ids_HMM'] = SEP.join(hmms) if hmms else NA_FIELD
        row['deriv_otros_ids_inference'] = SEP.join(oth) if oth else NA_FIELD

        # --- GFF
        g = S['gff_cds'][pid]
        row['gff_n_filas_CDS'] = len(g)
        row['gff_seqid'] = SEP.join(sorted({x['seqid'] for x in g}))
        row['gff_source'] = SEP.join(sorted({x['source'] for x in g}))
        row['gff_coordenadas'] = SEP.join(f'{x["start"]}-{x["end"]}' for x in g)
        row['gff_strand'] = SEP.join(sorted({x['strand'] for x in g}))
        attr_sets = [tuple(x['attrs']) for x in g]
        if len(set(attr_sets)) > 1:
            obs.append('atributos distintos entre filas GFF de la misma CDS')
        ga = collections.OrderedDict()
        for x in g:
            greg = f'línea {x["line"]}'
            for fld in ('seqid', 'source', 'start', 'end', 'strand', 'phase'):
                rec(pid, s, 'GFF_CDS', INPUTS[f'{s}_gff'], greg, f'[{fld}]', 1, x[fld])
            for i, (k, v) in enumerate(x['attrs'], 1):
                d = dec(v)
                rec(pid, s, 'GFF_CDS', INPUTS[f'{s}_gff'], greg, k, 1, v, d if d != v else '')
                ga.setdefault(k, [])
                if v not in ga[k]:
                    ga[k].append(v)
        for k in GFF_MAIN:
            row['gff_' + k] = SEP.join(ga[k]) if k in ga else NA_FIELD
        oth_g = [k for k in ga if k not in GFF_MAIN]
        for k in oth_g:
            gff_other_keys[k] += 1
        row['gff_otros_atributos'] = SEP.join(f'{k}={v}' for k in oth_g for v in ga[k]) or NA_FIELD
        # gene parent row
        parents = ga.get('Parent', [])
        prow = [x for p in parents for x in S['gff_by_id'].get(p, [])]
        gat = []
        for x in prow:
            for k, v in x['attrs']:
                rec(pid, s, 'GFF_gene', INPUTS[f'{s}_gff'], f'línea {x["line"]}', k, 1, v, dec(v) if dec(v) != v else '')
                if k not in ('ID', 'locus_tag'):
                    gat.append(f'{k}={v}')
        row['gff_gene_atributos'] = SEP.join(gat) if gat else NA_NOREC
        if len(prow) != 1:
            obs.append(f'{len(prow)} filas gene padre en GFF')

        # --- FAA
        h = S['heads'][pid]
        seq = S['seqs'][pid]
        desc, org = faa_description(h, pid)
        row['faa_cabecera'] = h
        row['faa_descripcion'] = desc
        row['faa_organismo'] = org or NA_FIELD
        row['faa_longitud_aa'] = len(seq)
        row['faa_md5_secuencia'] = hashlib.md5(seq.encode()).hexdigest()
        rec(pid, s, 'FAA', INPUTS[f'{s}_faa'], pid, '[cabecera]', 1, h)
        rec(pid, s, 'FAA', INPUTS[f'{s}_faa'], pid, '[longitud_aa]', 1, str(len(seq)))

        # --- eggNOG (literal)
        e = S['erows'].get(pid)
        row['eggnog_fila'] = 'sí' if e else 'no'
        for c in EGG:
            row['eggnog_' + c] = e[c] if e else NA_NOROW
            if e:
                rec(pid, s, 'eggNOG', INPUTS[f'{s}_eggnog'], f'query {pid}', c, 1, e[c])

        # --- controles por proteína (mecánicos)
        p_gb = q.get('product', [None])[0]
        p_gf = dec(ga['product'][0]) if 'product' in ga else None
        def cmp(a, b):
            if a is None or b is None:
                return 'no_comparable'
            return 'igual' if a == b else 'diferente'
        row['chk_product_GBFF_GFF'] = cmp(p_gb, p_gf)
        if row['chk_product_GBFF_GFF'] == 'diferente':
            obs.append(f'product GBFF «{p_gb}» ≠ GFF decodificado «{p_gf}»')
        # Convenciones de cabecera del FAA de NCBI: puede añadir el locus_tag y,
        # en replicones plasmídicos, el sufijo "(plasmid)". Se reconocen explícitamente.
        variants = {p_gb: 'igual',
                    f'{p_gb} {lt}': 'igual_con_locus_tag_añadido_en_FAA',
                    f'{p_gb} (plasmid)': 'igual_con_sufijo_plasmid_en_FAA',
                    f'{p_gb} {lt} (plasmid)': 'igual_con_locus_tag_y_sufijo_plasmid_en_FAA'} if p_gb is not None else {}
        if desc in variants:
            row['chk_product_GBFF_FAA'] = variants[desc]
        else:
            row['chk_product_GBFF_FAA'] = cmp(p_gb, desc)
            if row['chk_product_GBFF_FAA'] == 'diferente':
                obs.append(f'product GBFF «{p_gb}» ≠ descripción FAA «{desc}»')
        row['chk_product_GBFF_PA'] = cmp(p_gb, r['product'])
        lt_gff = ga.get('locus_tag', [None])[0]
        row['chk_locus_tag'] = 'igual' if lt == lt_gff == r['locus_tag'] else 'diferente'
        lens = {len(seq), len(tr), int(r['longitud_aa'])}
        row['chk_longitud_FAA_GBFF_PA'] = 'igual' if len(lens) == 1 else 'diferente'
        row['chk_secuencia_FAA_GBFF'] = 'igual' if seq == tr else 'diferente'
        gb_gene = q.get('gene', [None])[0]
        gf_gene = ga.get('gene', [None])[0]
        row['chk_gene_GBFF_GFF'] = 'ambos_ausentes' if gb_gene is None and gf_gene is None else cmp(gb_gene, gf_gene)
        inf_gb = q.get('inference', [])
        inf_gf = [dec(x) for x in ga.get('inference', [])]
        if not inf_gb and not inf_gf:
            row['chk_inference_GBFF_GFF'] = 'ambos_ausentes'
        elif inf_gb == inf_gf:
            row['chk_inference_GBFF_GFF'] = 'igual'
        elif inf_gf and set(inf_gf) < set(inf_gb):
            row['chk_inference_GBFF_GFF'] = 'GFF_conserva_solo_parte_de_los_valores_GBFF'
            falt = [x for x in inf_gb if x not in inf_gf]
            obs.append(f'inference del GBFF ausente en el GFF: {SEP.join(falt)}')
        else:
            row['chk_inference_GBFF_GFF'] = 'diferente'
        ec_gb = set(q.get('EC_number', []))
        row['chk_EC_GBFF_en_GFF'] = ('sin_EC_en_GBFF' if not ec_gb else
                                     'EC_presente_en_GFF' if 'ec_number' in ga or 'EC_number' in ga else 'EC_ausente_en_GFF')
        # diferencias entre fuentes (NCBI vs eggNOG), sin juzgar significado
        if e and gb_gene and e['Preferred_name'] not in ('-', ''):
            row['dif_gene_NCBI_vs_eggNOG_Preferred_name'] = 'igual' if gb_gene.lower() == e['Preferred_name'].lower() else 'diferente'
        else:
            row['dif_gene_NCBI_vs_eggNOG_Preferred_name'] = 'no_comparable'
        if e and ec_gb and e['EC'] not in ('-', ''):
            ee = set(e['EC'].split(','))
            row['dif_EC_NCBI_vs_eggNOG'] = 'igual' if ee == ec_gb else ('solapan' if ee & ec_gb else 'diferente')
        else:
            row['dif_EC_NCBI_vs_eggNOG'] = 'no_comparable'

        # --- indicadores de disponibilidad (descriptivos)
        yn = lambda b: 'sí' if b else 'no'
        row['disp_NCBI_gene'] = yn(gb_gene)
        row['disp_NCBI_EC_number'] = yn(ec_gb)
        row['disp_NCBI_inference'] = yn(inf_gb)
        row['disp_NCBI_note'] = yn('note' in q)
        row['disp_NCBI_id_RefSeq_en_inference'] = yn(refs)
        row['disp_NCBI_id_HMM_en_inference'] = yn(hmms)
        for c in ('Description', 'Preferred_name', 'COG_category', 'PFAMs', 'KEGG_ko', 'EC', 'GOs', 'KEGG_Pathway'):
            row['disp_eggNOG_' + c] = yn(e and e[c] not in ('-', ''))
        func = ['COG_category', 'Description', 'Preferred_name', 'GOs', 'EC', 'KEGG_ko', 'KEGG_Pathway',
                'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass', 'BRITE', 'KEGG_TC', 'CAZy', 'BiGG_Reaction', 'PFAMs']
        row['n_campos_eggNOG_funcionales_con_valor'] = sum(1 for c in func if e and e[c] not in ('-', '')) if e else NA_NOROW

        # observaciones mecánicas
        if len(g) > 1:
            obs.append(f'CDS de ubicación compuesta ({len(g)} filas GFF)')
        if 'ribosomal_slippage' in q:
            obs.append('calificador ribosomal_slippage en GBFF')
        if len(inf_gb) > 1:
            obs.append(f'{len(inf_gb)} valores de inference')
        if not e:
            obs.append('sin fila en eggNOG (causa no verificada)')
        if row['chk_EC_GBFF_en_GFF'] == 'EC_ausente_en_GFF':
            obs.append('EC_number del GBFF no aparece en el GFF')
        row['observaciones_registro'] = '; '.join(obs) if obs else 'Ninguna'
        master.append(row)

    # ---------------- controles agregados
    for name in ('chk_product_GBFF_GFF', 'chk_product_GBFF_FAA', 'chk_product_GBFF_PA', 'chk_locus_tag',
                 'chk_longitud_FAA_GBFF_PA', 'chk_secuencia_FAA_GBFF', 'chk_gene_GBFF_GFF',
                 'chk_inference_GBFF_GFF', 'chk_EC_GBFF_en_GFF',
                 'dif_gene_NCBI_vs_eggNOG_Preferred_name', 'dif_EC_NCBI_vs_eggNOG'):
        for s in STRAINS:
            cnt = collections.Counter(m[name] for m in master if m['pa_cepa_origen'] == s)
            ok = 'diferente' not in cnt and 'EC_ausente_en_GFF' not in cnt or name.startswith('dif_')
            C(f'{s}: {name}', ok, '; '.join(f'{k}={v}' for k, v in sorted(cnt.items())))
    # equivalencia con la tabla integrada previa (eggNOG): '-' original vs vacío previo
    prev = {x['protein_id']: x for x in read_tsv(INPUTS['integrated_prev'])}
    kinds = collections.Counter()
    for m in master:
        p = prev[m['protein_id']]
        for c in EGG:
            a = m['eggnog_' + c]
            b = p[c]
            if a == NA_NOROW:
                kinds['sin_fila_y_previo_vacio' if b == '' else 'sin_fila_y_previo_con_valor'] += 1
            elif a == b:
                kinds['igual'] += 1
            elif a == '-' and b == '':
                kinds['guion_original_vacio_en_previo'] += 1
            else:
                kinds['otra_diferencia'] += 1
    C('eggNOG: tabla maestra vs integrated_proteins.tsv (2026-11-07)', kinds['otra_diferencia'] == 0 and kinds['sin_fila_y_previo_con_valor'] == 0,
      '; '.join(f'{k}={v}' for k, v in sorted(kinds.items())))

    md5_after = {k: md5(p) for k, p in INPUTS.items()}
    for k in INPUTS:
        C(f'md5 sin cambios: {INPUTS[k]}', md5_before[k] == md5_after[k], md5_after[k])

    # ---------------- product inventory
    inv = collections.defaultdict(list)
    for m in master:
        s = m['pa_cepa_origen']
        inv[('NCBI_GBFF_product', s, m['gbff_product'])].append(m['protein_id'])
        if m['eggnog_fila'] == 'sí':
            inv[('eggNOG_Description', s, m['eggnog_Description'])].append(m['protein_id'])
        else:
            inv[('eggNOG_Description', s, NA_NOROW)].append(m['protein_id'])
    inv_rows = []
    for (fu, s, val), pids in sorted(inv.items(), key=lambda x: (x[0][0], x[0][1], -len(x[1]), x[0][2])):
        low = val.lower()
        marks = [w for w in LEXICAL if w.lower() in low]
        inv_rows.append({'fuente': fu, 'cepa': s, 'valor_original': val, 'n_proteinas': len(pids),
                         'marcadores_lexicos': ','.join(marks) if marks else '',
                         'protein_ids': SEP.join(pids)})

    # ---------------- summary_by_strain
    groups = [('NBRC 15308 (total)', lambda m: m['pa_cepa_origen'] == 'NBRC'),
              ('NBRC 15308 cromosoma', lambda m: m['pa_cepa_origen'] == 'NBRC' and m['pa_tipo_replicon'] == 'cromosoma'),
              ('NBRC 15308 plásmidos', lambda m: m['pa_cepa_origen'] == 'NBRC' and m['pa_tipo_replicon'] != 'cromosoma'),
              ('DSM 319 (cromosoma)', lambda m: m['pa_cepa_origen'] == 'DSM')]
    metrics = [('proteinas_procesadas', 'Filas de la tabla maestra', lambda m: True, 'presence_absence_full/proteins.tsv')]
    for k in ('product', 'gene', 'EC_number', 'inference', 'note'):
        metrics.append((f'con_GBFF_{k}', f'CDS del GBFF con el calificador /{k}', lambda m, k=k: m['gbff_' + k] != NA_FIELD, 'GBFF'))
    metrics.append(('con_GBFF_otros_calificadores', 'CDS con calificadores fuera de la lista principal', lambda m: m['gbff_otros_calificadores'] != NA_FIELD, 'GBFF'))
    metrics.append(('con_id_RefSeq_en_inference', 'Algún RefSeq:<id> en /inference', lambda m: m['deriv_ids_RefSeq'] != NA_FIELD, 'GBFF (derivado)'))
    metrics.append(('con_id_HMM_en_inference', 'Algún HMM:<id> en /inference', lambda m: m['deriv_ids_HMM'] != NA_FIELD, 'GBFF (derivado)'))
    for k in ('product', 'gene', 'inference', 'Note', 'exception'):
        metrics.append((f'con_GFF_{k}', f'CDS del GFF con el atributo {k}', lambda m, k=k: m['gff_' + k] != NA_FIELD, 'GFF'))
    metrics.append(('CDS_GFF_varias_filas', 'CDS representadas en más de una fila del GFF', lambda m: m['gff_n_filas_CDS'] > 1, 'GFF'))
    metrics.append(('con_fila_eggNOG', 'protein_id presente como query en *.emapper.annotations', lambda m: m['eggnog_fila'] == 'sí', 'eggNOG'))
    metrics.append(('sin_fila_eggNOG', 'protein_id ausente del archivo eggNOG (causa no verificada)', lambda m: m['eggnog_fila'] == 'no', 'eggNOG'))
    for c in EGG:
        metrics.append((f'eggNOG_{c}_con_valor', f'Fila eggNOG con {c} distinto de "-"', lambda m, c=c: m['eggnog_fila'] == 'sí' and m['eggnog_' + c] not in ('-', ''), 'eggNOG'))
    metrics.append(('eggNOG_fila_sin_campos_funcionales', 'Fila eggNOG con los 15 campos funcionales = "-"', lambda m: m['eggnog_fila'] == 'sí' and m['n_campos_eggNOG_funcionales_con_valor'] == 0, 'eggNOG'))
    metrics.append(('productos_distintos_NCBI', 'Valores distintos de /product (texto literal)', None, 'GBFF'))
    metrics.append(('descripciones_distintas_eggNOG', 'Valores distintos de Description en filas eggNOG (incluye "-")', None, 'eggNOG'))
    metrics.append(('registros_en_annotation_records', 'Filas de la tabla larga', None, 'annotation_records.tsv'))
    metrics.append(('registros_con_alguna_discrepancia_interna_NCBI', 'Algún chk_* = diferente entre GBFF, GFF, FAA y proteins.tsv', lambda m: any(m[c] == 'diferente' for c in m if c.startswith('chk_')), 'controles'))
    metrics.append(('registros_con_EC_GBFF_ausente_en_GFF', 'chk_EC_GBFF_en_GFF = EC_ausente_en_GFF', lambda m: m['chk_EC_GBFF_en_GFF'] == 'EC_ausente_en_GFF', 'controles'))
    metrics.append(('dif_gene_vs_Preferred_name', 'gene (NCBI) y Preferred_name (eggNOG) presentes y distintos', lambda m: m['dif_gene_NCBI_vs_eggNOG_Preferred_name'] == 'diferente', 'controles'))
    metrics.append(('dif_EC_NCBI_vs_eggNOG', 'EC de NCBI y de eggNOG presentes y sin coincidencia total', lambda m: m['dif_EC_NCBI_vs_eggNOG'] in ('diferente', 'solapan'), 'controles'))
    summ = []
    rec_count = collections.Counter(x['protein_id'] for x in records)
    for gname, gf in groups:
        sub = [m for m in master if gf(m)]
        for key, defi, fn, fu in metrics:
            if key == 'productos_distintos_NCBI':
                n = len({m['gbff_product'] for m in sub})
            elif key == 'descripciones_distintas_eggNOG':
                n = len({m['eggnog_Description'] for m in sub if m['eggnog_fila'] == 'sí'})
            elif key == 'registros_en_annotation_records':
                n = sum(rec_count[m['protein_id']] for m in sub)
            else:
                n = sum(1 for m in sub if fn(m))
            summ.append({'grupo': gname, 'metrica': key, 'n': n, 'n_proteinas_grupo': len(sub),
                         'fuente': fu, 'definicion': defi})

    # ---------------- escritura
    mcols = list(master[0].keys())
    first = ['cepa', 'protein_id', 'pa_locus_tag']
    mcols = first + [c for c in mcols if c not in first]
    write_tsv(os.path.join(OUT, 'tables/master_annotation_table.tsv'), master, mcols)
    write_tsv(os.path.join(OUT, 'tables/annotation_records.tsv'), records,
              ['protein_id', 'cepa', 'fuente', 'archivo', 'registro', 'campo', 'indice_valor', 'valor_original', 'valor_decodificado'])
    write_tsv(os.path.join(OUT, 'tables/summary_by_strain.tsv'), summ, ['grupo', 'metrica', 'n', 'n_proteinas_grupo', 'fuente', 'definicion'])
    write_tsv(os.path.join(OUT, 'tables/product_inventory.tsv'), inv_rows, ['fuente', 'cepa', 'valor_original', 'n_proteinas', 'marcadores_lexicos', 'protein_ids'])
    write_tsv(os.path.join(OUT, 'tables/consistency_checks.tsv'), checks, ['control', 'resultado', 'detalle'])
    write_tsv(os.path.join(OUT, 'reports/input_md5.tsv'),
              [{'clave': k, 'ruta': INPUTS[k], 'md5_antes': md5_before[k], 'md5_despues': md5_after[k]} for k in INPUTS],
              ['clave', 'ruta', 'md5_antes', 'md5_despues'])
    L(f'otros_calificadores_GBFF\t{dict(gbff_other_keys)}')
    L(f'otros_atributos_GFF\t{dict(gff_other_keys)}')
    L(f'filas_master\t{len(master)}; filas_records\t{len(records)}; filas_inventario\t{len(inv_rows)}')
    L(f'controles\t{sum(1 for c in checks if c["resultado"]=="OK")} OK / {len(checks)}')
    with open(os.path.join(OUT, 'reports/commands_and_versions.log'), 'a') as f:
        f.write('\n'.join(log) + '\n')
    print('\n'.join(log))
    for c in checks:
        if c['resultado'] != 'OK':
            print('DISCREPANCIA:', c)


if __name__ == '__main__':
    main()
