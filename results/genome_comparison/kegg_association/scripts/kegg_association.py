#!/usr/bin/env python
"""Asociación de las 1095 proteínas `sin_correspondencia_detectable` con rutas KEGG,
usando solo información ya disponible: anotación NCBI (Parte 1), eggNOG-mapper 2.1.13
(KO, rutas y módulos que asigna eggNOG) y la jerarquía local de rutas KEGG (br08901).

Criterios (indicados por el usuario, 2026-11-25):
  - Las proteínas cuyo producto NCBI es «hypothetical protein» o «conserved hypothetical
    protein» se interpretan como hipotéticas y NO se asocian a ruta, aunque eggNOG
    les asigne un KO (ese KO se conserva en columnas informativas).
  - El locus (bloque de candidatas contiguas) es información complementaria.
  - Sin consultas externas, sin nuevas anotaciones.

Ejecución (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
        results/genome_comparison/kegg_association/scripts/kegg_association.py
Dependencias: Python 3.11 (biblioteca estándar). No sobrescribe salidas existentes.
"""
import csv, json, os, sys, hashlib, datetime, platform, collections

GC = 'results/genome_comparison'
OUT = os.environ.get('KA_OUT', f'{GC}/kegg_association')
DSMD = 'data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1'
INPUTS = {
    'master': f'{GC}/annotation_recovery/tables/master_annotation_table.tsv',
    'functional': f'{GC}/functional_classification/tables/protein_functional_categories.tsv',
    'pa_proteins': f'{GC}/presence_absence_full/tables/proteins.tsv',
    'eggnog_NBRC': f'{GC}/eggnog/NBRC_15308.emapper.annotations',
    'eggnog_DSM': f'{GC}/eggnog/DSM_319.emapper.annotations',
    'kegg_br08901': f'{GC}/eggnog/kegg_br08901.json',
    'gff_NBRC': 'data/genomes/NBRC_15308/genomic.gff',
    'gff_DSM': f'{DSMD}/genomic.gff',
    'integrated_prev': f'{GC}/functional_presence_absence/tables/integrated_proteins.tsv',
}
NA = 'No disponible'
SEP = ' | '
GROUPS = [('NBRC_cromosoma', 'NBRC 15308 cromosoma'), ('NBRC_plasmidos', 'NBRC 15308 plásmidos'),
          ('NBRC_total', 'NBRC 15308 total'), ('DSM_cromosoma', 'DSM 319 (cromosoma)')]


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_tsv(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(name, rows, cols):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        sys.exit(f'ERROR: {p} ya existe')
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def ok(v):
    return bool(v) and v != '-' and not v.startswith('No disponible')


def kegg_hierarchy(p):
    """map ID -> (nivel A, nivel B, nombre) desde br08901."""
    d = json.load(open(p))
    out = {}
    for a in d['children']:
        for b in a.get('children', []):
            for c in b.get('children', []):
                code, _, name = c['name'].partition(' ')
                out['map' + code] = (a['name'], b['name'], name.strip())
    return out


def eggnog_kos(p):
    kos = set()
    for l in open(p):
        if l.startswith('#'):
            continue
        r = l.rstrip('\n').split('\t')
        if r[11] != '-':
            kos.update(r[11].split(','))
    return kos


def cds_order(p):
    """Orden de las CDS con protein_id por replicón (primera fila de cada CDS)."""
    seen, order = set(), collections.defaultdict(list)
    for l in open(p):
        if l.startswith('#'):
            continue
        c = l.rstrip('\n').split('\t')
        if len(c) < 9 or c[2] != 'CDS':
            continue
        a = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
        pid = a.get('protein_id')
        if pid and pid not in seen:
            seen.add(pid)
            order[c[0]].append((int(c[3]), pid))
    return {s: [pid for _, pid in sorted(v)] for s, v in order.items()}


def main():
    for d in ('tables', 'reports'):
        p = os.path.join(OUT, d)
        if os.path.exists(p) and os.listdir(p):
            sys.exit(f'ERROR: {p} no está vacío')
        os.makedirs(p, exist_ok=True)
    md5_before = {k: md5(v) for k, v in INPUTS.items()}
    master = read_tsv(INPUTS['master'])
    fc = {x['protein_id']: x for x in read_tsv(INPUTS['functional'])}
    pa = {x['protein_id']: x for x in read_tsv(INPUTS['pa_proteins'])}
    prev = {x['protein_id']: x for x in read_tsv(INPUTS['integrated_prev'])}
    H = kegg_hierarchy(INPUTS['kegg_br08901'])
    allkos = {'NBRC': eggnog_kos(INPUTS['eggnog_NBRC']), 'DSM': eggnog_kos(INPUTS['eggnog_DSM'])}
    cand = {m['protein_id'] for m in master}

    # bloques de candidatas contiguas (información complementaria)
    block_of, block_members = {}, collections.defaultdict(list)
    for s in ('NBRC', 'DSM'):
        for seqid, pids in cds_order(INPUTS[f'gff_{s}']).items():
            run, n = [], 0
            for pid in pids + [None]:
                if pid in cand:
                    run.append(pid)
                else:
                    if run:
                        n += 1
                        bid = f'{s}_{seqid}_B{n:03d}'
                        for q in run:
                            block_of[q] = (bid, len(run))
                        block_members[bid] = list(run)
                    run = []

    checks = []
    C = lambda n, okk, d: checks.append({'control': n, 'resultado': 'OK' if okk else 'DISCREPANCIA', 'detalle': d})
    C('1095 proteínas (733 NBRC, 362 DSM)', len(master) == 1095 and sum(m['pa_cepa_origen'] == 'NBRC' for m in master) == 733, '')
    C('Mismos protein_id en Parte 1, Parte 2 y presencia-ausencia', cand == set(fc) == set(pa), '')
    C('Todas las candidatas tienen bloque', all(p in block_of for p in cand), f'{sum(p in block_of for p in cand)}')

    rows, unknown_maps = [], collections.Counter()
    for m in master:
        pid, s = m['protein_id'], m['pa_cepa_origen']
        f = fc[pid]
        other = 'DSM' if s == 'NBRC' else 'NBRC'
        hyp = f['especificidad_NCBI'] == 'hipotetica'
        egg = m['eggnog_fila'] == 'sí'
        kos = [k for k in m['eggnog_KEGG_ko'].split(',')] if egg and ok(m['eggnog_KEGG_ko']) else []
        maps = [p for p in m['eggnog_KEGG_Pathway'].split(',') if p.startswith('map')] if egg and ok(m['eggnog_KEGG_Pathway']) else []
        mods = m['eggnog_KEGG_Module'].split(',') if egg and ok(m['eggnog_KEGG_Module']) else []
        met, glob, nonmet, unk = [], [], [], []
        for p in maps:
            if p not in H:
                if p.startswith('map011') or p.startswith('map012'):
                    # mapas globales/retirados que no figuran en la versión local de br08901 (p. ej. map01130)
                    glob.append(f'{p} (mapa global; sin nombre en br08901 local)')
                else:
                    unk.append(p); unknown_maps[p] += 1
                continue
            A, B, name = H[p]
            lab = f'{p} {name}'
            if B == 'Global and overview maps':
                glob.append(lab)
            elif A == 'Metabolism':
                met.append(lab)
            else:
                nonmet.append(f'{lab} [{A}]')
        ko_other = [k for k in kos if k in allkos[other]]
        if not kos:
            ko_state = 'sin_KO'
        elif len(ko_other) == len(kos):
            ko_state = 'todos_en_otra_cepa'
        elif ko_other:
            ko_state = 'alguno_en_otra_cepa'
        else:
            ko_state = 'ninguno_en_otra_cepa'
        # estado de asociación
        if hyp:
            estado = 'hipotetica_no_asociada'
        elif met:
            estado = 'ruta_metabolica'
        elif nonmet:
            estado = 'solo_ruta_no_metabolica'
        elif glob:
            estado = 'solo_mapa_global'
        elif kos:
            estado = 'KO_sin_ruta'
        else:
            estado = 'sin_KO'
        bid, bn = block_of[pid]
        grupo = f['grupo']
        rows.append({
            'protein_id': pid, 'locus_tag': m['pa_locus_tag'], 'cepa': m['cepa'], 'grupo': grupo,
            'replicon': m['pa_replicon'], 'coordenadas_GFF': m['gff_coordenadas'], 'hebra': m['gff_strand'],
            'longitud_aa': m['faa_longitud_aa'],
            'clase_pa': pa[pid]['clase'], 'subtipo_pa': pa[pid]['subtipo'] or NA,
            'bloque_candidatas_contiguas': bid, 'n_proteinas_en_bloque': bn,
            'producto_NCBI': m['gbff_product'], 'gene_NCBI': m['gbff_gene'], 'EC_NCBI': m['gbff_EC_number'],
            'hipotetica_NCBI': 'sí' if hyp else 'no', 'especificidad_NCBI': f['especificidad_NCBI'],
            'eggNOG_fila': m['eggnog_fila'], 'eggNOG_Description': m['eggnog_Description'],
            'eggNOG_Preferred_name': m['eggnog_Preferred_name'], 'eggNOG_COG_category': m['eggnog_COG_category'],
            'eggNOG_EC': m['eggnog_EC'], 'eggNOG_PFAMs': m['eggnog_PFAMs'],
            'KEGG_ko': SEP.join(kos) or NA, 'n_KO': len(kos),
            'KEGG_rutas_metabolicas': SEP.join(met) or NA,
            'KEGG_rutas_no_metabolicas': SEP.join(nonmet) or NA,
            'KEGG_mapas_globales': SEP.join(glob) or NA,
            'KEGG_rutas_sin_nombre_local': SEP.join(unk) or NA,
            'KEGG_Module': SEP.join(mods) or NA,
            'KEGG_Reaction': m['eggnog_KEGG_Reaction'] if egg else NA,
            'KO_en_proteoma_otra_cepa': ko_state,
            'KO_ausentes_en_otra_cepa': SEP.join(k for k in kos if k not in allkos[other]) or NA,
            'estado_asociacion_KEGG': estado,
            'categoria_funcional_parte2': f['categoria_principal_nombre'],
        })

    # controles adicionales
    C('KO_en_otra_cepa coincide con integrated_proteins.tsv (2026-11-07)',
      all((r['KO_en_proteoma_otra_cepa'] == 'sin_KO') == (prev[r['protein_id']]['KO_en_otra_cepa'] == 'sin_KEGG_ko') and
          ((r['KO_en_proteoma_otra_cepa'] in ('todos_en_otra_cepa', 'alguno_en_otra_cepa')) == (prev[r['protein_id']]['KO_en_otra_cepa'] == 'alguno_en_proteoma_otra_cepa'))
          for r in rows), 'equivalencia de las categorías sin_KO / alguno / ninguno')
    C('Todas las rutas map de eggNOG tienen nombre en br08901', not unknown_maps, str(dict(unknown_maps)))
    C('Ninguna hipotética NCBI queda asociada a ruta', all(r['estado_asociacion_KEGG'] == 'hipotetica_no_asociada' for r in rows if r['hipotetica_NCBI'] == 'sí'), '')

    cols = list(rows[0].keys())
    write_tsv('tables/protein_kegg_association.tsv', rows, cols)

    def gsel(g):
        return [r for r in rows if r['grupo'] == g or (g == 'NBRC_total' and r['grupo'].startswith('NBRC'))]

    # resumen de estados
    est_order = ['ruta_metabolica', 'solo_ruta_no_metabolica', 'solo_mapa_global', 'KO_sin_ruta', 'sin_KO', 'hipotetica_no_asociada']
    st = []
    for e in est_order:
        r = {'estado_asociacion_KEGG': e}
        for g, _ in GROUPS:
            s = gsel(g); n = sum(1 for x in s if x['estado_asociacion_KEGG'] == e)
            r[f'{g}_n'] = n; r[f'{g}_pct'] = f'{100*n/len(s):.1f}'
        st.append(r)
    extra = [('hipoteticas_con_KO_eggNOG', 'Hipotéticas NCBI con KO de eggNOG (no asociadas; solo informativo)',
              lambda x: x['hipotetica_NCBI'] == 'sí' and x['n_KO'] > 0),
             ('con_KO_total', 'Con al menos un KO (incluye hipotéticas)', lambda x: x['n_KO'] > 0),
             ('ruta_metabolica_KO_ninguno_en_otra', 'Ruta metabólica y ningún KO en el proteoma de la otra cepa',
              lambda x: x['estado_asociacion_KEGG'] == 'ruta_metabolica' and x['KO_en_proteoma_otra_cepa'] == 'ninguno_en_otra_cepa'),
             ('ruta_metabolica_KO_en_otra', 'Ruta metabólica y algún o todos los KO en el proteoma de la otra cepa',
              lambda x: x['estado_asociacion_KEGG'] == 'ruta_metabolica' and x['KO_en_proteoma_otra_cepa'] in ('todos_en_otra_cepa', 'alguno_en_otra_cepa'))]
    for key, d, fn in extra:
        r = {'estado_asociacion_KEGG': key}
        for g, _ in GROUPS:
            s = gsel(g); n = sum(1 for x in s if fn(x))
            r[f'{g}_n'] = n; r[f'{g}_pct'] = f'{100*n/len(s):.1f}'
        st.append(r)
    tot = {'estado_asociacion_KEGG': 'TOTAL'}
    for g, _ in GROUPS:
        tot[f'{g}_n'] = len(gsel(g)); tot[f'{g}_pct'] = '100.0'
    st.append(tot)
    write_tsv('tables/association_status_summary.tsv', st, list(st[0].keys()))

    # resumen por ruta (solo proteínas no hipotéticas; una proteína cuenta en cada ruta en que aparece)
    def per_path(field, include_class=True):
        agg = collections.defaultdict(lambda: collections.defaultdict(list))
        for r in rows:
            if r['hipotetica_NCBI'] == 'sí' or r[field] == NA:
                continue
            for lab in r[field].split(SEP):
                agg[lab][r['grupo']].append(r)
        out = []
        for lab, d in agg.items():
            pid = lab.split(' ')[0]
            A, B, name = H.get(pid, ('?', '?', '?'))
            row = {'ruta': pid, 'nombre': name, 'nivel_A': A, 'nivel_B': B}
            tot = 0
            for g in ('NBRC_cromosoma', 'NBRC_plasmidos', 'DSM_cromosoma'):
                L = d.get(g, [])
                row[f'{g}_n_proteinas'] = len(L)
                row[f'{g}_n_bloques'] = len({x['bloque_candidatas_contiguas'] for x in L})
                row[f'{g}_n_KO_ausente_en_otra'] = sum(1 for x in L if x['KO_en_proteoma_otra_cepa'] == 'ninguno_en_otra_cepa')
                row[f'{g}_proteinas'] = SEP.join(f'{x["locus_tag"]} ({x["producto_NCBI"][:40]})' for x in L) or '—'
                tot += len(L)
            row['total_proteinas'] = tot
            out.append(row)
        out.sort(key=lambda r: (r['nivel_B'], -r['total_proteinas']))
        return out
    pm = per_path('KEGG_rutas_metabolicas')
    cols_p = ['ruta', 'nombre', 'nivel_A', 'nivel_B', 'total_proteinas'] + [f'{g}_{k}' for g in ('NBRC_cromosoma', 'NBRC_plasmidos', 'DSM_cromosoma') for k in ('n_proteinas', 'n_bloques', 'n_KO_ausente_en_otra', 'proteinas')]
    write_tsv('tables/metabolic_pathway_summary.tsv', pm, cols_p)
    pn = per_path('KEGG_rutas_no_metabolicas')
    for r in pn:
        pass
    write_tsv('tables/nonmetabolic_pathway_summary.tsv', pn, cols_p)
    # resumen por nivel B (subsistema metabólico), contando proteínas distintas
    bsum = []
    Bs = sorted({H[x.split(' ')[0]][1] for r in rows if r['estado_asociacion_KEGG'] == 'ruta_metabolica' for x in r['KEGG_rutas_metabolicas'].split(SEP)})
    for B in Bs:
        row = {'nivel_B_metabolismo': B}
        for g, _ in GROUPS:
            s = [r for r in gsel(g) if r['estado_asociacion_KEGG'] == 'ruta_metabolica' and any(H[x.split(' ')[0]][1] == B for x in r['KEGG_rutas_metabolicas'].split(SEP))]
            row[f'{g}_n_proteinas'] = len(s)
            row[f'{g}_n_bloques'] = len({x['bloque_candidatas_contiguas'] for x in s})
        bsum.append(row)
    write_tsv('tables/metabolism_levelB_summary.tsv', bsum, list(bsum[0].keys()))
    # módulos (solo IDs: los nombres no están disponibles localmente)
    msum = collections.defaultdict(lambda: collections.Counter())
    mprot = collections.defaultdict(list)
    for r in rows:
        if r['hipotetica_NCBI'] == 'sí' or r['KEGG_Module'] == NA:
            continue
        for mo in r['KEGG_Module'].split(SEP):
            msum[mo][r['grupo']] += 1
            mprot[mo].append(f'{r["locus_tag"]} ({r["producto_NCBI"][:35]})')
    write_tsv('tables/module_summary.tsv',
              [{'modulo': mo, 'nombre': 'No disponible localmente', 'NBRC_cromosoma': c['NBRC_cromosoma'], 'NBRC_plasmidos': c['NBRC_plasmidos'],
                'DSM_cromosoma': c['DSM_cromosoma'], 'proteinas': SEP.join(mprot[mo])} for mo, c in sorted(msum.items())],
              ['modulo', 'nombre', 'NBRC_cromosoma', 'NBRC_plasmidos', 'DSM_cromosoma', 'proteinas'])
    # bloques con asociación metabólica (información complementaria)
    bl = []
    for bid, mem in block_members.items():
        R_ = [r for r in rows if r['protein_id'] in set(mem)]
        metp = sorted({x for r in R_ if r['estado_asociacion_KEGG'] == 'ruta_metabolica' for x in r['KEGG_rutas_metabolicas'].split(SEP)})
        if not metp:
            continue
        bl.append({'bloque': bid, 'grupo': R_[0]['grupo'], 'n_proteinas': len(R_),
                   'locus_inicio': R_[0]['locus_tag'], 'locus_fin': R_[-1]['locus_tag'],
                   'n_con_ruta_metabolica': sum(r['estado_asociacion_KEGG'] == 'ruta_metabolica' for r in R_),
                   'n_hipoteticas': sum(r['hipotetica_NCBI'] == 'sí' for r in R_),
                   'clases_pa': ','.join(sorted({r['clase_pa'] + (r['subtipo_pa'][1:] if r['subtipo_pa'] != NA else '') for r in R_})),
                   'rutas_metabolicas': SEP.join(metp),
                   'productos': SEP.join(r['producto_NCBI'][:40] for r in R_)})
    bl.sort(key=lambda r: (r['grupo'], -r['n_con_ruta_metabolica']))
    write_tsv('tables/blocks_with_metabolic_pathways.tsv', bl, list(bl[0].keys()))

    md5_after = {k: md5(v) for k, v in INPUTS.items()}
    for k in INPUTS:
        C(f'md5 sin cambios: {INPUTS[k]}', md5_before[k] == md5_after[k], md5_after[k])
    write_tsv('tables/consistency_checks.tsv', checks, ['control', 'resultado', 'detalle'])
    write_tsv('reports/input_md5.tsv', [{'clave': k, 'ruta': INPUTS[k], 'md5_antes': md5_before[k], 'md5_despues': md5_after[k]} for k in INPUTS],
              ['clave', 'ruta', 'md5_antes', 'md5_despues'])
    log = [f'fecha_ejecucion\t{datetime.datetime.now().isoformat(timespec="seconds")}',
           f'python\t{sys.version.split()[0]} ({sys.executable})', f'plataforma\t{platform.platform()}',
           f'comando\t{sys.executable} -I {" ".join(sys.argv)}',
           f'controles\t{sum(c["resultado"]=="OK" for c in checks)} OK / {len(checks)}']
    with open(os.path.join(OUT, 'reports/commands_and_versions.log'), 'w') as fh:
        fh.write('\n'.join(log) + '\n')
    print('\n'.join(log))
    for c in checks:
        if c['resultado'] != 'OK':
            print('DISCREPANCIA', c)


if __name__ == '__main__':
    main()
