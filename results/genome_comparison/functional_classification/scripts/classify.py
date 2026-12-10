#!/usr/bin/env python
"""Fase 2 (2026-11-24): clasificación funcional descriptiva de las 1095 proteínas
`sin_correspondencia_detectable`, a partir de las anotaciones consolidadas en la fase 1.

Ejecución (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
        results/genome_comparison/functional_classification/scripts/classify.py

Dependencias: Python 3.11 (biblioteca estándar) y matplotlib 3.11 (solo figuras).
Entradas (solo lectura): ver INPUTS. Las reglas y categorías están en rules.py.
No modifica ningún archivo existente y se detiene si las carpetas de salida tienen contenido.
"""
import csv, os, re, sys, hashlib, datetime, platform, collections

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rules as R  # noqa: E402

GC = 'results/genome_comparison'
OUT = os.environ.get('FC_OUT', f'{GC}/functional_classification')  # FC_OUT solo para pruebas fuera del repositorio
INPUTS = {
    'master': f'{GC}/annotation_recovery/tables/master_annotation_table.tsv',
    'records': f'{GC}/annotation_recovery/tables/annotation_records.tsv',
    'inventory': f'{GC}/annotation_recovery/tables/product_inventory.tsv',
    'summary_f1': f'{GC}/annotation_recovery/tables/summary_by_strain.tsv',
    'pa_proteins': f'{GC}/presence_absence_full/tables/proteins.tsv',
    'prev_classification': f'{GC}/functional_differences/tables/functional_classification.tsv',
    'rules_py': os.path.relpath(os.path.join(HERE, 'rules.py')),
}
NOROW = 'No disponible: sin fila en el archivo eggNOG'
NA = 'No disponible'
LEVEL_RANK = {'directa': 2, 'general': 1}
GROUPS = [('NBRC_cromosoma', 'NBRC 15308 cromosoma'), ('NBRC_plasmidos', 'NBRC 15308 plásmidos'),
          ('NBRC_total', 'NBRC 15308 total'), ('DSM_cromosoma', 'DSM 319 (cromosoma)')]
CAT_NAME = {c[0]: c[1] for c in R.CATEGORIES}
CAT_ORDER = [c[0] for c in R.CATEGORIES]
COMPILED = [(r, re.compile(r[4], re.I), re.compile(r[5], re.I) if r[5] else None) for r in R.RULES]
UNC = re.compile(R.UNCERTAINTY, re.I)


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
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n', extrasaction='raise')
        w.writeheader()
        w.writerows(rows)


def informative(t):
    return bool(t) and t != '-' and not t.startswith('No disponible')


def evaluate(text, field):
    """Devuelve (categoria, nivel, subtipo, regla, todas_las_coincidencias) para un texto."""
    if not informative(text):
        return None
    hits = []
    for r, rx, req in COMPILED:
        if field not in r[6]:
            continue
        if rx.search(text) and (req is None or req.search(text)):
            hits.append(r)
    if not hits:
        return {'cat': None, 'nivel': 'sin_regla', 'subtipo': 'texto_sin_regla_aplicable', 'regla': '', 'hits': []}
    first = hits[0]
    return {'cat': first[1], 'nivel': first[2], 'subtipo': first[3], 'regla': first[0], 'hits': hits}


def spec_label(ev):
    if ev is None:
        return 'sin_texto'
    if ev['nivel'] == 'no_det':
        return ev['subtipo']
    if ev['nivel'] == 'sin_regla':
        return 'sin_regla_aplicable'
    return {'directa': 'especifica', 'general': 'general'}[ev['nivel']]


def has_cat(ev):
    return ev is not None and ev['nivel'] in LEVEL_RANK


def main():
    for d in ('tables', 'reports', 'figures'):
        p = os.path.join(OUT, d)
        if os.path.exists(p) and os.listdir(p):
            sys.exit(f'ERROR: {p} no está vacío')
        os.makedirs(p, exist_ok=True)
    md5_before = {k: md5(v) for k, v in INPUTS.items()}
    master = read_tsv(INPUTS['master'])
    pa = {r['protein_id']: r for r in read_tsv(INPUTS['pa_proteins'])}
    prev = {r['protein_id']: r for r in read_tsv(INPUTS['prev_classification'])}
    checks = []
    C = lambda n, ok, d: checks.append({'control': n, 'resultado': 'OK' if ok else 'DISCREPANCIA', 'detalle': d})
    C('1095 proteínas en la tabla maestra', len(master) == 1095 and len({m['protein_id'] for m in master}) == 1095, f'{len(master)}')
    cnt = collections.Counter(m['pa_cepa_origen'] for m in master)
    C('733 NBRC y 362 DSM', cnt['NBRC'] == 733 and cnt['DSM'] == 362, str(dict(cnt)))
    C('Mismos protein_id que presence_absence_full', {m['protein_id'] for m in master} == set(pa), '')
    C('Clase y subtipo idénticos a presence_absence_full', all(m['pa_clase'] == pa[m['protein_id']]['clase'] and m['pa_subtipo'] == pa[m['protein_id']]['subtipo'] for m in master), '')
    C('product NCBI idéntico a presence_absence_full', all(m['gbff_product'] == pa[m['protein_id']]['product'] for m in master), '')
    C('locus_tag idéntico a presence_absence_full', all(m['pa_locus_tag'] == pa[m['protein_id']]['locus_tag'] for m in master), '')
    C('Mismos protein_id que la clasificación del 2026-11-07', set(prev) == {m['protein_id'] for m in master}, '')

    out, rule_use = [], collections.Counter()
    for m in master:
        pid, s = m['protein_id'], m['pa_cepa_origen']
        txt_n = m['gbff_product']
        txt_d = m['eggnog_Description'] if m['eggnog_fila'] == 'sí' else NOROW
        txt_p = m['eggnog_Preferred_name'] if m['eggnog_fila'] == 'sí' else NOROW
        evN = evaluate(txt_n, 'N')
        evD = evaluate(txt_d, 'D')
        evE, src_e = evD, 'eggNOG_Description'
        if not has_cat(evD):
            evP = evaluate(txt_p, 'P')
            if has_cat(evP):
                evE, src_e = evP, 'eggNOG_Preferred_name'
        obs, flags = [], []
        prim = sec = None
        fuente = ''
        tipo = ''
        regla = ''
        nivel = ''
        cN = evN['cat'] if has_cat(evN) else None
        cE = evE['cat'] if has_cat(evE) else None
        if not cN and not cE:
            if (evN and evN['nivel'] == 'sin_regla') or (evE and evE['nivel'] == 'sin_regla'):
                prim, tipo = 'NO_CONCL', 'no_concluyente'
                flags.append('texto_informativo_sin_regla')
                fuente = ' + '.join(x for x, e in (('NCBI_product', evN), (src_e, evE)) if e and e['nivel'] == 'sin_regla')
            else:
                prim, tipo = 'NO_DET', 'no_determinada'
                fuente = ' + '.join(x for x, e in (('NCBI_product', evN), (src_e, evE)) if e) or 'ninguna (sin texto)'
            regla = ' + '.join(e['regla'] for e in (evN, evE) if e and e['regla'])
        elif cN and not cE:
            prim, fuente, regla, nivel = cN, 'NCBI_product', evN['regla'], evN['nivel']
        elif cE and not cN:
            prim, fuente, regla, nivel = cE, src_e, evE['regla'], evE['nivel']
            if evN and evN['nivel'] == 'no_det':
                obs.append(f'NCBI sin función ({evN["subtipo"]}); la asignación procede solo de eggNOG')
                flags.append('solo_eggNOG_aporta_funcion')
        else:
            lN, lE = LEVEL_RANK[evN['nivel']], LEVEL_RANK[evE['nivel']]
            if cN == cE:
                prim, fuente, nivel = cN, f'NCBI_product + {src_e} (concordantes)', max(evN['nivel'], evE['nivel'], key=LEVEL_RANK.get)
                regla = f'{evN["regla"]} + {evE["regla"]}'
            elif (cN in R.GENERIC) != (cE in R.GENERIC):
                spec_ev, spec_src = (evE, src_e) if cN in R.GENERIC else (evN, 'NCBI_product')
                gen_cat = cN if cN in R.GENERIC else cE
                prim, fuente, regla, nivel = spec_ev['cat'], spec_src, spec_ev['regla'], spec_ev['nivel']
                obs.append(f'La otra fuente da una categoría genérica ({gen_cat}); se toma la más precisa')
                flags.append('refinamiento_entre_fuentes')
            elif lN != lE:
                hi, hsrc, lo = (evN, 'NCBI_product', evE) if lN > lE else (evE, src_e, evN)
                prim, fuente, regla, nivel = hi['cat'], hsrc, hi['regla'], hi['nivel']
                sec = lo['cat']
                obs.append(f'Fuentes con categorías distintas ({cN} NCBI / {cE} eggNOG); principal = la de mayor nivel de evidencia ({hsrc})')
                flags.append('discrepancia_resuelta_por_nivel')
            elif frozenset((cN, cE)) in R.COMPAT:
                prim, sec, fuente = cN, cE, f'NCBI_product (principal) + {src_e} (secundaria)'
                regla, nivel = f'{evN["regla"]} + {evE["regla"]}', evN['nivel']
                obs.append(f'Categorías complementarias entre fuentes ({cN} NCBI / {cE} eggNOG); principal = NCBI por convención')
                flags.append('categorias_complementarias')
            else:
                prim, tipo = 'NO_CONCL', 'no_concluyente'
                fuente = f'NCBI_product ({cN}) vs {src_e} ({cE})'
                regla = f'{evN["regla"]} vs {evE["regla"]}'
                obs.append(f'Discrepancia no resuelta: NCBI sugiere {cN} y eggNOG sugiere {cE}, con el mismo nivel')
                flags.append('discrepancia_no_resuelta')
        if not tipo:
            tipo = {'directa': 'funcion_sugerida_directamente', 'general': 'asociacion_general'}[nivel]
        # secundaria a partir de otras reglas directas del texto principal
        if sec is None and prim not in ('NO_DET', 'NO_CONCL'):
            main_ev = evN if fuente.startswith('NCBI') else evE
            for h in main_ev['hits'][1:]:
                if h[1] != prim and h[2] == 'directa' and h[1] not in R.GENERIC and h[1] != 'NO_DET':
                    sec = h[1]
                    obs.append(f'Categoría secundaria por otra regla del mismo texto ({h[0]})')
                    break
        for e in (evN, evE):
            if e and e['regla']:
                rule_use[e['regla']] += 1
        # incertidumbre
        used = []
        if 'NCBI' in fuente:
            used.append(txt_n)
        if 'eggNOG_Description' in fuente:
            used.append(txt_d)
        if 'Preferred_name' in fuente:
            used.append(txt_p)
        terms = sorted({t.group(0).strip().lower() for u in used for t in UNC.finditer(u)})
        inc = ('sí: ' + ', '.join(terms)) if terms else 'no'
        # discrepancias heredadas de la fase 1
        if m['dif_gene_NCBI_vs_eggNOG_Preferred_name'] == 'diferente':
            obs.append(f'gene NCBI «{m["gbff_gene"]}» ≠ Preferred_name eggNOG «{m["eggnog_Preferred_name"]}» (fase 1)')
            flags.append('dif_nombre_gen')
        if m['dif_EC_NCBI_vs_eggNOG'] in ('diferente', 'solapan'):
            obs.append(f'EC NCBI «{m["gbff_EC_number"]}» ≠ EC eggNOG «{m["eggnog_EC"]}» (fase 1)')
            flags.append('dif_EC')
        if m['eggnog_fila'] == 'no':
            obs.append('Sin fila eggNOG (causa no verificada)')
        if evN and evN['nivel'] == 'no_det' and has_cat(evE):
            pass
        spN, spE = spec_label(evN), spec_label(evE)
        order = ['especifica', 'general']
        if spN in order or spE in order:
            sp_glob = 'especifica' if 'especifica' in (spN, spE) else 'general'
        elif 'sin_regla_aplicable' in (spN, spE):
            sp_glob = 'sin_regla_aplicable'
        elif spN == 'sin_texto' and spE == 'sin_texto':
            sp_glob = 'sin_texto'
        else:
            sp_glob = 'sin_funcion_' + (spN if spN not in ('sin_texto',) else spE)
        grupo = ('NBRC_cromosoma' if m['pa_tipo_replicon'] == 'cromosoma' else 'NBRC_plasmidos') if s == 'NBRC' else 'DSM_cromosoma'
        disc = 'sí' if any(f in flags for f in ('discrepancia_resuelta_por_nivel', 'discrepancia_no_resuelta', 'dif_nombre_gen', 'dif_EC')) else 'no'
        just = {
            'NO_DET': 'Ninguna fuente aporta una función: ' + '; '.join(f'{n}: {spec_label(e)}' for n, e in (('NCBI', evN), ('eggNOG', evE))),
            'NO_CONCL': 'No concluyente: ' + ('; '.join(obs[:1]) if 'discrepancia_no_resuelta' in flags else 'el texto informativo no cumple ninguna regla'),
        }.get(prim, f'Regla {regla} sobre {fuente}: «' + (txt_n if fuente.startswith('NCBI') else (txt_d if 'Description' in fuente else txt_p)) + '»')
        out.append({
            'protein_id': pid, 'locus_tag': m['pa_locus_tag'], 'cepa': m['cepa'], 'grupo': grupo,
            'replicon': m['pa_replicon'], 'clase_pa': m['pa_clase'], 'subtipo_pa': m['pa_subtipo'] or NA,
            'marcas_pa': m['pa_marcas'] or NA,
            'producto_NCBI': txt_n,
            'descripcion_eggNOG': txt_d, 'preferred_name_eggNOG': txt_p, 'COG_category_eggNOG': m['eggnog_COG_category'],
            'categoria_principal': prim, 'categoria_principal_nombre': CAT_NAME[prim],
            'categoria_secundaria': sec or NA, 'categoria_secundaria_nombre': CAT_NAME[sec] if sec else NA,
            'tipo_asignacion': tipo,
            'justificacion': just, 'fuente_asignacion': fuente, 'reglas_aplicadas': regla or NA,
            'categoria_por_NCBI': (evN['cat'] or 'sin_regla') if evN else 'sin_texto',
            'regla_NCBI': (evN['regla'] or NA) if evN else NA,
            'categoria_por_eggNOG': (evE['cat'] or 'sin_regla') if evE else 'sin_texto',
            'regla_eggNOG': (evE['regla'] or NA) if evE else NA, 'campo_eggNOG_evaluado': src_e if evE else NA,
            'todas_las_reglas_coincidentes': ' | '.join(f'{x}:{h[0]}' for x, e in (('N', evN), ('E', evE)) if e for h in e['hits']) or NA,
            'especificidad_NCBI': spN, 'especificidad_eggNOG': spE, 'especificidad_global': sp_glob,
            'indicador_incertidumbre': inc,
            'discrepancia_entre_fuentes': disc, 'marcas_clasificacion': ';'.join(flags) or NA,
            'observaciones': '; '.join(obs) or 'Ninguna',
            'categoria_2026-11-07': prev[pid]['categoria_principal'], 'confianza_2026-11-07': prev[pid]['confianza'],
            'tiene_KO_eggNOG': 'sí' if informative(m['eggnog_KEGG_ko']) else 'no',
            'tiene_PFAM_eggNOG': 'sí' if informative(m['eggnog_PFAMs']) else 'no',
        })

    C('Cada proteína tiene exactamente una categoría principal', len(out) == 1095 and all(o['categoria_principal'] in CAT_NAME for o in out), '')
    C('La secundaria nunca coincide con la principal', all(o['categoria_secundaria'] != o['categoria_principal'] for o in out), '')
    C('Producto NCBI y descripción eggNOG copiados sin cambios', all(o['producto_NCBI'] == m['gbff_product'] for o, m in zip(out, master)), '')

    # ---------------- tablas
    cols = list(out[0].keys())
    write_tsv('tables/protein_functional_categories.tsv', out, cols)
    write_tsv('tables/unclassified_proteins.tsv',
              [o for o in out if o['categoria_principal'] in ('NO_DET', 'NO_CONCL')], cols)
    defs = []
    for code, name, d, crit, cambio, eq in R.CATEGORIES:
        rl = [r[0] for r in R.RULES if r[1] == code]
        defs.append({'codigo': code, 'categoria': name, 'definicion': d, 'criterio_de_asignacion': crit,
                     'reglas': ', '.join(rl) or '—', 'cambio_respecto_a_la_propuesta': cambio,
                     'equivalente_clasificacion_2026-11-07': eq})
    write_tsv('tables/category_definitions.tsv', defs, list(defs[0].keys()))
    write_tsv('tables/classification_rules.tsv',
              [{'regla': r[0], 'categoria': r[1], 'nivel': r[2], 'subtipo': r[3] or NA, 'patron': r[4], 'requiere_ademas': r[5] or NA,
                'campos': r[6], 'nota': r[7] or NA, 'n_textos_con_esta_regla_como_primera': rule_use[r[0]]} for r in R.RULES],
              ['regla', 'categoria', 'nivel', 'subtipo', 'patron', 'requiere_ademas', 'campos', 'nota', 'n_textos_con_esta_regla_como_primera'])

    def gsel(g):
        return [o for o in out if (o['grupo'] == g) or (g == 'NBRC_total' and o['grupo'].startswith('NBRC'))]

    summ = []
    for code in CAT_ORDER:
        row = {'codigo': code, 'categoria': CAT_NAME[code]}
        for g, _ in GROUPS:
            sub = gsel(g)
            n = sum(1 for o in sub if o['categoria_principal'] == code)
            na = sum(1 for o in sub if code in (o['categoria_principal'], o['categoria_secundaria']))
            nd = sum(1 for o in sub if o['categoria_principal'] == code and o['tipo_asignacion'] == 'funcion_sugerida_directamente')
            row[f'{g}_n_principal'] = n
            row[f'{g}_pct_principal'] = f'{100*n/len(sub):.1f}'
            row[f'{g}_n_directa'] = nd
            row[f'{g}_n_principal_o_secundaria'] = na
        summ.append(row)
        if code == 'NO_CONCL':
            pass
    tot = {'codigo': 'TOTAL', 'categoria': 'Total de proteínas evaluadas'}
    for g, _ in GROUPS:
        sub = gsel(g)
        tot[f'{g}_n_principal'] = len(sub); tot[f'{g}_pct_principal'] = '100.0'
        tot[f'{g}_n_directa'] = sum(1 for o in sub if o['tipo_asignacion'] == 'funcion_sugerida_directamente')
        tot[f'{g}_n_principal_o_secundaria'] = NA
    summ.append(tot)
    write_tsv('tables/category_summary.tsv', summ, list(summ[0].keys()))

    # resumen de tipo de asignación, especificidad, discrepancias y disponibilidad
    asum = []
    def add(metric, defi, fn):
        r = {'metrica': metric, 'definicion': defi}
        for g, _ in GROUPS:
            sub = gsel(g)
            n = sum(1 for o in sub if fn(o))
            r[f'{g}_n'] = n; r[f'{g}_pct'] = f'{100*n/len(sub):.1f}'
        asum.append(r)
    add('proteinas_evaluadas', 'Total del grupo', lambda o: True)
    for t in ('funcion_sugerida_directamente', 'asociacion_general', 'no_concluyente', 'no_determinada'):
        add(f'tipo_{t}', f'tipo_asignacion = {t}', lambda o, t=t: o['tipo_asignacion'] == t)
    add('sin_funcion_asignable', 'Categoría principal NO_DET o NO_CONCL', lambda o: o['categoria_principal'] in ('NO_DET', 'NO_CONCL'))
    add('anotacion_general', 'Asignación por asociación general (incluye FUNC_GEN)', lambda o: o['tipo_asignacion'] == 'asociacion_general')
    add('en_FUNC_GEN', 'Categoría principal FUNC_GEN', lambda o: o['categoria_principal'] == 'FUNC_GEN')
    for sp in sorted({o['especificidad_NCBI'] for o in out}):
        add(f'especificidad_NCBI_{sp}', 'Etiqueta de especificidad del /product de NCBI', lambda o, sp=sp: o['especificidad_NCBI'] == sp)
    for sp in sorted({o['especificidad_eggNOG'] for o in out}):
        add(f'especificidad_eggNOG_{sp}', 'Etiqueta de especificidad de la descripción eggNOG evaluada', lambda o, sp=sp: o['especificidad_eggNOG'] == sp)
    add('con_indicador_incertidumbre', 'putative/probable/possible/predicted/-like/homolog en el texto usado', lambda o: o['indicador_incertidumbre'] != 'no')
    add('con_discrepancia_entre_fuentes', 'Categorías distintas entre fuentes o diferencias de gen/EC de la fase 1', lambda o: o['discrepancia_entre_fuentes'] == 'sí')
    for f in ('discrepancia_resuelta_por_nivel', 'discrepancia_no_resuelta', 'categorias_complementarias', 'refinamiento_entre_fuentes', 'solo_eggNOG_aporta_funcion', 'dif_nombre_gen', 'dif_EC', 'texto_informativo_sin_regla'):
        add(f'marca_{f}', f'marcas_clasificacion contiene {f}', lambda o, f=f: f in o['marcas_clasificacion'].split(';'))
    add('con_secundaria', 'Tiene categoría secundaria', lambda o: o['categoria_secundaria'] != NA)
    add('disp_fila_eggNOG', 'Disponibilidad: fila en eggNOG', lambda o: not o['descripcion_eggNOG'].startswith('No disponible'))
    add('disp_KO_eggNOG', 'Disponibilidad: KO en eggNOG', lambda o: o['tiene_KO_eggNOG'] == 'sí')
    add('NO_DET_con_KO_o_PFAM', 'NO_DET o NO_CONCL con KO o PFAM en eggNOG (información no usada para asignar)', lambda o: o['categoria_principal'] in ('NO_DET', 'NO_CONCL') and (o['tiene_KO_eggNOG'] == 'sí' or o['tiene_PFAM_eggNOG'] == 'sí'))
    write_tsv('tables/assignment_summary.tsv', asum, list(asum[0].keys()))

    # categoría × clase de presencia-ausencia (recuentos)
    cls = sorted({(o['clase_pa'] if o['clase_pa'] != '1' else '1' + o['subtipo_pa'][1:]) for o in out})
    cx = []
    for code in CAT_ORDER:
        for g in ('NBRC_cromosoma', 'NBRC_plasmidos', 'DSM_cromosoma'):
            r = {'codigo': code, 'grupo': g}
            for c in cls:
                r[f'clase_{c}'] = sum(1 for o in out if o['grupo'] == g and o['categoria_principal'] == code and (o['clase_pa'] if o['clase_pa'] != '1' else '1' + o['subtipo_pa'][1:]) == c)
            r['total'] = sum(v for k, v in r.items() if k.startswith('clase_'))
            cx.append(r)
    write_tsv('tables/category_by_pa_class.tsv', cx, list(cx[0].keys()))
    # correspondencia con la clasificación anterior
    cw = collections.Counter((o['categoria_2026-11-07'], o['categoria_principal']) for o in out)
    write_tsv('tables/crosswalk_2026-11-07.tsv',
              [{'categoria_2026-11-07': a, 'categoria_fase2': b, 'n_proteinas': n} for (a, b), n in sorted(cw.items(), key=lambda x: (x[0][0], -x[1]))],
              ['categoria_2026-11-07', 'categoria_fase2', 'n_proteinas'])

    md5_after = {k: md5(v) for k, v in INPUTS.items()}
    for k in INPUTS:
        C(f'md5 sin cambios: {INPUTS[k]}', md5_before[k] == md5_after[k], md5_after[k])
    write_tsv('tables/consistency_checks.tsv', checks, ['control', 'resultado', 'detalle'])
    write_tsv('reports/input_md5.tsv', [{'clave': k, 'ruta': INPUTS[k], 'md5_antes': md5_before[k], 'md5_despues': md5_after[k]} for k in INPUTS],
              ['clave', 'ruta', 'md5_antes', 'md5_despues'])

    figs = make_figures(out, gsel)
    import matplotlib
    log = [f'fecha_ejecucion\t{datetime.datetime.now().isoformat(timespec="seconds")}',
           f'python\t{sys.version.split()[0]} ({sys.executable})', f'matplotlib\t{matplotlib.__version__}',
           f'plataforma\t{platform.platform()}', f'comando\t{sys.executable} -I {" ".join(sys.argv)}',
           f'reglas\t{len(R.RULES)}; categorias\t{len(R.CATEGORIES)}', f'figuras\t{", ".join(figs)}',
           f'controles\t{sum(c["resultado"]=="OK" for c in checks)} OK / {len(checks)}']
    with open(os.path.join(OUT, 'reports/commands_and_versions.log'), 'w') as f:
        f.write('\n'.join(log) + '\n')
    print('\n'.join(log))
    for c in checks:
        if c['resultado'] != 'OK':
            print('DISCREPANCIA', c)


def make_figures(out, gsel):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    INK, INK2, MUTED, GRID, BASE, SURF = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#fcfcfb'
    SERIES = [('NBRC_cromosoma', 'NBRC 15308 – cromosoma', '#2a78d6'),
              ('NBRC_plasmidos', 'NBRC 15308 – plásmidos', '#eb6834'),
              ('DSM_cromosoma', 'DSM 319 – cromosoma', '#1baf7a')]
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': BASE, 'axes.labelcolor': INK2,
                         'xtick.color': INK2, 'ytick.color': INK, 'figure.facecolor': SURF, 'axes.facecolor': SURF})
    files = []
    # Figura 1: porcentaje por categoría (principal), excluidas NO_DET/NO_CONCL (mostradas en la figura 2)
    cats = [c for c in CAT_ORDER if c not in ('NO_DET', 'NO_CONCL')]
    fig, ax = plt.subplots(figsize=(8.2, 9.2))
    h = 0.26
    for i, (g, lab, col) in enumerate(SERIES):
        sub = gsel(g); N = len(sub)
        vals = [100 * sum(1 for o in sub if o['categoria_principal'] == c) / N for c in cats]
        ns = [sum(1 for o in sub if o['categoria_principal'] == c) for c in cats]
        ys = [k + (i - 1) * h for k in range(len(cats))]
        ax.barh(ys, vals, height=h * 0.86, color=col, label=f'{lab} (n = {N})', edgecolor=SURF, linewidth=1)
        for y, v, n in zip(ys, vals, ns):
            if n:
                ax.text(v + 0.15, y, str(n), va='center', fontsize=6.5, color=INK2)
    ax.set_yticks(range(len(cats)))
    ax.set_yticklabels([CAT_NAME[c] for c in cats], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel('% del total de proteínas del grupo (categoría principal)')
    ax.xaxis.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    fig.suptitle('Categoría funcional principal por grupo', x=0.01, ha='left', fontsize=10, color=INK)
    fig.text(0.01, 0.955, 'El número junto a cada barra es el recuento de proteínas.', fontsize=7.5, color=INK2)
    fig.legend(*ax.get_legend_handles_labels(), frameon=False, loc='upper left', bbox_to_anchor=(0.01, 0.945), ncol=3, fontsize=7.5)
    fig.text(0.01, 0.005, 'No incluye «Función no determinada» ni «No concluyente» (figura 2). Descriptivo: sin prueba estadística.',
             fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 0.92))
    for ext in ('png', 'svg'):
        p = f'figures/fig1_categorias_por_grupo_pct.{ext}'
        fig.savefig(os.path.join(OUT, p), dpi=200); files.append(p)
    plt.close(fig)
    # Figura 2: tipo de asignación, 100 % apilado (rampa secuencial de un tono)
    tipos = [('funcion_sugerida_directamente', 'Función sugerida directamente', '#184f95'),
             ('asociacion_general', 'Asociación general', '#3987e5'),
             ('no_concluyente', 'No concluyente', '#86b6ef'),
             ('no_determinada', 'Función no determinada', '#cde2fb')]
    fig, ax = plt.subplots(figsize=(8.2, 2.9))
    for k, (g, lab, _) in enumerate(SERIES):
        sub = gsel(g); N = len(sub); left = 0
        for t, tl, col in tipos:
            n = sum(1 for o in sub if o['tipo_asignacion'] == t); v = 100 * n / N
            ax.barh(k, v, left=left, color=col, edgecolor=SURF, linewidth=2, height=0.62, label=tl if k == 0 else None)
            if v >= 6:
                ax.text(left + v / 2, k, f'{v:.0f} %\n({n})', ha='center', va='center', fontsize=7,
                        color='#ffffff' if col in ('#184f95', '#3987e5') else INK)
            left += v
    ax.set_yticks(range(3)); ax.set_yticklabels([f'{l}\n(n = {len(gsel(g))})' for g, l, _ in SERIES], fontsize=8)
    ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel('% de las proteínas del grupo')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, ncol=4, fontsize=7.5, loc='upper center', bbox_to_anchor=(0.5, -0.32))
    ax.set_title('Tipo de asignación funcional por grupo', fontsize=9.5, color=INK, loc='left')
    fig.tight_layout()
    for ext in ('png', 'svg'):
        p = f'figures/fig2_tipo_asignacion_por_grupo.{ext}'
        fig.savefig(os.path.join(OUT, p), dpi=200); files.append(p)
    plt.close(fig)
    return files


if __name__ == '__main__':
    main()
