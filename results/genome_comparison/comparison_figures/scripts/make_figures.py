#!/usr/bin/env python
"""Figuras descriptivas (2026-11-25) de:
  A) la asociación con rutas KEGG (kegg_association/), y
  B) las categorías funcionales de la Parte 2 (functional_classification/),
para NBRC 15308 (cromosoma y plásmidos) y DSM 319.

Solo lee resultados existentes; no reclasifica ni modifica nada.
Criterios de presentación (auditoría de la Parte 3):
  - recuentos absolutos con número de loci (bloques de candidatas contiguas);
  - categorías funcionales separadas por clase de presencia-ausencia;
  - «nivel de información» (NO_DET, FUNC_GEN, NO_CONCL) separado de las funciones;
  - no se usa la distinción directa/general.

Ejecución (desde la raíz del repositorio):
    /Volumes/TDG_SSD/conda_envs/sintenia/bin/python -I \
        results/genome_comparison/comparison_figures/scripts/make_figures.py
Dependencias: Python 3.11 y matplotlib 3.11 (entorno `sintenia`).
"""
import csv, os, sys, hashlib, datetime, collections

GC = 'results/genome_comparison'
OUT = os.environ.get('CF_OUT', f'{GC}/comparison_figures')
INPUTS = {
    'kegg_protein': f'{GC}/kegg_association/tables/protein_kegg_association.tsv',
    'kegg_pathways': f'{GC}/kegg_association/tables/metabolic_pathway_summary.tsv',
    'functional': f'{GC}/functional_classification/tables/protein_functional_categories.tsv',
}
GROUPS = [('NBRC_cromosoma', 'NBRC 15308 – cromosoma'), ('NBRC_plasmidos', 'NBRC 15308 – plásmidos'),
          ('DSM_cromosoma', 'DSM 319 – cromosoma')]
GCOL = {'NBRC_cromosoma': '#2a78d6', 'NBRC_plasmidos': '#eb6834', 'DSM_cromosoma': '#1baf7a'}
INK, INK2, MUTED, GRID, BASE, SURF = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#fcfcfb'
NOTE = ('Recuentos descriptivos, sin prueba estadística. DSM 319 sin plásmidos ensamblados; '
        'anotación asimétrica (69 % de hipotéticas en DSM frente a 44 % en NBRC).')


def md5(p):
    return hashlib.md5(open(p, 'rb').read()).hexdigest()


def read_tsv(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(name, rows, cols):
    p = os.path.join(OUT, name)
    if os.path.exists(p):
        sys.exit(f'ERROR: {p} ya existe')
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def setup():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 8.5, 'axes.edgecolor': BASE, 'axes.labelcolor': INK2,
                         'xtick.color': INK2, 'ytick.color': INK, 'figure.facecolor': SURF, 'axes.facecolor': SURF,
                         'svg.fonttype': 'none'})
    return plt


def finish(fig, ax_list, name, files, note=NOTE):
    for ax in ax_list:
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
    import textwrap
    fig.text(0.01, 0.006, '\n'.join(textwrap.wrap(note, int(fig.get_figwidth() * 19))), fontsize=6.8, color=MUTED, va='bottom')
    for ext in ('png', 'svg'):
        p = os.path.join(OUT, f'figures/{name}.{ext}')
        if os.path.exists(p):
            sys.exit(f'ERROR: {p} ya existe')
        fig.savefig(p, dpi=200)
        files.append(f'figures/{name}.{ext}')


def main():
    for d in ('figures', 'tables', 'reports'):
        p = os.path.join(OUT, d)
        if os.path.exists(p) and os.listdir(p):
            sys.exit(f'ERROR: {p} no está vacío')
        os.makedirs(p, exist_ok=True)
    md5_before = {k: md5(v) for k, v in INPUTS.items()}
    kp = read_tsv(INPUTS['kegg_protein'])
    paths = read_tsv(INPUTS['kegg_pathways'])
    fc = read_tsv(INPUTS['functional'])
    block = {r['protein_id']: r['bloque_candidatas_contiguas'] for r in kp}
    assert {r['protein_id'] for r in kp} == {r['protein_id'] for r in fc} and len(fc) == 1095
    plt = setup()
    files = []
    N = {g: sum(1 for r in kp if r['grupo'] == g) for g, _ in GROUPS}

    # ---------------- A1: estado de asociación KEGG (100 %)
    states = [('ruta_metabolica', 'Ruta metabólica', '#104281'),
              ('solo_ruta_no_metabolica', 'Solo ruta no metabólica', '#256abf'),
              ('KO_sin_ruta', 'KO sin ruta', '#5598e7'),
              ('sin_KO', 'Sin KO', '#9ec5f4'),
              ('hipotetica_no_asociada', 'Hipotética (no asociada)', '#cde2fb')]
    dA1 = []
    fig, ax = plt.subplots(figsize=(8.4, 3.1))
    for k, (g, lab) in enumerate(GROUPS):
        left = 0
        for s, sl, col in states:
            n = sum(1 for r in kp if r['grupo'] == g and r['estado_asociacion_KEGG'] == s)
            v = 100 * n / N[g]
            dA1.append({'grupo': g, 'estado': s, 'n': n, 'pct': f'{v:.1f}', 'total_grupo': N[g]})
            ax.barh(k, v, left=left, color=col, edgecolor=SURF, linewidth=2, height=0.62, label=sl if k == 0 else None)
            if v >= 7:
                ax.text(left + v / 2, k, f'{v:.0f} %\n({n})', ha='center', va='center', fontsize=7,
                        color='#ffffff' if col in ('#104281', '#256abf', '#5598e7') else INK)
            elif n:
                ax.text(left + v / 2, k + 0.34, f'{n}', ha='center', va='top', fontsize=6.5, color=INK2)
            left += v
    ax.set_yticks(range(3)); ax.set_yticklabels([f'{l}\n(n = {N[g]})' for g, l in GROUPS])
    ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel('% de las proteínas sin correspondencia detectable del grupo')
    ax.legend(frameon=False, ncol=5, fontsize=7.2, loc='upper center', bbox_to_anchor=(0.45, -0.36))
    ax.set_title('Asociación con rutas KEGG (KO asignados por eggNOG)', fontsize=9.5, color=INK, loc='left')
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    finish(fig, [ax], 'A1_estado_asociacion_KEGG', files)
    plt.close(fig)
    write_tsv('tables/data_A1_estado_asociacion_KEGG.tsv', dA1, ['grupo', 'estado', 'n', 'pct', 'total_grupo'])

    # ---------------- A2: subsistemas metabólicos (nivel B), recuentos y loci
    met = [r for r in kp if r['estado_asociacion_KEGG'] == 'ruta_metabolica']
    pathB = {r['ruta']: r['nivel_B'] for r in paths}
    Bs = collections.Counter()
    cnt = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in met:
        for lab in r['KEGG_rutas_metabolicas'].split(' | '):
            B = pathB[lab.split(' ')[0]]
            cnt[B][r['grupo']].add(r['protein_id'])
    Blist = sorted(cnt, key=lambda B: -sum(len(v) for v in cnt[B].values()))
    dA2 = []
    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    h = 0.26
    for i, (g, lab) in enumerate(GROUPS):
        ys = [k + (i - 1) * h for k in range(len(Blist))]
        vals = [len(cnt[B][g]) for B in Blist]
        loci = [len({block[p] for p in cnt[B][g]}) for B in Blist]
        ax.barh(ys, vals, height=h * 0.86, color=GCOL[g], label=lab, edgecolor=SURF, linewidth=1)
        for y, v, l in zip(ys, vals, loci):
            if v:
                ax.text(v + 0.15, y, f'{v} ({l} loci)' if l != v else f'{v}', va='center', fontsize=6.5, color=INK2)
        for B, v, l in zip(Blist, vals, loci):
            dA2.append({'nivel_B': B, 'grupo': g, 'n_proteinas': v, 'n_loci': l})
    ax.set_yticks(range(len(Blist))); ax.set_yticklabels(Blist); ax.invert_yaxis()
    ax.set_xlabel('Número de proteínas (una proteína puede estar en varios subsistemas)')
    ax.xaxis.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    fig.suptitle('Subsistemas metabólicos KEGG (nivel B) de las proteínas asociadas a rutas', x=0.01, ha='left', fontsize=9.5, color=INK)
    fig.text(0.01, 0.945, 'Entre paréntesis, número de loci (bloques de candidatas contiguas) cuando difiere del de proteínas. Hipotéticas excluidas.', fontsize=7, color=INK2)
    fig.legend(*ax.get_legend_handles_labels(), frameon=False, loc='upper left', bbox_to_anchor=(0.01, 0.93), ncol=3, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.02, 1, 0.89))
    finish(fig, [ax], 'A2_subsistemas_metabolicos_KEGG', files)
    plt.close(fig)
    write_tsv('tables/data_A2_subsistemas_metabolicos_KEGG.tsv', dA2, ['nivel_B', 'grupo', 'n_proteinas', 'n_loci'])

    # ---------------- A3: mapa de calor ruta × grupo
    rows = [r for r in paths]
    rows.sort(key=lambda r: (r['nivel_B'], -int(r['total_proteinas'])))
    import matplotlib.colors as mcolors
    cmap = mcolors.LinearSegmentedColormap.from_list('seq', ['#f3f7fd', '#9ec5f4', '#3987e5', '#184f95'])
    vmax = max(int(r[f'{g}_n_proteinas']) for r in rows for g, _ in GROUPS)
    fig, ax = plt.subplots(figsize=(8.4, 0.22 * len(rows) + 1.6))
    dA3 = []
    for i, r in enumerate(rows):
        for j, (g, _) in enumerate(GROUPS):
            n = int(r[f'{g}_n_proteinas']); nb = int(r[f'{g}_n_bloques']); na = int(r[f'{g}_n_KO_ausente_en_otra'])
            ax.add_patch(plt.Rectangle((j, i), 0.96, 0.92, color=cmap(n / vmax) if n else '#f6f5f2'))
            if n:
                txt = f'{n}' + (f' ({nb})' if nb != n else '') + ('' if na == n else ' *')
                ax.text(j + 0.48, i + 0.46, txt, ha='center', va='center', fontsize=6.3,
                        color='#ffffff' if n / vmax > 0.55 else INK)
            dA3.append({'ruta': r['ruta'], 'nombre': r['nombre'], 'nivel_B': r['nivel_B'], 'grupo': g,
                        'n_proteinas': n, 'n_loci': nb, 'n_KO_ausente_en_otra_cepa': na})
    ax.set_xlim(0, 3); ax.set_ylim(len(rows), 0)
    ax.set_xticks([0.48, 1.48, 2.48]); ax.set_xticklabels([l.replace(' – ', '\n') for _, l in GROUPS], fontsize=7.5)
    ax.xaxis.tick_top()
    ax.set_yticks([i + 0.46 for i in range(len(rows))])
    ax.set_yticklabels([f'{r["nombre"]}  ·  {r["nivel_B"]}' for r in rows], fontsize=6.3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    fig.suptitle('Rutas metabólicas KEGG por grupo (número de proteínas)', x=0.01, ha='left', fontsize=9.5, color=INK)
    fig.text(0.01, 1 - 0.55 / (0.22 * len(rows) + 1.6), 'Entre paréntesis: loci, si difieren. * = al menos una proteína tiene su KO también en el proteoma de la otra cepa.',
             fontsize=6.8, color=INK2)
    fig.tight_layout(rect=(0, 0.015, 1, 1 - 0.75 / (0.22 * len(rows) + 1.6)))
    finish(fig, [], 'A3_rutas_metabolicas_KEGG_mapa_calor', files)
    plt.close(fig)
    write_tsv('tables/data_A3_rutas_metabolicas_KEGG.tsv', dA3, ['ruta', 'nombre', 'nivel_B', 'grupo', 'n_proteinas', 'n_loci', 'n_KO_ausente_en_otra_cepa'])

    # ---------------- B1: categorías funcionales por clase de presencia-ausencia
    INFO = {'NO_DET', 'NO_CONCL', 'FUNC_GEN'}
    names = {}
    order = []
    for r in fc:
        names[r['categoria_principal']] = r['categoria_principal_nombre']
        if r['categoria_principal'] not in order:
            order.append(r['categoria_principal'])
    CAT_ORDER = ['TR_CARB', 'TR_SOLUT', 'TR_GEN', 'MET_CARB', 'MET_LIP', 'MET_AA', 'MET_NUC', 'MET_ENER', 'MET_COF', 'MET_INORG',
                 'ENVOLT', 'REG_TRANS', 'SENAL', 'ADN', 'TRANSC_TRAD', 'PROT', 'ESTRES', 'MOTIL', 'ESPOR', 'MOVIL', 'DIVERSAS']
    def clsgrp(r):
        c = r['clase_pa']
        return {'2': 'Clase 2', '1': 'Clases 1 y 3', '3': 'Clases 1 y 3', '4': 'Clase 4', '0': 'Clase 0 (plásmido)'}[c]
    CLS = [('Clase 2', '#2a78d6'), ('Clases 1 y 3', '#1baf7a'), ('Clase 4', '#eda100'), ('Clase 0 (plásmido)', '#eb6834')]
    dB1 = []
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 7.2), sharey=True)
    xmax = max(sum(1 for r in fc if r['grupo'] == g and r['categoria_principal'] == c) for g, _ in GROUPS for c in CAT_ORDER)
    small = [c for c in CAT_ORDER if max(sum(1 for r in fc if r['grupo'] == g and r['categoria_principal'] == c) for g, _ in GROUPS) < 5]
    for ax, (g, lab) in zip(axes, GROUPS):
        for k, c in enumerate(CAT_ORDER):
            S = [r for r in fc if r['grupo'] == g and r['categoria_principal'] == c]
            left = 0
            for cl, col in CLS:
                n = sum(1 for r in S if clsgrp(r) == cl)
                if n:
                    ax.barh(k, n, left=left, color=col, edgecolor=SURF, linewidth=1.5, height=0.7)
                left += n
                dB1.append({'grupo': g, 'categoria': c, 'clase': cl, 'n_proteinas': n})
            if S:
                nl = len({block[r['protein_id']] for r in S})
                ax.text(left + 0.4, k, f'{len(S)}' + (f' ({nl})' if nl != len(S) else ''), va='center', fontsize=6.5, color=INK2)
        ax.set_title(f'{lab}\n(n = {N[g]})', fontsize=8.5, color=INK, loc='left')
        ax.set_xlim(0, xmax * 1.25)
        ax.xaxis.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
        ax.set_xlabel('Número de proteínas')
    axes[0].set_yticks(range(len(CAT_ORDER)))
    axes[0].set_yticklabels([names[c] + (' †' if c in small else '') for c in CAT_ORDER], fontsize=7.3)
    axes[0].invert_yaxis()
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for _, col in CLS]
    fig.legend(handles, [cl for cl, _ in CLS], frameon=False, ncol=4, loc='upper left', bbox_to_anchor=(0.01, 0.935), fontsize=7.5)
    fig.suptitle('Categorías funcionales (categoría principal) por clase de presencia-ausencia', x=0.01, ha='left', fontsize=9.5, color=INK)
    fig.text(0.01, 0.948, 'Junto a cada barra: proteínas (loci). † = menos de 5 proteínas en todos los grupos: no admite comparación. '
             'Clases 1 y 3: hay señal genómica en la otra cepa.', fontsize=6.8, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.9))
    finish(fig, axes, 'B1_categorias_por_clase_presencia_ausencia', files,
           note=NOTE + ' Clasificación de la Parte 2 sin los ajustes de la auditoría (p. ej., 2 de las 7 de transporte de carbohidratos son dudosas).')
    plt.close(fig)
    write_tsv('tables/data_B1_categorias_por_clase.tsv', dB1, ['grupo', 'categoria', 'clase', 'n_proteinas'])

    # ---------------- B2: nivel de información (100 %)
    lev = [('Función asignada (categoría funcional)', lambda r: r['categoria_principal'] not in INFO, '#104281'),
           ('Actividad molecular general sin proceso', lambda r: r['categoria_principal'] == 'FUNC_GEN', '#5598e7'),
           ('No concluyente', lambda r: r['categoria_principal'] == 'NO_CONCL', '#9ec5f4'),
           ('Función no determinada', lambda r: r['categoria_principal'] == 'NO_DET', '#cde2fb')]
    dB2 = []
    fig, ax = plt.subplots(figsize=(8.4, 3.0))
    for k, (g, lab) in enumerate(GROUPS):
        left = 0
        for ll, fn, col in lev:
            n = sum(1 for r in fc if r['grupo'] == g and fn(r)); v = 100 * n / N[g]
            dB2.append({'grupo': g, 'nivel': ll, 'n': n, 'pct': f'{v:.1f}'})
            ax.barh(k, v, left=left, color=col, edgecolor=SURF, linewidth=2, height=0.62, label=ll if k == 0 else None)
            if v >= 7:
                ax.text(left + v / 2, k, f'{v:.0f} %\n({n})', ha='center', va='center', fontsize=7,
                        color='#ffffff' if col in ('#104281', '#5598e7') else INK)
            elif n:
                ax.text(left + v / 2, k + 0.34, f'{n}', ha='center', va='top', fontsize=6.5, color=INK2)
            left += v
    ax.set_yticks(range(3)); ax.set_yticklabels([f'{l}\n(n = {N[g]})' for g, l in GROUPS])
    ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel('% de las proteínas del grupo')
    ax.legend(frameon=False, ncol=2, fontsize=7.2, loc='upper center', bbox_to_anchor=(0.45, -0.3))
    ax.set_title('Nivel de información de la anotación (clasificación de la Parte 2)', fontsize=9.5, color=INK, loc='left')
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    finish(fig, [ax], 'B2_nivel_informacion', files)
    plt.close(fig)
    write_tsv('tables/data_B2_nivel_informacion.tsv', dB2, ['grupo', 'nivel', 'n', 'pct'])

    # ---------------- B3: proteínas con función asignada por clase (incluye subtipos de la clase 1)
    def cl_det(r):
        return r['subtipo_pa'] if r['clase_pa'] == '1' else r['clase_pa']
    CLD = ['1a', '1b', '1c', '1_indeterminado', '2', '3', '4', '0']
    dB3 = []
    fig, ax = plt.subplots(figsize=(8.4, 3.6))
    h = 0.26
    xs = []
    seen_lab = set()
    for i, (g, lab) in enumerate(GROUPS):
        for j, c in enumerate(CLD):
            S = [r for r in fc if r['grupo'] == g and cl_det(r) == c]
            if not S:
                continue
            a = sum(1 for r in S if r['categoria_principal'] not in INFO)
            v = 100 * a / len(S)
            x = j + (i - 1) * h
            ax.bar(x, v, width=h * 0.86, color=GCOL[g], edgecolor=SURF, linewidth=1, label=lab if lab not in seen_lab else None)
            seen_lab.add(lab)
            ax.text(x, v + 1.2, f'{a}/{len(S)}', ha='center', va='bottom', fontsize=6, color=INK2, rotation=90)
            dB3.append({'grupo': g, 'clase': c, 'n_con_funcion': a, 'n_total': len(S), 'pct': f'{v:.1f}'})
    ax.set_xticks(range(len(CLD)))
    ax.set_xticklabels(['1a', '1b', '1c', '1 indet.', '2', '3', '4', '0 (plásmido)'])
    ax.set_xlabel('Clase de presencia-ausencia'); ax.set_ylabel('% con categoría funcional'); ax.set_ylim(0, 118)
    ax.yaxis.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, ncol=3, fontsize=7.2, loc='upper left')
    ax.set_title('Proporción de proteínas con categoría funcional, por clase de presencia-ausencia (etiqueta: con función / total)',
                 fontsize=9, color=INK, loc='left')
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    finish(fig, [ax], 'B3_funcion_asignada_por_clase', files,
           note=NOTE + ' «Con categoría funcional» excluye función no determinada, no concluyente y actividad general.')
    plt.close(fig)
    write_tsv('tables/data_B3_funcion_por_clase.tsv', dB3, ['grupo', 'clase', 'n_con_funcion', 'n_total', 'pct'])

    md5_after = {k: md5(v) for k, v in INPUTS.items()}
    write_tsv('reports/input_md5.tsv', [{'clave': k, 'ruta': INPUTS[k], 'md5_antes': md5_before[k], 'md5_despues': md5_after[k]} for k in INPUTS],
              ['clave', 'ruta', 'md5_antes', 'md5_despues'])
    import matplotlib
    with open(os.path.join(OUT, 'reports/commands_and_versions.log'), 'w') as fh:
        fh.write(f'fecha_ejecucion\t{datetime.datetime.now().isoformat(timespec="seconds")}\n'
                 f'python\t{sys.version.split()[0]}\nmatplotlib\t{matplotlib.__version__}\n'
                 f'comando\t{sys.executable} -I {" ".join(sys.argv)}\nfiguras\t{", ".join(files)}\n'
                 f'entradas_sin_cambios\t{md5_before == md5_after}\n')
    print('\n'.join(files)); print('entradas sin cambios:', md5_before == md5_after)


if __name__ == '__main__':
    main()
