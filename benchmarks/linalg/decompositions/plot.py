#!/usr/bin/env python3
"""Plot the decompositions study's CSVs as the SVG figures in figures/.

    python3 plot.py [results-dir] [figures-dir]

The report_* figures are the ones the report shows; the others have one panel
for each of PANEL_TYPES and are linked from its appendix.

Needs matplotlib. The SVGs carry no date and a fixed hash salt, so the same
CSVs give the same files.
"""
import csv
import math
import os
import sys

import matplotlib

matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt'] = 'mp-numerics-14'
matplotlib.rcParams['font.size'] = 8
import matplotlib.pyplot as plt  # noqa: E402

from summarize import reach  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
QR = ['householder_mtl5', 'householder_recomputed', 'householder_textbook', 'givens_mtl5']
LS = ['qr_householder', 'qr_householder_recomputed', 'qr_givens', 'normal_equations']
COLOR = {
    'householder_mtl5': '#2ca02c', 'householder_recomputed': '#ff7f0e', 'householder_textbook': '#1f77b4',
    'givens_mtl5': '#d62728',
    'qr_householder': '#2ca02c', 'qr_householder_recomputed': '#ff7f0e', 'qr_givens': '#d62728',
    'normal_equations': '#9467bd',
}
COLS = 4
PANEL_TYPES = ['float', 'double', 'long double', 'cfloat<8,4>', 'cfloat<16,5>', 'cfloat<16,5,nosub>',
               'cfloat<128,15>', 'dd', 'posit<8,2>', 'posit<16,2>', 'posit<32,2>', 'posit<64,2>', 'lns<16,10>',
               'lns<32,23>', 'fixpnt<16,8,sat>', 'fixpnt<32,16,sat>', 'takum<16>', 'takum<32>', 'takum<64>', 'qd']


def panel_types(rows):
    present = {r['type'] for r in rows}
    return [t for t in PANEL_TYPES if t in present]


def load(d, name):
    with open(os.path.join(d, name + '.csv'), newline='') as fh:
        return list(csv.DictReader(fh))


def has(d, name):
    return os.path.exists(os.path.join(d, name + '.csv'))


def save(fig, d, name):
    path = os.path.join(d, name + '.svg')
    fig.savefig(path, metadata={'Date': None, 'Creator': None}, bbox_inches='tight')
    plt.close(fig)
    print('wrote', path)


def value(x):
    """A CSV number as a float, or None for a row with no finite samples."""
    v = float(x)
    return v if math.isfinite(v) else None


def panels(types):
    rows = (len(types) + COLS - 1) // COLS
    fig, axes = plt.subplots(rows, COLS, figsize=(2.6 * COLS, 2.1 * rows), squeeze=False, sharex=True)
    for ax in axes.flat[len(types):]:
        ax.set_visible(False)
    return fig, list(axes.flat)


def qr_figure(rows, n, key, title, d, name):
    """key in eps against the generated kappa: randsvd solid, graded dashed."""
    rows = [r for r in rows if int(r['n']) == n and r['matrix'] in ('randsvd', 'graded')]
    types = panel_types(rows)
    fig, axes = panels(types)
    for ax, t in zip(axes, types):
        for m in QR:
            for cls, ls in (('randsvd', '-'), ('graded', '--')):
                rs = sorted((r for r in rows if r['type'] == t and r['method'] == m and r['matrix'] == cls),
                            key=lambda r: float(r['param']))
                pts = [(float(r['param']), value(r[key])) for r in rs]
                pts = [(x, max(y / float(rs[0]['eps']), 0.1)) for x, y in pts if y is not None]
                if pts:
                    ax.plot(*zip(*pts), ls, color=COLOR[m], lw=1,
                            label=m if cls == 'randsvd' else None)
        ax.set_yscale('log')
        ax.set_title(t)
        ax.axvline(math.log10(1 / float(next(r['eps'] for r in rows if r['type'] == t))), color='0.7', lw=0.6)
        ax.grid(True, which='major', lw=0.3)
    for ax in axes[max(len(types) - COLS, 0):len(types)]:
        ax.set_xlabel('log10 kappa')
    fig.suptitle('%s, n = %d (eps; solid randsvd, dashed graded, grey line 1/eps)' % (title, n))
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=4,
               bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, d, name)


def ls_figure(rows, m, n, d, name):
    """Forward error against the stored kappa, randsvd: zero residual solid,
    large residual dashed; grey lines kappa eps and kappa^2 eps."""
    rows = [r for r in rows if int(r['m']) == m and int(r['n']) == n and r['matrix'] == 'randsvd']
    types = panel_types(rows)
    fig, axes = panels(types)
    for ax, t in zip(axes, types):
        eps = float(next(r['eps'] for r in rows if r['type'] == t))
        for x in LS:
            for res, ls in (('zero', '-'), ('large', '--')):
                rs = sorted((r for r in rows if r['type'] == t and r['method'] == x and r['residual'] == res),
                            key=lambda r: float(r['param']))
                pts = [(value(r['kappa_stored_p50']), value(r['fwd_max'])) for r in rs]
                pts = [(math.log10(k), max(y, 1e-40)) for k, y in pts if k is not None and y is not None]
                if pts:
                    ax.plot(*zip(*pts), ls, color=COLOR[x], lw=1, label=x if res == 'zero' else None)
        ks = [value(r['kappa_stored_p50']) for r in rows if r['type'] == t]
        top = math.log10(max(k for k in ks if k is not None))
        xs = [0, top]
        ax.plot(xs, [eps * 10 ** v for v in xs], color='0.6', lw=0.6)
        ax.plot(xs, [eps * 10 ** (2 * v) for v in xs], ':', color='0.6', lw=0.6)
        ax.set_yscale('log')
        ax.set_ylim(max(eps / 100, 1e-40), 1e3)
        ax.set_title(t)
        ax.grid(True, which='major', lw=0.3)
    for ax in axes[max(len(types) - COLS, 0):len(types)]:
        ax.set_xlabel('log10 kappa of the stored A')
    fig.suptitle('Least squares %d x %d, randsvd: relative forward error '
                 '(solid zero residual, dashed large; grey kappa eps, dotted kappa^2 eps)' % (m, n))
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=4,
               bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, d, name)


# ---- the report's figures ----------------------------------------------------
# Drawn 7.5 in wide, the 720 px of the site's content column. The wrapping
# fixed-point types give the same results as the saturating ones but for three
# rows, and recomputing the pivot changes which problems fail but hardly the
# accuracy of the rest, so neither is drawn.

WIDTH = 7.5
REPORT_TYPES = ['cfloat<16,5>', 'float', 'double', 'cfloat<128,15>', 'dd', 'posit<8,2>', 'posit<16,2>', 'posit<32,2>',
                'posit<64,2>', 'takum<32>', 'takum<64>', 'lns<32,23>', 'fixpnt<16,8,sat>', 'fixpnt<32,16,sat>']
SVD_TYPES = ['cfloat<8,4>'] + REPORT_TYPES
TYPE_COLOR = [('float', '#1f77b4'), ('double', '#17becf'), ('posit<16,2>', '#ff7f0e'), ('posit<32,2>', '#d62728'),
              ('posit<64,2>', '#9467bd'), ('fixpnt<32,16,sat>', '#8c564b')]
REPORT_LS = [('qr_householder', 'Householder QR', 'o', '-'), ('qr_givens', 'Givens QR', 'D', '--'),
             ('normal_equations', 'normal equations', 's', '-')]


def pick(rows, **want):
    return [r for r in rows if all(r[k] == v for k, v in want.items())]


def by_param(rows):
    return sorted(rows, key=lambda r: float(r['param']))


def legend_above(fig, ax, ncol):
    fig.legend(*ax.get_legend_handles_labels(), loc='outside upper center', ncol=ncol, fontsize=9, frameon=False)


def type_axis(ax, types):
    ax.set_yticks(range(len(types)), types, fontsize=9)
    ax.set_ylim(len(types) - 0.4, -0.6)
    for i in range(len(types)):
        ax.axhline(i, color='#e4e4e4', lw=0.8, zorder=0)


def reach_figure(ls, d):
    """The largest stored kappa up to which every solution is usable."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 5.0), sharey=True, layout='constrained')
    for ax, res, title in zip(axes, ('zero', 'large'), ('zero residual', 'large residual (45\u00b0)')):
        type_axis(ax, REPORT_TYPES)
        for i, t in enumerate(REPORT_TYPES):
            rows = pick(ls, type=t, matrix='randsvd', residual=res, m='32', n='16')
            ax.plot([1 / float(rows[0]['eps'])] * 2, [i - 0.35, i + 0.35], color='black', lw=1.5,
                    label='1/eps' if i == 0 else None)
            for j, (m, label, marker, _) in enumerate(REPORT_LS):
                k = reach(pick(rows, method=m))
                if k is None:
                    if j == 1:
                        ax.text(40, i, 'none', fontsize=9, color='#8a1f1f', va='center')
                    continue
                ax.plot([k], [i + (j - 1) * 0.22], ls='none', marker=marker, ms=5, color=COLOR[m],
                        label=label if i == 0 else None)
        ax.set_xscale('log')
        ax.set_xlim(0.5, 1e36)
        ax.set_title(title, fontsize=10)
        ax.tick_params(axis='x', labelsize=9)
    fig.supxlabel('largest condition number with at most 10% error', fontsize=9)
    legend_above(fig, axes[0], 4)
    save(fig, d, 'report_lstsq_reach')


def columnwise_figure(qr, d):
    """Columnwise backward error of Householder QR against kappa."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.5), sharey=True, layout='constrained')
    for ax, cls, title in zip(axes, ('randsvd', 'graded'), ('columns of similar size', 'graded columns')):
        for t, color in TYPE_COLOR:
            rs = by_param(pick(qr, type=t, method='householder_mtl5', matrix=cls, n='16'))
            ax.plot([10 ** float(r['param']) for r in rs], [float(r['bwd_col_max']) / float(r['eps']) for r in rs],
                    color=color, lw=1.5, label=t)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    fig.supxlabel('condition number', fontsize=9)
    axes[0].set_ylabel('worst columnwise backward error (eps)', fontsize=9)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_qr_columnwise')


def number_systems_figure(qr, d):
    """Columnwise backward error on graded columns, where the number systems
    differ: tapered precision, and a range shorter than the grading."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.0), sharey=True, layout='constrained')
    cases = [('tapered precision', [('posit<16,2>', '#ffbb78', '-'), ('posit<32,2>', '#ff7f0e', '-'),
                                    ('posit<64,2>', '#d62728', '-'), ('takum<16>', '#9edae5', '--'),
                                    ('takum<32>', '#17becf', '--'), ('takum<64>', '#1f77b4', '--')]),
             ('narrow exponent range', [('cfloat<16,5>', '#2ca02c', '-'), ('cfloat<16,5,nosub>', '#98df8a', '--'),
                                        ('lns<16,10>', '#9467bd', '-'), ('cfloat<24,8>', '#7f7f7f', '-'),
                                        ('float', 'black', ':')])]
    for ax, (title, types) in zip(axes, cases):
        for t, color, ls in types:
            rs = by_param(pick(qr, type=t, method='householder_mtl5', matrix='graded', n='16'))
            ax.plot([10 ** float(r['param']) for r in rs], [float(r['bwd_col_max']) / float(r['eps']) for r in rs],
                    color=color, lw=1.5, ls=ls, label=t)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
        ax.legend(fontsize=8, frameon=False, loc='upper left', ncol=1)
    axes[0].set_ylim(1, 1e7)
    fig.supxlabel('condition number (grading of the columns)', fontsize=9)
    axes[0].set_ylabel('worst columnwise backward error (eps)', fontsize=9)
    save(fig, d, 'report_qr_number_systems')


def precision_figure(ls, d):
    """Reach against 1/eps, one marker per type. A cfloat variant or a
    wrapping fixed-point type has the reach of its base type."""
    base = [t for t in dict.fromkeys(r['type'] for r in ls) if not t.endswith((',nosub>', ',sat>', ',mod>'))]
    base += ['fixpnt<16,8,sat>', 'fixpnt<32,16,sat>']
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.9), sharey=True, layout='constrained')
    for ax, res, title in zip(axes, ('zero', 'large'), ('zero residual', 'large residual (45\u00b0)')):
        ax.plot([1, 1e36], [1, 1e36], color='black', lw=0.9, ls=':', label='1/eps')
        ax.plot([1, 1e36], [1, 1e18], color='black', lw=0.9, ls='--', label='square root of 1/eps')
        for m, label, marker, _ in (REPORT_LS[0], REPORT_LS[2]):
            pts = []
            for t in base:
                rows = pick(ls, type=t, matrix='randsvd', residual=res, m='32', n='16', method=m)
                k = reach(rows)
                if k is not None:
                    pts.append((1 / float(rows[0]['eps']), k))
            ax.plot(*zip(*pts), ls='none', marker=marker, ms=5, color=COLOR[m], label=label, alpha=0.8)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(color='#eeeeee', lw=0.6)
    fig.supxlabel('1/eps of the type', fontsize=9)
    axes[0].set_ylabel('largest condition number\nwith at most 10% error', fontsize=9)
    legend_above(fig, axes[0], 4)
    save(fig, d, 'report_lstsq_precision')


def orthogonality_figure(qr, d):
    """Worst orthogonality over every matrix, per method and type."""
    fig, ax = plt.subplots(figsize=(WIDTH, 4.8), layout='constrained')
    type_axis(ax, REPORT_TYPES)
    for m, label, marker in (('householder_mtl5', 'Householder, scaled', 'o'), ('givens_mtl5', 'Givens', 'D'),
                             ('householder_textbook', 'Householder, textbook', '^')):
        xs = [max(float(r['orth_max']) / float(r['eps']) for r in pick(qr, type=t, method=m, n='16'))
              for t in REPORT_TYPES]
        ax.plot(xs, range(len(xs)), ls='none', marker=marker, ms=6, color=COLOR[m], label=label)
    ax.set_xscale('log')
    ax.set_xlabel('worst orthogonality error of Q (eps)', fontsize=9)
    ax.tick_params(axis='x', labelsize=9)
    legend_above(fig, ax, 3)
    save(fig, d, 'report_qr_orthogonality')


def forward_figure(ls, d):
    """Forward error against the stored kappa, by residual and type."""
    types = ['double', 'posit<32,2>', 'fixpnt<32,16,sat>']
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 5.4), sharex='col', sharey='col', layout='constrained')
    for i, (res, what) in enumerate((('zero', 'zero residual'), ('large', 'large residual'))):
        for ax, t in zip(axes[i], types):
            rows = pick(ls, type=t, matrix='randsvd', residual=res, m='32', n='16')
            eps = float(rows[0]['eps'])
            ks = [float(r['kappa_stored_p50']) for r in rows if int(r['singular']) == 0]
            xs = [1, max(ks)]
            for p, style, label in ((1, ':', 'kappa eps'), (2, '-.', 'kappa\u00b2 eps')):
                ax.plot(xs, [eps * x ** p for x in xs], color='black', lw=0.9, ls=style, label=label)
            for m, label, _, style in REPORT_LS:
                # A row where a sample failed has no worst error to draw.
                pts = [(float(r['kappa_stored_p50']), float(r['fwd_max'])) for r in by_param(pick(rows, method=m))
                       if sum(int(r[k]) for k in ('singular', 'nonfinite', 'thrown', 'breakdown')) == 0]
                ax.plot(*zip(*pts), color=COLOR[m], lw=1.5, ls=style, label=label)
            ax.axhline(0.1, color='#bbbbbb', lw=0.8)
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_ylim(eps / 10, 1e3)
            ax.set_title(t + ',\n' + what, fontsize=9)
            ax.tick_params(labelsize=8)
    fig.supxlabel('condition number of the stored matrix', fontsize=9)
    fig.supylabel('worst relative error of the solution', fontsize=9)
    legend_above(fig, axes[0][0], 5)
    save(fig, d, 'report_lstsq_error')


def stored_figure(ls, d):
    """The condition number a type stores, against the one generated."""
    cases = [('hilbert', '16', '8', 'Hilbert, 16 \u00d7 8'), ('hilbert', '32', '16', 'Hilbert, 32 \u00d7 16'),
             ('kahan', '32', '16', 'Kahan, 32 \u00d7 16')]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 4.8), sharey=True, sharex=True, layout='constrained')
    for ax, (cls, m, n, title) in zip(axes, cases):
        type_axis(ax, REPORT_TYPES)
        rows = pick(ls, matrix=cls, m=m, n=n, method='qr_householder', residual='zero')
        theta = min(float(r['param']) for r in rows)
        rows = {r['type']: r for r in rows if float(r['param']) == theta}
        ax.axvline(float(rows['double']['kappa']), color='black', lw=1.2, ls='--', label='generated')
        good = [(float(rows[t]['kappa_stored_p50']), i) for i, t in enumerate(REPORT_TYPES)
                if int(rows[t]['singular']) == 0]
        ax.plot(*zip(*good), ls='none', marker='o', ms=6, color='#1f77b4', label='stored')
        for i, t in enumerate(REPORT_TYPES):
            if int(rows[t]['singular']):
                ax.text(3, i, 'singular', fontsize=9, color='#8a1f1f', va='center')
        ax.set_xscale('log')
        ax.set_xlim(1, 1e21)
        ax.set_title(title, fontsize=10)
        ax.tick_params(axis='x', labelsize=9)
    fig.supxlabel('condition number', fontsize=9)
    legend_above(fig, axes[0], 2)
    save(fig, d, 'report_stored_kappa')


SIMILARITY = [('hessenberg', 'Hessenberg form', 'o', '#1f77b4'), ('schur', 'Schur form', 'D', '#d62728')]


def schur_errors_figure(schur, d):
    """Worst backward and orthogonality errors over every matrix, per type."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 5.0), sharey=True, layout='constrained')
    for ax, key, title in zip(axes, ('bwd_max', 'orth_max'), ('backward error', 'orthogonality error of Q')):
        type_axis(ax, REPORT_TYPES)
        for m, label, marker, color in SIMILARITY:
            # nan, which draws no marker, if no sample of a type gave a result.
            xs = [max((float(r[key]) / float(r['eps']) for r in pick(schur, type=t, method=m, n='16')
                       if r[key] != 'nan'), default=float('nan')) for t in REPORT_TYPES]
            ax.plot(xs, range(len(xs)), ls='none', marker=marker, ms=6, color=color, label=label)
        ax.set_xscale('log')
        ax.set_xlim(1, 1e3)
        ax.set_title(title, fontsize=10)
        ax.tick_params(axis='x', labelsize=9)
    fig.supxlabel('worst error (eps)', fontsize=9)
    legend_above(fig, axes[0], 2)
    save(fig, d, 'report_schur_errors')


def schur_kappa_figure(schur, d):
    """Backward error of the Schur form against kappa."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.5), sharey=True, layout='constrained')
    types = [('double', '#17becf'), ('posit<64,2>', '#9467bd'), ('takum<64>', '#ff7f0e'),
             ('cfloat<16,5>', '#2ca02c'), ('fixpnt<32,16,sat>', '#8c564b')]
    for ax, cls, title in zip(axes, ('randsvd', 'graded'), ('columns of similar size', 'graded columns')):
        for t, color in types:
            rs = by_param(pick(schur, type=t, method='schur', matrix=cls, n='16'))
            ax.plot([10 ** float(r['param']) for r in rs], [float(r['bwd_max']) / float(r['eps']) for r in rs],
                    color=color, lw=1.5, label=t)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_ylim(1, 1e3)
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    fig.supxlabel('condition number', fontsize=9)
    axes[0].set_ylabel('worst backward error (eps)', fontsize=9)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_schur_kappa')


def schur_figures(schur, d):
    missing = set(REPORT_TYPES) - {r['type'] for r in schur}
    if not pick(schur, n='16'):
        missing.add('Schur at n = 16')
    if missing:
        print('skipped the Schur figures: no results for', ', '.join(sorted(missing)))
        return
    schur_errors_figure(schur, d)
    schur_kappa_figure(schur, d)


SVD = [('jacobi', 'one-sided Jacobi', 'o', '#1f77b4'), ('golub_kahan', 'Golub\u2013Kahan', 'D', '#d62728')]


def svd_errors_figure(svd, d):
    """Worst backward and orthogonality errors over every matrix, per type."""
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 5.0), sharey=True, layout='constrained')
    for ax, key, title in zip(axes, ('bwd_max', 'orth_u_max', 'orth_v_max'),
                              ('backward error', 'orthogonality of U', 'orthogonality of V')):
        type_axis(ax, SVD_TYPES)
        for m, label, marker, color in SVD:
            # nan, which draws no marker, if no sample of a type gave a result.
            xs = [max((float(r[key]) / float(r['eps']) for r in pick(svd, type=t, method=m, n='16')
                       if r[key] != 'nan'), default=float('nan')) for t in SVD_TYPES]
            ax.plot(xs, range(len(xs)), ls='none', marker=marker, ms=6, color=color, label=label)
        ax.set_xscale('log')
        ax.set_xlim(1, 3e5)
        ax.set_xticks([1, 1e2, 1e4])
        ax.set_title(title, fontsize=10)
        ax.tick_params(axis='x', labelsize=9)
    fig.supxlabel('worst error (eps)', fontsize=9)
    legend_above(fig, axes[0], 2)
    save(fig, d, 'report_svd_errors')


def svd_small_figure(svd, d):
    """Relative error of the smallest singular value against kappa."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.9), sharey=True, layout='constrained')
    types = [('double', '#17becf'), ('posit<64,2>', '#9467bd'), ('takum<64>', '#ff7f0e'), ('cfloat<16,5>', '#2ca02c')]
    for ax, cls, title in zip(axes, ('randsvd', 'graded'), ('columns of similar size', 'graded columns')):
        for t, color in types:
            for m, ls in (('jacobi', '-'), ('golub_kahan', '--')):
                rs = [r for r in by_param(pick(svd, type=t, method=m, matrix=cls, n='16')) if value(r['sigma_min_max'])]
                ax.plot([10 ** float(r['param']) for r in rs], [float(r['sigma_min_max']) for r in rs], color=color,
                        ls=ls, lw=1.5, label=t if ls == '-' else None)
        ax.axhline(1, color='black', lw=0.9, ls=':')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_ylim(1e-20, 1e6)
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    for label, ls in (('one-sided Jacobi', '-'), ('Golub\u2013Kahan', '--')):
        axes[0].plot([], [], color='black', lw=1.5, ls=ls, label=label)
    fig.supxlabel('condition number', fontsize=9)
    axes[0].set_ylabel('worst relative error', fontsize=9)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_svd_small')


def svd_figures(svd, d):
    missing = set(SVD_TYPES) - {r['type'] for r in svd}
    if not pick(svd, n='16'):
        missing.add('SVD at n = 16')
    if missing:
        print('skipped the SVD figures: no results for', ', '.join(sorted(missing)))
        return
    svd_errors_figure(svd, d)
    svd_small_figure(svd, d)


BAND = [('householder', 'Householder', 'o', '#2ca02c'), ('givens', 'Givens', 'D', '#d62728')]


def band_cost_figure(cost, d):
    """Operations against the bandwidth, and fill-in of an arrow matrix against n."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.9), layout='constrained')
    top = max(int(r['n']) for r in cost)
    for m, label, marker, color in BAND + [('householder_mtl5', 'Householder, dense', None, '#888888')]:
        rs = sorted(pick(cost, matrix='band', method=m, n=str(top)), key=lambda r: int(r['p']))
        axes[0].plot([int(r['p']) for r in rs], [int(r['operations']) for r in rs], color=color, marker=marker, ms=5,
                     lw=1.5, ls='-' if marker else '--', label=label)
    axes[0].set_xscale('log', base=2)
    axes[0].set_xticks([1, 4, 16, 64, 255], ['1', '4', '16', '64', '255'])
    axes[0].set_xlabel('diagonals on each side', fontsize=9)
    axes[0].set_title('operations, band matrices, n = %d' % top, fontsize=10)
    for m, label, marker, color in BAND:
        rs = sorted(pick(cost, matrix='arrow', method=m), key=lambda r: int(r['n']))
        axes[1].plot([int(r['n']) for r in rs], [int(r['nonzeros_peak']) for r in rs], color=color, marker=marker, ms=5,
                     lw=1.5)
    axes[1].plot([int(r['n']) for r in rs], [int(r['nonzeros_a']) for r in rs], color='black', lw=1, ls=':')
    axes[1].annotate('the matrix itself', (int(rs[1]['n']), int(rs[1]['nonzeros_a'])), xytext=(0, 12),
                     textcoords='offset points', fontsize=9, ha='right')
    axes[1].set_xscale('log', base=2)
    axes[1].set_xticks([int(r['n']) for r in rs], [r['n'] for r in rs])
    axes[1].set_xlabel('n', fontsize=9)
    axes[1].set_title('most nonzeros at any time, arrow matrices', fontsize=10)
    for ax in axes:
        ax.set_yscale('log')
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_band_cost')


def band_errors_figure(band, d):
    """Worst backward and orthogonality errors over every structured matrix, per type."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 5.0), sharey=True, layout='constrained')
    for ax, key, title in zip(axes, ('bwd_max', 'orth_max'), ('backward error', 'orthogonality error of Q')):
        type_axis(ax, REPORT_TYPES)
        for m, label, marker, color in BAND:
            # nan, which draws no marker, if no sample of a type gave a result.
            xs = [max((float(r[key]) / float(r['eps']) for r in pick(band, type=t, method=m) if r[key] != 'nan'),
                      default=float('nan')) for t in REPORT_TYPES]
            ax.plot(xs, range(len(xs)), ls='none', marker=marker, ms=6, color=color, label=label)
        ax.set_xscale('log')
        ax.set_xlim(0.5, 300)
        ax.set_title(title, fontsize=10)
        ax.tick_params(axis='x', labelsize=9)
    fig.supxlabel('worst error (eps)', fontsize=9)
    legend_above(fig, axes[0], 2)
    save(fig, d, 'report_band_errors')


def band_figures(band, cost, d):
    missing = set(REPORT_TYPES) - {r['type'] for r in band}
    if len({r['n'] for r in cost}) < 2:
        missing.add('operation counts at several sizes')
    if missing:
        print('skipped the structured-matrix figures: no results for', ', '.join(sorted(missing)))
        return
    band_cost_figure(cost, d)
    band_errors_figure(band, d)


def report_figures(qr, ls, d):
    # They compare fixed types at fixed sizes, so a run restricted with --family
    # or --quick cannot draw them; the per-type figures above still can.
    missing = set(REPORT_TYPES + PANEL_TYPES) - {'qd'} - ({r['type'] for r in qr} & {r['type'] for r in ls})
    if not pick(qr, n='16'):
        missing.add('QR at n = 16')
    for m, n in (('16', '8'), ('32', '16')):
        if not pick(ls, m=m, n=n):
            missing.add('least squares at %s x %s' % (m, n))
    if missing:
        print('skipped the report figures: no results for', ', '.join(sorted(missing)))
        return
    reach_figure(ls, d)
    columnwise_figure(qr, d)
    number_systems_figure(qr, d)
    orthogonality_figure(qr, d)
    precision_figure(ls, d)
    forward_figure(ls, d)
    stored_figure(ls, d)


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'results')
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'figures')
    os.makedirs(out, exist_ok=True)
    if has(d, 'schur'):
        schur_figures(load(d, 'schur'), out)
    if has(d, 'svd'):
        svd_figures(load(d, 'svd'), out)
    if has(d, 'band'):
        band_figures(load(d, 'band'), load(d, 'band_cost'), out)
    if not has(d, 'qr'):   # a run with --study schur, svd or band
        return
    qr = load(d, 'qr')
    ls = load(d, 'lstsq')
    n = max(int(r['n']) for r in qr)
    qr_figure(qr, n, 'bwd_col_max', 'QR columnwise backward error', out, 'qr_backward_n%d' % n)
    qr_figure(qr, n, 'orth_max', 'QR orthogonality ||Q^T Q - I||', out, 'qr_orthogonality_n%d' % n)
    if ls:   # a run of qd alone has no least-squares rows
        m, k = max({(int(r['m']), int(r['n'])) for r in ls})
        ls_figure(ls, m, k, out, 'lstsq_forward_%dx%d' % (m, k))
    report_figures(qr, ls, out)


if __name__ == '__main__':
    main()
