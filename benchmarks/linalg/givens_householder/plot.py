#!/usr/bin/env python3
"""Plot the givens_householder study's CSVs as the SVG figures in figures/.

The report_* figures are the ones the report shows; the others cover every
type, several dozen panels at a time, and are linked from its data appendix.

    python3 plot.py [results-dir] [figures-dir]

Needs matplotlib. The SVGs carry no date and a fixed hash salt, so the same
CSVs give the same files.
"""
import csv
import math
import os
import sys
from collections import OrderedDict, defaultdict

import matplotlib

matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt'] = 'mp-numerics-13'
matplotlib.rcParams['font.size'] = 9
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OPS = ['givens_mtl5', 'givens_max_scaled', 'givens_safe_scaled', 'givens_pow2_scaled',
       'householder_mtl5', 'householder_textbook', 'householder_lapack_pow2']
ROTATIONS = OPS[:4]
REFLECTORS = OPS[4:]
STYLE = {
    'givens_mtl5': ('#d62728', '-'), 'givens_max_scaled': ('#ff7f0e', '--'),
    'givens_safe_scaled': ('#9467bd', '-.'), 'givens_pow2_scaled': ('#2ca02c', '-'),
    'householder_mtl5': ('#d62728', '-'), 'householder_textbook': ('#1f77b4', '--'),
    'householder_lapack_pow2': ('#2ca02c', '-'),
}
FLOOR = 1e-1   # errors below 0.1 eps are drawn at the floor of the log axis


def load(d, name):
    with open(os.path.join(d, name + '.csv'), newline='') as fh:
        return list(csv.DictReader(fh))


def save(fig, d, name):
    path = os.path.join(d, name + '.svg')
    fig.savefig(path, metadata={'Date': None, 'Creator': None}, bbox_inches='tight')
    plt.close(fig)
    print('wrote', path)


def by_type(rows):
    g = OrderedDict()
    for r in rows:
        if int(r['samples']) == 0:   # the bottom of a range that flushes to zero
            continue
        g.setdefault(r['type'], defaultdict(list))[r['operator']].append(r)
    return g


def clean(r):
    return int(r['samples']) > 0 and int(r['gross']) + int(r['nonfinite']) == 0


def finite_eps(r):
    """orth_max in eps of a clean row, or None."""
    if not clean(r) or r['orth_max'] == 'nan':
        return None
    return max(float(r['orth_max']) / float(r['eps']), FLOOR)


def gross_level(rows):
    """Where gross and non-finite rows are drawn: two decades above the
    largest finite error among the rows plotted, so none is clipped."""
    finite = [v for v in map(finite_eps, rows) if v is not None]
    top = max(finite, default=1.0)
    return 10.0 ** (math.ceil(math.log10(max(top, 1.0))) + 2)


def clean_share(rs):
    """The share of the exponent range on which every sample is clean. Each
    sampled k stands for the half-intervals to its neighbours, so the closely
    spaced exponents scale_grid adds at each end weigh what they cover. A k
    with no samples (every input flushed to zero) counts as not clean."""
    rs = sorted(rs, key=lambda r: float(r['param']))
    ks = [float(r['param']) for r in rs]
    if len(ks) == 1:
        return float(clean(rs[0]))
    w = [((ks[min(i + 1, len(ks) - 1)] - ks[max(i - 1, 0)]) / 2) for i in range(len(ks))]
    return sum(wi for wi, r in zip(w, rs) if clean(r)) / sum(w)


def heatmap(scale_rows, d):
    """Share of each type's exponent range on which every sample is clean."""
    g = by_type(scale_rows)
    types = list(g)
    data = []
    every = defaultdict(lambda: defaultdict(list))   # by_type, keeping empty rows
    for r in scale_rows:
        every[r['type']][r['operator']].append(r)
    for t in types:
        row = []
        for o in OPS:
            rs = every[t].get(o, [])
            row.append(clean_share(rs) if rs else float('nan'))
        data.append(row)
    fig, ax = plt.subplots(figsize=(7.2, 0.2 * len(types) + 1.6))
    im = ax.imshow(data, aspect='auto', cmap='RdYlGn', vmin=0, vmax=1)
    ax.set_xticks(range(len(OPS)), [o.replace('_', '\n', 1) for o in OPS], fontsize=7)
    ax.set_yticks(range(len(types)), types, fontsize=7)
    for i, row in enumerate(data):
        for j, v in enumerate(row):
            if v == v:
                ax.text(j, i, '%d' % round(100 * v), ha='center', va='center', fontsize=6)
    ax.set_title('Scale sweep: % of the exponent range where every sample is clean')
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    save(fig, d, 'scale_clean_range')


def family_panels(rows, families, ops, xkey, xlabel, title, name, d, normalize_x=False):
    """One panel per type, one line per operator: worst orthogonality in eps."""
    g = by_type(rows)
    types = [t for t in g if g[t][ops[0]] and g[t][ops[0]][0]['family'] in families]
    if not types:
        return
    cols = 4
    nrows = math.ceil(len(types) / cols)
    fig, axes = plt.subplots(nrows, cols, figsize=(10, 1.9 * nrows + 1.0), squeeze=False, sharey=True,
                             layout='constrained')
    gross = gross_level([r for t in types for o in ops for r in g[t].get(o, [])])
    for ax, t in zip(axes.flat, types):
        for o in ops:
            rs = g[t].get(o, [])
            if not rs:
                continue
            xs = [float(r[xkey]) for r in rs]
            if normalize_x:
                lo, hi = min(xs), max(xs)
                xs = [(x - lo) / (hi - lo) if hi > lo else 0.0 for x in xs]
            color, ls = STYLE[o]
            ys = [finite_eps(r) for r in rs]
            ax.plot(xs, [gross if y is None else y for y in ys], color=color, ls=ls, lw=1, label=o)
        ax.set_yscale('log')
        ax.set_ylim(FLOOR / 2, gross * 10)
        ax.axhline(gross / 10, color='#999', lw=0.5)
        ax.set_title(t, fontsize=8)
        ax.tick_params(labelsize=6)
    for ax in axes.flat[len(types):]:
        ax.axis('off')
    fig.supxlabel(xlabel, fontsize=8)
    fig.supylabel('worst ||Q^T Q - I|| / eps  (top band: gross or non-finite)', fontsize=8)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=len(ops), fontsize=7, frameon=False,
               title=title, title_fontsize=10)
    save(fig, d, name)


def repeat_panels(rows, d):
    """Worst deviation in eps against k, per operator, one panel per mode;
    one line per type, coloured by family."""
    fam_color = {'ieee': '#1f77b4', 'posit': '#d62728', 'fixpnt': '#8c564b', 'cfloat': '#7f7f7f',
                 'lns': '#9467bd', 'takum': '#e377c2', 'dd': '#17becf', 'qd': '#bcbd22'}
    for mode in ('power', 'product'):
        fig, axes = plt.subplots(2, 4, figsize=(10, 5), squeeze=False, sharey=True, layout='constrained')
        series = defaultdict(list)
        for r in rows:
            if r['mode'] == mode:
                series[(r['operator'], r['type'], r['family'])].append(r)
        for ax, o in zip(axes.flat, OPS):
            for (op, t, fam), rs in series.items():
                if op != o:
                    continue
                # dev_max is over the trials that stayed finite; a checkpoint
                # where some overflowed is still drawn, and marked with an x.
                pts = [(int(r['k']), float(r['dev_max']) / float(r['eps']), int(r['nonfinite']) > 0)
                       for r in rs if r['dev_max'] != 'nan']
                lost = [int(r['k']) for r in rs if r['dev_max'] == 'nan']
                if lost:   # every trial overflowed: no deviation to draw
                    ax.plot(lost, [0.97] * len(lost), ls='none', marker='^', ms=3,
                            color=fam_color.get(fam, 'k'), transform=ax.get_xaxis_transform(), clip_on=False)
                if pts:
                    color = fam_color.get(fam, 'k')
                    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=color, lw=0.7, alpha=0.7)
                    over = [p for p in pts if p[2]]
                    if over:
                        ax.plot([p[0] for p in over], [p[1] for p in over], ls='none', marker='x',
                                ms=3, color=color)
            ax.set_xscale('log', base=2)
            ax.set_yscale('log')
            ax.set_title(o, fontsize=8)
            ax.tick_params(labelsize=6)
        axes.flat[-1].axis('off')
        for fam, c in fam_color.items():
            axes.flat[-1].plot([], [], color=c, label=fam)
        axes.flat[-1].legend(loc='center', fontsize=8, frameon=False)
        what = ('one operator applied k times to unit vectors' if mode == 'power'
                else 'product of k fresh operators on an 8 x 8 Q')
        fig.suptitle('Repeated application (%s): worst deviation / eps over the finite trials;\n'
                     'x: some trials overflowed; triangle at the top: every trial overflowed' % what, fontsize=9)
        fig.supxlabel('k', fontsize=8)
        save(fig, d, 'repeat_' + mode)


# ---- the report's figures ----------------------------------------------------
# Few panels of representative types, drawn 7.5 in wide: the 720 px of the
# site's content column. The figures above cover every type.

LABEL = {
    'givens_mtl5': 'unscaled', 'givens_max_scaled': 'max-scaled',
    'givens_safe_scaled': 'safe-scaled', 'givens_pow2_scaled': 'power-of-two',
    'householder_mtl5': 'Parlett sign', 'householder_textbook': 'textbook',
    'householder_lapack_pow2': 'LAPACK sign',
}
# The commit of the committed results. From 5.22.0 on, MTL5's own kernels are
# the power-of-two and LAPACK-sign forms, so the names above no longer fit them.
MTL5_BASELINE = 'd442189'
WIDTH = 7.5
SPAN_TYPES = ['cfloat<16,5>', 'float', 'double', 'posit<16,2>', 'posit<32,2>', 'posit<64,2>',
              'takum<32>', 'lns<32,23>', 'fixpnt<32,16,sat>', 'dd']
SWEEP_TYPES = ['float', 'cfloat<32,8,nosub>', 'posit<32,2>', 'takum<32>', 'lns<32,23>', 'fixpnt<32,16,sat>']
TAIL_TYPES = ['float', 'posit<16,2>', 'posit<32,2>', 'takum<32>', 'lns<32,23>', 'fixpnt<32,16,sat>']
ACCURATE = 10   # eps: the bound outcome_bars calls accurate


def label_mtl5(results_dir):
    """Name MTL5's kernels neutrally unless the results are the baseline's. A
    checkout with local changes (+dirty) may hold other kernels."""
    path = os.path.join(results_dir, 'scale.csv.sysinfo')
    lines = open(path).read().splitlines() if os.path.exists(path) else []
    if not any(x.startswith('mtl5_commit=' + MTL5_BASELINE) and not x.endswith('+dirty') for x in lines):
        LABEL.update(givens_mtl5='MTL5', householder_mtl5='MTL5')


def legend_above(fig, ax, ncol):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=ncol, fontsize=9, frameon=False)


def outcome_bars(scale_rows, d):
    """Per operator, how many types it serves accurately over their whole
    range, serves without gross failure but inaccurately, or fails in."""
    every = defaultdict(lambda: defaultdict(list))
    for r in scale_rows:
        if int(r['samples']) > 0:
            every[r['operator']][r['type']].append(r)
    counts = []
    for o in OPS:
        n = [0, 0, 0]
        for rs in every[o].values():
            if not all(clean(r) for r in rs):
                n[2] += 1
            else:
                n[0 if max(finite_eps(r) for r in rs) <= ACCURATE else 1] += 1
        counts.append(n)
    fig, ax = plt.subplots(figsize=(WIDTH, 3.4), layout='constrained')
    names = ['accurate (within %d eps) over the whole range' % ACCURATE,
             'usable over the whole range, but less accurate', 'fails in part of the range']
    left = [0] * len(OPS)
    ys = [i + (0.5 if o in REFLECTORS else 0) for i, o in enumerate(OPS)]
    for j, (name, color) in enumerate(zip(names, ['#2ca02c', '#f2c14e', '#d62728'])):
        w = [n[j] for n in counts]
        ax.barh(ys, w, left=left, color=color, label=name, height=0.75)
        for y, x0, v in zip(ys, left, w):
            if v > 1:
                ax.text(x0 + v / 2, y, str(v), ha='center', va='center', fontsize=9,
                        color='black' if j == 1 else 'white')
            elif v:   # too narrow to hold its label
                ax.text(x0 + v + 0.5, y, str(v), ha='left', va='center', fontsize=9)
        left = [a + b for a, b in zip(left, w)]
    ax.set_yticks(ys, [('rotation, ' if o in ROTATIONS else 'reflector, ') + LABEL[o] for o in OPS])
    ax.invert_yaxis()
    ax.set_xlim(0, max(left) + 3)
    ax.set_xlabel('number of types')
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=1, fontsize=9, frameon=False)
    save(fig, d, 'report_outcomes')


def clean_runs(rs):
    """The intervals of the sweep, as fractions of it, in which no sample fails.
    Each exponent stands for the interval up to halfway to its neighbours."""
    rs = sorted(rs, key=lambda r: float(r['param']))
    ks = [float(r['param']) for r in rs]
    edges = [ks[0]] + [(a + b) / 2 for a, b in zip(ks, ks[1:])] + [ks[-1]]
    runs = []
    for r, a, b in zip(rs, edges, edges[1:]):
        if not clean(r):
            continue
        if runs and runs[-1][1] == a:
            runs[-1][1] = b
        else:
            runs.append([a, b])
    return [((a - ks[0]) / (ks[-1] - ks[0]), (b - ks[0]) / (ks[-1] - ks[0])) for a, b in runs]


def span_bars(scale_rows, ops, name, d):
    """Per operator, the clean parts of each type's exponent range.
    An exponent where every input rounds to zero (by_type drops it) is not in
    the type's range, as in summarize.py and the report's text."""
    g = by_type(scale_rows)
    fig, axes = plt.subplots(1, len(ops), figsize=(WIDTH, 3.5), sharey=True, layout='constrained')
    for ax, o in zip(axes, ops):
        for i, t in enumerate(SPAN_TYPES):
            ax.barh(i, 1, color='#e4e4e4', height=0.65)
            for a, b in clean_runs(g[t][o]):
                ax.barh(i, b - a, left=a, color=STYLE[o][0], height=0.65)
        ax.set_title(LABEL[o], fontsize=10)
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 1], ['min', 'max'], fontsize=9)
        for label, ha in zip(ax.get_xticklabels(), ('left', 'right')):
            label.set_ha(ha)
    axes[0].set_yticks(range(len(SPAN_TYPES)), SPAN_TYPES, fontsize=9)
    axes[0].invert_yaxis()
    fig.supxlabel(r'position of $\|x\|$ in the exponent range', fontsize=9)
    save(fig, d, name)


def sweep_panels(rows, types, ops, xlabel, name, d, span=True, cols=3):
    """Worst orthogonality in eps across a sweep, one panel per type; gross
    and non-finite points sit in the shaded band at the top."""
    g = by_type(rows)
    nrows = math.ceil(len(types) / cols)
    fig, axes = plt.subplots(nrows, cols, figsize=(WIDTH, 2.3 * nrows + 0.5), sharey=True,
                             squeeze=False, layout='constrained')
    shown = [r for t in types for o in ops for r in g[t][o]]
    top = gross_level(shown)
    any_failed = not all(map(clean, shown))
    for ax, t in zip(axes.flat, types):
        failed = False
        for o in ops:
            rs = g[t][o]
            xs = [float(r['param']) for r in rs]
            if span:
                lo, hi = min(xs), max(xs)
                xs = [(x - lo) / (hi - lo) for x in xs]
            ys = [finite_eps(r) for r in rs]
            failed = failed or None in ys
            color, ls = STYLE[o]
            ax.plot(xs, [top if y is None else y for y in ys], color=color, ls=ls, lw=1.5, label=LABEL[o])
        ax.set_yscale('log')
        ax.set_ylim(FLOOR, top * 10 if any_failed else top)
        if any_failed:
            ax.axhspan(top / 10, top * 10, color='#f3d9d9', lw=0)
        if failed:
            ax.text(0.5, top / 7, 'fails', fontsize=9, color='#8a1f1f', ha='center', va='bottom',
                    transform=ax.get_yaxis_transform())
        ax.set_title(t, fontsize=10)
        if span:
            ax.set_xticks([0, 0.5, 1], ['min', 'mid', 'max'])
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    fig.supxlabel(xlabel, fontsize=9)
    fig.supylabel('worst orthogonality error (eps)', fontsize=9)
    legend_above(fig, axes.flat[0], len(ops))
    save(fig, d, name)


def worst(rs):
    return max((v for v in map(finite_eps, rs) if v is not None), default=float('nan'))


def cfloat_precision(scale_rows, d):
    """Worst error within the clean band against precision, for the cfloats
    from 16 to 64 bits, with and without subnormals."""
    g = by_type(scale_rows)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.1), sharey=True, layout='constrained')
    for ax, variant, title in zip(axes, ('ieee', 'nosub'), ('with subnormals', 'without subnormals')):
        suffix = '>' if variant == 'ieee' else ',nosub>'
        types = [t for t in g if t.startswith('cfloat') and t.endswith(suffix)
                 and (variant == 'nosub' or t.count(',') == 1)
                 and 16 <= int(g[t][OPS[0]][0]['bits']) <= 64]
        for o in ROTATIONS:
            xs = [1 - math.log2(float(g[t][o][0]['eps'])) for t in types]
            color, ls = STYLE[o]
            ax.plot(xs, [worst(g[t][o]) for t in types], color=color, ls=ls, lw=1.5, marker='o', ms=3.5,
                    label=LABEL[o])
        ax.set_yscale('log')
        ax.set_title(title, fontsize=10)
        ax.set_xlabel('precision (bits)', fontsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    axes[0].set_ylabel('worst orthogonality error (eps)', fontsize=9)
    legend_above(fig, axes[0], 4)
    save(fig, d, 'report_cfloat_precision')


def width_panels(scale_rows, tail_rows, d):
    """Posit, takum and cfloat side by side: worst error against width, over
    the scale and the tail sweep."""
    scale, tail = by_type(scale_rows), by_type(tail_rows)
    fams = [('posit, es = 2', '#d62728', 'o', ['posit<%d,2>' % n for n in (8, 16, 32, 64)]),
            ('takum', '#1f77b4', 's', ['takum<%d>' % n for n in (8, 16, 32, 64)]),
            ('cfloat', '#7f7f7f', '^', ['cfloat<8,4>', 'cfloat<16,5>', 'cfloat<32,8>', 'cfloat<64,11>'])]
    ops = ['givens_safe_scaled', 'givens_pow2_scaled', 'householder_mtl5', 'householder_lapack_pow2']
    fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 2.9), sharey=True, layout='constrained')
    for ax, o in zip(axes, ops):
        for label, color, marker, types in fams:
            ax.plot([8, 16, 32, 64], [max(worst(scale[t][o]), worst(tail[t][o])) for t in types],
                    color=color, marker=marker, ms=4, lw=1.5, label=label)
        ax.set_xscale('log', base=2)
        ax.set_yscale('log')
        ax.set_xticks([8, 16, 32, 64], ['8', '16', '32', '64'])
        ax.set_title(('rotation,\n' if o in ROTATIONS else 'reflector,\n') + LABEL[o], fontsize=10)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    axes[0].set_ylabel('worst orthogonality error (eps)', fontsize=9)
    fig.supxlabel('width (bits)', fontsize=9)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_tapered_width')


def multi_component(scale_rows, d):
    """dd and qd against the exponent itself, where the low limbs run out."""
    g = by_type(scale_rows)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.2), sharey=True, layout='constrained')
    top = gross_level([r for t in ('dd', 'qd') for o in ROTATIONS for r in g[t][o]])
    for ax, t in zip(axes, ('dd', 'qd')):
        for o in ROTATIONS:
            rs = g[t][o]
            color, ls = STYLE[o]
            ys = [finite_eps(r) for r in rs]
            ax.plot([float(r['param']) for r in rs], [top if y is None else y for y in ys],
                    color=color, ls=ls, lw=1.5, label=LABEL[o])
        ax.set_yscale('log')
        ax.set_ylim(FLOOR / 2, top * 100)
        ax.axhspan(top / 100, top * 100, color='#f3d9d9', lw=0)
        ax.set_title(t, fontsize=10)
        ax.set_xlabel(r'exponent k, where $\|x\| = 2^k$', fontsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    axes[0].text(0.5, top / 60, 'fails', fontsize=9, color='#8a1f1f', ha='center',
                 transform=axes[0].get_yaxis_transform())
    axes[0].set_ylabel('worst orthogonality error (eps)', fontsize=9)
    legend_above(fig, axes[0], 4)
    save(fig, d, 'report_dd_qd')


def repeat_series(rows):
    g = defaultdict(list)
    for r in rows:
        g[(r['type'], r['operator'], r['mode'])].append(r)
    return g


def repeat_growth(rows, d):
    """Growth under repetition for a few types, with slopes k and sqrt(k)."""
    g = repeat_series(rows)
    types = [('float', '#1f77b4'), ('posit<32,2>', '#d62728'), ('takum<32>', '#e377c2'),
             ('lns<32,23>', '#9467bd'), ('fixpnt<32,16,sat>', '#8c564b'), ('dd', '#17becf')]
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 5.4), sharex='row', sharey=True, layout='constrained')
    for i, (mode, what) in enumerate((('power', 'one operator applied k times'),
                                      ('product', 'k operators accumulated'))):
        for ax, o in zip(axes[i], ('givens_pow2_scaled', 'householder_lapack_pow2')):
            for t, color in types:
                rs = g[(t, o, mode)]
                ax.plot([int(r['k']) for r in rs], [max(float(r['dev_max']) / float(r['eps']), FLOOR) for r in rs],
                        color=color, lw=1.5, label=t)
            ks = [int(r['k']) for r in rs]
            ax.plot(ks, ks, color='black', lw=0.9, ls=':', label='k')
            ax.plot(ks, [math.sqrt(k) for k in ks], color='black', lw=0.9, ls='--', label='sqrt(k)')
            ax.set_xscale('log', base=2)
            ax.set_yscale('log')
            ax.set_title(('rotation, ' if o in ROTATIONS else 'reflector, ') + LABEL[o] + ':\n' + what, fontsize=10)
            ax.set_xlabel('k', fontsize=9)
            ax.grid(axis='y', color='#eeeeee', lw=0.6)
    fig.supylabel('worst deviation (eps)', fontsize=9)
    legend_above(fig, axes[0][0], 4)
    save(fig, d, 'report_repeat_growth')


def repeat_overflow(rows, d):
    """What an overflowing repetition reports, per cfloat variant."""
    g = repeat_series(rows)
    cases = [('cfloat<8,4%s>', 'givens_pow2_scaled'), ('cfloat<8,5%s>', 'givens_pow2_scaled'),
             ('cfloat<16,5%s>', 'householder_mtl5')]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.0), sharey=True, layout='constrained')
    for ax, (pattern, o) in zip(axes, cases):
        for suffix, label, color, ls in (('', 'IEEE', '#1f77b4', '-'), (',maxexp', 'maxexp', '#2ca02c', '--'),
                                         (',sat', 'saturating', '#d62728', '-')):
            every = g[(pattern % suffix, o, 'power')]
            gone = [int(r['k']) for r in every if r['dev_max'] == 'nan']
            if gone:   # every trial overflowed: no deviation to draw
                ax.plot(gone, [0.97] * len(gone), ls='none', marker='^', ms=5, color=color,
                        transform=ax.get_xaxis_transform(), clip_on=False)
            rs = [r for r in every if r['dev_max'] != 'nan']
            xs = [int(r['k']) for r in rs]
            ys = [max(float(r['dev_max']) / float(r['eps']), FLOOR) for r in rs]
            ax.plot(xs, ys, color=color, ls=ls, lw=1.5, label=label)
            lost = [i for i, r in enumerate(rs) if int(r['nonfinite'])]
            ax.plot([xs[i] for i in lost], [ys[i] for i in lost], ls='none', marker='x', ms=5, color=color)
        ax.set_xscale('log', base=2)
        ax.set_yscale('log')
        ax.set_title(pattern % '' + '\n' + ('rotation, ' if o in ROTATIONS else 'reflector, ') + LABEL[o],
                     fontsize=10)
        ax.set_xlabel('k', fontsize=9)
        ax.grid(axis='y', color='#eeeeee', lw=0.6)
    axes[0].set_ylabel('worst deviation (eps)', fontsize=9)
    legend_above(fig, axes[0], 3)
    save(fig, d, 'report_repeat_overflow')


def report_figures(scale, tail, repeat, d):
    # They compare fixed types across families, so a run restricted with
    # --family cannot draw them; the per-family figures above still can.
    missing = {'ieee', 'posit', 'fixpnt', 'cfloat', 'lns', 'takum', 'dd', 'qd'} - {r['family'] for r in scale}
    if missing:
        print('skipped the report figures: no results for', ', '.join(sorted(missing)))
        return
    position = r'position of $\|x\|$ in the exponent range'
    outcome_bars(scale, d)
    span_bars(scale, ROTATIONS, 'report_rotation_range', d)
    span_bars(scale, REFLECTORS, 'report_reflector_range', d)
    sweep_panels(scale, SWEEP_TYPES, ROTATIONS, position, 'report_rotation_accuracy', d)
    sweep_panels(tail, TAIL_TYPES, REFLECTORS, r'j, where $x = (\pm 1, \pm 2^{-j})$', 'report_reflector_tail', d,
                 span=False)
    cfloat_precision(scale, d)
    width_panels(scale, tail, d)
    sweep_panels(scale, ['fixpnt<32,16,sat>', 'lns<32,23>'], REFLECTORS, position,
                 'report_fixpnt_lns_reflectors', d, cols=2)
    multi_component(scale, d)
    repeat_growth(repeat, d)
    repeat_overflow(repeat, d)


def main():
    rdir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'results')
    fdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'figures')
    os.makedirs(fdir, exist_ok=True)
    scale, tail, repeat = load(rdir, 'scale'), load(rdir, 'tail'), load(rdir, 'repeat')
    heatmap(scale, fdir)
    groups = [('ieee_posit_fixpnt', {'ieee', 'posit', 'fixpnt'}), ('cfloat', {'cfloat'}),
              ('lns_takum_dd_qd', {'lns', 'takum', 'dd', 'qd'})]
    for tag, fams in groups:
        family_panels(scale, fams, ROTATIONS, 'param', 'position of ||x|| in the exponent range (0 = denorm_min, 1 = max)',
                      'Scale sweep, rotations: worst orthogonality', 'scale_rotations_' + tag, fdir, True)
        family_panels(scale, fams, REFLECTORS, 'param', 'position of ||x|| in the exponent range (0 = denorm_min, 1 = max)',
                      'Scale sweep, reflectors: worst orthogonality', 'scale_reflectors_' + tag, fdir, True)
        family_panels(tail, fams, REFLECTORS, 'param', 'j, where x = (1, 2^-j)',
                      'Tail sweep, reflectors: worst orthogonality', 'tail_reflectors_' + tag, fdir)
    repeat_panels(repeat, fdir)
    label_mtl5(rdir)
    report_figures(scale, tail, repeat, fdir)


if __name__ == '__main__':
    main()
