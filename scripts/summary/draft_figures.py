"""Numbers and figures for the Results draft from one run_bench.py run (PE, gssw and xdrop variants).

usage: draft_figures.py OUTDIR [BASEDIR]

Needs OUTDIR/runs.jsonl (breakdown for gssw and xdrop; e2e and load for gssw and xdrop) and
OUTDIR/summary/accuracy_hg002.tsv (eval_accuracy_hg002.py). Medians over reps.
Writes OUTDIR/summary/draft.tsv (gssw vs xdrop), draft_qa.tsv (gssw_qa vs xdrop_qa, the same
columns, when both have a breakdown) and draft_accuracy.tsv, and fig_kernel.svg, fig_time.svg,
fig_accuracy.svg (gssw vs xdrop). With BASEDIR, an earlier run with the same layout, also writes
OUTDIR/summary/compare.tsv: per region x len x aligner, the e2e time, the breakdown mapping time
per read and the correct reads of both runs.

Breakdown (1 thread, probe build), per region x len x aligner:
  kernel     DP + traceback: gssw_fill + gssw_trace, or dz_fill + dz_scan + dz_trace
  interface  rest of the aligner call: gssw_align - kernel (graph conversion, result conversion,
             topological order), or dz_align + dz_order - kernel (topological order,
             extension calls, result conversion).
             GSSW calls made in an X-drop run are added to the X-drop run's kernel and interface
             and reported separately as gssw_in_xdrop_s.
  other      map_align_paired - (gssw_align + dz_align)
Times per read (*_us_read, us): the time over the reads of the breakdown input (the -f file of the
run; both mates of a pair are counted).
dz_cells_per_pos is 8 * dz_cell_vectors / dz_fill_columns, the query positions computed per filled
column (dz_fill_columns: the columns filled by dz_extend and dz_scan, once per pass). Runs measured
before the counter existed have no value; the script stops on them.
kernel_speedup and step_speedup are the ratios of kernel and of kernel + interface (the alignment step)
time per read.
Shares of the mapping time saved per read (GSSW minus X-drop, breakdown): saved_kernel_frac and
saved_iface_frac are the differences of kernel and interface per read over the difference of
mapping time per read. They can be negative or exceed 1 when another part takes
longer with X-drop.
e2e (fix build, no probes; threads as in the run): wall - load wall. e2e_pred is the GSSW e2e time with only the
kernel and interface share of its breakdown replaced by X-drop's (other kept as in GSSW).
"""
import collections, os, statistics, sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from summarize_bench import load_runs, probe_totals, write  # noqa: E402

REGIONS = [('A_ctrl_chr6', 'Control'), ('B_MHC', 'MHC'), ('D_SMN', 'SMN')]
LENS = [100, 150, 250]
COLOR = {'gssw': '#7f7f7f', 'xdrop': '#1f77b4'}
LABEL = {'gssw': 'GSSW', 'xdrop': 'dozeu'}


def med(xs):
    return statistics.median(xs) if xs else float('nan')


READS = {}


def input_reads(r):
    """Reads in the input of run R (the -f file of vg map, FASTQ; both mates of a pair counted)."""
    cmd = r['cmd'].split()
    path = cmd[cmd.index('-f') + 1]
    if path not in READS:
        with open(path) as f:
            READS[path] = sum(1 for _ in f) // 4
    return READS[path]


def breakdown(runs):
    tots = collections.defaultdict(list)
    reads = {}
    for r in runs:
        if r['phase'] == 'breakdown' and r['mode'] == 'pe':
            k = (r['region'], r['length'], r['aligner'])
            tots[k].append(probe_totals(r['probe']))
            reads[k] = input_reads(r)
    out = {}
    for k, ts in tots.items():
        def m(name):
            return med([t[name] for t in ts])
        if not k[2].startswith('gssw') and not all(t['dz_fill_columns:calls'] for t in ts):
            sys.exit('%s: no dz_fill_columns counter in the probe output' % (k,))
        g_kernel = m('gssw_fill') + m('gssw_trace')
        g_iface = m('gssw_align') - g_kernel
        d = dict(reads=reads[k], map_s=m('map_align_paired'))
        if k[2].startswith('gssw'):
            d.update(calls=m('gssw_align:calls'), kernel=g_kernel, iface=g_iface, fill=m('gssw_fill'),
                     cells=m('gssw_cells:calls'), in_xdrop=0.0)
            d['node_len'] = d['cells'] / k[1]  # total node length over calls (cells = node length x read length)
            d['gcups'] = d['cells'] / d['fill'] / 1e9
        else:
            dz_kernel = m('dz_fill') + m('dz_scan') + m('dz_trace')
            d.update(calls=m('dz_align:calls'), dz_kernel=dz_kernel, dz_iface=m('dz_align') + m('dz_order') - dz_kernel, dz_order=m('dz_order'),
                     kernel=dz_kernel + g_kernel, iface=m('dz_align') + m('dz_order') - dz_kernel + g_iface,
                     fill=m('dz_fill') + m('dz_scan'), in_xdrop=m('gssw_align'),
                     gssw_calls=m('gssw_align:calls'))
            d['gcups'] = 8 * m('dz_cell_vectors:calls') / d['fill'] / 1e9
            d['cells_per_pos'] = 8 * m('dz_cell_vectors:calls') / m('dz_fill_columns:calls')
        d['us_read'] = (d['kernel'] if k[2].startswith('gssw') else d['dz_kernel']) / d['reads'] * 1e6
        d['other'] = d['map_s'] - d['kernel'] - d['iface']
        out[k] = d
    return out


def e2e(runs):
    w = collections.defaultdict(list)
    for r in runs:
        if r['mode'] == 'pe' and r['phase'] in ('e2e', 'load'):
            w[(r['phase'], r['region'], r['length'], r['aligner'])].append(r['wall_s'])
    return {k[1:]: med(v) - med(w[('load',) + k[1:]]) for k, v in w.items()
            if k[0] == 'e2e' and w[('load',) + k[1:]]}


def accuracy(outdir):
    """(region, len, aligner) -> (reads, correct reads, accuracy)"""
    out = {}
    for l in list(open(os.path.join(outdir, 'summary', 'accuracy_hg002.tsv')))[1:]:
        mode, region, length, march, aligner, n, ok, acc, _ = l.split('\t')
        if mode == 'pe':
            out[(region, int(length), aligner)] = (int(n), int(ok), float(acc))
    return out


def per_read(d, part):
    """Microseconds per read."""
    return d[part] / d['reads'] * 1e6


def compare(outdir, basedir):
    """Rows of compare.tsv: the same configuration in BASEDIR and OUTDIR."""
    runs = {d: load_runs(d) for d in (basedir, outdir)}
    B = {d: breakdown(r) for d, r in runs.items()}
    E = {d: e2e(r) for d, r in runs.items()}
    A = {d: accuracy(d) for d in (basedir, outdir)}
    nan = float('nan')
    rows = []
    for k in sorted(set(E[basedir]) & set(E[outdir]), key=lambda k: ([r for r, _ in REGIONS].index(k[0]), k[1], k[2])):
        b0, b1 = B[basedir].get(k), B[outdir].get(k)
        a0, a1 = A[basedir].get(k, (0, nan, nan)), A[outdir].get(k, (0, nan, nan))
        rows.append(list(k) + [
            E[basedir][k], E[outdir][k], E[outdir][k] / E[basedir][k],
            per_read(b0, 'map_s') if b0 else nan, per_read(b1, 'map_s') if b1 else nan,
            a1[0], a0[1], a1[1], a1[1] - a0[1]])
    return rows


def draft_rows(B, E, keys, ga, xa):
    """Rows of draft.tsv for the GSSW aligner GA against the X-drop aligner XA."""
    rows = []
    for k in keys:
        g, x = B[k + (ga,)], B[k + (xa,)]
        eg, ex = E.get(k + (ga,), float('nan')), E.get(k + (xa,), float('nan'))
        frac_kept = (g['other'] + x['kernel'] + x['iface']) / g['map_s']
        saved = per_read(g, 'map_s') - per_read(x, 'map_s')
        shares = [(per_read(g, part) - per_read(x, part)) / saved for part in ('kernel', 'iface')]
        step = (g['us_read'] + per_read(g, 'iface')) / (x['us_read'] + per_read(x, 'dz_iface'))
        rows.append(list(k) + [
            g['us_read'], x['us_read'], g['us_read'] / x['us_read'], g['gcups'], x['gcups'], x['cells_per_pos'],
            g['node_len'] / g['calls'], per_read(g, 'iface'), per_read(x, 'dz_iface'),
            x['dz_iface'] / x['dz_kernel'], x['in_xdrop'] / x['map_s'],
            g['kernel'] / g['map_s'], g['iface'] / g['map_s'], g['other'] / g['map_s'],
            x['kernel'] / x['map_s'], x['iface'] / x['map_s'], x['other'] / x['map_s'],
            per_read(g, 'map_s'), per_read(x, 'map_s'), g['other'] / x['other'],
            eg, ex, eg / ex, 1 / frac_kept] + shares + [step])
    return rows


def main():
    outdir = sys.argv[1]
    sdir = os.path.join(outdir, 'summary')
    runs = load_runs(outdir)
    B, E, A = breakdown(runs), e2e(runs), accuracy(outdir)
    keys = [(r, n) for r, _ in REGIONS for n in LENS if (r, n, 'gssw') in B and (r, n, 'xdrop') in B]

    header = ['region', 'len', 'gssw_us_read', 'dz_us_read', 'kernel_speedup', 'gssw_gcups', 'dz_gcups', 'dz_cells_per_pos',
              'gssw_subgraph_bp', 'gssw_iface_us_read', 'dz_iface_us_read',
              'dz_iface_over_kernel', 'gssw_in_xdrop_frac', 'g_kernel_frac', 'g_iface_frac', 'g_other_frac',
              'x_kernel_frac', 'x_iface_frac', 'x_other_frac', 'g_map_us_read', 'x_map_us_read', 'other_ratio_g_x',
              'e2e_gssw_s', 'e2e_xdrop_s', 'e2e_speedup', 'e2e_speedup_kernel_iface_only',
              'saved_kernel_frac', 'saved_iface_frac', 'step_speedup']
    write(os.path.join(sdir, 'draft.tsv'), header, draft_rows(B, E, keys, 'gssw', 'xdrop'))
    qa_keys = [(r, n) for r, _ in REGIONS for n in LENS if (r, n, 'gssw_qa') in B and (r, n, 'xdrop_qa') in B]
    if qa_keys:
        write(os.path.join(sdir, 'draft_qa.tsv'), header, draft_rows(B, E, qa_keys, 'gssw_qa', 'xdrop_qa'))

    variants = [v for v in ['gssw', 'xdrop', 'xdrop_g60', 'xdrop_g80', 'gssw_qa', 'xdrop_qa', 'xdrop_g60_qa', 'xdrop_g80_qa']
                if any(k[2] == v for k in A)]
    acc_rows = [list(k) + [A.get(k + (v,), (0, 0, float('nan')))[2] for v in variants] for k in keys]
    write(os.path.join(sdir, 'draft_accuracy.tsv'), ['region', 'len'] + variants, acc_rows)

    if len(sys.argv) > 2:
        write(os.path.join(sdir, 'compare.tsv'),
              ['region', 'len', 'aligner', 'base_e2e_s', 'e2e_s', 'e2e_ratio', 'base_map_us_read', 'map_us_read',
               'reads', 'base_correct', 'correct', 'correct_diff'],
              compare(outdir, sys.argv[2]))

    xt = ['%s\n%d' % (dict(REGIONS)[r], n) for r, n in keys]
    pos = range(len(keys))

    # kernel time per read
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    for i, al in enumerate(('gssw', 'xdrop')):
        ax.bar([p + (i - 0.5) * 0.38 for p in pos], [B[k + (al,)]['us_read'] for k in keys], 0.38,
               color=COLOR[al], label=LABEL[al])
    for p, k in zip(pos, keys):
        ax.text(p, B[k + ('gssw',)]['us_read'] * 1.03, '%.1f×' % (B[k + ('gssw',)]['us_read'] / B[k + ('xdrop',)]['us_read']),
                ha='center', va='bottom', fontsize=7)
    ax.set_xticks(list(pos), xt, fontsize=8)
    ax.set_ylabel('Kernel time per read (µs)')
    ax.legend(frameon=False, fontsize=8)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(sdir, 'fig_kernel.' + ext), dpi=150)

    # mapping time per read, split into kernel, interface and the rest of vg map (1 thread)
    parts = [('kernel', 'Kernel (DP + traceback)', 1.0), ('iface', 'Aligner interface', 0.55), ('other', 'Rest of vg map', 0.2)]
    fig, axes = plt.subplots(1, len(REGIONS), figsize=(7.5, 3.0))
    for ax, (region, name) in zip(axes, REGIONS):
        ks = [k for k in keys if k[0] == region]
        xs, ticks = [], []
        for j, k in enumerate(ks):
            for i, al in enumerate(('gssw', 'xdrop')):
                d = B[k + (al,)]
                x0 = j * 2.6 + i
                bottom = 0.0
                for part, plabel, alpha in parts:
                    v = per_read(d, part) / 1e3
                    ax.bar(x0, v, 0.85, bottom=bottom, color=COLOR[al], alpha=alpha,
                           label=plabel if (region, j, i) == (REGIONS[0][0], 0, 1) else None)
                    bottom += v
            ticks.append((j * 2.6 + 0.5, '%d' % k[1]))
        ax.set_xticks([t for t, _ in ticks], [l for _, l in ticks], fontsize=8)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel('Read length (bp); left GSSW, right dozeu', fontsize=7)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylabel('Mapping time per read (ms)')
    axes[0].legend(frameon=False, fontsize=7, loc='upper left')
    fig.tight_layout()
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(sdir, 'fig_time.' + ext), dpi=150)

    # accuracy difference from GSSW
    fig, ax = plt.subplots(figsize=(6.5, 3.0))
    show = [('xdrop', 'dozeu, max gap 40 (default)'), ('xdrop_g60', 'dozeu, max gap 60'),
            ('xdrop_g80', 'dozeu, max gap 80'), ('xdrop_qa', 'dozeu, quality-adjusted (vs GSSW quality-adjusted)')]
    show = [(v, lab) for v, lab in show if v in variants]
    wd = 0.2
    for i, (v, lab) in enumerate(show):
        base = 'gssw_qa' if v.endswith('_qa') else 'gssw'
        ax.bar([p + (i - (len(show) - 1) / 2) * wd for p in pos], [100 * (A.get(k + (v,), (0, 0, float('nan')))[2] - A.get(k + (base,), (0, 0, float('nan')))[2]) for k in keys],
               wd, label=lab)
    ax.axhline(0, color='black', lw=0.6)
    ax.set_xticks(list(pos), xt, fontsize=8)
    ax.set_ylabel('Accuracy − GSSW (points)')
    ax.legend(frameon=False, fontsize=7)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(sdir, 'fig_accuracy.' + ext), dpi=150)


if __name__ == '__main__':
    main()
