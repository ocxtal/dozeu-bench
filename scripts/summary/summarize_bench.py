"""Summarize run_bench.py output into TSV tables.

usage: summarize_bench.py OUTDIR [--accuracy]

Writes OUTDIR/summary/{e2e,breakdown,accuracy}.tsv and prints them.
  e2e.tsv        median wall per config; map_s = e2e wall - load wall (index loading);
                 xdrop/gssw speedup per region x length x march
  breakdown.tsv  1-thread probe totals (median over reps): time in read mapping
                 (map_align_paired for pe, map_align_multi for se), pair consistency search
                 and rescue (pe), alignment calls, DP fill / scan / traceback, the
                 DP share of mapping, kernel speedups, cell throughput and the dozeu
                 per-call reference length distribution
  combined.tsv   e2e and kernel results in one row per config
  accuracy.tsv   vg gamcompare -r 100 against the simulated truth (first e2e rep)
"""
import collections, glob, json, os, re, statistics, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
READS = os.path.join(ROOT, 'bench', 'regions', 'reads')
VG = os.path.join(ROOT, 'vg', 'bin', 'vg')
RLEN = ['dz_rlen_1', 'dz_rlen_2_4', 'dz_rlen_5_8', 'dz_rlen_9_16', 'dz_rlen_17_32', 'dz_rlen_33_up']


def med(xs):
    return statistics.median(xs) if xs else float('nan')


def load_runs(outdir):
    runs = [json.loads(l) for l in open(os.path.join(outdir, 'runs.jsonl'))]
    ok = [r for r in runs if r['returncode'] == 0]
    bad = [r['label'] for r in runs if r['returncode'] != 0]
    if bad:
        print('failed runs:', len(bad), bad[:5], file=sys.stderr)
    return ok


def key(r):
    return (r.get('mode', 'pe'), r['region'], r['length'], r['march'], r['aligner'])


def probe_totals(path):
    tot = collections.Counter()
    for line in open(path):
        if line.startswith('#') or line.startswith('thread'):
            continue
        _, name, calls, sec = line.rstrip('\n').split('\t')
        tot[name + ':calls'] += int(calls)  # counters (gssw_cells, dz_*) store their value here
        tot[name] += float(sec)
    return tot


def write(path, header, rows):
    with open(path, 'w') as f:
        f.write('\t'.join(header) + '\n')
        for r in rows:
            f.write('\t'.join(x if isinstance(x, str) else ('%.4g' % x if isinstance(x, float) else str(x)) for x in r) + '\n')
    print('## ' + os.path.basename(path))
    print(open(path).read())


def e2e_table(runs, outdir):
    walls = collections.defaultdict(list)
    for r in runs:
        if r['phase'] in ('e2e', 'load'):
            walls[(r['phase'],) + key(r)].append(r['wall_s'])
    rows = []
    for k in sorted({k[1:] for k in walls if k[0] == 'e2e'}):
        e, l = med(walls[('e2e',) + k]), med(walls[('load',) + k])
        rows.append(list(k) + [len(walls[('e2e',) + k]), e, min(walls[('e2e',) + k]), max(walls[('e2e',) + k]), l, e - l])
    by = {tuple(r[:5]): r for r in rows}
    out = []
    for r in rows:
        if r[4] != 'xdrop':
            continue
        g = by.get(tuple(r[:4]) + ('gssw',))
        nh = by.get((r[0], r[1], r[2], 'nehalem', 'xdrop'))
        gn = by.get((r[0], r[1], r[2], 'nehalem', 'gssw'))
        nan = float('nan')
        out.append(r[:4] + [g[10] if g else nan, r[10], g[10] / r[10] if g else nan,
                            gn[10] / g[10] if gn and g else nan, nh[10] / r[10] if nh else nan,
                            r[6], g[6] if g else nan])
    write(os.path.join(outdir, 'summary', 'e2e_all.tsv'),
          ['mode', 'region', 'len', 'march', 'aligner', 'n', 'wall_med', 'wall_min', 'wall_max', 'load_med', 'map_s'], rows)
    write(os.path.join(outdir, 'summary', 'e2e.tsv'),
          ['mode', 'region', 'len', 'march', 'gssw_map_s', 'xdrop_map_s', 'speedup_xdrop_vs_gssw',
           'gssw_speedup_vs_nehalem', 'xdrop_speedup_vs_nehalem',
           'xdrop_wall', 'gssw_wall'], out)


def breakdown_table(runs, outdir):
    tots = collections.defaultdict(list)
    for r in runs:
        if r['phase'] == 'breakdown' and r.get('probe') and os.path.exists(r['probe']):
            tots[key(r)].append(probe_totals(r['probe']))

    def m(k, name):
        return med([t[name] for t in tots[k]])

    rows = []
    for k in sorted(k for k in tots if k[4] == 'xdrop'):
        g = k[:4] + ('gssw',)
        if g not in tots:
            continue
        top = 'map_align_paired' if k[0] == 'pe' else 'map_align_multi'
        g_multi, x_multi = m(g, top), m(k, top)
        g_fill, g_trace = m(g, 'gssw_fill'), m(g, 'gssw_trace')
        x_fill, x_scan, x_trace = m(k, 'dz_fill'), m(k, 'dz_scan'), m(k, 'dz_trace')
        x_dp = x_fill + x_scan
        calls = m(k, 'dz_fill:calls') + m(k, 'dz_scan:calls')
        cells = 8 * m(k, 'dz_cell_vectors:calls')
        hist = [m(k, h + ':calls') for h in RLEN]
        hsum = sum(hist) or 1
        rows.append(list(k[:4]) + [
            g_multi, x_multi, g_multi / x_multi,
            m(g, 'map_pair_consistent'), m(k, 'map_pair_consistent'), m(g, 'map_pair_rescue'), m(k, 'map_pair_rescue'),
            m(g, 'map_align_to_graph'), m(k, 'map_align_to_graph'),
            g_fill, x_fill, x_scan, g_fill / x_dp if x_dp else float('nan'),
            g_trace, x_trace, g_trace / x_trace if x_trace else float('nan'),
            (g_fill + g_trace) / g_multi, (x_dp + x_trace) / x_multi,
            1 / (1 - (x_dp + x_trace) / x_multi),
            m(g, 'gssw_cells:calls') / g_fill / 1e9 if g_fill else float('nan'),
            cells / x_dp / 1e9 if x_dp else float('nan'),
            m(g, 'gssw_cells:calls') / max(cells, 1),
            m(k, 'dz_fill_bases:calls') / calls if calls else float('nan'),
            calls / m(k, 'dz_align:calls') if m(k, 'dz_align:calls') else float('nan'),
        ] + [h / hsum for h in hist])
    write(os.path.join(outdir, 'summary', 'breakdown.tsv'),
          ['mode', 'region', 'len', 'march', 'gssw_map_s', 'xdrop_map_s', 'map_speedup',
           'gssw_pair_consistent_s', 'xdrop_pair_consistent_s', 'gssw_rescue_s', 'xdrop_rescue_s',
           'gssw_align_to_graph_s', 'xdrop_align_to_graph_s',
           'gssw_fill_s', 'dz_extend_s', 'dz_scan_s', 'fill_speedup',
           'gssw_trace_s', 'dz_trace_s', 'trace_speedup',
           'gssw_dp_share', 'xdrop_dp_share', 'xdrop_amdahl_limit',
           'gssw_gcells_per_s', 'dz_gcells_per_s', 'gssw_cells_per_dz_cell',
           'dz_ref_bases_per_call', 'dz_calls_per_alignment'] + ['frac_' + h[3:] for h in RLEN], rows)


def combined_table(outdir):
    """Join e2e and kernel results into one row per mode x region x length x march."""
    def rows(name):
        lines = [l.rstrip('\n').split('\t') for l in open(os.path.join(outdir, 'summary', name))]
        return {tuple(r[:4]): dict(zip(lines[0], r)) for r in lines[1:]}
    e2e, bd = rows('e2e.tsv'), rows('breakdown.tsv')
    cols = ['gssw_map_s', 'xdrop_map_s', 'speedup_xdrop_vs_gssw']
    kcols = ['fill_speedup', 'trace_speedup', 'gssw_cells_per_dz_cell', 'gssw_gcells_per_s', 'dz_gcells_per_s',
             'gssw_dp_share', 'xdrop_dp_share']
    out = []
    for k in sorted(e2e):
        if k in bd:
            out.append(list(k) + [e2e[k][c] for c in cols] + [bd[k][c] for c in kcols])
    write(os.path.join(outdir, 'summary', 'combined.tsv'),
          ['mode', 'region', 'len', 'march', 'e2e_gssw_map_s', 'e2e_xdrop_map_s', 'e2e_speedup'] + kcols, out)


def accuracy_table(runs, outdir):
    rows = []
    for r in sorted((r for r in runs if r['phase'] == 'e2e' and r.get('gam')), key=key):
        truth = os.path.join(READS, '%s.%d.truth.gam' % (r['region'], r['length']))
        # gamcompare: correct = within 100 bp of the true position
        p = subprocess.run([VG, 'gamcompare', '-r', '100', '-s', r['gam'], truth], stdout=subprocess.DEVNULL,
                           stderr=subprocess.PIPE)
        m = re.search(r'(\d+) reads correct, (\d+) reads eligible', p.stderr.decode())
        rows.append(list(key(r)) + ([int(m.group(1)), int(m.group(2)), int(m.group(1)) / int(m.group(2))] if m else ['', '', '']))
    write(os.path.join(outdir, 'summary', 'accuracy.tsv'), ['mode', 'region', 'len', 'march', 'aligner', 'correct', 'eligible', 'fraction'], rows)


def main():
    outdir = sys.argv[1]
    os.makedirs(os.path.join(outdir, 'summary'), exist_ok=True)
    runs = load_runs(outdir)
    e2e_table(runs, outdir)
    breakdown_table(runs, outdir)
    combined_table(outdir)
    if '--accuracy' in sys.argv:
        accuracy_table(runs, outdir)


if __name__ == '__main__':
    main()
