"""Summary tables of the kernel comparison.

usage: kcmp_summarize.py OUTDIR

Reads OUTDIR/record.jsonl, OUTDIR/runs.jsonl and OUTDIR/results/*.tsv and writes to OUTDIR/summary/:
  problems.tsv  one line per region and read length: reads, recorded problems (X-drop alignment
                calls of vg map with a seed), problems with a base other than A, C, G, T
                (left out below: the kernels score N differently), and the mean nodes, graph bases
                and query bases of a problem
  kcmp.tsv      one line per region, read length and kernel
    fill_ns_per_base, trace_ns_per_base   time inside the DP fill and the traceback of the kernel,
                summed over the problems, / graph bases of the problems (the same for every kernel)
    columns     graph positions at which the kernel filled a DP column (NA: POASTA, an A* search)
    fill_ns_per_column, trace_ns_per_column   the same times / columns, the unit of the main text
    found       fraction of the problems for which the kernel returned an alignment
    anchored    fraction whose alignment starts at the start position with the first query base
    eq, lt, gt  fraction whose rescored score is equal to, lower than and higher than the baseline
                (gssw). gt happens only for alignments that are not anchored.
    mean_loss   mean of max(0, baseline - score) over all problems
  check.tsv     not a result: the time of the whole call and what remains of it after the fill and
                the traceback (the glue code of the harness and the per-call setup of the kernel),
                per graph base, to check the breakdown.
  kcmp.md       kcmp.tsv as one table per read length
The baseline is checked against the scalar DP (kernel ref): every problem must have the same score.
"""
import json, os, sys

KERNELS = ['dozeu', 'gssw', 'abpoa.avx2', 'abpoa.sse41', 'spoa.avx2', 'spoa.sse41', 'graphaligner', 'poasta']


def without_n(path):
    """For each problem, whether its query and graph consist of A, C, G and T only."""
    keep = []
    for line in open(path):
        if line[0] == 'P':
            keep.append(True)
        elif line[0] in 'QN' and line[2:-1].strip('ACGT'):
            keep[-1] = False
    return keep


def load(path):
    """(bases, call_ns, fill_ns, trace_ns, columns, found, score, valid, anchored) per problem."""
    rows = []
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        rows.append((int(f[4]), float(f[6]), float(f[7]), float(f[8]), int(f[9]), f[10] == '1', int(f[12]),
                     f[13] == '1', f[14] == '1'))
    return rows


def fmt(v):
    return 'NA' if v is None else '%.4g' % v if isinstance(v, float) else str(v)


def main():
    d = sys.argv[1]
    os.makedirs(os.path.join(d, 'summary'), exist_ok=True)
    records = {}
    for line in open(os.path.join(d, 'record.jsonl')):
        r = json.loads(line)
        if r['returncode'] == 0:
            records[r['label']] = r
    runs = {}
    for line in open(os.path.join(d, 'runs.jsonl')):
        r = json.loads(line)
        if r['returncode'] == 0:
            runs[(r['problems_label'], r['kernel'])] = r
    order = sorted(records.values(), key=lambda r: (r['length'], r['region']))
    table, check, keeps = [], [], {}
    for rec in order:
        label = rec['label']
        keep = keeps[label] = without_n(rec['problems_file'])

        def kept(path):
            rows = load(path)
            if len(rows) != len(keep):
                sys.exit('%s: %d results for %d problems' % (path, len(rows), len(keep)))
            return [r for r, k in zip(rows, keep) if k]

        if (label, 'gssw') not in runs:
            continue
        base = kept(runs[(label, 'gssw')]['result'])
        if (label, 'ref') in runs:
            bad = sum(1 for b, r in zip(base, kept(runs[(label, 'ref')]['result'])) if b[6] != r[6])
            if bad:
                sys.exit('%s: the baseline differs from the scalar DP in %d problems' % (label, bad))
        n, bases = len(base), sum(b[0] for b in base)
        for kernel in KERNELS:
            if (label, kernel) not in runs:
                continue
            rows = kept(runs[(label, kernel)]['result'])
            if any(not r[7] for r in rows):
                sys.exit('%s %s: invalid alignments' % (label, kernel))
            call, fill, trace = (sum(r[i] for r in rows) for i in (1, 2, 3))
            columns = sum(r[4] for r in rows) or None
            table.append(dict(
                region=rec['region'], length=rec['length'], kernel=kernel, problems=n, bases=bases,
                fill_ns_per_base=fill / bases, trace_ns_per_base=trace / bases, columns=columns,
                fill_ns_per_column=fill / columns if columns else None,
                trace_ns_per_column=trace / columns if columns else None,
                found=sum(r[5] for r in rows) / n, anchored=sum(r[8] for r in rows) / n,
                eq=sum(r[6] == b[6] for r, b in zip(rows, base)) / n,
                lt=sum(r[6] < b[6] for r, b in zip(rows, base)) / n,
                gt=sum(r[6] > b[6] for r, b in zip(rows, base)) / n,
                mean_loss=sum(max(0, b[6] - r[6]) for r, b in zip(rows, base)) / n))
            check.append(dict(region=rec['region'], length=rec['length'], kernel=kernel,
                              call_ns_per_base=call / bases, fill_ns_per_base=fill / bases,
                              trace_ns_per_base=trace / bases, rest_ns_per_base=(call - fill - trace) / bases,
                              fill_and_trace_exceed_call=sum(r[2] + r[3] > r[1] for r in rows)))

    with open(os.path.join(d, 'summary', 'problems.tsv'), 'w') as out:
        out.write('region\tlength\treads\tproblems\twith_n\tmean_nodes\tmean_bases\tmean_query\tmax_bases\n')
        for r in order:
            n = r['problems']
            out.write('%s\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.1f\t%d\n' % (
                r['region'], r['length'], r['reads'], n,
                keeps[r['label']].count(False), r['nodes'] / n, r['bases'] / n, r['query_bases'] / n, r['max_bases']))
    for name, rows in (('kcmp.tsv', table), ('check.tsv', check)):
        with open(os.path.join(d, 'summary', name), 'w') as out:
            if rows:
                out.write('\t'.join(rows[0]) + '\n')
            for row in rows:
                out.write('\t'.join(fmt(v) for v in row.values()) + '\n')
    with open(os.path.join(d, 'summary', 'kcmp.md'), 'w') as out:
        for length in sorted(set(r['length'] for r in table)):
            out.write('### %d bp\n\n| region | kernel | fill (ns/base) | traceback (ns/base) | fill (ns/column) | '
                      'traceback (ns/column) | anchored (%%) | = baseline (%%) | < baseline (%%) | > baseline (%%) '
                      '| mean loss |\n|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|\n' % length)
            for r in table:
                if r['length'] == length:
                    per_column = ['NA' if r[k] is None else '%.1f' % r[k] for k in ('fill_ns_per_column', 'trace_ns_per_column')]
                    out.write('| %s | %s | %.1f | %.1f | %s | %s | %.1f | %.2f | %.2f | %.2f | %.3f |\n' % (
                        r['region'], r['kernel'], r['fill_ns_per_base'], r['trace_ns_per_base'], per_column[0],
                        per_column[1], 100 * r['anchored'], 100 * r['eq'], 100 * r['lt'], 100 * r['gt'], r['mean_loss']))
            out.write('\n')


if __name__ == '__main__':
    main()
