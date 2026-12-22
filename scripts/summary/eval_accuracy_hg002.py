"""Accuracy of the kept GAMs of a run_bench.py run on the HG002 ART reads, by MAPQ threshold.

usage: eval_accuracy_hg002.py OUTDIR READSDIR REGIONS_HG002.tsv

For every OUTDIR/gam/<label>.gam this runs vg gamcompare with the chromosome distance index
(bench/regions/hg002_dist) against READSDIR/<region>.<len>.truth.gam and keeps the per-read TSV in
OUTDIR/acc/<label>.tsv. A read is correct when the first and the last aligned bases of its
primary (top) alignment are each within RANGE bp, in the graph, of the first and the last aligned
bases of the truth; soft-clipped bases are not aligned bases, and unmapped reads count as incorrect.
The comparison is made by vg gamcompare on 1-bp alignments placed at these bases. Writes
  OUTDIR/summary/accuracy_hg002.tsv  per run: reads, correct, accuracy
  OUTDIR/summary/mapq_curve.tsv      per run and threshold t: reads with MAPQ > t, their fraction
                                     of all reads, and their accuracy
"""
import collections, concurrent.futures, json, os, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
VG = os.path.join(ROOT, 'vg', 'bin', 'vg')
DIST = os.path.join(ROOT, 'bench', 'regions', 'hg002_dist')
RANGE = 10
THRESHOLDS = [-1, 0, 1, 5, 10, 20, 30, 40, 50, 59]


def ends(gam, out):
    """Writes to OUT, for every alignment of GAM, two 1-bp alignments <name>/s and <name>/e at the
    graph positions of its first and last aligned bases (without a path for an unaligned read)."""
    view = subprocess.Popen([VG, 'view', '-aj', gam], stdout=subprocess.PIPE)
    with open(out + '.tmp', 'wb') as f:
        pack = subprocess.Popen([VG, 'view', '-JaG', '-'], stdin=subprocess.PIPE, stdout=f)
        for line in view.stdout:
            a = json.loads(line)
            graph = lambda m: sum(int(e.get('from_length', 0)) for e in m['edit'])
            ms = [m for m in a.get('path', {}).get('mapping', []) if graph(m)]
            for tag, m in (('s', ms[0] if ms else None), ('e', ms[-1] if ms else None)):
                rec = {'name': a['name'] + '/' + tag, 'sequence': 'N', 'mapping_quality': a.get('mapping_quality', 0)}
                if m:
                    pos = dict(m['position'])
                    if tag == 'e':
                        pos['offset'] = str(int(pos.get('offset', 0)) + graph(m) - 1)
                    rec['path'] = {'mapping': [{'position': pos, 'edit': [{'from_length': 1, 'to_length': 1}], 'rank': '1'}]}
                pack.stdin.write((json.dumps(rec) + '\n').encode())
        pack.stdin.close()
        assert view.wait() == 0 and pack.wait() == 0
    os.rename(out + '.tmp', out)


def compare(outdir, readsdir, chroms, label):
    out = os.path.join(outdir, 'acc', label + '.tsv')
    if not os.path.exists(out):
        _, mode, region, length = label.split('.')[:4]
        e = os.path.join(outdir, 'acc', label + '.ends.gam')
        ends(os.path.join(outdir, 'gam', label + '.gam'), e)
        r = subprocess.run([VG, 'gamcompare', '-t', '4', '-d', os.path.join(DIST, chroms[region] + '.dist'),
                            '-r', str(RANGE), '-T', e, os.path.join(outdir, 'acc', '%s.%s.truth.ends.gam' % (region, length))],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True)
        os.remove(e)
        ok, mq, order = collections.Counter(), {}, []
        for line in r.stdout.decode().splitlines()[1:]:
            f = line.split('\t')
            name = f[3].rsplit('/', 1)[0]
            if name not in mq:
                order.append(name)
            ok[name] += f[0] == '1'
            mq[name] = f[1]
        with open(out + '.tmp', 'w') as f:
            f.write('correct\tmq\tread\n')
            for name in order:
                f.write('%d\t%s\t%s\n' % (ok[name] == 2, mq[name], name))
        os.rename(out + '.tmp', out)
    return label, out


def main():
    outdir, readsdir, regions = sys.argv[1:4]
    chroms = {}
    for line in open(regions):
        if not line.startswith('#') and line.strip():
            chroms.setdefault(line.split()[0], line.split()[1])
    os.makedirs(os.path.join(outdir, 'acc'), exist_ok=True)
    os.makedirs(os.path.join(outdir, 'summary'), exist_ok=True)
    labels = sorted(f[:-4] for f in os.listdir(os.path.join(outdir, 'gam')) if f.endswith('.gam'))
    truths = [os.path.join(outdir, 'acc', base + '.truth.ends.gam')
              for base in sorted(set('.'.join(l.split('.')[2:4]) for l in labels))]
    for t in truths:
        ends(os.path.join(readsdir, os.path.basename(t)[:-len('.ends.gam')] + '.gam'), t)
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        results = list(ex.map(lambda l: compare(outdir, readsdir, chroms, l), labels))
    for t in truths:
        os.remove(t)
    head = ['mode', 'region', 'len', 'march', 'aligner']
    with open(os.path.join(outdir, 'summary', 'accuracy_hg002.tsv'), 'w') as acc, \
            open(os.path.join(outdir, 'summary', 'mapq_curve.tsv'), 'w') as curve:
        acc.write('\t'.join(head + ['reads', 'correct', 'accuracy', 'mapq0_frac']) + '\n')
        curve.write('\t'.join(head + ['mapq_gt', 'reads', 'frac_reads', 'accuracy']) + '\n')
        for label, path in results:
            key = label.split('.')[1:6]
            by_mq = collections.Counter()
            ok_by_mq = collections.Counter()
            for line in list(open(path))[1:]:
                correct, mq = line.split('\t')[:2]
                by_mq[int(mq)] += 1
                ok_by_mq[int(mq)] += correct == '1'
            n, ok = sum(by_mq.values()), sum(ok_by_mq.values())
            acc.write('\t'.join(key + [str(n), str(ok), '%.5f' % (ok / n), '%.5f' % (by_mq[0] / n)]) + '\n')
            for t in THRESHOLDS:
                k = sum(v for mq, v in by_mq.items() if mq > t)
                kok = sum(v for mq, v in ok_by_mq.items() if mq > t)
                curve.write('\t'.join(key + [str(t), str(k), '%.5f' % (k / n), '%.5f' % (kok / k) if k else 'nan']) + '\n')
    print(open(os.path.join(outdir, 'summary', 'accuracy_hg002.tsv')).read())


if __name__ == '__main__':
    main()
