"""Record the alignment problems of the kernel comparison from vg map.

usage: kcmp_record.py OUTDIR --build-tag TAG [--regions A_ctrl_chr6,B_MHC,D_SMN] [--lengths 100,150,250]
                      [--reads-dir DIR] [--regions-tsv TSV] [--reads c1.fq] [--cpus 2,10]

Runs vg-native-kcmp-TAG (the build of the kcmp branch of vg) as vg map --xdrop-alignment on
<region>.<len>.<reads>, single-end (the interleaved FASTQ without -i, so both mates are mapped as
independent reads) with 1 thread, and VG_KCMP_RECORD set. The build writes one problem at every
call of the X-drop alignment that has a seed, at the point where the downward extension starts
(DozeuInterface::record_problem; format in scripts/kcmp/problem.h).
Results: OUTDIR/problems/<region>.<len>.txt and one line per run in OUTDIR/record.jsonl with the
number of problems, their nodes, bases and query bases.
Runs already in record.jsonl are skipped.
"""
import argparse, json, os, queue, subprocess, threading, time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
BIN = os.path.join(ROOT, 'bench', 'bin')
INDEX = os.path.join(ROOT, 'data', 'hprc-release2', 'map-index', 'haplotype-aware')
LOCK = threading.Lock()


def region_chroms(tsv):
    out = {}
    for line in open(tsv):
        if not line.startswith('#') and line.strip():
            region, chrom = line.split('\t')[:2]
            out[region] = chrom
    return out


def problem_stats(path):
    s = dict(problems=0, nodes=0, bases=0, query_bases=0, max_bases=0)
    bases = 0
    with open(path) as f:
        for line in f:
            if line[0] == 'P':
                s['max_bases'] = max(s['max_bases'], bases)
                bases = 0
                s['problems'] += 1
            elif line[0] == 'N':
                s['nodes'] += 1
                bases += len(line) - 3
                s['bases'] += len(line) - 3
            elif line[0] == 'Q':
                s['query_bases'] += len(line) - 3
    s['max_bases'] = max(s['max_bases'], bases)
    return s


def record(a, region, chrom, length, cpu):
    label = '%s.%d' % (region, length)
    reads = os.path.join(a.reads_dir, '%s.%s' % (label, a.reads))
    out = os.path.join(a.outdir, 'problems', label + '.txt')
    vg = os.path.join(BIN, 'vg-native-kcmp-' + a.build_tag)
    idx = os.path.join(INDEX, chrom)
    cmd = ['taskset', '-c', str(cpu), vg, 'map', '-x', idx + '.xg', '-g', idx + '.gcsa', '-f', reads, '-t', '1',
           '--xdrop-alignment']
    env = dict(os.environ, VG_KCMP_RECORD=out)
    t0 = time.perf_counter()
    with open(os.devnull, 'wb') as null:
        r = subprocess.run(cmd, stdout=null, stderr=subprocess.PIPE, env=env)
    rec = dict(label=label, region=region, chrom=chrom, length=length, cmd=' '.join(cmd), problems_file=out,
               cpu=cpu, returncode=r.returncode, wall_s=time.perf_counter() - t0,
               time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if r.returncode:
        rec['stderr_tail'] = r.stderr.decode(errors='replace')[-1000:]
    else:
        rec['reads'] = sum(1 for _ in open(reads)) // 4
        rec.update(problem_stats(out))
    with LOCK:
        with open(os.path.join(a.outdir, 'record.jsonl'), 'a') as f:
            f.write(json.dumps(rec) + '\n')
        print('%-20s rc=%d wall=%.1f problems=%s' % (label, r.returncode, rec['wall_s'], rec.get('problems')),
              flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir')
    ap.add_argument('--build-tag', required=True)
    ap.add_argument('--regions', default='A_ctrl_chr6,B_MHC,D_SMN')
    ap.add_argument('--lengths', default='100,150,250')
    ap.add_argument('--reads-dir', default=os.path.join(ROOT, 'bench', 'regions', 'hg002_reads'))
    ap.add_argument('--regions-tsv', default=os.path.join(ROOT, 'scripts', 'regions', 'regions_hg002.tsv'))
    ap.add_argument('--reads', default='c1.fq', help='suffix of the read file after <region>.<len>.')
    ap.add_argument('--cpus', default='2,10')
    a = ap.parse_args()
    os.makedirs(os.path.join(a.outdir, 'problems'), exist_ok=True)
    chroms = region_chroms(a.regions_tsv)
    path = os.path.join(a.outdir, 'record.jsonl')
    done = set()
    if os.path.exists(path):
        done = {json.loads(l)['label'] for l in open(path) if json.loads(l)['returncode'] == 0}
    q = queue.Queue()
    for region in a.regions.split(','):
        for length in a.lengths.split(','):
            if '%s.%s' % (region, length) not in done:
                q.put((region, chroms[region], int(length)))

    def work(cpu):
        while True:
            try:
                job = q.get_nowait()
            except queue.Empty:
                return
            record(a, *job, cpu)

    workers = [threading.Thread(target=work, args=(int(c),)) for c in a.cpus.split(',')]
    for w in workers:
        w.start()
    for w in workers:
        w.join()


if __name__ == '__main__':
    main()
