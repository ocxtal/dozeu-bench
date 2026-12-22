"""Run the GSSW vs dozeu (X-drop) benchmark matrix inside vg map.

usage: run_bench.py OUTDIR [--phase e2e|breakdown|load|all] [--reps N] [--dry-run]
                     [--regions A_bg,B_MHC] [--lengths 100,150] [--marches ...] [--modes pe,se]
                     [--aligners gssw,xdrop,xdrop_g60] [--e2e-reads small.fq] [--breakdown-reads tiny.fq]
                     [--reads-dir DIR] [--regions-tsv TSV] [--build-tag TAG] [--cpus 2,10]

Configurations: region (regions.tsv) x read length x -march build x aligner x mode.
Modes: pe = interleaved paired-end (vg map -i -f); se = the same FASTQ without -i,
so both mates are mapped as independent single-end reads.
  e2e        fix build, 16 threads on cores 0-15, full read set (100k pairs)
  load       fix build, 16 threads, first pair only (index loading baseline)
  breakdown  probe build, 1 thread on CPU 2, small read set (~20k pairs), VG_PROBE output
--e2e-reads/--breakdown-reads replace a phase's read set (suffix after <region>.<len>.);
tiny.fq is generated on demand as every 10th pair of small.fq.
--build-tag TAG runs the binaries vg-<march>-fix-TAG / vg-<march>-probe-TAG instead of -fix / -probe.
--reads-dir/--regions-tsv switch to another read set (default: the old chunk reads); the regions
TSV only needs region and chromosome in its first two columns.
GAM input is not used
because vg map -G runs single-threaded in vg v1.77.0.
Each repetition runs every configuration once in a seeded random order.
--cpus C1,C2,... runs every phase with 1 thread instead, one run at a time on each listed CPU in
parallel: each repetition puts all phases and configurations in one seeded random queue that the
CPUs take runs from. Each run records its cpu; cpuinfo_avg_freq of the listed CPUs and the run on
each are sampled every second into OUTDIR/freq.<time>.tsv. time_used_s is not computed (it ran
vg view on an unpinned CPU).
Results: OUTDIR/runs.jsonl (one line per run), OUTDIR/probe/*.tsv, OUTDIR/gam/*.gam
(first e2e repetition only, for accuracy checks), OUTDIR/env.json.
Every e2e run also records time_used_s, the sum of vg map's per-read mapping times from its GAM
(free of thread imbalance at the end of a run), and n_reads.
"""
import argparse, hashlib, json, os, platform, queue, random, re, resource, subprocess, sys, threading, time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
BIN = os.path.join(ROOT, 'bench', 'bin')
INDEX = os.path.join(ROOT, 'data', 'hprc-release2', 'map-index', 'haplotype-aware')
READS = os.path.join(ROOT, 'bench', 'regions', 'reads')
REGIONS_TSV = os.path.join(ROOT, 'bench', 'regions', 'regions.tsv')

BUILD_TAG = None  # --build-tag
LOCK = threading.Lock()  # runs.jsonl, stdout and on-demand read files with --cpus
TIME_USED = re.compile(rb'"time_used": ([0-9.eE+]+)')
MARCHES = ['nehalem', 'znver4', 'native']
MODES = ['pe', 'se']
ALIGNERS = ['gssw', 'xdrop']  # xdrop_gN = --xdrop-alignment --max-gap-length N (vg default N = 40); suffix _qa adds --qual-adjust
READ_LENGTHS = [100, 150, 250]
PHASES = {
    'e2e': dict(build='fix', threads=16, cpus='0-15', reads='fq'),
    'load': dict(build='fix', threads=16, cpus='0-15', reads='one.fq'),
    'breakdown': dict(build='probe', threads=1, cpus='2', reads='small.fq'),
}


def region_chroms():
    out = {}
    for line in open(REGIONS_TSV):
        if not line.startswith('#') and line.strip():
            region, chrom = line.split('\t')[:2]
            out[region] = chrom
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def read_file(path):
    try:
        return open(path).read().strip()
    except OSError:
        return None


def environment():
    cpus = sorted(set(read_file('/sys/devices/system/cpu/cpu%d/cpufreq/scaling_governor' % i) for i in range(os.cpu_count())))
    env = dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), kernel=platform.release(),
               governors=cpus, boost=read_file('/sys/devices/system/cpu/cpufreq/boost'),
               epp=read_file('/sys/devices/system/cpu/cpu0/cpufreq/energy_performance_preference'),
               cpu=subprocess.run(['lscpu'], stdout=subprocess.PIPE).stdout.decode().split('Model name:')[1].split('\n')[0].strip(),
               binaries={b: sha256(os.path.join(BIN, b)) for b in sorted(os.listdir(BIN)) if b.startswith('vg-')})
    return env


def ensure_one_pair(fq, one):
    if not os.path.exists(one):
        with open(fq) as f, open(one, 'w') as o:
            for _ in range(8):
                o.write(f.readline())


def ensure_tiny(small, tiny):
    if not os.path.exists(tiny):
        with open(small) as f, open(tiny, 'w') as o:
            for i, line in enumerate(f):
                if (i // 8) % 10 == 0:
                    o.write(line)


def configs(phase, chroms, regions, lengths, marches, modes, aligners):
    for region, chrom in chroms.items():
        if region not in regions:
            continue
        for length in lengths:
            for march in marches:
                for aligner in aligners:
                    for mode in modes:
                        yield dict(phase=phase, region=region, chrom=chrom, length=length, march=march,
                                   aligner=aligner, mode=mode)


def make_label(cfg, rep):
    return '%s.%s.%s.%d.%s.%s.r%d' % (cfg['phase'], cfg['mode'], cfg['region'], cfg['length'], cfg['march'],
                                      cfg['aligner'], rep)


def run_one(outdir, cfg, rep, dry, cpu=None):
    p = PHASES[cfg['phase']]
    if cpu is not None:
        p = dict(p, threads=1, cpus=str(cpu))
    base = '%s.%d' % (cfg['region'], cfg['length'])
    reads = os.path.join(READS, base + '.' + p['reads'])
    with LOCK:
        if cfg['phase'] == 'load':
            ensure_one_pair(os.path.join(READS, base + '.fq'), reads)
        if p['reads'] == 'tiny.fq':
            ensure_tiny(os.path.join(READS, base + '.small.fq'), reads)
    label = make_label(cfg, rep)
    vg = os.path.join(BIN, 'vg-%s-%s%s' % (cfg['march'], p['build'], '-' + BUILD_TAG if BUILD_TAG else ''))
    idx = os.path.join(INDEX, cfg['chrom'])
    cmd = ['taskset', '-c', p['cpus'], vg, 'map', '-x', idx + '.xg', '-g', idx + '.gcsa', '-f', reads, '-t', str(p['threads'])]
    if cfg['mode'] == 'pe':
        cmd.insert(cmd.index('-f'), '-i')
    aligner = cfg['aligner']
    if aligner.endswith('_qa'):
        aligner = aligner[:-len('_qa')]
        cmd.append('--qual-adjust')
    if aligner == 'xdrop':
        cmd.append('--xdrop-alignment')
    elif aligner.startswith('xdrop_g'):
        cmd += ['--xdrop-alignment', '--max-gap-length', str(int(aligner[len('xdrop_g'):]))]
    env = dict(os.environ)
    env.pop('VG_PROBE', None)
    probe = None
    if p['build'] == 'probe':
        probe = os.path.join(outdir, 'probe', label + '.tsv')
        env['VG_PROBE'] = probe
    out_path = os.devnull
    if cfg['phase'] == 'e2e':
        out_path = os.path.join(outdir, 'gam', label + '.gam')
    rec = dict(cfg, rep=rep, label=label, cmd=' '.join(cmd), probe=probe, gam=out_path if rep == 1 and out_path != os.devnull else None)
    if cpu is not None:
        rec['cpu'] = cpu
    if dry:
        with LOCK:
            print(label, ' '.join(cmd), flush=True)
        return
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    with open(out_path, 'wb') as out:
        r = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, env=env)
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec.update(returncode=r.returncode, wall_s=wall, user_s=after.ru_utime - before.ru_utime,
               sys_s=after.ru_stime - before.ru_stime, maxrss_gib=after.ru_maxrss / 2**20,
               time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if out_path != os.devnull:
        if r.returncode == 0 and cpu is None:
            rec.update(time_used_sum(vg, out_path, cfg['mode']))
        if rep != 1:
            os.remove(out_path)
    if r.returncode:
        rec['stderr_tail'] = r.stderr.decode(errors='replace')[-1000:]
    with LOCK:
        with open(os.path.join(outdir, 'runs.jsonl'), 'a') as f:
            f.write(json.dumps(rec) + '\n')
        print('%-60s rc=%d wall=%.2f%s' % (label, r.returncode, wall, '' if cpu is None else ' cpu=%d' % cpu),
              flush=True)


def time_used_sum(vg, gam, mode):
    """Sum of vg map's per-read time_used (microseconds, measured around each read or pair inside
    the mapper). In pe both mates carry the pair's time, so it is counted once per pair."""
    view = subprocess.Popen([vg, 'view', '-a', gam], stdout=subprocess.PIPE)
    n, total = 0, 0.0
    for line in view.stdout:
        n += 1
        m = TIME_USED.search(line)
        if m:
            total += float(m.group(1))
    view.wait()
    return dict(n_reads=n, time_used_s=total / 1e6 / (2 if mode == 'pe' else 1))


def run_parallel(outdir, jobs, cpus, dry):
    """Runs JOBS ((cfg, rep) in order) on CPUS, one run at a time on each, and samples their clock."""
    q = queue.Queue()
    for j in jobs:
        q.put(j)
    current = {c: '-' for c in cpus}
    stop = threading.Event()

    def sample():
        path = os.path.join(outdir, 'freq.%s.tsv' % time.strftime('%Y%m%dT%H%M%S'))
        with open(path, 'w') as f:
            f.write('time_utc\t' + '\t'.join('cpu%d_khz\tcpu%d_run' % (c, c) for c in cpus) + '\n')
            while not stop.wait(1.0):
                f.write(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()) + '\t' + '\t'.join(
                    '%s\t%s' % (read_file('/sys/devices/system/cpu/cpu%d/cpufreq/cpuinfo_avg_freq' % c), current[c])
                    for c in cpus) + '\n')
                f.flush()

    def work(c):
        while True:
            try:
                cfg, rep = q.get_nowait()
            except queue.Empty:
                current[c] = '-'
                return
            current[c] = make_label(cfg, rep)
            run_one(outdir, cfg, rep, dry, cpu=c)

    sampler = threading.Thread(target=sample, daemon=True)
    if not dry:
        sampler.start()
    workers = [threading.Thread(target=work, args=(c,)) for c in cpus]
    for w in workers:
        w.start()
    for w in workers:
        w.join()
    stop.set()


def done_labels(outdir):
    path = os.path.join(outdir, 'runs.jsonl')
    if not os.path.exists(path):
        return set()
    return {json.loads(l)['label'] for l in open(path) if json.loads(l).get('returncode') == 0}


def main():
    global READS, REGIONS_TSV, BUILD_TAG
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir')
    ap.add_argument('--phase', default='all', choices=['all'] + list(PHASES))
    ap.add_argument('--reps', type=int, default=3)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--regions', default=None, help='comma-separated region names (default: all)')
    ap.add_argument('--lengths', default=','.join(map(str, READ_LENGTHS)))
    ap.add_argument('--marches', default=','.join(MARCHES))
    ap.add_argument('--modes', default=','.join(MODES))
    ap.add_argument('--aligners', default=','.join(ALIGNERS), help='gssw, xdrop, xdrop_gN (comma-separated)')
    ap.add_argument('--e2e-reads', default=PHASES['e2e']['reads'])
    ap.add_argument('--breakdown-reads', default=PHASES['breakdown']['reads'])
    ap.add_argument('--reads-dir', default=READS)
    ap.add_argument('--regions-tsv', default=REGIONS_TSV)
    ap.add_argument('--build-tag', default=None,
                    help='use the binaries vg-<march>-fix-TAG and vg-<march>-probe-TAG (a vg branch build)')
    ap.add_argument('--cpus', default=None,
                    help='comma-separated CPUs: 1 thread, one run at a time on each CPU, in parallel')
    a = ap.parse_args()
    BUILD_TAG = a.build_tag
    READS, REGIONS_TSV = os.path.abspath(a.reads_dir), os.path.abspath(a.regions_tsv)
    PHASES['e2e']['reads'], PHASES['breakdown']['reads'] = a.e2e_reads, a.breakdown_reads
    for d in ['', 'probe', 'gam']:
        os.makedirs(os.path.join(a.outdir, d), exist_ok=True)
    if not a.dry_run:
        with open(os.path.join(a.outdir, 'env.%s.json' % time.strftime('%Y%m%dT%H%M%S')), 'w') as f:
            json.dump(environment(), f, indent=2)
    chroms = region_chroms()
    regions = a.regions.split(',') if a.regions else list(chroms)
    lengths = [int(x) for x in a.lengths.split(',')]
    marches, modes = a.marches.split(','), a.modes.split(',')
    phases = list(PHASES) if a.phase == 'all' else [a.phase]
    done = done_labels(a.outdir)
    if a.cpus:
        for rep in range(1, a.reps + 1):
            jobs = [(cfg, rep) for phase in phases
                    for cfg in configs(phase, chroms, regions, lengths, marches, modes, a.aligners.split(','))]
            random.Random('cpus:%d' % rep).shuffle(jobs)
            run_parallel(a.outdir, [j for j in jobs if make_label(*j) not in done],
                         [int(c) for c in a.cpus.split(',')], a.dry_run)
        return
    for rep in range(1, a.reps + 1):
        for phase in phases:
            cfgs = list(configs(phase, chroms, regions, lengths, marches, modes, a.aligners.split(',')))
            random.Random('%s:%d' % (phase, rep)).shuffle(cfgs)
            for cfg in cfgs:
                label = make_label(cfg, rep)
                if label in done:
                    continue
                run_one(a.outdir, cfg, rep, a.dry_run)


if __name__ == '__main__':
    main()
