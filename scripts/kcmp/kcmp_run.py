"""Run the kernels of the kernel comparison on the recorded problems.

usage: kcmp_run.py OUTDIR --build-tag TAG [--regions A_ctrl_chr6,B_MHC,D_SMN] [--lengths 100,150,250] [--reps N]
                   [--cpus 2,10] [--kernels ...]

Problems: OUTDIR/problems/<region>.<len>.txt (kcmp_record.py). Kernels (scripts/kcmp/harness.cpp):
  dozeu, gssw, graphaligner, poasta, ref   bench/bin/kcmp-harness-avx2-TAG (ref: the scalar DP of the
                                           harness, a check of gssw). The two harness binaries
                                           differ only in the flags of abPOA and SPOA.
  abpoa.avx2, abpoa.sse41                  bench/bin/kcmp-harness-<simd>-TAG
  spoa.avx2, spoa.sse41
One run is one kernel on one problem file, 1 thread, on one of --cpus; the runs are taken from one
seeded random queue by the CPUs. Inside a run the harness solves every problem --reps times and
reports the minimum of each time of each problem.
Results: OUTDIR/results/<region>.<len>.<kernel>.tsv (one line per problem), OUTDIR/runs.jsonl
(one line per run), OUTDIR/env.<time>.json. Runs already in runs.jsonl are skipped.
"""
import argparse, hashlib, json, os, queue, random, subprocess, threading, time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
BIN = os.path.join(ROOT, 'bench', 'bin')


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


KERNELS = ['dozeu', 'gssw', 'ref', 'abpoa.avx2', 'abpoa.sse41', 'spoa.avx2', 'spoa.sse41', 'graphaligner', 'poasta']
LOCK = threading.Lock()


def environment(a):
    return dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), kernel=os.uname().release,
                governors=sorted(set(read_file('/sys/devices/system/cpu/cpu%d/cpufreq/scaling_governor' % i)
                                     for i in range(os.cpu_count()))),
                boost=read_file('/sys/devices/system/cpu/cpufreq/boost'),
                cpu=subprocess.run(['lscpu'], stdout=subprocess.PIPE).stdout.decode().split('Model name:')[1].split('\n')[0].strip(),
                binaries={b: sha256(os.path.join(BIN, b)) for b in ['kcmp-harness-%s-%s' % (s, a.build_tag) for s in ('avx2', 'sse41')]})


def run_one(a, label, kernel, cpu):
    problems = os.path.join(a.outdir, 'problems', label + '.txt')
    out = os.path.join(a.outdir, 'results', '%s.%s.tsv' % (label, kernel))
    name, _, simd = kernel.partition('.')
    cmd = ['taskset', '-c', str(cpu), os.path.join(BIN, 'kcmp-harness-%s-%s' % (simd or 'avx2', a.build_tag)), name, problems,
           '--reps', str(a.reps)]
    t0 = time.perf_counter()
    with open(out, 'wb') as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE)
    rec = dict(label='%s.%s' % (label, kernel), problems_label=label, kernel=kernel, cpu=cpu, result=out,
               cmd=' '.join(cmd), returncode=r.returncode, wall_s=time.perf_counter() - t0,
               time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if r.returncode:
        rec['stderr_tail'] = r.stderr.decode(errors='replace')[-1000:]
    with LOCK:
        with open(os.path.join(a.outdir, 'runs.jsonl'), 'a') as f:
            f.write(json.dumps(rec) + '\n')
        print('%-40s rc=%d wall=%.1f cpu=%d' % (rec['label'], r.returncode, rec['wall_s'], cpu), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir')
    ap.add_argument('--build-tag', required=True)
    ap.add_argument('--regions', default='A_ctrl_chr6,B_MHC,D_SMN')
    ap.add_argument('--lengths', default='100,150,250')
    ap.add_argument('--reps', type=int, default=3)
    ap.add_argument('--cpus', default='2,10')
    ap.add_argument('--kernels', default=','.join(KERNELS))
    a = ap.parse_args()
    os.makedirs(os.path.join(a.outdir, 'results'), exist_ok=True)
    with open(os.path.join(a.outdir, 'env.%s.json' % time.strftime('%Y%m%dT%H%M%S')), 'w') as f:
        json.dump(environment(a), f, indent=2)
    path = os.path.join(a.outdir, 'runs.jsonl')
    done = set()
    if os.path.exists(path):
        done = {json.loads(l)['label'] for l in open(path) if json.loads(l)['returncode'] == 0}
    jobs = [('%s.%s' % (region, length), kernel) for region in a.regions.split(',') for length in a.lengths.split(',')
            for kernel in a.kernels.split(',')]
    random.Random('kcmp').shuffle(jobs)
    q = queue.Queue()
    for label, kernel in jobs:
        if '%s.%s' % (label, kernel) not in done:
            q.put((label, kernel))

    def work(cpu):
        while True:
            try:
                label, kernel = q.get_nowait()
            except queue.Empty:
                return
            run_one(a, label, kernel, cpu)

    workers = [threading.Thread(target=work, args=(int(c),)) for c in a.cpus.split(',')]
    for w in workers:
        w.start()
    for w in workers:
        w.join()


if __name__ == '__main__':
    main()
