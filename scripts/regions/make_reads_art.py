"""Simulate paired-end reads with ART from the HG002 benchmark intervals, with graph truth.

usage: make_reads_art.py SRCDIR OUTDIR [COV ...]

SRCDIR holds <region>.h<hap>.fa and .steps.tsv from hap_interval_walks.py. For each region and
read length, ART simulates both haplotypes at MAX_COV / 2 each (diploid coverage MAX_COV), and this writes
    OUTDIR/<region>.<len>.fq          interleaved FASTQ of all pairs in a seeded random order
    OUTDIR/<region>.<len>.truth.gam   true graph path of every read (for vg gamcompare -d)
    OUTDIR/<region>.<len>.c<COV>.fq   for each COV given: the first pairs of .fq, diploid coverage COV
Read names are <region>.h<hap>-<ART id>_1 / _2. Truth paths follow ART's SAM alignment along the
HG002 walk, in the read's orientation.
"""
import bisect, json, os, random, subprocess, sys, tempfile, zlib

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
VG = os.path.join(ROOT, 'vg', 'bin', 'vg')
ART = os.path.join(ROOT, '.tools', 'art', 'usr', 'bin', 'art_illumina')
ART_LIB = os.path.join(ROOT, '.tools', 'art', 'usr', 'lib', 'x86_64-linux-gnu')

PROFILES = {100: 'HS20', 150: 'HSXn', 250: 'MSv1'}  # one real instrument profile per read length
MAX_COV = 10            # diploid coverage of the full read set
FRAG_MEAN, FRAG_SD = 500, 50
CIGAR_OPS = {'=': (1, 1), 'X': (1, 1), 'M': (1, 1), 'I': (0, 1), 'D': (1, 0)}


def load_steps(path):
    steps = [tuple(map(int, l.split())) for l in open(path).readlines()[1:]]
    return steps, [s[2] for s in steps]


def parse_cigar(cigar, read_len):
    """CIGAR ops; ART 2.5.8 rarely writes a CIGAR whose query length differs from the read (seen as
    251= on a 250 bp read with an indel). The last match op is then resized to fit, which moves the
    truth by a few bases at most. Returns (ops, fixed)."""
    ops, num = [], ''
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            ops.append([ch, int(num)]); num = ''
    diff = read_len - sum(n for op, n in ops if CIGAR_OPS[op][1])
    if diff:
        last = max(i for i, (op, _) in enumerate(ops) if CIGAR_OPS[op] == (1, 1))
        ops[last][1] += diff
        assert ops[last][1] > 0
    return ops, diff != 0


def truth_path(steps, starts, pos, ops, reverse):
    """Mappings along the walk for a forward alignment at interval offset pos; reversed for reverse reads."""
    i = bisect.bisect_right(starts, pos) - 1
    node, rev, start, length = steps[i]
    maps = [dict(node=node, rev=rev, len=length, offset=pos - start, edits=[])]
    x = pos
    for op, n in ops:
        f, t = CIGAR_OPS[op]
        while n:
            if f and x == start + length:  # next ref base is on the next step
                i += 1
                node, rev, start, length = steps[i]
                maps.append(dict(node=node, rev=rev, len=length, offset=0, edits=[]))
            k = min(n, start + length - x) if f else n
            maps[-1]['edits'].append((k * f, k * t))
            x += k * f; n -= k
    if reverse:
        maps = [dict(m, rev=1 - m['rev'], offset=m['len'] - m['offset'] - sum(e[0] for e in m['edits']),
                     edits=m['edits'][::-1]) for m in maps[::-1]]
    path = []
    for m in maps:
        edits = []
        for f, t in m['edits']:
            e = {}
            if f:
                e['from_length'] = f
            if t:
                e['to_length'] = t
            if f != t and t:
                e['sequence'] = 'N' * t
            edits.append(e)
        path.append({'position': {'node_id': m['node'], 'offset': m['offset'], 'is_reverse': bool(m['rev'])},
                     'edit': edits})
    return {'mapping': path}


def fastq(path):
    with open(path) as f:
        while True:
            rec = [f.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec[0][1:].split('/')[0].strip(), rec


def simulate(srcdir, tmp, region, hap, length):
    prefix = os.path.join(tmp, '%s.h%d.%d.' % (region, hap, length))
    seed = zlib.crc32(('%s:%d:%d' % (region, hap, length)).encode()) & 0x7fffffff
    cmd = [ART, '-ss', PROFILES[length], '-p', '-l', str(length), '-f', str(MAX_COV / 2), '-m', str(FRAG_MEAN),
           '-s', str(FRAG_SD), '-rs', str(seed), '-sam', '-na', '-i', os.path.join(srcdir, '%s.h%d.fa' % (region, hap)),
           '-o', prefix]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, env=dict(os.environ, LD_LIBRARY_PATH=ART_LIB))
    steps, starts = load_steps(os.path.join(srcdir, '%s.h%d.steps.tsv' % (region, hap)))
    truth, fixed = {}, 0
    for line in open(prefix + '.sam'):
        if line.startswith('@'):
            continue
        f = line.split('\t')
        flag = int(f[1])
        ops, bad = parse_cigar(f[5], len(f[9]))
        fixed += bad
        truth[(f[0], 1 if flag & 64 else 2)] = truth_path(steps, starts, int(f[3]) - 1, ops, bool(flag & 16))
    pairs = []
    for (n1, r1), (n2, r2) in zip(fastq(prefix + '1.fq'), fastq(prefix + '2.fq')):
        assert n1 == n2
        pairs.append((n1, [r1, r2], [truth[(n1, 1)], truth[(n1, 2)]]))
    for suffix in ('1.fq', '2.fq', '.sam'):
        os.remove(prefix + suffix)
    return pairs, seed, fixed


def main():
    srcdir, outdir = sys.argv[1:3]
    covs = sys.argv[3:]
    os.makedirs(outdir, exist_ok=True)
    regions = sorted({f.rsplit('.h', 1)[0] for f in os.listdir(srcdir) if f.endswith('.steps.tsv')})
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        for region in regions:
            for length in PROFILES:
                pairs, seeds, fixed = [], [], 0
                for hap in (1, 2):
                    p, s, k = simulate(srcdir, tmp, region, hap, length)
                    pairs += p; seeds.append(s); fixed += k
                random.Random(seeds[0] ^ seeds[1]).shuffle(pairs)
                base = os.path.join(outdir, '%s.%d' % (region, length))
                with open(base + '.fq', 'w') as fq, open(base + '.truth.json', 'w') as tj:
                    for name, recs, paths in pairs:
                        for mate, rec, path in zip((1, 2), recs, paths):
                            read = '%s_%d' % (name, mate)
                            fq.write('@%s\n%s+\n%s' % (read, rec[1], rec[3]))
                            tj.write(json.dumps({'name': read, 'sequence': rec[1].strip(), 'path': path}) + '\n')
                with open(base + '.truth.gam', 'wb') as gam:
                    subprocess.run([VG, 'view', '-JaG', base + '.truth.json'], stdout=gam, check=True)
                os.remove(base + '.truth.json')
                for cov in covs:
                    n = round(len(pairs) * float(cov) / MAX_COV)
                    with open(base + '.fq') as f, open('%s.c%s.fq' % (base, cov), 'w') as o:
                        for _ in range(8 * n):
                            o.write(f.readline())
                print(region, length, len(pairs), 'pairs', fixed, 'CIGARs resized', flush=True)


if __name__ == '__main__':
    main()
