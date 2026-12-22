"""Cut each benchmark interval out of the HG002 walks: sequence and graph steps.

usage: hap_interval_walks.py REGIONS_HG002.tsv OUTDIR

For every row (region, haplotype) of REGIONS_HG002.tsv this writes
  OUTDIR/<region>.h<hap>.fa         the interval sequence (read source for the simulator)
  OUTDIR/<region>.h<hap>.steps.tsv  the walk steps covering it: node, rev, start, len, with start
                                    relative to the interval start
The interval must start and end on step boundaries, with the anchor nodes just outside it.
The sequence spelled by the steps is checked against the HG002 fragment FASTA (bench/regions/hg002_graph).
"""
import array, collections, os, re, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
VG = os.path.join(ROOT, 'vg', 'bin', 'vg')
INDEX = os.path.join(ROOT, 'data', 'hprc-release2', 'map-index', 'haplotype-aware')
FRAGMENTS = os.path.join(ROOT, 'bench', 'regions', 'hg002_graph')
STEP = re.compile(rb'([<>])(\d+)')
COMP = bytes.maketrans(b'ACGTNacgtn', b'TGCANtgcan')


def stream(*args):
    return subprocess.Popen([VG, *args], stdout=subprocess.PIPE, bufsize=1 << 24)


def node_sequences(chrom):
    seqs = {}
    p = stream('convert', '-f', os.path.join(INDEX, chrom + '.xg'))
    for line in p.stdout:
        if line.startswith(b'S\t'):
            f = line.split(b'\t', 3)
            seqs[int(f[1])] = f[2].rstrip(b'\n')
    assert p.wait() == 0
    return seqs


def hg002_walks(chrom):
    walks = {}
    p = stream('paths', '-x', os.path.join(INDEX, chrom + '.gbz'), '-Q', 'HG002#', '-A')
    for line in p.stdout:
        if line.startswith(b'@'):
            continue
        f = line.split(b'\t', 6)
        name = f[0].decode()
        if name.split('#')[2] == chrom:
            walks[name] = f[5]
    assert p.wait() == 0
    return walks


def fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path, 'rb'):
        if line.startswith(b'>'):
            if name:
                seqs[name] = b''.join(buf)
            name, buf = line[1:].split()[0].decode(), []
        else:
            buf.append(line.strip())
    seqs[name] = b''.join(buf)
    return seqs


def main():
    regions, out = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    rows = collections.defaultdict(list)
    for line in open(regions):
        if not line.startswith('#') and line.strip():
            region, chrom, hap, start, end, left, right = line.split()
            rows[chrom].append((region, int(hap), int(start), int(end), {int(left), int(right)}))
    for chrom, rs in rows.items():
        seqs = node_sequences(chrom)
        walks = hg002_walks(chrom)
        frags = fasta(os.path.join(FRAGMENTS, chrom + '.fa'))
        for region, hap, start, end, anchors in rs:
            name, off = next((n, int(n.split('#')[3])) for n in walks
                             if n.startswith('HG002#%d#' % hap) and int(n.split('#')[3]) <= start
                             and int(n.split('#')[3]) + len(frags[n]) >= end)
            pos, steps, before, after = off, [], None, None
            for o, n in STEP.findall(walks[name]):
                n = int(n); w = len(seqs[n])
                if pos + w <= start:
                    before = n
                elif pos < end:
                    assert pos >= start and pos + w <= end, (region, hap, 'interval cuts a node')
                    steps.append((n, o == b'<', pos - start, w))
                else:
                    after = n
                    break
                pos += w
            assert {before, after} == anchors, (region, hap, before, after)
            spelled = b''.join(seqs[n][::-1].translate(COMP) if rev else seqs[n] for n, rev, _, _ in steps)
            assert spelled == frags[name][start - off:end - off].upper(), (region, hap, 'sequence mismatch')
            base = os.path.join(out, '%s.h%d' % (region, hap))
            with open(base + '.fa', 'wb') as f:
                f.write(b'>%s.h%d\n' % (region.encode(), hap))
                for i in range(0, len(spelled), 80):
                    f.write(spelled[i:i + 80] + b'\n')
            with open(base + '.steps.tsv', 'w') as f:
                f.write('node\trev\tstart\tlen\n')
                for n, rev, s, w in steps:
                    f.write('%d\t%d\t%d\t%d\n' % (n, rev, s, w))
            print(region, hap, name, len(steps), 'steps', len(spelled), 'bp', flush=True)


if __name__ == '__main__':
    main()
