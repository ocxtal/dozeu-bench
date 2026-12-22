"""Table of the indel read sets (make_reads_indel.py) by aligner: recall and alignments ended at
the indel.

usage: indel_gap_table.py RUNSDIR MAINDIR > table.tsv

RUNSDIR holds one run_bench.py OUTDIR per read set (del10, ins30, ...), each evaluated with
eval_accuracy_hg002.py. MAINDIR is the run of the reads without an indel (set none; the 250-bp
reads of the control region, PE, without --qual-adjust).
Recall is that of eval_accuracy_hg002.py (within range of the truth and no soft clip at either end).
A read is ended at the indel when one end of the alignment is the end of the read, the other end is
within TOLERANCE bp of the indel, and the rest of the read is soft-clipped.
"""
import concurrent.futures, json, os, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
VG = os.path.join(ROOT, 'vg', 'bin', 'vg')
REGION, LENGTH = 'A_ctrl_chr6', 250
TOLERANCE = 5


def clip(edit):
    return edit.get('to_length', 0) if not edit.get('from_length') else 0


def indel_ends(s):
    """Read offsets of the last base before and the first base after the indel (None for none)."""
    if s == 'none':
        return None
    n = int(s[3:])
    if s.startswith('del'):
        m = (LENGTH - n) // 2
        return m, m
    return LENGTH // 2, LENGTH // 2 + n


def tally(job):
    s, gam = job[0], job[4]
    ends = indel_ends(s)
    view = subprocess.Popen([VG, 'view', '-aj', gam], stdout=subprocess.PIPE)
    n = ended = 0
    for line in view.stdout:
        n += 1
        aln = json.loads(line)
        mappings = aln.get('path', {}).get('mapping', [])
        if not mappings:
            continue
        head, tail = clip(mappings[0]['edit'][0]), clip(mappings[-1]['edit'][-1])
        if ends and (head or tail):
            stop = len(aln['sequence']) - tail
            if (not head and abs(stop - ends[0]) <= TOLERANCE) or (not tail and abs(head - ends[1]) <= TOLERANCE):
                ended += 1
    view.wait()
    return n, ended


def max_gap(aligner):
    return 'gssw' if aligner == 'gssw' else '40' if aligner == 'xdrop' else aligner[len('xdrop_g'):]


def main():
    runs, main_dir = sys.argv[1:3]
    dirs = [('none', main_dir)] + [(s, os.path.join(runs, s)) for s in sorted(os.listdir(runs))
                                   if os.path.isdir(os.path.join(runs, s))]
    jobs = []
    for s, d in dirs:
        for line in list(open(os.path.join(d, 'summary', 'accuracy_hg002.tsv')))[1:]:
            f = line.split('\t')
            if f[:4] != ['pe', REGION, str(LENGTH), 'native'] or f[4].endswith('_qa'):
                continue
            gam = os.path.join(d, 'gam', 'e2e.%s.r1.gam' % '.'.join(f[:5]))
            jobs.append((s, max_gap(f[4]), int(f[5]), int(f[6]), gam))
    kinds = {'non': 0, 'del': 1, 'ins': 2}
    jobs.sort(key=lambda j: (kinds[j[0][:3]], int(j[0][3:]) if j[0] != 'none' else 0, 1 << 30 if j[1] == 'gssw' else int(j[1])))
    with concurrent.futures.ThreadPoolExecutor(16) as ex:
        counts = list(ex.map(tally, jobs))
    print('\t'.join(['set', 'max_gap', 'reads', 'correct', 'recall_pct', 'ended_at_indel', 'ended_at_indel_pct']))
    for (s, gap, reads, correct, _), (n, ended) in zip(jobs, counts):
        assert n == reads, (s, gap, n, reads)
        print('\t'.join([s, gap, str(reads), str(correct), '%.2f' % (100 * correct / reads), str(ended),
                         '%.2f' % (100 * ended / n)]))


if __name__ == '__main__':
    main()
