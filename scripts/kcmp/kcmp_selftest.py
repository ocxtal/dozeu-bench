"""Self-test of the kernel comparison harness on random problems.

usage: kcmp_selftest.py HARNESS [N]

Writes N random problems (a chain of bubbles with SNV, insertion and deletion branches, cut into
nodes of at most 32 bp; the query is a walk from the start with substitutions and indels), runs
every kernel of the harness on them, and prints, for each kernel, how many alignments are valid,
start at the start position, rescore to the score the kernel reported, and reach the score of the
scalar full DP (ref).
"""
import os, random, subprocess, sys, tempfile

def random_problem(rng, name):
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    nodes, edges = [seq(rng.randint(0, 32))], []
    tails = [0]             # nodes whose successors are the next segment
    for _ in range(rng.randint(3, 25)):
        kind = rng.random()
        if kind < 0.5:      # plain segment
            new = [seq(rng.randint(1, 32))]
            skip = False
        elif kind < 0.8:    # SNV bubble
            new = [rng.choice('ACGT'), rng.choice('ACGT')]
            skip = False
        else:               # insertion/deletion: one branch that can be skipped
            new = [seq(rng.randint(1, 40))[:32]]
            skip = True
        ids = []
        for s in new:
            ids.append(len(nodes)); nodes.append(s)
            edges += [(t, ids[-1]) for t in tails]
        tails = ids + (tails if skip else [])
    # query: walk from node 0
    succ = {}
    for a, b in edges: succ.setdefault(a, []).append(b)
    walk, cur = nodes[0], 0
    while cur in succ:
        cur = rng.choice(succ[cur]); walk += nodes[cur]
    q = []
    for c in walk[:rng.randint(20, 250)]:
        r = rng.random()
        if r < 0.03: q.append(rng.choice('ACGT'))
        elif r < 0.04: q.append(c + seq(rng.randint(1, 6)))
        elif r < 0.05: pass
        else: q.append(c)
    if rng.random() < 0.3: q.append(seq(rng.randint(5, 60)))     # unrelated tail
    q = ''.join(q) or 'A'
    edges = sorted(set(edges))
    out = ['P\t%s\t%d\t%d\t%d' % (name, len(nodes), len(edges), len(q)), 'Q\t' + q]
    out += ['N\t' + s for s in nodes] + ['E\t%d\t%d' % e for e in edges]
    return '\n'.join(out) + '\n'

def main():
    harness, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    rng = random.Random(20261218)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'problems.txt')
        with open(path, 'w') as f:
            for i in range(n): f.write(random_problem(rng, 'p%d' % i))
        res = {}
        for tool in ['ref', 'dozeu', 'gssw', 'abpoa', 'spoa', 'graphaligner', 'poasta']:
            out = subprocess.run([harness, tool, path, '--reps', '1'], capture_output=True, text=True)
            if out.returncode: sys.exit('%s failed: %s' % (tool, out.stderr[-2000:]))
            res[tool] = [l.split('\t') for l in out.stdout.splitlines()]
        print('tool\tproblems\tfound\tvalid\tanchored\tnative==rescored\t==ref\t<ref\t>ref')
        for tool, rows in res.items():
            c = dict(found=0, valid=0, anch=0, same=0, eq=0, lt=0, gt=0)
            for r, ref in zip(rows, res['ref']):
                found, native, score, valid, anch = int(r[10]), int(r[11]), int(r[12]), int(r[13]), int(r[14])
                refscore = int(ref[12])
                c['found'] += found; c['valid'] += valid; c['anch'] += anch
                c['same'] += found and native == score
                c['eq'] += score == refscore; c['lt'] += score < refscore; c['gt'] += score > refscore
            print('\t'.join(map(str, [tool, len(rows), c['found'], c['valid'], c['anch'], c['same'], c['eq'], c['lt'], c['gt']])))

main()
