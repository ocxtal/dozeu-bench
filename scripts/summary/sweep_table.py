"""Table of a --max-gap-length sweep run (run_bench.py aligners xdrop_gN and xdrop_gN_qa, PE; xdrop and
xdrop_qa, when present, are N = 40, the default).

usage: sweep_table.py OUTDIR [GSSWDIR]

Needs OUTDIR/runs.jsonl (breakdown, e2e and load) and OUTDIR/summary/accuracy_hg002.tsv
(eval_accuracy_hg002.py). Writes OUTDIR/summary/sweep.tsv, one row per region x len x qa x N.
Quantities are those of draft_figures.py (medians over reps):
  dz_us_read, dz_iface_us_read  dozeu kernel and interface time per read (breakdown, 1 thread)
  step_us_read              their sum (the alignment step)
  dz_gcups, dz_cells_per_pos, x_map_us_read (mapping time per read)
  e2e_s                     wall - load wall (threads as in the run)
  *_vs_g40                  the time at N over the time at N = 40 with the same qa setting
The speedups over GSSW with the same qa setting, kernel_speedup, step_speedup (breakdown) and
e2e_speedup, use gssw (and gssw_qa) of OUTDIR, or of GSSWDIR when given (a run on the same binary
and reads).
"""
import os, re, sys

sys.path.insert(0, os.path.dirname(__file__))
from draft_figures import REGIONS, accuracy, breakdown, e2e, per_read  # noqa: E402
from summarize_bench import load_runs, write  # noqa: E402


def main():
    outdir = sys.argv[1]
    runs = load_runs(outdir)
    B, E, A = breakdown(runs), e2e(runs), accuracy(outdir)
    if len(sys.argv) > 2:
        gruns = load_runs(sys.argv[2])
        GB, GE = breakdown(gruns), e2e(gruns)
    else:
        GB, GE = B, E
    nan = float('nan')

    def parse(aligner):
        m = re.fullmatch(r'xdrop(?:_g(\d+))?(_qa)?', aligner)
        return (int(m.group(1) or 40), bool(m.group(2))) if m else None

    regions = [r for r, _ in REGIONS]
    name = {(k[0], k[1], parse(k[2])[1], parse(k[2])[0]): k[2] for k in B if parse(k[2]) and k[0] in regions}
    keys = sorted(name, key=lambda k: (regions.index(k[0]), k[1], k[2], k[3]))
    header = ['region', 'len', 'qa', 'max_gap_length', 'dz_us_read', 'dz_iface_us_read', 'step_us_read', 'dz_gcups',
              'dz_cells_per_pos', 'x_map_us_read', 'e2e_s', 'reads', 'correct', 'accuracy',
              'kernel_vs_g40', 'step_vs_g40', 'e2e_vs_g40', 'kernel_speedup', 'step_speedup', 'e2e_speedup']
    rows = []
    for region, length, qa, n in keys:
        sfx = '_qa' if qa else ''
        al, al0 = name[(region, length, qa, n)], name.get((region, length, qa, 40))
        x = B[(region, length, al)]
        x0 = B.get((region, length, al0))
        ex = E.get((region, length, al), nan)
        ex0 = E.get((region, length, al0), nan)
        step = x['us_read'] + per_read(x, 'dz_iface')
        step0 = x0['us_read'] + per_read(x0, 'dz_iface') if x0 else nan
        g = GB.get((region, length, 'gssw' + sfx))
        gstep = g['us_read'] + per_read(g, 'iface') if g else nan
        eg = GE.get((region, length, 'gssw' + sfx), nan)
        a = A.get((region, length, al), (0, nan, nan))
        rows.append([region, length, int(qa), n, x['us_read'], per_read(x, 'dz_iface'), step, x['gcups'],
                     x['cells_per_pos'], per_read(x, 'map_s'), ex, a[0], a[1], a[2],
                     x['us_read'] / x0['us_read'] if x0 else nan, step / step0, ex / ex0,
                     g['us_read'] / x['us_read'] if g else nan, gstep / step, eg / ex])
    write(os.path.join(outdir, 'summary', 'sweep.tsv'), header, rows)


if __name__ == '__main__':
    main()
