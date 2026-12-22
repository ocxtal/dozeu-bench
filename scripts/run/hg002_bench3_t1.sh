#!/usr/bin/env bash
# All phases measured with the reads of bench/regions/hg002_reads as regenerated on 2026-12-17
# (scripts/regions/make_reads_art.py). e2e and load: standard build vg-native-fix-bench2 (vg bench branch
# 97a37e322). breakdown: probe build vg-native-probe-bench3 (ae3d7028f: only the probes the results
# use; the counts are taken outside the timed DP fill; dz_fill_columns, the columns dozeu filled).
# Boost off. PE, control/MHC/SMN, 1 thread per run; runs go two at a time, one on CPU 2 and one on
# CPU 10, taken from one seeded random queue per phase and block. One run per configuration:
#   e2e        the full read set (<region>.<len>.fq): mapping time, accuracy
#   load       the first pair (<region>.<len>.one.fq, made by run_bench.py): index loading time,
#              subtracted from e2e
#   breakdown  c1 (the first tenth of the full set)
#   Block 1: gssw, xdrop (N = 40) with and without --qual-adjust, 100/150/250 bp.
#   Block 2: xdrop --max-gap-length N = 8,16,24,32,56,64,80 with and without --qual-adjust, 250 bp.
# First the files in $D older than the reads (results of the earlier reads) are deleted.
# Labels already in runs.jsonl are skipped, so the script can be run again to continue.
# Then the accuracy and the summary tables are made (REPRODUCE.md §5).
set -e
cd /home/suzukihajime/docs/ncc/work/dozeu_bench
D=bench/runs/hg002_bench3_t1
Q=bench/regions/hg002_reads
REGIONS=A_ctrl_chr6,B_MHC,D_SMN
python3 - $D $Q $REGIONS <<'EOF'
import os, sys
d, q, regions = sys.argv[1:4]
t = max(os.path.getmtime(os.path.join(q, '%s.%d%s' % (r, n, s)))
        for r in regions.split(',') for n in (100, 150, 250) for s in ('.fq', '.c1.fq', '.truth.gam'))
n = 0
for root, _, files in os.walk(d):
    for f in files:
        p = os.path.join(root, f)
        if os.path.getmtime(p) < t:
            os.remove(p)
            n += 1
print('deleted %d files older than the reads' % n, flush=True)
EOF
B=/sys/devices/system/cpu/cpufreq/boost
b0=$(cat $B)
trap "echo $b0 | sudo tee $B" EXIT  # restore the boost setting of before this run
echo 0 | sudo tee $B
common="--reps 1 --cpus 2,10 --marches native --modes pe --regions $REGIONS --reads-dir $Q --regions-tsv scripts/regions/regions_hg002.tsv --breakdown-reads c1.fq"
R="python3 scripts/run/run_bench.py $D"
S=xdrop_g8,xdrop_g16,xdrop_g24,xdrop_g32,xdrop_g56,xdrop_g64,xdrop_g80
for p in e2e:bench2 load:bench2 breakdown:bench3; do
    $R --phase ${p%:*} --build-tag ${p#*:} --lengths 100,150,250 --aligners gssw,xdrop,gssw_qa,xdrop_qa $common
    $R --phase ${p%:*} --build-tag ${p#*:} --lengths 250 --aligners $S,${S//,/_qa,}_qa $common
done
python3 scripts/summary/eval_accuracy_hg002.py $D $Q scripts/regions/regions_hg002.tsv > $D/eval.log 2>&1
python3 scripts/summary/draft_figures.py $D
python3 scripts/summary/sweep_table.py $D
echo ALL_DONE
