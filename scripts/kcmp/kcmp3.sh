#!/usr/bin/env bash
# Kernel comparison: the DP fill and the traceback of dozeu, GSSW, SPOA, abPOA, GraphAligner and
# POASTA on the alignment problems vg map hands to its X-drop kernel, measured by probes inside
# the kernels as the main text measures GSSW and dozeu.
#   record   bench/bin/vg-native-kcmp-kcmp3 (kcmp branch of vg), vg map --xdrop-alignment,
#            single-end, c1 reads of bench/regions/hg002_reads, control/MHC/SMN x 100/150/250 bp
#   run      bench/bin/kcmp-harness-{avx2,sse41}-kcmp3 (scripts/kcmp; libraries in kcmp/, each
#            on its kcmp branch). 1 thread per run, two runs at a time (CPU 2 and 10), boost off,
#            3 repetitions of every problem inside a run (the minimum is used).
#   summary  summary/problems.tsv, summary/kcmp.tsv, summary/kcmp.md, summary/check.tsv
# Labels already in record.jsonl and runs.jsonl are skipped, so the script can be run again.
set -e
cd /home/suzukihajime/docs/ncc/work/dozeu_bench
D=bench/runs/kcmp3
B=/sys/devices/system/cpu/cpufreq/boost
b0=$(cat $B)
trap "echo $b0 | sudo tee $B" EXIT  # restore the boost setting of before this run
echo 0 | sudo tee $B
python3 scripts/kcmp/kcmp_record.py $D --build-tag kcmp3 --cpus 2,10
python3 scripts/kcmp/kcmp_run.py $D --build-tag kcmp3 --reps 3 --cpus 2,10
python3 scripts/kcmp/kcmp_summarize.py $D
echo ALL_DONE
