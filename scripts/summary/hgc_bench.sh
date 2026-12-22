#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N vgsum
#$ -pe def_slot 16
#$ -l s_vmem=8G,mem_req=8G
#$ -l hostname=pc0*
#$ -binding linear:1
#$ -v PATH
#$ -j y
#$ -o bench/runs/hgc_bench/logs/
# Section 5 of REPRODUCE.md (集計) for the runs of scripts/run/hgc_bench.sh, on the cores bound to this job.
# Submit from the project root after all the runs: qsub scripts/summary/hgc_bench.sh
# - runs.jsonl is the per-run records, with the inputs in cmd at their paths from the project root (the
#   runs used copies in $TMPDIR; draft_figures.py reads the -f file of cmd).
# - PATH is that of the submitting shell, for python3 with matplotlib.
OUT=bench/runs/hgc_bench
echo "job $JOB_ID on $(hostname), CPUs $SGE_BINDING, $(date -u +%FT%TZ)"
cat $OUT/runs/*.json | sed -e "s#/tmp/[^/ ]*/vg-#bench/bin/vg-#g" \
    -e "s#/tmp/[^/ ]*/chr#data/hprc-release2/map-index/haplotype-aware/chr#g" \
    -e "s#/tmp/[^/ ]*/#bench/regions/hg002_reads/#g" > $OUT/runs.jsonl
C=$(echo $SGE_BINDING | tr ' ' ,)
taskset -c $C python3 scripts/summary/eval_accuracy_hg002.py $OUT bench/regions/hg002_reads scripts/regions/regions_hg002.tsv > $OUT/eval.log 2>&1
taskset -c $C python3 scripts/summary/draft_figures.py $OUT
taskset -c $C python3 scripts/summary/sweep_table.py $OUT
echo "done $(date -u +%FT%TZ)"
