#!/usr/bin/env bash
# Reads with one indel (scripts/regions/make_reads_indel.py; insertion at the middle of the read, deletion
# leaving the same number of bases on both sides) of the 250-bp reads of the control region, mapped
# with gssw and with xdrop at --max-gap-length 8,16,24,32,40 (xdrop, the default),56,64,80.
# Standard build vg-native-fix-bench2, PE, 1 thread per run, one run per configuration. The six read
# sets run at the same time, each on two CPUs (physical cores 1-12). Times are not used.
# Then recall (eval_accuracy_hg002.py with the truth of the original reads) and the table.
set -e
cd /home/suzukihajime/docs/ncc/work/dozeu_bench
D=bench/runs/indel_gap2
R=bench/regions/hg002_reads_indel2
SRC=bench/regions/hg002_reads
i=0
for s in del10 del30 del50 ins10 ins30 ins50; do
    mkdir -p $R/$s
    python3 scripts/regions/make_reads_indel.py $SRC/A_ctrl_chr6.250.fq $R/$s/A_ctrl_chr6.250.fq ${s:0:3} ${s:3}
    ln -sf ../../hg002_reads/A_ctrl_chr6.250.truth.gam $R/$s/A_ctrl_chr6.250.truth.gam
    python3 scripts/run/run_bench.py $D/$s --phase e2e --reps 1 --regions A_ctrl_chr6 --lengths 250 \
        --marches native --modes pe \
        --aligners gssw,xdrop,xdrop_g8,xdrop_g16,xdrop_g24,xdrop_g32,xdrop_g56,xdrop_g64,xdrop_g80 \
        --reads-dir $R/$s --regions-tsv scripts/regions/regions_hg002.tsv --build-tag bench2 \
        --cpus $((1 + 2 * i)),$((2 + 2 * i)) > $D/$s.log 2>&1 &
    i=$((i + 1))
done
wait
for s in del10 del30 del50 ins10 ins30 ins50; do
    python3 scripts/summary/eval_accuracy_hg002.py $D/$s $R/$s scripts/regions/regions_hg002.tsv > $D/$s.eval.log 2>&1
done
python3 scripts/summary/indel_gap_table.py $D bench/runs/hg002_bench3_t1 > $D/table.tsv
