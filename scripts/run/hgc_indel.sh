#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N vgindel
#$ -pe def_slot 12
#$ -l s_vmem=8G,mem_req=8G
#$ -l hostname=pc0*
#$ -binding linear:1
#$ -v PATH
#$ -j y
#$ -o bench/runs/hgc_indel/run.log
# Section 6 of REPRODUCE.md (scripts/run/indel_gap2.sh) on HGC: the 250-bp reads of the control
# region with one indel (make_reads_indel.py), mapped with gssw and with xdrop at --max-gap-length
# 8,16,24,32,40 (xdrop, the default),56,64,80. vg-native-fix-hgc, PE, 1 thread per run, one run per
# configuration; the six read sets at the same time, the whole job on the cores bound to it (12 slots:
# two per set). Times are not used. Then recall (eval_accuracy_hg002.py) and the table, with set none
# from bench/runs/hgc_bench, so submit after scripts/summary/hgc_bench.sh:
#   qsub -hold_jid vgsum scripts/run/hgc_indel.sh
D=bench/runs/hgc_indel
R=bench/regions/hg002_reads_indel2
SRC=bench/regions/hg002_reads
IDX=data/hprc-release2/map-index/haplotype-aware/chr6
C=$(echo $SGE_BINDING | tr ' ' ,)
taskset -cp $C $$ > /dev/null
echo "job $JOB_ID on $(hostname), CPUs $C, $(date -u +%FT%TZ)"

for s in del10 del30 del50 ins10 ins30 ins50; do
    (
        mkdir -p $R/$s $D/$s/gam
        python3 scripts/regions/make_reads_indel.py $SRC/A_ctrl_chr6.250.fq $R/$s/A_ctrl_chr6.250.fq ${s:0:3} ${s:3}
        ln -sf ../../hg002_reads/A_ctrl_chr6.250.truth.gam $R/$s/A_ctrl_chr6.250.truth.gam
        for a in gssw xdrop xdrop_g8 xdrop_g16 xdrop_g24 xdrop_g32 xdrop_g56 xdrop_g64 xdrop_g80; do
            case $a in
                gssw) opts= ;;
                xdrop) opts="--xdrop-alignment" ;;
                xdrop_g*) opts="--xdrop-alignment --max-gap-length ${a#xdrop_g}" ;;
            esac
            OMP_NUM_THREADS=1 bench/bin/vg-native-fix-hgc map -x $IDX.xg -g $IDX.gcsa -i -f $R/$s/A_ctrl_chr6.250.fq \
                -t 1 $opts > $D/$s/gam/e2e.pe.A_ctrl_chr6.250.native.$a.r1.gam 2> /dev/null
            echo "$s $a rc=$?"
        done
    ) &
done
wait

for s in del10 del30 del50 ins10 ins30 ins50; do
    python3 scripts/summary/eval_accuracy_hg002.py $D/$s $R/$s scripts/regions/regions_hg002.tsv > $D/$s.eval.log 2>&1
done
python3 scripts/summary/indel_gap_table.py $D bench/runs/hgc_bench > $D/table.tsv
echo "done $(date -u +%FT%TZ)"
