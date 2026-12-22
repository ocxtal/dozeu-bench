#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N vgbench
#$ -pe def_slot 16
#$ -l s_vmem=8G,mem_req=8G
#$ -l hostname=pc0*
#$ -binding linear:1
#$ -j y
#$ -o bench/runs/hgc_bench/logs/
# scripts/run/hg002_bench3_t1.sh on HGC, for one region and read length: the same phases and
# aligners, PE, 1 thread per run. The job is bound to one core per slot ($SGE_BINDING) and each run is
# pinned with taskset to two of these cores: vg map -t 1 has a second thread (the libvgio output writer,
# which waits by yielding) that takes about half of a shared core on this kernel. So a job runs NSLOTS/2
# runs at a time, each pair of cores its share of the runs one after another. Submit from the project
# root with an even slot count, e.g.
#   qsub scripts/run/hgc_bench.sh D_SMN 250 1              # REGION LENGTH [REPS], REPS default "1 2 3 4 5"
#   qsub -pe def_slot 8 scripts/run/hgc_bench.sh B_MHC 100
# The binaries are -march=native builds on pc045 (AMD EPYC 9654), so the job asks for the pc001-pc061
# nodes (the same type as pc045); on another CPU it runs nothing.
# Inputs are copied to $TMPDIR (home is NFS). Each run writes $OUT/runs/<label>.json (the fields of
# run_bench.py; scripts/summary/hgc_bench.sh collects them into runs.jsonl); a run with a record is skipped, so
# the same qsub continues an interrupted job. GAM of e2e rep 1 goes to $OUT/gam, probe output to $OUT/probe.
REGION=$1
LENGTH=$2
REPS=${3:-1 2 3 4 5}
OUT=bench/runs/hgc_bench
CPU="AMD EPYC 9654 96-Core Processor"

model=$(grep -m1 "model name" /proc/cpuinfo | sed 's/.*: //')
echo "job $JOB_ID: $REGION $LENGTH reps $REPS on $(hostname) ($model), $NSLOTS slots, $(date -u +%FT%TZ)"
if [ "$model" != "$CPU" ]; then
    echo "not $CPU: no run"
    exit 0
fi

CHROM=$(awk -v r=$REGION '$1 == r {print $2; exit}' scripts/regions/regions_hg002.tsv)  # one row per haplotype
L=$TMPDIR
mkdir -p $L/out $OUT/runs $OUT/gam $OUT/probe
cp bench/bin/vg-native-fix-hgc bench/bin/vg-native-probe-hgc $L/
cp data/hprc-release2/map-index/haplotype-aware/$CHROM.xg data/hprc-release2/map-index/haplotype-aware/$CHROM.gcsa \
   data/hprc-release2/map-index/haplotype-aware/$CHROM.gcsa.lcp $L/
cp bench/regions/hg002_reads/$REGION.$LENGTH.fq bench/regions/hg002_reads/$REGION.$LENGTH.one.fq \
   bench/regions/hg002_reads/$REGION.$LENGTH.c1.fq $L/
echo "inputs copied $(date -u +%FT%TZ)"

ALIGNERS="gssw xdrop gssw_qa xdrop_qa"
if [ $LENGTH = 250 ]; then
    for n in 8 16 24 32 56 64 80; do ALIGNERS="$ALIGNERS xdrop_g$n xdrop_g${n}_qa"; done
fi

run() {  # CPUS PHASE ALIGNER REP
    cpus=$1 phase=$2 aligner=$3 rep=$4
    label=$phase.pe.$REGION.$LENGTH.native.$aligner.r$rep
    [ -e $OUT/runs/$label.json ] && return
    case $phase in
        e2e) build=fix reads=fq ;;
        load) build=fix reads=one.fq ;;
        breakdown) build=probe reads=c1.fq ;;
    esac
    opts=
    a=$aligner
    case $a in *_qa) opts="--qual-adjust"; a=${a%_qa} ;; esac
    case $a in
        xdrop) opts="$opts --xdrop-alignment" ;;
        xdrop_g*) opts="$opts --xdrop-alignment --max-gap-length ${a#xdrop_g}" ;;
    esac
    cmd="taskset -c $cpus $L/vg-native-$build-hgc map -x $L/$CHROM.xg -g $L/$CHROM.gcsa -i -f $L/$REGION.$LENGTH.$reads -t 1 $opts"
    out=/dev/null
    [ $phase = e2e ] && out=$L/out/$label.gam
    probe=
    [ $build = probe ] && probe=$L/out/$label.tsv
    rc=0
    TIMEFORMAT="%3R %3U %3S"
    { time env OMP_NUM_THREADS=1 ${probe:+VG_PROBE=$probe} $cmd > $out 2> $L/out/$label.err; } 2> $L/out/$label.time || rc=$?
    read wall user sys < $L/out/$label.time
    gam=null
    if [ $phase = e2e ]; then
        if [ $rep = 1 ]; then mv $out $OUT/gam/$label.gam; gam="\"$OUT/gam/$label.gam\""; else rm -f $out; fi
    fi
    probe_rec=null
    if [ -n "$probe" ]; then mv $probe $OUT/probe/$label.tsv; probe_rec="\"$OUT/probe/$label.tsv\""; fi
    printf '{"phase": "%s", "region": "%s", "chrom": "%s", "length": %d, "march": "native", "aligner": "%s", "mode": "pe", "rep": %d, "label": "%s", "cmd": "%s", "probe": %s, "gam": %s, "returncode": %d, "wall_s": %s, "user_s": %s, "sys_s": %s, "cpus": "%s", "host": "%s", "job": "%s", "time_utc": "%s"}\n' \
        $phase $REGION $CHROM $LENGTH $aligner $rep $label "$cmd" $probe_rec $gam $rc $wall $user $sys $cpus \
        $(hostname) $JOB_ID $(date -u +%FT%TZ) > $OUT/runs/$label.json
    echo "$label rc=$rc wall=$wall cpus=$cpus"
}

# rep outermost so that the reps of one configuration run at different times
TASKS=()
for rep in $REPS; do
    for phase in e2e load breakdown; do
        for aligner in $ALIGNERS; do
            TASKS+=("$phase $aligner $rep")
        done
    done
done
CPUS=($SGE_BINDING)
N=$((${#CPUS[@]} / 2))  # runs at a time, two cores each
echo "${#TASKS[@]} runs, $N at a time, on CPUs ${CPUS[*]}"
for ((i = 0; i < N; i++)); do
    for ((k = i; k < ${#TASKS[@]}; k += N)); do
        run ${CPUS[2*i]},${CPUS[2*i+1]} ${TASKS[$k]}
    done &
done
wait
echo "done $(date -u +%FT%TZ)"
