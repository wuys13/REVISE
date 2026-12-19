#!/bin/bash
# Launcher (jyf-h800), 2026-12-18: the 7 sST slices whose image was found (10x-CRC x3 microscope H&E, GSE225690 x4 hires), same route and settings as the 48, all in parallel.
set -u
export NUMPY_MADVISE_HUGEPAGE=0 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
R=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE
T=$R/sst_placement_bench_20261216/tier1_fill_v1
mkdir -p $T/jobs $T/locks $T/done
# $1 = grep pattern of the slices to launch (GSE225690 first, 10x-CRC after its upload); slices.txt = every record
PAT=${1:?pattern}; TAG=$(printf %s "$PAT" | tr -c 'A-Za-z0-9' _)
ls $T/image_records/*.json | xargs -n1 basename | sed 's/\.json$//' > $T/jobs/slices.txt
grep -- "$PAT" $T/jobs/slices.txt > $T/jobs/slices_$TAG.txt
echo "$(date -u +%FT%TZ) host $(hostname) slices $(wc -l < $T/jobs/slices_$TAG.txt) ($PAT) parallel 7"
sha256sum $T/jobs/fill_slice.sh
nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader
NG=$(nvidia-smi -L | wc -l)
nl -v0 $T/jobs/slices_$TAG.txt | xargs -P 7 -L1 bash -c 'bash '$T'/jobs/fill_slice.sh $1 $(( $0 % '$NG' ))'
echo "$(date -u +%FT%TZ) FILL-DONE $PAT $(ls $T/done | wc -l) done"
