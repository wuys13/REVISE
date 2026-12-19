# Tier 1 pilot v2: in-spot mhast_hand+hipt (unchanged) + gap gap_centroid_hand+hipt (training-free, pre-registered pick)
# x gap expression {weighted (rule pick), nearest_donor}; engine_oos_v2; every scorer step at 8 threads (A1 root).
# Also rescore the v1 route (HEDeST gap, weighted) at 8 threads as the reference.
set -u
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8 PYTHONHASHSEED=0
R=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE
Q=$R/sst_placement_bench_20261216
S=$Q/scripts_v19
E=$Q/engine_oos_v2/code
PY=/root/revise_envs/rescore_20261209/venv/bin/python
T=$Q/tier1_pilot; IN_ARM=mhast_hand+hipt; GAP=gap_centroid_hand+hipt
SPP="env PYTHONPATH=$R/tier1_a1_raw_resolution_20261214/scripts"
cd /tmp
one() {
  SID=$1; L=$T/logs_v2/$SID; mkdir -p $L
  REF=$($PY -c "import json;print(json.load(open('$T/stage/$SID.json'))['reference'])")
  BROAD=$($PY -c "import json;print(json.load(open('$T/stage/$SID.json'))['broad_column'])")
  CASE=$T/cases/$SID/off0/seg; SIM=$T/sim/$SID/off0; SEG=$T/seg/$SID
  step() { local name=$1; shift; local t=$(date +%s); "$@" > $L/$name.log 2>&1; local rc=$?; echo "$SID $name rc=$rc $(( $(date +%s) - t ))s"; return $rc; }
  [ -f $CASE/arms/$GAP.csv ] || step gap_arm $PY $S/sst_placement_bench.py gap-arms --case $CASE --sim $SIM --seg $SEG --condition seg \
     --in-arm $IN_ARM --feature-sets hand+hipt --only $GAP --sample-seeds 0 || return 1
  step score_v1t8 $SPP $PY $S/tier1_sst_nucleus_route.py score --sid $SID --root $T --cells $T/cells/$SID/$IN_ARM \
     --method REVISE-nuclei --threads 8 --c4-threads 8 --score-dir score_v1t8
  for MODE in weighted nearest_donor; do
    W=$CASE/route_v2_${GAP}_$MODE; C=$T/cells/$SID/v2_$MODE
    [ -f $W/application.yaml ] || step engine_check_$MODE $PY $S/sst_placement_bench.py engine-check --case $CASE --reference $REF \
       --broad-column $BROAD --in-arm $IN_ARM --gap-arm $GAP --gap-expression $MODE --out $W || return 1
    [ -f $W/revise/SVC_out_of_spot.h5ad ] || step engine2_$MODE env PYTHONPATH=$E $PY $E/reconstruct.py --config $W/application.yaml || return 1
    step compare_$MODE $PY $S/sst_placement_bench.py engine-compare --case $CASE --reference $REF --broad-column $BROAD \
       --in-arm $IN_ARM --gap-arm $GAP --gap-expression $MODE --out $W; tail -1 $L/compare_$MODE.log
    step cells_$MODE $PY $S/tier1_sst_nucleus_route.py cells --sid $SID --root $T --run $W/revise --out $C || return 1
    step score_$MODE $SPP $PY $S/tier1_sst_nucleus_route.py score --sid $SID --root $T --cells $C --method REVISE-nuclei \
       --threads 8 --c4-threads 8 --score-dir score_v2_$MODE
  done
  echo "PILOT-V2-SLICE-DONE $SID"
}
set -- Visium__Visium-mouse-brain__ST-mouse-brain Visium__E-MTAB-13530__P17-B2 Visium__GSE243280__Sample-1 \
       Visium__E-MTAB-13530__P11-T1 Visium__zenodo.4739739__CID4465 Visium__GSE210041__GSM6415705
for SID in "$@"; do one $SID & done
wait
echo PILOT-V2-DONE
