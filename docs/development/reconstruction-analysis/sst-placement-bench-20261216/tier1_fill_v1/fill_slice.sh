#!/bin/bash
# Tier 1 sST nucleus route, image fill 2026-12-18 (same route and settings as the full run of 2026-12-17; user decision 2026-12-17): in-spot mhast_hand+hipt, gap gap_centroid_hand+hipt
# (training-free), gap expression nearest_donor, engine_oos_v2, every step at 8 threads. One slice: $1 = SID, $2 = GPU.
set -u
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8 \
       PYTHONHASHSEED=0 TF_FORCE_GPU_ALLOW_GROWTH=true
R=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE
Q=$R/sst_placement_bench_20261216
S=$Q/scripts_v20
E=$Q/engine_oos_v2/code
PY=/root/revise_envs/rescore_20261209/venv/bin/python
T=$Q/tier1_fill_v1; IN_ARM=mhast_hand+hipt; GAP=gap_centroid_hand+hipt; MODE=nearest_donor
SID=$1; GPU=$2; L=$T/logs/$SID; mkdir -p $L
[ -f $T/done/$SID ] && { echo "$SID already done"; exit 0; }
cd /tmp
step() { local name=$1; shift; local t=$(date +%s); "$@" > $L/$name.log 2>&1; local rc=$?; echo "$(date +%H:%M:%S) $SID $name rc=$rc $(( $(date +%s) - t ))s"; [ $rc = 0 ] || { tail -5 $L/$name.log | sed "s/^/  $SID | /"; exit 1; }; }
# StarDist re-extracts its pretrained zip into ~/.keras on every load: a private HOME per slice avoids the race.
SDH=/tmp/sdhome/$SID; mkdir -p $SDH/.keras/models/StarDist2D/2D_versatile_he
cp /root/.keras/models/StarDist2D/2D_versatile_he/2D_versatile_he.zip $SDH/.keras/models/StarDist2D/2D_versatile_he/
gpu() { flock $T/locks/gpu$GPU.$(hostname).lock env CUDA_VISIBLE_DEVICES=$GPU "$@"; }
# image found 2026-12-18 (10x microscope H&E / GEO zip hires): stage from tier1_fill_v1/image_records
REC=$(ls $T/image_records/$SID.json 2>/dev/null)
RECON=$R/tier1_runs_20261117/outputs/sST/$SID/$SID/reconstruction.json
[ -n "$REC" ] || { echo "$SID no image record"; exit 1; }
[ -f $T/stage/$SID.json ] || step stage $PY $S/tier1_sst_nucleus_route.py stage --sid $SID --root $T --spotiphy-record $REC --reconstruction $RECON
IMG=$T/image/$SID/he-crop.png; META=$T/image/$SID/image_transform.json; SEG=$T/seg/$SID
REF=$($PY -c "import json;print(json.load(open('$T/stage/$SID.json'))['reference'])")
BROAD=$($PY -c "import json;print(json.load(open('$T/stage/$SID.json'))['broad_column'])")
[ -f $SEG/nuclei.csv ] || step segment gpu env HOME=$SDH /root/revise_envs/spotiphy013/bin/python $S/sst_placement_bench.py segment --image $IMG --meta $META --out $SEG --upsample 2
[ -f $SEG/features_hand_seg.npy ] || step features $PY $S/sst_placement_bench.py features --image $IMG --meta $META --seg $SEG
[ -f $SEG/features_hipt_seg.npy ] || step hipt gpu /root/revise_envs/istar_venv/bin/python $S/sst_placement_bench.py hipt --image $IMG --meta $META --seg $SEG \
   --upstream $R/baseline_integration_20261009_run1/baselines/istar/upstream --weights $R/baseline_integration_20261009_run1/raw_data/HIPT_weights/vit256_small_dino.pth
CASE=$T/cases/$SID/off0/seg; SIM=$T/sim/$SID/off0
[ -f $CASE/application.yaml ] || step prepare $PY $S/sst_placement_bench.py prepare --sim $SIM --seg $SEG --condition seg --reference $REF --broad-column $BROAD --sample-id ${SID}_nuclei --out $CASE
[ -f $CASE/revise/SVC.h5ad ] || step engine1 env PYTHONPATH=$E $PY $E/reconstruct.py --config $CASE/application.yaml
[ -f $CASE/arms/$IN_ARM.csv ] || step arms $PY $S/sst_placement_bench.py arms --case $CASE --sim $SIM --seg $SEG --condition seg \
   --reference $REF --broad-column $BROAD --feature-sets hand+hipt --only $IN_ARM
[ -f $CASE/arms/$GAP.csv ] || step gap_arm $PY $S/sst_placement_bench.py gap-arms --case $CASE --sim $SIM --seg $SEG --condition seg \
   --in-arm $IN_ARM --feature-sets hand+hipt --only $GAP --sample-seeds 0
W=$CASE/route_${GAP}_$MODE; C=$T/cells/$SID
[ -f $W/application.yaml ] || step engine_check $PY $S/sst_placement_bench.py engine-check --case $CASE --reference $REF \
   --broad-column $BROAD --in-arm $IN_ARM --gap-arm $GAP --gap-expression $MODE --out $W
[ -f $W/revise/SVC_out_of_spot.h5ad ] || step engine2 env PYTHONPATH=$E $PY $E/reconstruct.py --config $W/application.yaml
step compare $PY $S/sst_placement_bench.py engine-compare --case $CASE --reference $REF --broad-column $BROAD \
   --in-arm $IN_ARM --gap-arm $GAP --gap-expression $MODE --out $W
[ -f $C/cells.json ] || step cells $PY $S/tier1_sst_nucleus_route.py cells --sid $SID --root $T --run $W/revise --out $C
step score env PYTHONPATH=$R/tier1_a1_raw_resolution_20261214/scripts $PY $S/tier1_sst_nucleus_route.py score --sid $SID --root $T \
   --cells $C --method REVISE-nuclei --threads 8 --c4-threads 8 --score-dir score
step subtypes $PY $S/tier1_sst_nucleus_route.py subtypes --sid $SID --root $T --score-dir score \
   --subtype-scripts $R/tier1_subtype_resolution_cell_20261214/scripts_v1
mkdir -p $T/done; date -u +%FT%TZ > $T/done/$SID
echo "$(date +%H:%M:%S) SLICE-DONE $SID"
