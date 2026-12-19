#!/bin/bash
# for each 10x-CRC slice: wait for its crop upload, build records on QZ, launch the route for that slice
set -u
W=/home/orca/.cache/revise-session-scratch/fill_20261218/crc
cd /home/orca/projects/revise-2.0
J=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/sst_placement_bench_20261216/tier1_fill_v1/jobs
NB=6403acda-c1be-4569-beaf-44da0285fad5
for s in ${SLICES:-P2CRC P3NAT P5NAT}; do
  until grep -q "UPLOAD-OK .*/$s/${s}_microscope_crop.tif" $W/upload_crops.log; do
    pgrep -f upload_crops.sh >/dev/null || { echo "uploader gone before $s"; exit 1; }; sleep 60; done
  for a in 1 2 3 4; do
    out=$(timeout 600 tools/revise-qz submit $NB --workdir /tmp --sync --timeout 580 --shell "export NUMPY_MADVISE_HUGEPAGE=0; /root/revise_envs/rescore_20261209/venv/bin/python $J/fill_records.py" 2>&1)
    echo "$out" | grep -q "Visium__10x-CRC__$s" && break; echo "records attempt $a: $(echo "$out" | tail -2)"; sleep 60; done
  echo "$(date +%T) $(echo "$out" | grep RECORDS)"
  for a in 1 2 3 4; do
    out=$(timeout 120 tools/revise-qz submit $NB --workdir /tmp --name sst_route_fill_$s --shell "bash $J/fill_launch.sh $s > $J/fill_launch_$s.log 2>&1" 2>&1)
    echo "$out" | grep -q job_id && break; sleep 60; done
  echo "$(date +%T) launched $s $out"
done
echo ALL-LAUNCHED
