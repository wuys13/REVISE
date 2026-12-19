#!/bin/bash
set -u -o pipefail
cd /home/orca/projects/revise-2.0
D=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/raw_data_he_20261218/10x_crc_v2
for s in ${SLICES:-P2CRC P3NAT P5NAT}; do
  while [ ! -f /home/orca/.cache/revise-session-scratch/fill_20261218/crc/crop_$s/crop.json ]; do sleep 30; done
  for f in crop.json scalefactors_json.json tissue_positions.csv ${s}_microscope_crop.tif; do
    echo "$(date +%T) upload $s $f"
    .venv/bin/python /tmp/claude-1000/-home-orca-projects-revise-2-0/a610a2fb-1312-4b34-ab72-51768bdba2a2/scratchpad/qz_upload.py /home/orca/.cache/revise-session-scratch/fill_20261218/crc/crop_$s/$f $D/$s/$f 2>&1 | grep -vE "^chunk [0-9]+/[0-9]+ ok" | tail -4 || exit 1
  done
done
echo ALL-UPLOADS-DONE
