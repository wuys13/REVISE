#!/bin/bash
# download each 10x Visium v2 microscope image, crop to the spot region at 0.5 um/px, delete the download
set -u -o pipefail
W=/home/orca/.cache/revise-session-scratch/fill_20261218/crc
cd /home/orca/projects/revise-2.0
for spec in Cancer_P2:btf:P2CRC Normal_P3:tif:P3NAT Normal_P5:tif:P5NAT; do
  IFS=: read a ext s <<< "$spec"
  N=Visium_V2_Human_Colon_$a; F=$W/${N}_tissue_image.$ext; O=$W/crop_$s
  [ -f $O/crop.json ] && { echo "$s already cropped"; continue; }
  echo "$(date +%T) download $N"
  curl -sS --retry 5 -C - -o $F "https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/$N/${N}_tissue_image.$ext" || exit 1
  ls -l $F
  echo "$(date +%T) crop $s"
  .venv/bin/python -I scripts/tier1_sst_microscope_crop.py --image $F --positions $W/$N/spatial/tissue_positions.csv \
     --scalefactors $W/$N/spatial/scalefactors_json.json --out $O --name ${s}_microscope_crop 2>&1 | grep -v "^rows" || exit 1
  rm -f $F
  echo "$(date +%T) done $s"
done
echo ALL-CROPS-DONE
