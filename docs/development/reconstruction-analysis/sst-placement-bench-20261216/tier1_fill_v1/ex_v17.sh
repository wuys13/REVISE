# Fig. 3 examples v17 (2026-12-18): v16 with normal_colon (P5NAT) and normal_colon_p3 (P3NAT) drawn from all route
# nuclei (in spot + out of spot, tier1_fill_v1: microscope H&E of the same Visium v2 section); bars = all-cells metrics.
set -u
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8 PYTHONHASHSEED=0
R=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE
F=$R/fig3_examples_20261215; T=$R/sst_placement_bench_20261216/tier1_fill_v1; LE=/root/revise_envs/rescore_20261209
PY=$LE/venv/bin/python
cd /tmp
mkdir -p $T/figures
[ -d $F/extract_v9 ] || cp -a $F/extract_v8 $F/extract_v9
for SID in Visium__10x-CRC__P5NAT Visium__10x-CRC__P3NAT; do
$PY - <<PYEOF
import anndata as ad, pandas as pd
c = '$T/cells/$SID'
a = ad.read_h5ad(c + '/cells_all.h5ad', backed='r')
pos = pd.read_csv(c + '/positions_all.csv', dtype={'cell_id': str}).set_index('cell_id')
obs = a.obs
t = pd.DataFrame({'unit_id': obs.index.astype(str), 'x': pos.loc[obs.index.astype(str), 'x'].to_numpy(),
                  'y': pos.loc[obs.index.astype(str), 'y'].to_numpy(), 'Level1': obs['revise_Level1'].astype(str).to_numpy(),
                  'in_spot': obs['in_spot'].astype(bool).to_numpy()})
t.to_csv('$T/figures/${SID}.route_all_cells.csv.gz', index=False)
print('UNITS', '$SID', len(t), int(t.in_spot.sum()), int((~t.in_spot).sum()))
PYEOF
rm -rf $F/extract_v9/$SID
env PYTHONPATH=$LE/optional REVISE_TIER1_PACKAGE_ROOT=$LE/package $PY -u $F/scripts_v16/tier1_fig3_examples.py extract-sample \
  --sample-id $SID --modality sST --out $F/extract_v9 --revise-receipt $T/score/$SID/REVISE-nuclei-all/cluster/receipt.json \
  --revise-source 'sST nucleus route, all cells (in spot + out of spot; supplementary scores)' > $F/extract_v9/$SID.extract.log 2>&1
echo extract $SID exit $?
grep -E "CHECK|Error|Traceback" $F/extract_v9/$SID.extract.log | cut -c1-300
done
mkdir -p $F/scripts_v17; cp $F/scripts_v16/tier1_fig3_examples.py $F/scripts_v17/
ls -l $F/scripts_v17/fig3_long_tiles_v17.csv || exit 1
$PY $F/scripts_v17/tier1_fig3_examples.py plot --data $F/extract_v9 --long $F/scripts_v17/fig3_long_tiles_v17.csv --out $F/plots_v17 2>&1 | grep -E "plotted|Error|Traceback"
for f in $F/plots_v17/*.png; do b=$(basename $f); cmp -s $f $F/plots_v16/$b && echo "same $b" || echo "DIFF $b"; done
sha256sum $F/plots_v17/all_sections.pdf $F/plots_v17/summary.csv $F/plots_v17/marker_audit.csv $T/figures/*.route_all_cells.csv.gz
