# Launcher (jyf-h800-1): copies the per-slice script into the root, runs the slices __PAR__ at a time, GPU = slot % 8.
set -u
R=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE
T=$R/sst_placement_bench_20261216/tier1_full_v1
mkdir -p $T/jobs $T/locks $T/done
cat > $T/jobs/full_slice.sh <<'SLICE'
__SLICE__
SLICE
echo "__SIDS__" | tr ' ' '\n' > $T/jobs/slices.txt
echo "$(date -u +%FT%TZ) host $(hostname) slices $(wc -l < $T/jobs/slices.txt) parallel __PAR__"
sha256sum $T/jobs/full_slice.sh
nl -v0 $T/jobs/slices.txt | xargs -P __PAR__ -L1 bash -c 'bash '$T'/jobs/full_slice.sh $1 $(( $0 % 8 ))'
echo "$(date -u +%FT%TZ) FULL-DONE $(ls $T/done | wc -l) done"
