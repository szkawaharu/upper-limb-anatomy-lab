#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash work1000/repo/research/20261231-1300/prepare-ci-samebody1300.sh
cd work1000/repo
R=research/20261231-1330
python "$R/compact-symdepth1330.py" restore
python -u research/20261231-1300/fast-serratus-canonical1300.py cache
for m in fixed slide;do
 k="symdepth-native-serratus-$m-h12"
 python research/20261231-1000/exact-grid-occupied1000.py "../grid1200/$k-lat.npz"
 python research/20261231-1200/exact-common-monotone1200.py "../grid1200/$k-lat.npz"
 python research/20261231-1300/exact-serratus-canonical-material1300.py "../grid1300/$k-serratus.npz"
 python research/20261231-1200/exact-common-monotone1200.py "../grid1300/$k-serratus.npz"
 python research/20261231-1230/fast-common-evaluate1230.py "$m" "$k-lat"
 python research/20261231-1300/fast-serratus-canonical1300.py serratus "$k-serratus"
 python "$R/prepare-actual-symdepth1330.py" "$m"
done
