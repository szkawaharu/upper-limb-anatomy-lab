#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tag=${1:-adaptive-visual-ring1800}
D=../grid1400
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz" &
p1=$!
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz" &
p2=$!
wait "$p1";wait "$p2"
python research/20261231-2100/evaluate-shared-midpost2100.py "$tag"
# Contact and both-direction all-82-bone screens are independent.
mkdir -p ../grid1130
python research/20261231-2030/contact-shared-midpost2030.py "$tag" &
p1=$!
python research/20270101-1130/joint-bone-screen1130.py "$tag" &
p2=$!
python research/20270102-1800/source-crease1800.py "$tag"
wait "$p1";wait "$p2"
python research/20270101-1130/joint-parent-contact-diff1130.py "$tag"
