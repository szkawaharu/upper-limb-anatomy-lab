#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash research/20261231-1630/prepare-ci-local-h2-105-1630.sh
D=../grid1400; G=../grid1500; R=research/20261231-1630
mkdir -p ../grid1600
cp "$R/dense-h2-owner-null1630.json" ../grid1600/
cp "$R"/middle-last-local-h2-1600-lastdense1630.{npz,json} "$G/"
k=middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630
python "$R/compact-patchguard1630.py" restore "$k"
cp "$D/$k-compact.npz" "$D/$k.npz"
python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
python research/20261231-1530/evaluate-middle105-h4-1530.py "$k"
python "$R/lastdense-project1630.py"
python research/20261231-1600/hybrid-exact-material1600.py middle-last-local-h2-1600-lastdense1630
python research/20261231-1600/hybrid-exact-mono1600.py middle-last-local-h2-1600-lastdense1630
python "$R/combined-adaptive1630.py"
python research/20261231-1700/prepare-yaws-actual1700.py
python - <<'PY2'
import json
a=json.load(open('../grid1400/actual-yaws-105-1700/manifest.json'));b=json.load(open('research/20261231-1700/yaws-105-manifest1700.json'));assert a==b
PY2
