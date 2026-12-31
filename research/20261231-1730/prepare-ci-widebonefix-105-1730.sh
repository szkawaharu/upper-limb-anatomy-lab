#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash research/20261231-1700/prepare-ci-yaws-105-1700.sh
D=../grid1400; R=research/20261231-1730
seed=middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630
w="$seed-multiviewwide1730"; t="$w-widebonefix1730"
python "$R/pack-field1730.py" restore "$seed" "$w"
python "$R/pack-field1730.py" restore "$w" "$t"
python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
python research/20261231-1530/evaluate-middle105-h4-1530.py "$t"
python "$R/combined-widebonefix1730.py"
python "$R/prepare-widebonefix-actual1730.py"
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-widebonefix-105-1730/manifest.json'));b=json.load(open('research/20261231-1730/widebonefix-105-manifest1730.json'));assert a==b
PY
