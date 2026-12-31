#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; R=research/20261231-1900; N=research/20261231-1830
bash "$N/prepare-ci-middle-high4-1830.sh"
base=middle-high-a135-h4-1830-nestedguard-localbone1830-dense2
near="$base-near1830"
t="$near-bonefix1830-half"
python "$N/pack-high-local1830.py" restore "$base" "$near"
python "$N/pack-high-local1830.py" restore "$near" "$t"
python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
python "$N/evaluate-middle-high4-1830.py" "$t"
python "$R/compact-high1900.py" middle "$t"
python "$R/compact-high1900.py" trap upper135-local-h6-transfer1800
python "$R/prepare-high-dualcompact-payload1900.py"
