#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; R=research/20261231-1830
bash "$R/prepare-ci-middle-high1830.sh"
python research/20261231-1430/partition-middle-canonical1430.py 4 000 4
cp "$R/middle-high-a135-h8-1830-nestedguard-boneguard1830.npz" "$D/"
python "$R/middle-high-nested4-1830.py" 135 4
a=middle-high-a135-h4-1830-nestedguard
b="$a-localbone1830"
t="$b-dense2"
python "$R/pack-high-local1830.py" restore "$a" "$b"
python "$R/pack-high-local1830.py" restore "$b" "$t"
python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
python "$R/evaluate-middle-high4-1830.py" "$t"
python "$R/prepare-middle-high4-payload1830.py"
