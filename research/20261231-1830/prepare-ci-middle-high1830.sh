#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
L=research/20261231-1800; D=../grid1400; G=../grid1800; N=research/20261231-1830
# Source-bound high candidate, only 135/171. Exact unchanged original upper.
bash "$L/prepare-ci-upper132-local1800.sh"
python research/20261231-1400/compact-trap-ambient1400.py restore
t=trap-ambient-h24-p001-w0-boneguard-neighbor
python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
python "$L/evaluate-upper135-parent1800.py"
python "$L/upper135-transfer-base1800.py"
u=upper135-local-h6-transfer1800
cp "$L/$u.npz" "$G/"
python "$L/upper135-local-rational1800.py" "$u"
python "$L/upper132-local-material1800.py" "$u"
python "$L/upper132-local-mono1800.py" "$u"
python "$L/evaluate-upper135-local1800.py" "$u"
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-middlehigh1830.log"
node research/20261231-1000/stock-broad1000.cjs
node research/20261231-1430/neighbor-raw1430.mjs
python research/20261231-1430/partition-middle-canonical1430.py 16 000 4
m=middle-high-a135-h16-1830-admm025trial
cp "$N/$m.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$m.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$m.npz"
python "$N/evaluate-middle-high1830.py" "$m"
python "$N/prepare-middle-high-payload1830.py"
