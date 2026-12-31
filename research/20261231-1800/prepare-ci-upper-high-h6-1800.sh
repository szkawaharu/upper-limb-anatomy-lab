#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
L=research/20261231-1800; N=research/20261231-1500; D=../grid1400; U=../grid1800
bash "$L/prepare-ci-upper132-local1800.sh"
python research/20261231-1400/compact-trap-ambient1400.py restore
python research/20261231-1400/compact-trap-sampled1400.py restore
python research/20261231-1430/compact-trap-rayfit1430.py restore
python "$L/upper125-parent1800.py"
cp "$N/trap-intermediate-130-1500.npz" "$D/"
for tag in trap-intermediate-125-1500 trap-intermediate-130-1500 trap-ambient-h24-p001-w0-boneguard-neighbor; do
 python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
done
python "$L/evaluate-upper125-parent1800.py"
python "$N/evaluate-trap-intermediate1500.py" 130
python "$L/evaluate-upper135-parent1800.py"
for a in 125 130 135;do python "$L/upper${a}-transfer-base1800.py"; done
for a in 125 130 135;do
 t="upper${a}-local-h6-transfer1800"
 if [ "$a" = 125 ];then t="$t-onsetfix1800";fi
 cp "$L/$t.npz" "$U/"
 python "$L/upper${a}-local-rational1800.py" "$t"
 python "$L/upper132-local-material1800.py" "$t"
 python "$L/upper132-local-mono1800.py" "$t"
 python "$L/evaluate-upper${a}-local1800.py" "$t"
done
python "$L/prepare-high-h6-actual1800.py"
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-high-h6-1800/manifest.json'));b=json.load(open('research/20261231-1800/high-h6-actual-manifest1800.json'));assert a==b
PY
