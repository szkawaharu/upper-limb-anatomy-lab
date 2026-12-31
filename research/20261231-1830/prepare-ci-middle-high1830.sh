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
python - <<'PY2'
import json
from pathlib import Path
p=Path('../grid1400/atlas-middlehigh1830.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY2
node research/20261231-1000/stock-broad1000.cjs
node research/20261231-1430/neighbor-raw1430.mjs
python research/20261231-1430/partition-middle-canonical1430.py 16 000 4
for m in middle-high-a135-h16-1830-admm025trial middle-high-a135-h16-1830-admm025trial-boneguard1830;do
cp "$N/$m.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$m.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$m.npz"
python "$N/evaluate-middle-high1830.py" "$m"
done
python "$N/prepare-middle-high-payload1830.py"
