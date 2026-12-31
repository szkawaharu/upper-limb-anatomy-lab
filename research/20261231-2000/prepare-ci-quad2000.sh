#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; R=research/20261231-1900
mkdir -p "$D" ../grid1500
if [ ! -f "$D/actual-middle-high4-1830/manifest.json" ];then
 echo 'Verified previous artifact missing; reconstruct from exact durable source'
 bash research/20261231-1830/prepare-ci-middle-high4-1830.sh
else
 ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-deltpost1900.log"
 python - <<'PY'
import json
from pathlib import Path
p=Path('../grid1400/atlas-deltpost1900.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
 node research/20261231-1000/stock-broad1000.cjs
fi
node "$R/deltoid-raw1900.mjs"
python "$R/partition-deltpost1900.py" 12 000 4
N=research/20261231-1930;M=research/20261231-2000
seed=deltpost-a135-h12-mix0.25-1900-stockguard1900
cp "$R/$seed.npz" "$D/"
python "$N/pack-posterior-screen1930.py" restore "$seed" "$seed-screen1930"
python "$N/backtrack-screen1930.py" "$seed" "$seed-screen1930" .90
python "$N/pack-posterior-screen1930.py" restore "$seed-screen1930-backtrack90" "$seed-screen1930-backtrack90-adaptive1930"
seed="$seed-screen1930-backtrack90-adaptive1930"
candidate=$(python -c "import json;print(json.load(open('research/20261231-2000/quad-selected2000.json'))['candidate'])")
python "$M/pack-posterior-quad2000.py" restore "$seed" "$candidate"
wide=$(python -c "import json;print(json.load(open('research/20261231-2000/quad-selected2000.json'))['diagnostic'])")
python "$M/pack-posterior-quad2000.py" restore "$seed" "$wide"
for t in "$seed" "$candidate" "$wide";do
 python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
 python "$R/evaluate-deltpost1900.py" 135 12 "$t"
done
python "$M/prepare-quad2000-payload.py"
