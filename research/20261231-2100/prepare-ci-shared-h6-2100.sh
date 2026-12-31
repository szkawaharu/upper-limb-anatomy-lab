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
Q=research/20261231-2100
tag=shared-preserve-post2100-h6-snapshot200-clusterrepair2100-polish2100
python "$Q/partition-shared-midpost2100.py" 6 000 8
cp "$Q/$tag.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
python "$Q/evaluate-shared-midpost2100.py" "$tag"
python "$Q/prepare-shared-visual2100.py"
