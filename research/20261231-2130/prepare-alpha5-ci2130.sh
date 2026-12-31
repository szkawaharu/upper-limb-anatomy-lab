#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; Q=research/20261231-2130; R=research/20261231-2100
mkdir -p "$D" ../grid1500
test -f "$D/actual-shared-h6-2100/manifest.json"
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-alpha5-2130.log"
python - <<'PY'
from pathlib import Path
import json
p=Path('../grid1400/atlas-alpha5-2130.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node research/20261231-1000/stock-broad1000.cjs
node research/20261231-1900/deltoid-raw1900.mjs
python "$R/partition-shared-midpost2100.py" 6 000 8
tag=mid-contact-alpha-polish2130-5
cp "$Q/$tag.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
python "$R/evaluate-shared-midpost2100.py" "$tag"
python "$Q/prepare-alpha5-visual2130.py"
