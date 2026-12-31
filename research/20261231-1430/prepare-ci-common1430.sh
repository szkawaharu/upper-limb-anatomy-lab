#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400;R=research/20261231-1400;N=research/20261231-1430
mkdir -p "$D/trap"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python "$R/compact-trap-sampled1400.py" restore
python -u "$R/partition-trap1400.py" 24 001 4
python research/20261231-1000/exact-grid-material1000.py "$D/trap-sampled-30.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/trap-sampled-30.npz"
python -u "$R/evaluate-trap-sampled1400.py" 30
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-common1430.log"
python - <<'PY2'
import json
from pathlib import Path
p=Path('../grid1400/atlas-common1430.log')
r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed']
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY2
node research/20261231-1000/stock-broad1000.cjs
node "$N/neighbor-raw1430.mjs"
python -u "$N/partition-neighbor-canonical1430.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/neighbor-canonical-partition-h24-p001/neighbor-canonical-partition1430.json'));b=json.load(open('research/20261231-1430/neighbor-canonical-partition1430.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents']and a['closedEdgeIncidence2']
PY
cp "$N/common-subset-30-h24-1430.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/common-subset-30-h24-1430.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/common-subset-30-h24-1430.npz"
python -u "$N/evaluate-common-subset1430.py" common-subset-30-h24-1430
python - <<'PY'
import json
a=json.load(open('../grid1400/common-subset-30-h24-1430-parts/receipt.json'));b=json.load(open('research/20261231-1430/common-subset-30-shape1430.json'));assert a['allShapeAndOwnersPassed'] and a['fieldSHA']==b['fieldSHA']
for r,s in zip(a['rows'],b['rows']):
 for k in ['id','sourceWorldOrMmSHA','sourceFacesSHA','decodedSHA','highSHA','lowSHA','facesSHA','parentSHA','childFaces','childVertices','edgeViolations','areaViolations']:assert r[k]==s[k],(r['id'],k)
PY
python "$N/prepare-common-actual1430.py"
