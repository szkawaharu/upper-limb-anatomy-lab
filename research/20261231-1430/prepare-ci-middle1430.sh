#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400;R=research/20261231-1400;N=research/20261231-1430
mkdir -p "$D/trap"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python "$R/compact-trap-sampled1400.py" restore
if ! python -u "$R/partition-trap1400.py" 24 001 4; then
 echo "Retry source partition with one worker after explicit worker failure"
 python -u "$R/partition-trap1400.py" 24 001 1
fi
python research/20261231-1000/exact-grid-material1000.py "$D/trap-sampled-60.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/trap-sampled-60.npz"
python -u "$R/evaluate-trap-sampled1400.py" 60
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-middle1430.log"
python - <<'PY'
import json
from pathlib import Path
p=Path('../grid1400/atlas-middle1430.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node research/20261231-1000/stock-broad1000.cjs
node "$N/neighbor-raw1430.mjs"
python -u "$N/partition-middle-canonical1430.py" 16 000 4
python - <<'PY'
import json
a=json.load(open('../grid1400/middle-canonical-partition-h16-p000/middle-canonical-partition1430.json'));b=json.load(open('research/20261231-1430/middle-canonical-partition1430.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2']
PY
cp "$N/middle-separate-a60-h16-1430-ray0.25.npz" "$D/"
python "$N/compact-middle1430.py" restore
for mode in middle-separate-a60-h16-1430-ray0.25 middle-separate-a60-h16-1430-ray0.25-boneguard1430;do
 python research/20261231-1000/exact-grid-material1000.py "$D/$mode.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$mode.npz"
 python -u "$N/evaluate-middle1430.py" "$mode"
done
python - <<'PY'
import json
for mode in ['middle-separate-a60-h16-1430-ray0.25','middle-separate-a60-h16-1430-ray0.25-boneguard1430']:
 a=json.load(open('../grid1400/'+mode+'-part/receipt.json'));b=json.load(open('research/20261231-1430/'+mode+'-part-receipt.json'))
 for k in ['sourceAtlasSHA','sourceFacesSHA','childVertices','childFaces','highSHA','lowSHA','decodedSHA','facesSHA','parentSHA','ownerFloat32Exact','edgeViolations','areaViolations']:assert a[k]==b[k],(mode,k)
PY
python "$N/prepare-middle-actual1430.py"
