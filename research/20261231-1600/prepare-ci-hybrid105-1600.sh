#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; G=../grid1500; R=research/20261231-1400; N=research/20261231-1530
mkdir -p "$D/trap" "$G/intermediate-actual"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
gzip -dc research/20261231-1500/rig-dense-current1500.json.gz > "$G/rig-dense-current1500.json"
cp research/20261231-1500/trap-intermediate1500.json "$G/"
gzip -dc "$N/intermediate-actual-receipt1530.json.gz" > "$G/intermediate-actual/receipt.json"
cp research/20261231-1500/trap-intermediate-105-1500.npz "$D/"
cp "$N/trap-intermediate-105-1500-rayfit1530-compact.npz" "$D/trap-intermediate-105-1500-rayfit1530.npz"
python research/20261231-1600/compact-mixed-h4-1600.py restore middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600
cp "$D/middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-compact.npz" "$D/middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600.npz"
python -u "$R/partition-trap1400.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/trap-partition-h24-p001/trap-source-partition1400.json'));b=json.load(open('research/20261231-1400/trap-partition24-proof1400.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2']
PY
for k in trap-intermediate-105-1500 trap-intermediate-105-1500-rayfit1530;do
 python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
done
python -u research/20261231-1500/evaluate-trap-intermediate1500.py 105
python -u "$N/evaluate-upper-rayfit105-1530.py" 105
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas-ci1530.log"
python - <<'PY'
import json
from pathlib import Path
p=Path('../grid1500/atlas-ci1530.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node "$N/stock-intermediate1530.cjs"
node research/20261231-1430/neighbor-raw1430.mjs
python -u research/20261231-1430/partition-middle-canonical1430.py 4 000 4
python - <<'PY'
import json
a=json.load(open('../grid1400/middle-canonical-partition-h4-p000/middle-canonical-partition1430.json'));b=json.load(open('research/20261231-1530/middle-canonical-partition-h4-1530.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2']
PY
k=middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600
python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
python -u "$N/evaluate-middle105-h4-1530.py" "$k"
python -u research/20261231-1430/partition-middle-canonical1430.py 8 000 4
python - <<'PY2'
import json
a=json.load(open('../grid1400/middle-canonical-partition-h8-p000/middle-canonical-partition1430.json'));b=json.load(open('research/20261231-1530/middle-canonical-partition-h8-1530.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
PY2
python research/20261231-1600/hybrid-field1600.py "$k"
python research/20261231-1600/hybrid-exact-material1600.py "$k"
python research/20261231-1600/hybrid-exact-mono1600.py "$k"
python research/20261231-1600/hybrid-source1600.py "$k"
python research/20261231-1600/hybrid-evaluate1600.py "$k"
python research/20261231-1600/prepare-hybrid-actual1600.py
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-hybrid-105-1600/manifest.json'));b=json.load(open('research/20261231-1600/hybrid-105-manifest1600.json'));assert a==b
PY
