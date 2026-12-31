#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0000;D=../grid1400;G=../grid0000;tag=direct-neighbor-postant-guard0000
mkdir -p "$D" ../grid1500 "$G"
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas-ci.log"
python - <<'PY'
import json,gzip
from pathlib import Path
r=json.loads(next(x.split(' ',1)[1]for x in Path('../grid0000/atlas-ci.log').read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')))
a=json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))
assert r['allPassed'] and len(r['verified'])==156 and {x['id']:x['sha256']for x in r['verified']}=={x['id']:x['sha256']for x in a['verified']}
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node "$R/stock-neighbor0000.cjs"
ln -s /tmp/stock-neighbor0000 /tmp/stock-component1000
node research/20261231-1900/deltoid-raw1900.mjs
python research/20261231-2330/source-partition-cache2330.py restore ../grid2330/cache-ci
cp "$R/$tag.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
python "$R/evaluate-neighbor0000.py" "$tag"
python - <<'PY'
import json,shutil,gzip
from pathlib import Path
r=Path('research/20270101-0000');D=Path('../grid1400');tag='direct-neighbor-postant-guard0000';p=D/(tag+'-parts')
a=json.load(open(p/'receipt.json'));b=json.load(open(r/(tag+'-parts.json')));assert a['fieldSHA']==b['fieldSHA'] and a['angle']==b['angle']==134.5 and a['allShapeAndOwnersPassed'] and len(a['rows'])==len(b['rows'])
for x,y in zip(a['rows'],b['rows']):
 assert all(x[k]==y[k]for k in ['id','sourceWorldOrMmSHA','sourceFacesSHA','childVertices','childFaces','ownerFloat32Exact','virtualOwnerFloat32Exact','edgeViolations','areaViolations','decodedSHA','highSHA','lowSHA','facesSHA','parentSHA','sourceMmSHA'])
d=json.load(open(r/(tag+'-pairdiff0000.json')));assert d['added']==0 and d['removed']==4 and d['currentInternal']==0 and d['currentUnresolved']==0 and d['currentExternal']==1022
stock=json.load(open('/tmp/stock-neighbor0000/receipt.json'));old=json.load(gzip.open(r/'stock-neighbor-receipt0000.json.gz'));assert stock['source']==old['source'] and stock['poses']==old['poses']
shutil.copyfile(r/(tag+'-contact.json'),p/'contact-receipt2030.json')
PY
python "$R/prepare-neighbor-endpoint0000.py" ../grid0000/broad-payload-ci ../grid0000/neighbor-actual-payload
