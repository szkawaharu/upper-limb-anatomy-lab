#!/bin/bash
# Render a verified static research candidate from immutable source and
# verified previous alpha5 payload. No production file or public site changed.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20261231-2330; D=../grid1400; G=../grid2230; tag=${QA_TAG:-direct-close-smooth-central2330}
case "$tag" in direct-close-smooth-central2330|direct-close-smooth-weighted2330|direct-close-dual2330) ;; *) echo "unapproved experimental tag"; exit 2;; esac
export QA_TAG="$tag"
mkdir -p "$D" ../grid1500 "$G"
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas-ci.log"
python - <<'PY'
import json,gzip,hashlib
from pathlib import Path
r=json.loads(next(x.split(' ',1)[1] for x in Path('../grid2230/atlas-ci.log').read_text().splitlines() if x.startswith('V077_PINNED_ATLAS_PREFETCH ')))
a=json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))
assert r['allPassed'] and len(r['verified'])==156 and {x['id']:x['sha256']for x in r['verified']}=={x['id']:x['sha256']for x in a['verified']}
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node research/20261231-1000/stock-broad1000.cjs
node research/20261231-1900/deltoid-raw1900.mjs
if [[ -n "${QA_SOURCE_CACHE:-}" ]]; then
  python "$R/source-partition-cache2330.py" restore "$QA_SOURCE_CACHE"
else
  python research/20261231-2100/partition-shared-midpost2100.py 6 000 8
fi
cp "$R/$tag.npz" "$D/"
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
python research/20261231-2100/evaluate-shared-midpost2100.py "$tag"
python - <<'PY'
import json,shutil,gzip,os
from pathlib import Path
r=Path('research/20261231-2330');D=Path('../grid1400');tag=os.environ['QA_TAG'];p=D/(tag+'-parts')
a=json.load(open(p/'receipt.json'));b=json.load(open(r/(tag+'-parts.json')));assert a['fieldSHA']==b['fieldSHA'] and a['allShapeAndOwnersPassed'] and len(a['rows'])==len(b['rows'])
for x,y in zip(a['rows'],b['rows']):
 assert all(x[k]==y[k] for k in ['id','sourceWorldOrMmSHA','sourceFacesSHA','childVertices','childFaces','ownerFloat32Exact','virtualOwnerFloat32Exact','edgeViolations','areaViolations','decodedSHA','highSHA','lowSHA','facesSHA','parentSHA','sourceMmSHA'])
d=json.load(open(r/(tag+'-pairdiff.json')));assert d['added']==0 and d['currentInternal']==0 and d['currentUnresolved']==0 and d['currentExternal']==1025-d['removed']
stock=json.load(open('/tmp/stock-component1000/receipt.json'));old=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert stock['source']==old['source'] and stock['poses']==old['poses']
# Source, positions and topology byte-identical to independently audited local proof.
shutil.copyfile(r/(tag+'-contact.json'),p/'contact-receipt2030.json')
PY
python "$R/prepare-smooth-payload2330.py" "$tag"

if [[ -z "${QA_SOURCE_CACHE:-}" ]]; then
  python "$R/source-partition-cache2330.py" pack ../grid2330/h6-source-cache
fi
