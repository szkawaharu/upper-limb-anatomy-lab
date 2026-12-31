#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0030;D=../grid1400;G=../grid0030;label=${QA_GROUP:?}
case "$label" in A) samples='134.5625 134.625';; B) samples='134.6875 134.8125';; C) samples='134.875 134.9375';; *) exit 2;; esac
mkdir -p "$D" "$G" ../grid1500
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas-ci.log"
python - <<'PY'
import json,gzip
from pathlib import Path
r=json.loads(next(x.split(' ',1)[1]for x in Path('../grid0030/atlas-ci.log').read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')))
a=json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))
assert r['allPassed'] and len(r['verified'])==156 and {x['id']:x['sha256']for x in r['verified']}=={x['id']:x['sha256']for x in a['verified']}
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node "$R/stock-grid0030.cjs"
ln -s /tmp/stock-grid0030 /tmp/stock-component1000
node research/20261231-1900/deltoid-raw1900.mjs
python research/20261231-2330/source-partition-cache2330.py restore ../grid2330/cache-ci
for a in $samples;do
 tag=sample-${a/./p}-0030
 cp "$R/$tag.npz" "$D/"
 python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
 python "$R/evaluate-sample0030.py" "$tag" "$a"
 python - "$tag" "$a" <<'PY'
import json,shutil,gzip,sys
from pathlib import Path
r=Path('research/20270101-0030');D=Path('../grid1400');tag=sys.argv[1];angle=float(sys.argv[2]);p=D/(tag+'-parts')
a=json.load(open(p/'receipt.json'));b=json.load(open(r/(tag+'-parts.json')));assert a['fieldSHA']==b['fieldSHA']and a['angle']==b['angle']==angle and a['allShapeAndOwnersPassed'] and a['rows']==b['rows']
c=json.load(open(r/(tag+'-contact.json')));assert c['angle']==angle and not c['internalNew']and not c['unresolved']
stock=json.load(open('/tmp/stock-grid0030/receipt.json'));old=json.load(gzip.open(r/'stock-grid-receipt0030.json.gz'));assert stock['source']==old['source']and stock['poses']==old['poses']
shutil.copyfile(r/(tag+'-contact.json'),p/'contact-receipt2030.json')
PY
done
python "$R/prepare-grid-payload0030.py" ../grid0030/midpoint-payload-ci ../grid0030/grid-actual-payload "$label"
