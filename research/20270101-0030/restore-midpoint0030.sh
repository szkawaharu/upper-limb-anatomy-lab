#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0030;D=../grid1400;G=../grid0030
mkdir -p "$D" "$G" ../grid1500 ../grid1330 ../contact1000 ../grid2100 ../grid2030
python research/20261231-2330/source-partition-cache2330.py restore ../grid2330/cache-ci
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas.log"
python - <<'PY'
import json,gzip,hashlib
from pathlib import Path
a=json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))
assert a['allPassed'] and len(a['verified'])==156
for q in a['verified']:
 b=(Path('/tmp/atlas0530')/(q['id']+'.stl')).read_bytes()
 assert len(b)==q['bytes'] and hashlib.sha256(b).hexdigest()==q['sha256']
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==q['gitBlobSha1']
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(a))
print('156 immutable atlas source identities verified')
PY
node "$R/stock-midpoint0030.cjs" > "$G/stock-midpoint.log"
ln -s /tmp/stock-midpoint0030 /tmp/stock-component1000
node research/20261231-1900/deltoid-raw1900.mjs > "$G/raw.log"
python - <<'PY'
import json,hashlib,zipfile,io
from pathlib import Path
p=Path('research/20261230-1600');q=json.load(open(p/'final-recipes1600.json'));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for r in q['parts']:
 b=(p/r['file']).read_bytes();assert len(b)==r['bytes'] and H(b)==r['sha256'];parts.append(b)
raw=b''.join(parts);assert H(raw)==q['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None;O=Path('../recipes1600');O.mkdir(exist_ok=True)
for n in z.namelist():
 f=Path(n);assert not f.is_absolute() and '..' not in f.parts
 if n.endswith('/'):continue
 (O/f).parent.mkdir(parents=True,exist_ok=True);(O/f).write_bytes(z.read(n))
PY
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-f641600.cpp -o ../contact1000/strict-triangle-f641600
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-mixed1600.cpp -o ../contact1000/strict-triangle-mixed1600
python research/20261231-1600/build-near-guard1600.py
g++ -O3 -std=c++17 -ffp-contract=off ../contact1000/near-triangle-guard1600.cpp -o ../contact1000/near-triangle-guard1600
g++ -O3 -std=c++17 -shared -fPIC -pthread -ffp-contract=off research/20261231-1330/closed-distance1330.cpp -o ../grid1330/closed-distance1330.so
for tag in direct-broad-normal0000 direct-neighbor-postant-guard0000; do cp research/20270101-0000/$tag.npz "$D/"; done
python "$R/midpoint-owner0030.py"
