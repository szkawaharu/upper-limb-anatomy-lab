#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0100;D=../grid1400;G=../grid0100;T=research/20261231-1830
mkdir -p "$D/trap" "$G" ../grid1500 ../grid1800 ../grid1830 ../grid1330 ../contact1000 ../grid2030 ../grid0030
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
node research/20270101-0030/stock-midpoint0030.cjs > "$G/stock-midpoint.log"
ln -s /tmp/stock-midpoint0030 /tmp/stock-component1000
node research/20261231-1900/deltoid-raw1900.mjs > "$G/deltoid-raw.log"
( python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap" && python research/20261231-1400/partition-trap1400.py 24 001 4 && cp research/20261231-1800/upper135-local-h6-transfer1800.npz ../grid1800/upper132-local-h6-1800.npz && python research/20261231-1800/upper132-local-source1800.py ) > "$G/trap-upper-source.log" 2>&1 &
p1=$!
( node research/20261231-1430/neighbor-raw1430.mjs && python research/20261231-1430/partition-middle-canonical1430.py 4 000 4 ) > "$G/trap-middle-source.log" 2>&1 &
p2=$!
python - <<'PY'
import json,hashlib,zipfile,io
from pathlib import Path
p=Path('research/20261230-1600');q=json.load(open(p/'final-recipes1600.json'));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for r in q['parts']:
 b=(p/r['file']).read_bytes();assert len(b)==r['bytes'] and H(b)==r['sha256'];parts.append(b)
raw=b''.join(parts);assert H(raw)==q['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip()is None;O=Path('../recipes1600');O.mkdir(exist_ok=True)
for n in z.namelist():
 f=Path(n);assert not f.is_absolute() and '..'not in f.parts
 if n.endswith('/'):continue
 (O/f).parent.mkdir(parents=True,exist_ok=True);(O/f).write_bytes(z.read(n))
PY
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-f641600.cpp -o ../contact1000/strict-triangle-f641600
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-mixed1600.cpp -o ../contact1000/strict-triangle-mixed1600
python research/20261231-1600/build-near-guard1600.py
g++ -O3 -std=c++17 -ffp-contract=off ../contact1000/near-triangle-guard1600.cpp -o ../contact1000/near-triangle-guard1600
g++ -O3 -std=c++17 -shared -fPIC -pthread -ffp-contract=off research/20261231-1330/closed-distance1330.cpp -o ../grid1330/closed-distance1330.so
wait "$p2"
cp "$T/middle-high-a135-h8-1830-nestedguard-boneguard1830.npz" "$D/"
python "$T/middle-high-nested4-1830.py" 135 4
a=middle-high-a135-h4-1830-nestedguard
b="$a-localbone1830"
t="$b-dense2"
python "$T/pack-high-local1830.py" restore "$a" "$b"
python "$T/pack-high-local1830.py" restore "$b" "$t"
python research/20261231-1000/exact-grid-material1000.py "$D/$t.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$t.npz"
python "$T/evaluate-middle-high4-1830.py" "$t"
wait "$p1"
