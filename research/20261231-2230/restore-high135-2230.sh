#!/bin/bash
# Recovery of validated source/cache and previous diagnostic only; no production changes.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
G=../grid2230; D=../grid1400; P=research/20261231-2230
mkdir -p "$G" "$D" ../grid1500 ../grid1330 ../contact1000 ../grid2200 ../grid2030
if [ ! -f /tmp/atlas0530/FMA34682.stl ];then
  ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$G/atlas.log"
fi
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
print('156 immutable atlas files verified against durable prior receipt')
PY
if [ ! -f /tmp/stock-component1000/receipt.json ];then node research/20261231-1000/stock-broad1000.cjs > "$G/stock.log";fi
python - <<'PY'
import json,gzip,hashlib
from pathlib import Path
r=Path('/tmp/stock-component1000');a=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));b=json.load(open(r/'receipt.json'))
assert b['allPassed'] and b['source']==a['source'] and b['poses']==a['poses']
for q in b['source']:
 for f in q['files'].values():assert hashlib.sha256((r/'reference'/f['name']).read_bytes()).hexdigest()==f['sha']
for q in b['poses']:
 for f in q['files'].values():assert hashlib.sha256((r/f['name']).read_bytes()).hexdigest()==f['sha']
print('17 stock muscles and 6 posed rigs, exact receipt and files verified')
PY
if [ ! -f ../grid1500/deltoid-raw/receipt.json ];then node research/20261231-1900/deltoid-raw1900.mjs > "$G/raw.log";fi
if [ ! -f "$D/shared-midpost-canonical-partition-h6-p000/shared-midpost-canonical-partition2100.json" ];then
 python research/20261231-2100/partition-shared-midpost2100.py 6 000 8 > "$G/partition.log"
fi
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
g++ -O3 -std=c++17 -shared -fPIC -pthread -ffp-contract=off research/20261231-1330/closed-distance1330.cpp -o ../grid1330/closed-distance1330.so
cp research/20261231-2130/mid-contact-alpha-polish2130-5.npz "$D/"
cp research/20261231-2200/ray-guide-fit-large2200-common-unaccepted-localpolish2100.npz "$D/"
cp research/20261231-2200/{ray-safe-guide2200.json,ray-safe-guide10mm2200.json,source-ray-bone-exposure2200-witnesses.json.gz,source-ray-bone-exposure2200.json,mid-ray-target2200.json} ../grid2200/
if [ "$#" -eq 0 ];then set -- mid-contact-alpha-polish2130-5 ray-guide-fit-large2200-common-unaccepted-localpolish2100;fi
for tag in "$@"; do
 if [ ! -f "$D/$tag.npz" ];then cp "$P/$tag.npz" "$D/";fi
 python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
 python research/20261231-2100/evaluate-shared-midpost2100.py "$tag"
 python research/20261231-2030/contact-shared-midpost2030.py "$tag"
done
