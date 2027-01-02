#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p ../grid1800 ../contact1000 ../grid1330 /tmp/atlas0530
# Caller first downloads CI52984189581 artifact18338371381 and verifies original archive SHA.
test -f ../grid2330/cache-ci/cache-manifest.json
python research/20261231-2330/source-partition-cache2330.py restore ../grid2330/cache-ci
python research/20270102-1800/fetch-verified-atlas1800.py
node research/20270101-0030/stock-midpoint0030.cjs
if [ ! -e /tmp/stock-component1000 ]; then ln -s /tmp/stock-midpoint0030 /tmp/stock-component1000; fi
node research/20261231-1900/deltoid-raw1900.mjs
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
python research/20270102-1800/fixed-owner-bone1800.py
