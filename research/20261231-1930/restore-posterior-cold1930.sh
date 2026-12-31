#!/bin/bash
# Verified checkout at intended research commit, with H4 base payload
# artifact 18321310891 ZIP digest verified separately before extracting
# into ../grid1400/actual-middle-high4-1830. Does not require previously
# derived upper/middle chart lattices for posterior contact experiments.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400;R=research/20261231-1900;N=research/20261231-1930
mkdir -p "$D/trap" ../grid1500 ../grid1930 ../grid1900 ../grid1330 ../contact1000
test -f "$D/actual-middle-high4-1830/manifest.json"
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > "$D/atlas-deltpost1930.log"
python - <<'PY'
import json
from pathlib import Path
p=Path('../grid1400/atlas-deltpost1930.log');r=json.loads(next(x.split(' ',1)[1]for x in p.read_text().splitlines()if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY
node research/20261231-1000/stock-broad1000.cjs
node research/20261231-1430/neighbor-raw1430.mjs
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python "$N/restore-high135-contact1930.py"
node "$R/deltoid-raw1900.mjs"
python "$R/partition-deltpost1900.py" 12 000 4
# Build exact contact/depth executable from prior verified recovery.
python - <<'PY'
from pathlib import Path
import hashlib,json,zipfile,io
p=Path('research/20261230-1600');q=json.load(open(p/'final-recipes1600.json'));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for r in q['parts']:
 b=(p/r['file']).read_bytes();assert len(b)==r['bytes'] and H(b)==r['sha256'];parts.append(b)
raw=b''.join(parts);assert H(raw)==q['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip()is None;O=Path('../recipes1600');O.mkdir(exist_ok=True)
for n in z.namelist():
 f=Path(n);assert not f.is_absolute() and '..'not in f.parts
 if n.endswith('/'):continue
 (O/f).parent.mkdir(parents=True,exist_ok=True);(O/f).write_bytes(z.read(n))
PY
cp ../recipes1600/exact-shared-f641600.py ../contact1000/
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-f641600.cpp -o ../contact1000/strict-triangle-f641600
g++ -O3 -std=c++17 -ffp-contract=off ../recipes1600/strict-triangle-mixed1600.cpp -o ../contact1000/strict-triangle-mixed1600
python research/20261231-1600/build-near-guard1600.py
g++ -O3 -std=c++17 -ffp-contract=off ../contact1000/near-triangle-guard1600.cpp -o ../contact1000/near-triangle-guard1600
g++ -O3 -std=c++17 -shared -fPIC -pthread -ffp-contract=off research/20261231-1330/closed-distance1330.cpp -o ../grid1330/closed-distance1330.so
