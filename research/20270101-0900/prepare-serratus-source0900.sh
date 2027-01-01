#!/bin/bash
set -euo pipefail
# Run from repository root. Reconstruction only, no release files edited.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p ../grid0830/serratus135-cpp
node research/20270101-0300/stock-broad0300.cjs
node research/20270101-0830/prepare-serratus1350830.mjs
python - <<'PY'
import json
from pathlib import Path
a=json.load(open('../grid0830/serratus/receipt.json'));b=json.load(open('research/20270101-0830/serratus-raw-source-receipt0830.json'));assert a==b
m={'files':{}}
for alias,source,dt,shape in [('sourceFloat32','sourceWorld','<f8',[a['vertices'],3]),('faces','faces','<u4',[a['faces'],3])]:
 r=a['files'][source];m['files'][alias]={'file':r['name'],'sha256':r['sha'],'dtype':dt,'shape':shape}
Path('../grid0830/serratus/manifest.json').write_text(json.dumps(m))
PY
python research/20270101-0830/canonical-serratus1350830.py
# The coefficient restore imports the common lattice weight routine, which
# requires the immutable original LAT source pack even without a new LAT field.
python research/20270101-0700/restore-lat-pin-pack0700.py
python research/20270101-0830/compact-serratus0830.py restore
g++ -O3 -std=c++17 research/20270101-0830/exact-serratus-source-cut0830.cpp -lgmpxx -lgmp -o ../grid0830/exact-serratus-source-cut0830
g++ -O3 -std=c++17 -fno-fast-math research/20270101-0830/exact-serratus-source-map0830.cpp -lgmpxx -lgmp -o ../grid0830/exact-serratus-source-map0830
C=../grid0830/serratus135-cpp
../grid0830/exact-serratus-source-cut0830 ../grid0830/serratus/rawAtlas.bin ../grid0830/serratus/faces.bin 124319 248638 24 48 -84 12 11 26 17 "$C/cut" >"$C/cut.log"
python -c "import numpy as n;n.load('../grid0830/serratus-canonical-chart-h12.npz')['field'].astype('<f8').tofile('../grid0830/serratus135-cpp/field.f64')"
../grid0830/exact-serratus-source-map0830 ../grid0830/serratus/rawAtlas.bin "$C/cut-coords.txt" "$C/cut-faces.bin" "$C/cut-tet.bin" "$C/field.f64" 124319 184455 617548 24 48 -84 12 11 26 17 "$C/mapped" >"$C/map.log"
python - <<'PY'
from pathlib import Path
import json,hashlib
q=json.load(open('research/20270101-0830/serratus135-source-map-receipt0830.json'))
for n,h in q['hashes'].items():assert hashlib.sha256((Path('../grid0830/serratus135-cpp')/n).read_bytes()).hexdigest()==h,n
print('exact serratus map restored')
PY
