#!/bin/bash
# Assumes independently verified repo checkout at intended branch commit.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p ../grid1800 ../contact1000 ../grid1330
bash research/20261231-1730/prepare-ci-widebonefix-105-1730.sh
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
D=../grid1400
cp research/20261231-1500/trap-intermediate-132-1500.npz "$D/"
cp research/20261231-1500/trap-intermediate-132-1500-boneguard-compact.npz "$D/trap-intermediate-132-1500-boneguard.npz"
for tag in trap-intermediate-132-1500 trap-intermediate-132-1500-boneguard; do
 python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
done
python research/20261231-1500/evaluate-trap-intermediate1500.py 132
python research/20261231-1500/evaluate-trap-intermediate-boneguard1500.py 132
python research/20261231-1800/dense-upper132-bone1800.py
python research/20261231-1800/upper132-local-base1800.py
python research/20261231-1800/upper132-local-source1800.py
tag=upper132-local-h6-1800
python research/20261231-1800/upper132-local-rational1800.py "$tag"
python research/20261231-1800/upper132-local-material1800.py "$tag"
python research/20261231-1800/upper132-local-mono1800.py "$tag"
python research/20261231-1800/evaluate-upper132-local1800.py "$tag"
python research/20261231-1530/intermediate-contact1530.py 132 trap-intermediate-132-1500
python research/20261231-1530/intermediate-contact1530.py 132 "$tag"
