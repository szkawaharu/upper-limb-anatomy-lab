#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; G=../grid1500; U=../grid1800; R=research/20261231-1400; N=research/20261231-1500; L=research/20261231-1800
mkdir -p "$D/trap" "$G" "$U"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
gzip -dc "$N/rig-dense-current1500.json.gz" > "$G/rig-dense-current1500.json"
cp "$N/trap-intermediate1500.json" "$G/"
cp "$N/trap-intermediate-132-1500.npz" "$D/"
cp "$N/trap-intermediate-132-1500-boneguard-compact.npz" "$D/trap-intermediate-132-1500-boneguard.npz"
python -u "$R/partition-trap1400.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/trap-partition-h24-p001/trap-source-partition1400.json'));b=json.load(open('research/20261231-1400/trap-partition24-proof1400.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2']
PY
for k in trap-intermediate-132-1500 trap-intermediate-132-1500-boneguard; do
 python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
done
python -u "$N/evaluate-trap-intermediate1500.py" 132
python -u "$N/evaluate-trap-intermediate-boneguard1500.py" 132
cp "$L"/dense-upper132-R{1,2}-original.npz "$U/"
python "$L/upper132-local-base1800.py"
python "$L/upper132-local-source1800.py"
t=upper132-local-h6-1800-bonecontact1800
cp "$L/$t.npz" "$U/"
python "$L/upper132-local-rational1800.py" "$t"
python "$L/upper132-local-material1800.py" "$t"
python "$L/upper132-local-mono1800.py" "$t"
python "$L/evaluate-upper132-local1800.py" "$t"
python "$L/prepare-upper132-local-actual1800.py"
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-upper132-local-1800/manifest.json'));b=json.load(open('research/20261231-1800/upper132-local-actual-manifest1800.json'));assert a==b
PY
