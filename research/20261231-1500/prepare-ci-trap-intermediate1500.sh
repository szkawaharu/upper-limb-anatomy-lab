#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400; G=../grid1500; R=research/20261231-1400; N=research/20261231-1500
mkdir -p "$D/trap" "$G"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
gzip -dc "$N/rig-dense-current1500.json.gz" > "$G/rig-dense-current1500.json"
cp "$N/trap-intermediate1500.json" "$G/"
cp "$N"/trap-intermediate-*-1500.npz "$D/"
python -u "$R/partition-trap1400.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/trap-partition-h24-p001/trap-source-partition1400.json'));b=json.load(open('research/20261231-1400/trap-partition24-proof1400.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2'] and not a['parentEdgePartitionIssues']
PY
for a in 45 75 105 130 132;do
 k="trap-intermediate-$a-1500"
 python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
 python -u "$N/evaluate-trap-intermediate1500.py" "$a"
done
python "$N/prepare-trap-intermediate1500.py"
python - <<'PY'
import json
a=json.load(open('../grid1400/actual-trap-intermediate/manifest.json'));b=json.load(open('research/20261231-1500/trap-intermediate-manifest1500.json'));assert a==b
PY
