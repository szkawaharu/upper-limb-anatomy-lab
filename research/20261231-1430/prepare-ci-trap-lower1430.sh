#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400;R=research/20261231-1400;N=research/20261231-1430
mkdir -p "$D/trap"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python "$R/compact-trap-sampled1400.py" restore
python -u "$R/partition-trap1400.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/trap-partition-h24-p001/trap-source-partition1400.json'));b=json.load(open('research/20261231-1400/trap-partition24-proof1400.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2'] and not a['parentEdgePartitionIssues']
PY
for a in 0 30 60 90;do
 k="trap-sampled-$a"
 python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
 python -u "$R/evaluate-trap-sampled1400.py" "$a"
done
python "$N/prepare-trap-lower1430.py"
python - <<'PY'
import json,gzip
for p in json.load(gzip.open('research/20261231-1400/trap-sampled-proof1400.json.gz')):
 a=json.load(open('../grid1400/trap-sampled-'+str(p['angle'])+'-part/receipt.json'));b=p['actualSplitShape']
 for prop in ['sourceSHA','facesSHA','parentSHA','highSHA','lowSHA','decodedSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations','ownerFloat32Exact']:assert a[prop]==b[prop],(p['angle'],prop)
PY
