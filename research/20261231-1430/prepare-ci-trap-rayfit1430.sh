#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=../grid1400;R=research/20261231-1400
mkdir -p "$D/trap"
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python research/20261231-0400/restore-extra0400.py research/20261231-0400 "$D/trap-extra"
python "$R/compact-trap-ambient1400.py" restore
python research/20261231-1430/compact-trap-rayfit1430.py restore
python -u "$R/partition-trap1400.py" 24 001 4
python - <<'PY'
import json
a=json.load(open('../grid1400/trap-partition-h24-p001/trap-source-partition1400.json'));b=json.load(open('research/20261231-1400/trap-partition24-proof1400.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2'] and not a['parentEdgePartitionIssues']
PY
for k in trap-ambient-h24-p001-w0-boneguard-neighbor trap-ambient-h24-p001-w0-boneguard-neighbor-rayfit1430;do
 python research/20261231-1000/exact-grid-material1000.py "$D/$k.npz"
 python research/20261231-1200/exact-common-monotone1200.py "$D/$k.npz"
 python -u "$R/evaluate-trap-split1400.py" "$k" 001
done
python research/20261231-1430/prepare-trap-rayfit1430.py
python - <<'PY2'
import json
for k in ["trap-ambient-h24-p001-w0-boneguard-neighbor","trap-ambient-h24-p001-w0-boneguard-neighbor-rayfit1430"]:
 a=json.load(open("../grid1400/"+k+"-part/receipt.json"));b=json.load(open(("research/20261231-1430/" if k.endswith("rayfit1430") else "research/20261231-1400/")+k+"-part-receipt.json"));
 for prop in ["sourceSHA","facesSHA","parentSHA","highSHA","lowSHA","decodedSHA","sourceMmSHA","vertices","childFaces","edgeViolations","areaViolations"]:assert a[prop]==b[prop],(k,prop)
PY2
