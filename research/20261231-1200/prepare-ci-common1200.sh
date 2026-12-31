#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd work1000
mkdir -p source-cache
python - <<'PY'
from pathlib import Path
import json,subprocess,hashlib,zipfile,os
d=Path('source-cache');q=json.load(open('repo/research/20261230-2230/fast-source-proof2230.json'))
for row in q['artifacts']:
 p=d/(str(row['id'])+'.zip')
 with p.open('wb')as f:subprocess.run(['gh','api',f'repos/{os.environ["GITHUB_REPOSITORY"]}/actions/artifacts/{row["id"]}/zip'],stdout=f,check=True)
 b=p.read_bytes();assert len(b)==row['size'] and 'sha256:'+hashlib.sha256(b).hexdigest()==row['digest']
 with zipfile.ZipFile(p) as z:assert z.testzip() is None and all(Path(n).name==n for n in z.namelist());z.extractall(d)
print('Verified immutable source cache artifact digests')
PY
python repo/research/20261230-2230/restore-fast2230.py source-cache
cd repo
R=research/20261231-1200
python "$R/compact-common1200.py" restore
if ! python -u "$R/partition-common-parallel1200.py" 12 000 4; then
 echo 'Parallel source partition failed; deterministic sequential retry'
 python -u "$R/partition-common1200.py" 12 000
fi
python - <<'PY2'
import json
r=json.load(open('../grid1200/partition-h12-p000/common-source-partition1200.json'))
e=json.load(open('research/20261231-1200/common-source-partition12-proof1200.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert r[k]==e[k], k
assert r['exactAreaConservedAllNondegenerateCutParents'] and not r['parentEdgePartitionIssues']
print('immutable source partition coordinates and topology verified')
PY2
pids=()
for m in fixed slide;do
 label="commonrefine-$m-h12-p000-w2.5"
 (python "$R/../20261231-1000/exact-grid-occupied1000.py" "../grid1200/$label.npz" && python "$R/exact-common-monotone1200.py" "../grid1200/$label.npz" && python -u "$R/evaluate-common1200.py" "$m" "$label" 12 000) &pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-common-actual1200.py"
