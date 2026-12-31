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
R2=research/20261231-1230
R3=research/20261231-1300
mkdir -p ../grid1230 ../grid1300
python "$R2/compact-fields1230.py" restore contour
python -u "$R2/fast-common-evaluate1230.py" cache
python - <<'PY2'
import json
a=json.load(open('../grid1230/common-h12-integer-receipt1230.json'));b=json.load(open('research/20261231-1230/fast-common-equivalence1230.json'))['cache']
for k in ['rawSHA','sourceMmSHA','sourcePartitionSHA','facesSHA','parentSHA','tetSHA','exactCoordinatesDecodedSHA','materialMaskSHA','boundaryMaskSHA','vertices']:assert a[k]==b[k], k
PY2
for m in fixed slide;do
 label="commoncoarsecover-$m-h12-p000-w5"
 python "$R/../20261231-1000/exact-grid-occupied1000.py" "../grid1200/$label.npz"
 python "$R/exact-common-monotone1200.py" "../grid1200/$label.npz"
 python -u "$R2/fast-common-evaluate1230.py" "$m" "$label"
done
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > ../grid1300/atlas-prefetch.log
python - <<'PY2'
import json
from pathlib import Path
l=Path('../grid1300/atlas-prefetch.log').read_text().splitlines();r=json.loads(next(x.split(' ',1)[1]for x in l if x.startswith('V077_PINNED_ATLAS_PREFETCH ')));assert r['allPassed'];Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(r))
PY2
node research/20261231-1000/stock-broad1000.cjs
node "$R3/prepare-serratus1300.mjs"
python - <<'PY2'
import json
from pathlib import Path
p=Path('../grid1300/serratus');q=json.load(open(p/'receipt.json'));ref=json.load(open('research/20261231-1300/serratus-raw-source-receipt1300.json'))
assert q['files']==ref['files'] and q['sourceSHA']==ref['sourceSHA']
m={'files':{}}
for alias,src,dtype,shape in [('sourceFloat32','sourceWorld','<f8',[q['vertices'],3]),('faces','faces','<u4',[q['faces'],3])]:
 a=q['files'][src];m['files'][alias]={'file':a['name'],'sha256':a['sha'],'dtype':dtype,'shape':shape}
(p/'manifest.json').write_text(json.dumps(m))
PY2
python "$R3/canonical-serratus1300.py"
python "$R3/compact-serratus1300.py" restore
python -u "$R3/partition-serratus-canonical1300.py" 12 000 4
python - <<'PY2'
import json
a=json.load(open('../grid1300/serratus-canonical-partition-h12-p000/serratus-canonical-partition1300.json'));b=json.load(open('research/20261231-1300/serratus-canonical-partition-proof1300.json'))
for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],k
assert a['exactAreaConservedAllNondegenerateCutParents'] and a['closedEdgeIncidence2']
PY2
python "$R3/exact-serratus-canonical-material1300.py" ../grid1300/serratus-canonical-chart-h12.npz
python "$R/exact-common-monotone1200.py" ../grid1300/serratus-canonical-chart-h12.npz
python -u "$R3/evaluate-serratus-canonical1300.py" serratus-canonical-chart-h12
python "$R3/prepare-actual-samebody1300.py"
