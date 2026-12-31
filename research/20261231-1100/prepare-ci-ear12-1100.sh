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
R=research/20261231-1000
python "$R/compact-fields1000.py" restore
python "$R/compact-candidates1000.py" restore
python "$R/restore-combined1000.py"
python - <<'PY2'
from pathlib import Path
import json,subprocess,hashlib,zipfile,os,numpy as np
R=Path('research/20261231-1000');B=Path('../grid1000/partition16');B.mkdir(parents=True,exist_ok=True)
archive=B/'cache.zip'
with archive.open('wb') as f: subprocess.run(['gh','api',f'repos/{os.environ["GITHUB_REPOSITORY"]}/actions/artifacts/18294177820/zip'],stdout=f,check=True)
H=lambda b:hashlib.sha256(b).hexdigest()
assert H(archive.read_bytes())=='5a393f427fcb93bb5fea8c36a14f0e2d89b17c4fcabdbd4422b41f000d34b86b'
expected=json.load(open(R/'component-source-partition16-1000.json'))
names={'component-source-partition16-1000.npz':expected['arraySHA'],'component-source-partition16-1000-exact.json.gz':expected['exactCoordinatesGzipSHA'],'component-source-partition16-1000.json':None}
with zipfile.ZipFile(archive) as z:
 assert z.testzip() is None
 for k,h in names.items():
  hits=[n for n in z.namelist() if Path(n).name==k];assert len(hits)==1
  b=z.read(hits[0]);assert h is None or H(b)==h
  (B/k).write_bytes(b)
received=json.load(open(B/'component-source-partition16-1000.json'))
for k in ['sourceSHA','sourceFacesSHA','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA','exactCoordinatesGzipSHA','arraySHA','parentCoverage','childFaces']: assert received[k]==expected[k],k
print('Verified partition cache and immutable identities')
selected={}
for p in [R/'selected90-component-material1000.json',R/'guarded-selected90-material1000.json']:
 for row in json.load(open(p))['rows']:
  for field in row['fields']: selected[field['file']]=field
for f,r in selected.items():
 p=Path('../grid1000')/f; assert H(p.read_bytes())==r['fileSHA']
 subprocess.run(['python',str(R/'exact-grid-occupied1000.py'),str(p)],check=True)
 q=json.load(open(p.with_name(r['materialReceipt'])));assert q['allPassed'] and q['fieldSHA']==r['fieldSHA']
print('Rebuilt exact material receipts for all seven fields')
PY2

R2=research/20261231-1100
python "$R2/compact-group7-1100.py" restore
python - <<'PY3'
from pathlib import Path
import subprocess,zipfile,json,hashlib,os
r=json.load(open('research/20261231-1100/h12-partition-cache1100.json'))
p=Path('../grid1100/partition-g7-h12-p010');p.mkdir(exist_ok=True,parents=True);f=p/'artifact.zip'
with f.open('wb')as w:subprocess.run(['gh','api',f'repos/{os.environ["GITHUB_REPOSITORY"]}/actions/artifacts/{r["artifact"]}/zip'],stdout=w,check=True)
H=lambda b:hashlib.sha256(b).hexdigest();assert f.stat().st_size==r['bytes'] and H(f.read_bytes())==r['sha256']
with zipfile.ZipFile(f)as z:
 assert z.testzip()is None
 for n,h in r['members'].items():
  hits=[q for q in z.namelist()if Path(q).name==n];assert len(hits)==1;b=z.read(hits[0]);assert H(b)==h;(p/n).write_bytes(b)
print('Verified exact source-bound partition cache')
PY3
python -u "$R2/merge-partitions1100.py" 12 010
python -u "$R2/ear-partition1100.py" ../grid1100/mixed-h12-p010 ../grid1100/mixed-ear-h12-p010
pids=()
for m in fixed slide;do 
 python -u "$R2/evaluate-mixed1100.py" "$m" 12 010 local -b0.5 &pids+=("$!")
 python -u "$R2/evaluate-mixed1100.py" "$m" 12 010 local -b0.5 -ear &pids+=("$!")
done
for p in "${pids[@]}";do wait "$p";done
python "$R2/prepare-layout-actual1100.py" 12 010
python "$R2/prepare-layout-actual1100.py" 12 010 -ear
