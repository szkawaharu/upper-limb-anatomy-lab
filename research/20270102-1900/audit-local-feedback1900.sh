#!/bin/bash
# Independent exact encoded proof, parent identity comparison and local
# all82-bone sample screen; no product or actual display acceptance.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tag="$1";G=../grid1900;D=../grid1400
cp "$G/$tag-deltoid.npz" "$D/$tag-deltoid.npz"
python research/20261231-1000/exact-grid-material1000.py "$D/$tag-deltoid.npz" &
p1=$!
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag-deltoid.npz" &
p2=$!
python research/20270102-1900/fine-exact-material1900.py "$tag-fine" &
p3=$!
python research/20270102-1900/fine-exact-mono1900.py "$tag-fine" &
p4=$!
wait "$p1";wait "$p2";wait "$p3";wait "$p4"
python - "$tag" <<'PY'
import json,sys
from pathlib import Path
t=sys.argv[1];G=Path('../grid1900');D=Path('../grid1400');assert all(json.load(open(p))['allPassed']for p in [D/(t+'-deltoid-exact-material.json'),D/(t+'-deltoid-exact-monotone.json'),G/(t+'-fine-meta-exact-material.json'),G/(t+'-fine-meta-exact-monotone.json')])
PY
python research/20261231-2100/evaluate-shared-midpost2100.py "$tag-deltoid" &
p1=$!
python research/20270102-1900/evaluate-hybrid-serratus1900.py "$tag" &
p2=$!
wait "$p1";wait "$p2"
python research/20270102-1900/encoded-hybrid-child-census1900.py "$tag" "$D/$tag-deltoid-parts" "$G/$tag-serratus-part"
python - "$tag" <<'PY'
from pathlib import Path
import json,gzip,sys
G=Path('../grid1900/encoded-child-census');t=sys.argv[1];a=json.load(gzip.open(G/'base1900-ledger.json.gz'));b=json.load(gzip.open(G/(t+'-ledger.json.gz')));base={(q['A'],q['B']):set(map(tuple,q.get('parentPairs',[])))for q in a};baseChild={(q['A'],q['B']):set((int(x[0]),int(x[1]))for x in q.get('childPairs',[]))for q in a};rows=[]
for q in b:
 k=(q['A'],q['B']);x=base[k];y=set(map(tuple,q.get('parentPairs',[])));rows.append(dict(A=k[0],B=k[1],before=len(x),after=len(y),added=len(y-x),removed=len(x-y),retained=len(x&y),unresolved=q['unresolved']))
r=dict(scope='Exact split-encoded source-separated parent identity comparison',rows=rows,added=sum(x['added']for x in rows),removed=sum(x['removed']for x in rows),jointAdded=sum(x['added']for x in rows if x['B']=='v58Serratus'and x['A']!='v58Serratus'),jointRemoved=sum(x['removed']for x in rows if x['B']=='v58Serratus'and x['A']!='v58Serratus'),unresolved=sum(x['unresolved']for x in rows),childAdded=sum(x['childAdded']for x in rows),childRemoved=sum(x['childRemoved']for x in rows),releaseReady=False);(G/(t+'-parent-diff.json')).write_text(json.dumps(r,indent=2)+'\n');print(r['added'],r['removed'],r['jointRemoved'],r['unresolved'])
# If a parent contact moves into a new source location, reject before
# expensive independent bone screens. Do not loosen to a count-only pass.
if r['added']or r['childAdded']or r['unresolved']or not r['jointRemoved']:sys.exit(3)
PY
python research/20270102-1900/encoded-affected-bone1900.py "$tag"
