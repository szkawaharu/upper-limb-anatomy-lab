#!/bin/bash
# Independent exact finite payload checks after a numerically promising
# two-sided step; no release claim and no reuse of rejected fields.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
alpha="$1";G=../grid1830;D=../grid1400;base="joint-True-$alpha";d="$base-deltoid";s="$base-serratus"
cp "$G/$d.npz" "$D/$d.npz"
python research/20261231-1000/exact-grid-material1000.py "$D/$d.npz" &
p1=$!
python research/20261231-1200/exact-common-monotone1200.py "$D/$d.npz" &
p2=$!
python research/20270102-1830/serratus-canonical-audit1830.py "$s" &
p3=$!
wait "$p1";wait "$p2"
python research/20261231-2100/evaluate-shared-midpost2100.py "$d"
wait "$p3"
python research/20270102-1830/encoded-joint-census1830.py "$base-exact" "$D/$d-parts" "$G/serratus-cut/$s-canonical"
python - "$base-exact" <<'PY'
import json,gzip,sys
from pathlib import Path
D=Path('../grid1830/encoded-census');base='fresh-exact-base1830';new=sys.argv[1];a=json.load(gzip.open(D/(base+'-ledger.json.gz')));b=json.load(gzip.open(D/(new+'-ledger.json.gz')));old={(x['A'],x['B']):set(map(tuple,x.get('sourceParentPairs',[])))for x in a};rows=[]
for q in b:
 k=(q['A'],q['B']);x=old[k];y=set(map(tuple,q.get('sourceParentPairs',[])));rows.append(dict(A=k[0],B=k[1],before=len(x),after=len(y),added=len(y-x),removed=len(x-y),retained=len(y&x),unresolved=q['unresolved']))
out=dict(before=base,after=new,rows=rows,added=sum(x['added']for x in rows),removed=sum(x['removed']for x in rows),unresolved=sum(x['unresolved']for x in rows),releaseReady=False);(D/(new+'-parent-diff.json')).write_text(json.dumps(out,indent=2)+'\n');print(out['added'],out['removed'],out['unresolved'])
PY
