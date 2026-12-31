#!/bin/bash
# Independent endpoint gates for a completed posterior research candidate.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
seed="$1";tag="$2";h="$3";D=../grid1400;R=research/20261231-1930
python research/20261231-1000/exact-grid-material1000.py "$D/$tag.npz"
python research/20261231-1200/exact-common-monotone1200.py "$D/$tag.npz"
python research/20261231-1900/evaluate-deltpost1900.py 135 "$h" "$tag"
python research/20261231-1900/deltpost-contact1900.py 135 "$tag"
python "$R/tight-posterior1930.py" 135 "$tag" all
python - "$seed" "$tag" <<'PY'
import json,gzip,sys
from pathlib import Path
a,b=sys.argv[1:];D=Path('../grid1400');G=Path('../grid1930');A=D/(a+'-parts');B=D/(b+'-parts');rr=[]
for p in sorted(A.glob('*ledger.json.gz')):
 x=json.load(gzip.open(p));y=json.load(gzip.open(B/p.name));u={(q['parentA'],q['parentB'])for q in x['witnesses']};v={(q['parentA'],q['parentB'])for q in y['witnesses']};assert len(u)==x['newSourceSeparatedParentPairs']and len(v)==y['newSourceSeparatedParentPairs'];rr.append(dict(part=p.name,before=len(u),after=len(v),added=len(v-u),removed=len(u-v),unresolved=y['unresolved']))
r=json.load(open(G/('tight-135-'+b)/'tight-bone-all-1700.json'));assert r['mode']==b and len(r['rows'])==82
bone=dict(queries=sum(x.get('uniqueQueryCount',0)for x in r['rows']),adverseHits=sum(sum(y['adverseSampleHits']for y in x['levels'])for x in r['rows']),unresolved=sum(x.get('unresolvedLastLevel',0)for x in r['rows']),allNumericallyBounded=all(x['stop']in ['empty','allNumericallyBounded']for x in r['rows']))
z=dict(seed=a,candidate=b,before=sum(x['before']for x in rr),after=sum(x['after']for x in rr),added=sum(x['added']for x in rr),removed=sum(x['removed']for x in rr),unresolved=sum(x['unresolved']for x in rr),rows=rr,bone=bone,releaseReady=False)
(G/(b+'-audit1930.json')).write_text(json.dumps(z,indent=2));print({k:v for k,v in z.items()if k!='rows'})
PY
