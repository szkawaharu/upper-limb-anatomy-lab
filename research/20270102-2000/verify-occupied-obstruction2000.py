"""Independent rational dual certificate replay, no LP or geometry restore.
Verifies every witness endpoint belongs to the exact occupied-boundary
certificate, and nonnegative weighted fixed-chord inequalities imply a
single rotation cannot achieve global strong monotonicity .005.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,gzip,hashlib
import numpy as np
O=Path('../grid2000');c=O/'phase1-occupied-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(c.read_bytes()));r=json.load(open(O/'occupied-reference-obstruction2000.json'));lo=tuple(Q(v)for v in q['lo']);h=Q(q['h']);n=tuple(q['n']);F={int(i):tuple(Q(v)for v in y)for i,a,y in q['forms']if not a};ids=sorted(F)
X=[tuple(lo[k]+h*int(t)for k,t in enumerate(np.unravel_index(i,n)))for i in ids]+[tuple(Q(v)for v in p)for p,y in q['eq']];Y=[F[i]for i in ids]+[tuple(Q(v)for v in y)for p,y in q['eq']]
coeff=[Q(0)]*9;w0=Q(0)
for z in r['witness']:
 a,b=z['a'],z['b'];w=Q(z['weight']);assert w>0
 assert X[a]==tuple(Q(v)for v in z['sourceA']) and X[b]==tuple(Q(v)for v in z['sourceB'])
 assert Y[a]==tuple(Q(v)for v in z['targetA']) and Y[b]==tuple(Q(v)for v in z['targetB'])
 dx=[u-v for u,v in zip(X[a],X[b])];dy=[u-v for u,v in zip(Y[a],Y[b])];den=sum(x*x for x in dx);assert den>0
 coeff=[a+w*y for a,y in zip(coeff,[dy[u]*dx[v]/den for u in range(3)for v in range(3)])];w0+=w
assert w0==Q(r['dualWeightSum']) and coeff==[Q(v)for v in r['dualCoefficientSum']]
upper=sum(abs(x)for x in coeff)/w0;assert upper==Q(r['exactWeightedBoxUpper']) and upper<Q(1,200)
out=dict(scope=__doc__,certificateSHA=hashlib.sha256(c.read_bytes()).hexdigest(),witnessCount=len(r['witness']),upperExact=str(upper),upperNumeric=float(upper),required='1/200',valid=True,releaseReady=False)
(O/'verify-occupied-obstruction2000.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
