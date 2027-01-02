"""Strengthen the exact common-patch trace certificate with full occupied
material cross-section boundary node equality. Separate conservative
source-proven empty cells; keep original material thresholds in all
retained cells and strong monotonicity across the entire convex patch.
"""
from pathlib import Path
import numpy as np,json,gzip,hashlib,time,math
from fractions import Fraction as Q
from functools import lru_cache
O=Path('../grid2000');G=Path('../grid1900');base=O/'phase1-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(base.read_bytes()));occ=O/'phase1-boundary-exact2000-occupied-mask.npz';occRec=json.load(open(O/'phase1-boundary-exact2000-occupied-mask.json'));z=np.load(occ)
lo=tuple(Q(x)for x in q['lo']);h=Q(q['h']);n=tuple(q['n'])
assert occRec['crossBoundaryNodeOverlap']==0 and occRec['crossBoundaryMismatchNodes']==0 and occRec['deltoidExistingForcedConflicts']==0 and occRec['serratusExistingForcedConflicts']==0
def weights(p,lo,n,h):
 u=[(p[k]-lo[k])/h for k in range(3)];c=[min(n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-c[k]for k in range(3)];assert all(0<=x<=1 for x in v);o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]];st=(n[1]*n[2],n[2],1);j=[sum(c[k]*st[k]for k in range(3))]
 for k in o:j.append(j[-1]+st[k])
 return {i:x for i,x in zip(j,w)if x}
class Map:
 def __init__(self,p):
  z=np.load(p);self.lo=tuple(Q(float(v))for v in z['lo']);self.n=tuple(map(int,z['n']));self.h=Q(float(z['step']));self.field=z['field']
 @lru_cache(None)
 def value(self,i):return tuple(Q(float(v))for v in self.field[i])
 def eval(self,p):
  w=weights(p,self.lo,self.n,self.h);return tuple(sum((a*self.value(i)[k]for i,a in w.items()),Q(0))for k in range(3))
d=Map(G/'deltoid-fresh1351900.npz');c=Map(G/'serratus-fresh1351900-h12.npz');eq=[(tuple(Q(v)for v in p),tuple(Q(v)for v in y))for p,y in q['eq']]
for key,m in [('bdD',d),('bdS',c)]:
 # h1.5 aligned with both old chart subdivisions; full cross-section
 # material continuity follows from equality on all occupied face triangles.
 for i in z[key]:
  coord=np.unravel_index(int(i),n);p=tuple(lo[k]+h*int(coord[k])for k in range(3));y=m.eval(p);eq.append((p,y))
# Recompute exact affine elimination from all old and new equations.
rows={};support=set();ts=time.time()
for k,(p,y) in enumerate(eq):
 a=weights(p,lo,n,h);support.update(a);b=list(y)
 while a:
  i=min(a);v=a[i]
  if i not in rows:
   a={j:x/v for j,x in a.items()};b=[x/v for x in b];rows[i]=(a,b);break
  old,rhs=rows[i]
  for j,x in old.items():
   u=a.get(j,Q(0))-v*x
   if u:a[j]=u
   else:a.pop(j,None)
  b=[x-v*z for x,z in zip(b,rhs)]
 else:assert all(x==0 for x in b),(k,b)
free=support-set(rows);forms={i:({i:Q(1)},[Q(0)]*3)for i in free}
for i,(a,b) in sorted(rows.items(),reverse=True):
 c0={};bb=b.copy()
 for j,v in a.items():
  if j==i:continue
  f,r=forms[j];bb=[x-v*y for x,y in zip(bb,r)]
  for k,x in f.items():
   w=c0.get(k,Q(0))-v*x
   if w:c0[k]=w
   else:c0.pop(k,None)
 forms[i]=(c0,bb)
for p,y in eq:
 w=weights(p,lo,n,h);c0={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*x for u,x in zip(b,r)]
  for j,x in f.items():c0[j]=c0.get(j,Q(0))+v*x
 assert all(v==0 for v in c0.values())and tuple(b)==y
forced={i:y for i,(a,y)in forms.items()if not a}
payload=dict(q,scope=__doc__,eq=[[[str(v)for v in p],[str(v)for v in y]]for p,y in eq],forms=[[i,[[j,str(v)]for j,v in sorted(a.items())],[str(v)for v in y]]for i,(a,y)in sorted(forms.items())],parentCertificateSHA=hashlib.sha256(base.read_bytes()).hexdigest(),occupiedMaskSHA=hashlib.sha256(occ.read_bytes()).hexdigest(),referenceRotation=json.load(open(O/'phase1-boundary-exact2000-gauge.json'))['bestRotation'])
raw=gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0);(O/'phase1-occupied-boundary-exact2000.json.gz').write_bytes(raw)
r=dict(scope=__doc__,certificateSHA=hashlib.sha256(raw).hexdigest(),originalEquations=len(q['eq']),newOccupiedBoundaryEquations=len(eq)-len(q['eq']),allEquations=len(eq),supportNodes=len(support),exactRank=len(rows),freeSupportNodes=len(free),exactForcedNodes=len(forced),allEquationsExactSymbolicRecheck=True,materialCells=occRec['materialCells'],provenEmptyCells=occRec['emptyCells'],seconds=time.time()-ts,releaseReady=False)
(O/'phase1-occupied-boundary-export2000.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
