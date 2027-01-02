"""Independent exact seam32 anchor equality rank and all-pair global
strong-monotonicity screen using the optimized numerical gauge interpreted
as exact dyadic coefficients. Does not claim a valid full field.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,math,sys,time
from scipy.spatial.transform import Rotation
O=Path('../grid2000');p=O/'seam32-boundary-exact2000.json.gz';raw=p.read_bytes();q=json.loads(gzip.decompress(raw));lo=tuple(Q(v)for v in q['lo']);h=Q(q['h']);n=tuple(q['n']);st=(n[1]*n[2],n[2],1);forms={int(i):({int(j):Q(v)for j,v in a},tuple(Q(v)for v in y))for i,a,y in q['forms']};ts=time.time()
def wts(p):
 u=[(p[k]-lo[k])/h for k in range(3)];c=[min(n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-c[k]for k in range(3)];assert all(0<=x<=1 for x in v);o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]];j=[sum(c[k]*st[k]for k in range(3))]
 for k in o:j.append(j[-1]+st[k])
 return {i:x for i,x in zip(j,w)if x}
rankRows={}
for pp,y in q['eq']:
 w=wts([Q(v)for v in pp]);a={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*z for u,z in zip(b,r)]
  for j,x in f.items():a[j]=a.get(j,Q(0))+v*x
 assert all(x==0 for x in a.values()) and b==[Q(x)for x in y]
 a=w.copy()
 while a:
  i=min(a);v=a[i]
  if i not in rankRows:rankRows[i]={j:x/v for j,x in a.items()};break
  for j,x in rankRows[i].items():
   r=a.get(j,Q(0))-v*x
   if r:a[j]=r
   else:a.pop(j,None)
free={j for a,b in forms.values()for j in a};assert len(rankRows)==len(forms)-len(free)==1580 and len(free)==53
F={i:y for i,(a,y)in forms.items()if not a};ids=sorted(F);assert len(ids)==1511
X=[tuple(lo[k]+h*int(v)for k,v in enumerate(np.unravel_index(i,n)))for i in ids]+[tuple(Q(v)for v in a)for a,b in q['eq']]
Y=[F[i]for i in ids]+[tuple(Q(v)for v in b)for a,b in q['eq']]
den=math.lcm(*(v.denominator for a in X+Y for v in a));XI=[tuple(int(v*den)for v in a)for a in X];YI=[tuple(int(v*den)for v in a)for a in Y]
rv=json.load(open(O/'seam32-boundary-exact2000-all-direction-gauge.json'))['bestRotation'];r=[[Q(float(v))for v in row]for row in Rotation.from_rotvec(rv).as_matrix().T];rd=math.lcm(*(v.denominator for row in r for v in row));ri=[[int(v*rd)for v in row]for row in r];TY=[tuple(sum(a*b for a,b in zip(row,y))for row in ri)for y in YI]
bad=0;count=0;duplicates=0;best=None
for a in range(len(XI)):
 x0,x1,x2=XI[a];y0,y1,y2=TY[a]
 for b in range(a):
  x3,x4,x5=XI[b];dx=x0-x3;dy=x1-x4;dz=x2-x5;d2=dx*dx+dy*dy+dz*dz
  if not d2:
   assert YI[a]==YI[b];duplicates+=1;continue
  v0,v1,v2=TY[b];dot0=dx*(y0-v0)+dy*(y1-v1)+dz*(y2-v2);d2*=rd;count+=1;bad+=200*dot0<d2
  if best is None or dot0*best[1]<best[0]*d2:best=(dot0,d2,a,b)
res=dict(scope=__doc__,certificateSHA=hashlib.sha256(raw).hexdigest(),exactEquationCount=len(q['eq']),exactRecomputedRank=len(rankRows),exactForcedNodes=len(F),exactPairCount=count,coincidentEqualPairs=duplicates,exactMonoViolations=bad,exactMinNormalizedMono=str(Q(best[0],best[1])),numericMin=float(Q(best[0],best[1])),referenceRotation=rv,seconds=time.time()-ts,releaseReady=False)
assert bad==0;print(res,flush=True);(O/'seam32-exact-anchor-mono2000.json').write_text(json.dumps(res,indent=2)+'\n')
