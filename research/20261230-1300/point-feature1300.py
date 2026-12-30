"""Exact contact feature classification of remaining original-parent
point contact witnesses. Locate actual source rational point, whether
explicit vertex, edge or face interior in each child. No source edit."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('../../work1300/results');B=Path('../../work1230/rounded');R=Path('research');S=Q(111,20000)
q=np.load(B/'compact-common-partition1200.npz');F=q['faces'];used=q['used'];parent=q['parent'];x=q['source'];n=json.load(open(B/'common-source-partition1200.json'))['sourceVertices'];new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
@lru_cache(None)
def src(i):
 j=int(used[i]);return tuple(Q.from_float(float(c))for c in x[j])if j<n else tuple(Q(c)*S for c in new[j-n])
s=(R/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact helper','exec'))
def point(A,B):
 n=cross(sub(A[1],A[0]),sub(A[2],A[0]));m=cross(sub(B[1],B[0]),sub(B[2],B[0]));d=cross(n,m)
 if any(d):
  a=section(A,B,m);b=section(B,A,n);assert a and b
  k=max(range(3),key=lambda k:abs(d[k]));lo=max(min(p[k]for p in a),min(p[k]for p in b));hi=min(max(p[k]for p in a),max(p[k]for p in b));assert lo==hi
  for t in a+b:
   if t[k]==lo:return t
  for t in (a,b):
   if len(t)==2 and t[0][k]!=t[1][k]:return add(t[0],sc(sub(t[1],t[0]),(lo-t[0][k])/(t[1][k]-t[0][k])))
  raise ValueError('point reconstruction')
 assert dot(sub(A[0],B[0]),m)==0
 poly=A
 for i,j in [(0,1),(1,2),(2,0)]:
  e=sub(B[j],B[i])
  def side(v):return dot(cross(e,sub(v,B[i])),m)
  z=[]
  for p,q in zip(poly,poly[1:]+poly[:1]):
   a,b=side(p),side(q)
   if a>=0:z.append(p)
   if a*b<0:z.append(add(p,sc(sub(q,p),a/(a-b))))
  poly=list(dict.fromkeys(z))
 assert len(poly)==1
 return poly[0]
def feature(t,p):
 for k,a in enumerate(t):
  if a==p:return 'vertex',k
 for k in range(3):
  a,b=t[k],t[(k+1)%3];v=sub(b,a);ax=next(i for i in range(3)if v[i]);z=(p[ax]-a[ax])/v[ax]
  if 0<z<1 and add(a,sc(v,z))==p:return 'edge',k
 return 'face',-1
w=json.loads(gzip.decompress(Path('../../work1230/results/rounded-compact-fixed-nonshared-witness.json.gz').read_bytes()));rows=[]
for z in w['newOrIncreased']:
 if z['sourceParent']!='point' or z['actual']!='segment':continue
 i,j=z['child'];A=[src(int(k))for k in F[i]];B0=[src(int(k))for k in F[j]];assert classifyQ(A,B0)[0]=='point';p=point(A,B0);a,b=feature(A,p),feature(B0,p)
 rows.append({'child':[i,j],'parent':z['parent'],'pointModelExact':[str(v)for v in p],'featureA':a[0],'featureB':b[0],'featureIndexA':a[1],'featureIndexB':b[1],'sourcePointMm':[float(v/S)for v in p]})
res={'scope':__doc__,'rows':rows,'featurePairs':dict(Counter(x['featureA']+'/'+x['featureB']for x in rows)),'distinctContactPoints':len({tuple(x['pointModelExact'])for x in rows}),'releaseReady':False};(D/'point-feature1300.json').write_text(json.dumps(res,indent=2));print(res['featurePairs'],res['distinctContactPoints'])
