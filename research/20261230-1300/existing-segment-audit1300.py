"""Distinguish finite-precision allocation of a preexisting original
parent line-contact across partition children from new contact. Exact
original line endpoints, exact common PL mapped polyline, exact actual
child segment endpoints; numerical endpoint deviation in mm. No waiver
of new parent/child contact or source-parent dimension increases."""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1300/results');B=Path('../../work1300/final');P=Path('/tmp/native-lat-field0200');S=Q(111,20000)
mode=sys.argv[1];q=np.load(B/'compact-common-partition1200.npz');F=q['faces'];V=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);m=json.load(open(P/'manifest.json'))
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32');F0=rd('faces')
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact helper','exec'))
@lru_cache(None)
def source(i):return tuple(Q.from_float(float(x))for x in X[i])
@lru_cache(None)
def actual(i):return tuple(Q.from_float(float(x))for x in V[i])
def segment(A,B):
 n=cross(sub(A[1],A[0]),sub(A[2],A[0]));m=cross(sub(B[1],B[0]),sub(B[2],B[0]));d=cross(n,m)
 if any(d):
  a=section(A,B,m);b=section(B,A,n);assert a and b;k=max(range(3),key=lambda i:abs(d[i]));lo=max(min(p[k]for p in a),min(p[k]for p in b));hi=min(max(p[k]for p in a),max(p[k]for p in b));assert lo<hi
  def at(t):
   for z in a+b:
    if z[k]==t:return z
   for e in (a,b):
    if len(e)==2 and e[0][k]!=e[1][k]:return add(e[0],sc(sub(e[1],e[0]),(t-e[0][k])/(e[1][k]-e[0][k])))
   raise ValueError('segment endpoints')
  return at(lo),at(hi)
 assert not dot(sub(A[0],B[0]),m);poly=A
 for i,j in [(0,1),(1,2),(2,0)]:
  e=sub(B[j],B[i]);side=lambda x:dot(cross(e,sub(x,B[i])),m);z=[]
  for a,b in zip(poly,poly[1:]+poly[:1]):
   u,v=side(a),side(b)
   if u>=0:z.append(a)
   if u*v<0:z.append(add(a,sc(sub(b,a),u/(u-v))))
  poly=list(dict.fromkeys(z))
 assert len(poly)>=2
 return max(((a,b)for a in poly for b in poly),key=lambda z:norm2(sub(z[0],z[1])))
g=np.load(Path('../../work1230/results')/f'constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');W=g['mapped'];lo=tuple(Q.from_float(float(x))for x in g['origin']);h=Q.from_float(float(g['step']));n=tuple(map(int,g['sourceShape']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3))
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(x))for x in W[k])
def mapq(x):
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return x
 k=tuple(min(n[j]-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(z>=0 for z in w)and sum(w)==1
 p0=list(k);p1=p0.copy();p1[o[0]]+=1;p2=p1.copy();p2[o[1]]+=1;p3=[k[j]+1 for j in range(3)];N=[node(tuple(p))for p in [p0,p1,p2,p3]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))for j in range(3))
@lru_cache(None)
def reference(i,j):
 a,b=segment([source(int(k))for k in F0[i]],[source(int(k))for k in F0[j]]);a=tuple(x/S for x in a);b=tuple(x/S for x in b);u=[(a[k]-lo[k])/h for k in range(3)];v=[(b[k]-lo[k])/h for k in range(3)];A=u+[u[0]-u[1],u[0]-u[2],u[1]-u[2]];B=v+[v[0]-v[1],v[0]-v[2],v[1]-v[2]];cuts={Q(0),Q(1)}
 for l,(x,y)in enumerate(zip(A,B)):
  if x==y:continue
  for k in range(int(min(x,y)//1)+1,int(max(x,y)//1)+1):
   t=(k-x)/(y-x)
   if not 0<t<1:continue
   p=add(a,sc(sub(b,a),t))
   if (l<3 and k in [0,n[l]-1])or all(lo[m]<=p[m]<=hi[m]for m in range(3)):cuts.add(t)
 return np.array([[float(x)for x in mapq(add(a,sc(sub(b,a),t)))]for t in sorted(cuts)])
N=lambda x:np.linalg.norm(x,axis=-1)
def dist(p,line):
 a=line[:-1];v=line[1:]-a;l=np.sum(v*v,1);t=np.divide(np.sum((p-a)*v,1),l,out=np.zeros_like(l),where=l>0);t=np.clip(t,0,1);return float(N(p-a-t[:,None]*v).min())
w=json.loads(gzip.decompress((D/f'final-edge-{mode}-nonshared-witness.json.gz').read_bytes()));rows=[]
for r in w['newOrIncreased']:
 if r['sourceParent']!='segment'or r['sourceChild']!='point'or r['actual']!='segment':continue
 i,j=r['child'];a,b=segment([actual(int(k))for k in F[i]],[actual(int(k))for k in F[j]]);a=np.array([float(x/S)for x in a]);b=np.array([float(x/S)for x in b]);line=reference(*r['parent']);dev=max(dist(a+(b-a)*t,line)for t in [0,.25,.5,.75,1]);rows.append({'parent':r['parent'],'child':[i,j],'sampledMaxDeviationMm':dev,'segmentLengthMm':float(N(b-a))})
res={'scope':__doc__,'mode':mode,'count':len(rows),'uniqueOriginalParentPairs':len({tuple(r['parent'])for r in rows}),'maximumEndpointQuarterMidpointDeviationMm':max(r['sampledMaxDeviationMm']for r in rows),'conservativeUpperDeviationMm':max(r['sampledMaxDeviationMm']+r['segmentLengthMm']/8 for r in rows),'maximumActualChildSegmentLengthMm':max(r['segmentLengthMm']for r in rows),'deviationQuantilesMm':np.quantile([r['sampledMaxDeviationMm']for r in rows],[.5,.9,.99,1]).tolist(),'worst':sorted(rows,key=lambda r:-r['sampledMaxDeviationMm'])[:10],'releaseReady':False}
(D/f'existing-segment-{mode}1300.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
