"""Exact rational original triangle/tetra clipping and common mapped
piecewise-affine positions for a selected original parent-face witness
subset. Complete source geometry is not yet clipped/rendered; subset
proof is not full-body contact, shape, time or release acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
from fractions import Fraction as Q
D=Path('../../work1130/results');P=Path('/tmp/native-lat-field0200');R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces').astype(int);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels']
grid=np.load(D/'axis-pl-fixed-15-81130.npz');W=grid['mapped'];lo=tuple(Q.from_float(float(x))for x in grid['origin']);h=Q.from_float(float(grid['step']));n=grid['sourceShape'];cert=json.load(open(D/'neutral-pl-certificate1130.json'));assert cert['allPositive']and cert['boundaryExact'];assert H(W.tobytes())==cert['mappedArraySHA']
# Original exact rational predicate, accepting already-rational
# coordinates without converting them via binary float.
s=(R/'pec_three_exact_contact1230.py').read_text();a=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(a,'exact already-rational triangle helper','exec'))
from functools import lru_cache
@lru_cache(None)
def src(i):return tuple(Q.from_float(float(x))/Q(111,20000)for x in X[i])
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(x))for x in W[k])
def clip(poly,fun):
 if not poly:return []
 out=[];a=poly[-1];da=fun(a)
 for b in poly:
  db=fun(b)
  if (da<0)!=(db<0):
   v=add(a,sc(sub(b,a),da/(da-db)));out.append(v)
  if db>=0:out.append(b)
  a=b;da=db
 p=[]
 for a in out:
  if not p or p[-1]!=a:p.append(a)
 if len(p)>1 and p[0]==p[-1]:p.pop()
 # Remove collinear intermediates; avoids duplicate polygons on shared
 # cell-plane boundaries (same geometric polygon, different traversal).
 changed=True
 while changed and len(p)>=3:
  changed=False
  for i in range(len(p)):
   if not any(cross(sub(p[i],p[i-1]),sub(p[(i+1)%len(p)],p[i]))):
    del p[i];changed=True;break
 return p if len(p)>=3 else []
def mapped(x,k,order):
 b=tuple(lo[j]+h*k[j]for j in range(3));u=[(x[j]-b[j])/h for j in order];w=[1-u[0],u[0]-u[1],u[1]-u[2],u[2]];assert all(z>=0 for z in w)and sum(w)==1
 n0=list(k);n1=n0.copy();n1[order[0]]+=1;n2=n1.copy();n2[order[1]]+=1;n3=[k[j]+1 for j in range(3)];N=[node(tuple(x))for x in [n0,n1,n2,n3]]
 return tuple(sum(w[j]*N[j][a]for j in range(4))for a in range(3))
@lru_cache(None)
def triangulate(fid):
 t=tuple(src(int(i))for i in F[fid]);area=cross(sub(t[1],t[0]),sub(t[2],t[0]));assert any(area)
 low=[int((min(p[j]for p in t)-lo[j])//h)for j in range(3)];high=[int((max(p[j]for p in t)-lo[j])//h)for j in range(3)]
 if not all(0<=low[j]<=high[j]<n[j]-1 for j in range(3)):return None
 descendants=[];seen=set();total=(Q(0),Q(0),Q(0))
 for k in itertools.product(*(range(low[j],high[j]+1)for j in range(3))):
  b=tuple(lo[j]+h*k[j]for j in range(3));u=list(t)
  for j in range(3):
   u=clip(u,lambda x,j=j:x[j]-b[j]);u=clip(u,lambda x,j=j:b[j]+h-x[j])
   if not u:break
  if not u:continue
  for order in itertools.permutations(range(3)):
   a,d,e=order;p=clip(u,lambda x:x[a]-b[a]-x[d]+b[d]);p=clip(p,lambda x:x[d]-b[d]-x[e]+b[e])
   if not p:continue
   key=tuple(sorted(p))
   if key in seen:continue
   seen.add(key)
   for j in range(1,len(p)-1):
    tri=(p[0],p[j],p[j+1]);v=cross(sub(tri[1],tri[0]),sub(tri[2],tri[0]))
    if not any(v):continue
    total=add(total,v);descendants.append(tuple(mapped(x,k,order)for x in tri))
 assert total==area,(fid,total,area)
 return descendants
def bbox(t):return tuple(min(x[i]for x in t)for i in range(3)),tuple(max(x[i]for x in t)for i in range(3))
a=json.load(open(D/'axis-fixed-25-margin1130-self-sheet1130.json'));rows=[]
for r in a['rows']:
 if 'pair'not in r or not r['addedPairs']:continue
 k,l=map(int,r['pair']);A=np.flatnonzero((labels[F]==k).all(1));B=np.flatnonzero((labels[F]==l).all(1));pairs=r['addedPairs']
 # Distribute samples deterministically across the exact new identity list.
 chosen=np.unique(np.linspace(0,len(pairs)-1,min(35,len(pairs))).astype(int))
 for j in chosen:
  u,v=pairs[j];f0=int(A[u]);f1=int(B[v]);src0=[src(int(i))for i in F[f0]];src1=[src(int(i))for i in F[f1]];ty,_=classifyQ(src0,src1);assert ty=='separated'
  a0=triangulate(f0);b0=triangulate(f1)
  if a0 is None or b0 is None:rows.append({'parts':[k,l],'parent':[f0,f1],'outsideGrid':True});continue
  new=0;unc=0;cnt=0
  for ta in a0:
   a,b=bbox(ta)
   for tb in b0:
    c,d=bbox(tb)
    if any(b[i]<c[i]or d[i]<a[i]for i in range(3)):continue
    cnt+=1;typ,_=classifyQ(ta,tb)
    if typ=='degenerate':unc+=1
    elif typ!='separated':new+=1
  rows.append({'parts':[k,l],'parent':[f0,f1],'children':[len(a0),len(b0)],'sourceAreaExact':True,'broadChildren':cnt,'newExactIntersections':new,'unresolved':unc})
 print('parts',k,l,'rows',len(chosen),flush=True)
(D/'neutral-pl-witness-clip1130.json').write_text(json.dumps({'scope':__doc__,'latticeSHA':cert['gridSHA'],'rows':rows,'completeSubset':len(rows),'outsideGrid':sum(r.get('outsideGrid',False)for r in rows),'newExactIntersections':sum(r.get('newExactIntersections',0)for r in rows),'unresolved':sum(r.get('unresolved',0)for r in rows),'releaseReady':False},indent=2))
print('DONE',len(rows),sum(r.get('newExactIntersections',0)for r in rows),flush=True)
