"""Independent exact Python rational verification of a C++ source
partition fixture: child parent containment, full oriented source
area, true lattice tetra containment and exact original edge cut
schedule. No changed source geometry."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from fractions import Fraction as Q
from collections import Counter
H=lambda b:hashlib.sha256(b).hexdigest()
D=Path(sys.argv[1]);prefix=Path(sys.argv[2]);m=json.load(open(D/'original/manifest.json'));grid=np.load(D/'grid.npz');lo=tuple(Q(float(x))for x in grid['origin']);h=Q(float(grid['step']));n=grid['sourceShape'];S=Q(111,20000)
def raw(k):
 a=m['files'][k];b=(D/'original'/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=raw('sourceFloat32');F=raw('faces');new=[tuple(Q(x)for x in line.split())for line in Path(str(prefix)+'-coords.txt').read_text().splitlines()];T=np.fromfile(str(prefix)+'-faces.bin','<u4').reshape(-1,3);P=np.fromfile(str(prefix)+'-parents.bin','<u4');K=np.fromfile(str(prefix)+'-tet.bin','<i4').reshape(-1,4);assert len(T)==len(P)==len(K)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,s):return tuple(x*s for x in a)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
def xyz(i):return tuple(Q(float(v))/S for v in X[i])if i<len(X)else new[i-len(X)]
def edgecut(a,b):
 u=tuple((a[k]-lo[k])/h for k in range(3));v=tuple((b[k]-lo[k])/h for k in range(3));U=[*u,u[0]-u[1],u[0]-u[2],u[1]-u[2]];V=[*v,v[0]-v[1],v[0]-v[2],v[1]-v[2]];cuts={Q(0),Q(1)}
 for x,y in zip(U,V):
  if x==y:continue
  for k in range(int(min(x,y)//1)+1,int(max(x,y)//1)+1):
   t=(k-x)/(y-x)
   if 0<t<1:cuts.add(t)
 return [add(a,sc(sub(b,a),t))for t in sorted(cuts)]
count=0
for p in np.unique(P):
 ids=np.flatnonzero(P==p);a,b,c=map(xyz,F[p]);A=area(a,b,c);axis=next(i for i in range(3)if A[i]);normal=A[axis];total=(Q(0),)*3;edges=Counter()
 for j in ids:
  v=list(map(xyz,T[j]));d=area(*v);assert d[axis]*normal>0;total=add(total,d)
  k=K[j,:3];o=np.unravel_index(int(K[j,3]),(3,3,3));assert sorted(o)==[0,1,2]
  for x in v:
   assert sum(A[i]*(x[i]-a[i])for i in range(3))==0
   b0=area(x,b,c)[axis]/normal;c0=area(a,x,c)[axis]/normal;a0=area(a,b,x)[axis]/normal;assert min(b0,c0,a0)>=0 and b0+c0+a0==1
   u=tuple((x[i]-lo[i])/h-int(k[i])for i in range(3));assert all(0<=u[i]<=1 for i in range(3))and u[o[0]]>=u[o[1]]>=u[o[2]]
  for k in range(3):edges[tuple(sorted([v[k],v[(k+1)%3]]))]+=1
 assert total==A;expected=set()
 for x,y in [(a,b),(b,c),(c,a)]:
  p0=edgecut(x,y);expected.update(tuple(sorted((a,b)))for a,b in zip(p0,p0[1:]))
 assert set(k for k,v in edges.items()if v==1)==expected and all(v==1 if k in expected else v==2 for k,v in edges.items());count+=len(ids)
q=dict(scope=__doc__,sourceParents=len(np.unique(P)),verifiedChildren=count,exactAllPassed=True,releaseReady=False);Path('research/20270101-0800/source-cut-fixture0800.json').write_text(json.dumps(q,indent=2));print(q)
