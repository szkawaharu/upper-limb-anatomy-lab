"""Search for a source-material path between each high-angle pin pair; any
certificate requires exact no-intersection of every segment with source
triangles except its two source-vertex endpoints, exact interior parity,
and rational directed distance comparison. Failed search proves nothing.
No source modification, no anatomy/clinical assertion."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,hashlib,math,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');X=X0.astype(float)/S;F=rd('faces').astype(np.int64);T=X0[F].astype(float);LO=T.min(1);HI=T.max(1)
p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));p.SetPoints(pts);ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].ravel(),deep=True));p.SetPolys(ca);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p)
di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p)
def dist(x):return float(di.EvaluateFunction(x))
def proj(x,margin):
 x=x.copy()
 for it in range(12):
  d=dist(x)
  if d<=-margin:return x
  g=[0.,0.,0.];di.EvaluateGradient(x,g);g=np.asarray(g);n=np.linalg.norm(g)
  if n<1e-12:break
  x=x-(d+margin+1e-7)*g/n
 return x
def make_path(i,j,n,margin):
 a,b=X[i],X[j];t=np.linspace(0,1,n);z=(1-t[:,None])*a+t[:,None]*b
 for k in range(1,n-1):z[k]=proj(z[k],margin)
 for it in range(180):
  v=z.copy();v[1:-1]=.55*z[1:-1]+.225*(z[:-2]+z[2:])
  for k in range(1,n-1):v[k]=proj(v[k],margin)
  if np.max(np.linalg.norm(v-z,axis=1))<1e-6:z=v;break
  z=v
 return z
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,t):return tuple(x*t for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def exact(a):return tuple(Q.from_float(float(x))for x in a)
@lru_cache(None)
def vec(i):return exact(X0[i])
def intr(s,t,tri):
 a,b,c=tri;n=cross(sub(b,a),sub(c,a));assert any(n)
 d0=dot(n,sub(s,a));d1=dot(n,sub(t,a))
 if d0==d1==0:return 'coplanar',None
 if d0*d1>0:return 'none',None
 if d0==d1:return 'none',None
 u=d0/(d0-d1)
 if not 0<=u<=1:return 'none',None
 z=add(s,sc(sub(t,s),u))
 h=[dot(n,cross(sub(y,x),sub(z,x)))for x,y in [(a,b),(b,c),(c,a)]]
 return ('hit',u)if min(h)>=0 else ('none',None)
def parity(q):
 # Exact axis ray from source interior point: no edge hits or coplanar ray.
 # Segment extends strictly beyond source AABB in positive axis.
 v=np.array([float(x)for x in q]);counts=[]
 for axis in range(3):
  other=[k for k in range(3)if k!=axis];ids=np.flatnonzero(((LO[:,other]<=v[other])&(HI[:,other]>=v[other])).all(1)&(HI[:,axis]>=v[axis]))
  # Exact transverse barycentric ray intersection. Reject vertex/edge ambiguity.
  end=list(q);end[axis]=Q.from_float(float(HI[:,axis].max()))+1;end=tuple(end);hits=0;amb=False
  for k in ids:
   tri=[vec(int(i))for i in F[k]];t,u=intr(q,end,tri)
   if t=='coplanar':amb=True;break
   if t=='hit':
    z=add(q,sc(sub(end,q),u));a,b,c=tri;n=cross(sub(b,a),sub(c,a));h=[dot(n,cross(sub(y,x),sub(z,x)))for x,y in [(a,b),(b,c),(c,a)]]
    if 0 in h or u==0:amb=True;break
    hits+=1
  if not amb:counts.append(hits)
 return counts
def certify(z,i,j):
 world=z*S;world[0]=X0[i];world[-1]=X0[j];q=[exact(x)for x in world];hits=[];ntry=0
 for k,(a,b)in enumerate(zip(world[:-1],world[1:])):
  lo=np.minimum(a,b);hi=np.maximum(a,b);cand=np.flatnonzero(((LO<=hi)&(HI>=lo)).all(1));ntry+=len(cand)
  for f in cand:
   t,u=intr(q[k],q[k+1],[vec(int(v))for v in F[f]])
   if t=='none':continue
   if t=='hit' and ((k==0 and u==0) or (k==len(q)-2 and u==1)):continue
   hits.append({'segment':k,'face':int(f),'kind':t,'fraction':None if u is None else str(u)})
   if len(hits)>30:break
  if len(hits)>30:break
 counts=parity(q[len(q)//2])if not hits else []
 # Conservative rational upper length: integer ceiling sqrt at 1e-12 world units.
 scale=10**12;length=Q(0)
 for a,b in zip(q[:-1],q[1:]):
  x=dot(sub(a,b),sub(a,b));c=(x.numerator*scale*scale+x.denominator-1)//x.denominator;g=math.isqrt(c);g+=g*g<c;length+=Q(g,scale)
 return {'worldPath':world.tolist(),'exactBoundaryCandidates':ntry,'unexpectedIntersections':hits,'exactRayCrossingCounts':counts,'closedSourcePathCertified':not hits and len(counts)>=1 and all(n%2 for n in counts),'sourcePathLengthUpperWorld':str(length),'sourcePathLengthUpperMm':float(length/Q(111,20000))}
w=json.load(open('research/20261231-0930/high-angle-owner-witness0930.json'));rows=[]
for r in w['rows']:
 i,j=r['ids'];posed2=Q(r['posedSquaredExact']);trials=[]
 for n,margin in [(61,.25),(101,.15),(151,.08)]:
  z=make_path(i,j,n,margin);p0=certify(z,i,j);p0.update({'nodes':n,'marginMm':margin,'poseDistanceSquaredExact':str(posed2)})
  upper=Q(p0['sourcePathLengthUpperWorld']);p0['intrinsicNecessaryContradiction']=p0['closedSourcePathCertified'] and posed2>4*upper*upper;p0['requiredAverageStretchLower']=float(math.sqrt(float(posed2))/float(upper));trials.append(p0)
  print(r['modeApplicability'],n,margin,'certified',p0['closedSourcePathCertified'],'hits',len(p0['unexpectedIntersections']),'ratio',p0['requiredAverageStretchLower'],'contradiction',p0['intrinsicNecessaryContradiction'],flush=True)
  if p0['intrinsicNecessaryContradiction']:break
 rows.append({'ids':r['ids'],'modeApplicability':r['modeApplicability'],'trials':trials})
Path('research/20261231-0930/high-angle-intrinsic-path0930.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
