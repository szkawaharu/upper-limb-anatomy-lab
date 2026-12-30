"""Remove redundant centroid fans within single original parent and
single affine tetrahedron. Retain every original vertex, all exact
boundary edges, same exact polygon area, and parent identity. No source
surface is simplified or moved. Float32 quality-based triangulation is a
diagnostic; proofs and bone checks remain separate."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,time
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1200/results');H=lambda b:hashlib.sha256(b).hexdigest()
part=np.load(D/'common-source-partition1200.npz');r=json.load(open(D/'common-source-partition1200.json'));assert not r['parentEdgePartitionIssues']
F=part['faces'];P=part['parent'];T=part['tet'];X=part['source'];n=r['sourceVertices'];S=Q(111,20000)
q=json.loads(gzip.decompress((D/'common-source-partition1200-exact.json.gz').read_bytes()))
source=np.array(np.load(D/'conforming-common-fixed1200-diagnostic.npz')['source64']);pose=np.fromfile(D/'conforming-common-fixed1200.f32','<f4').reshape(-1,3).astype(float)/float(S)
@lru_cache(None)
def coord(i):return tuple(Q.from_float(float(x))/S for x in X[i])if i<n else tuple(Q(s)for s in q[i-n])
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def ar(i,j,k):return cross(sub(coord(j),coord(i)),sub(coord(k),coord(i)))
def norm(v):return np.sqrt(np.dot(v,v))
def score(i,j,k):
 a=source[[i,j,k]];b=pose[[i,j,k]];e=a-a[[1,2,0]];l=max(norm(x)for x in e)
 c=np.cross(e[0],e[1]);h=norm(c)/max(l,1e-30);d=b-b[[1,2,0]];q=norm(np.cross(d[0],d[1]));ratio=q/max(norm(c),1e-30)
 # Prefer no area failure and larger shortest altitude, not arbitrary
 # change to source shape. Exact nonzero area required separately.
 return (int(.5<=ratio<=2),h)
def optimize(poly):
 loop=poly.copy();out=[];total=(Q(0),)*3
 for j in range(1,len(poly)-1):total=add(total,ar(poly[0],poly[j],poly[j+1]))
 assert any(total)
 while len(loop)>3:
  ears=[]
  for j,b in enumerate(loop):
   a=loop[j-1];c=loop[(j+1)%len(loop)];v=ar(a,b,c)
   if not any(v)or v==total:continue
   ears.append((score(a,b,c),j,(a,b,c),v))
  assert ears,(poly,loop)
  _,j,tri,v=max(ears,key=lambda x:(x[0],-x[1]));out.append(tri);total=sub(total,v);del loop[j]
 assert ar(*loop)==total and any(total);out.append(tuple(loop));return out
# Each clipped polygon fan is contiguous in the original receipt,
# tagged by original face and exact affine region. Fully outside
# groups are kept as is because their polygon union may be nonconvex.
start=np.r_[0,np.flatnonzero((P[1:]!=P[:-1])|np.any(T[1:]!=T[:-1],axis=1))+1,len(F)]
faces=[];parents=[];tet=[];reduced=0;groups=0;t0=time.time()
for a,b in zip(start[:-1],start[1:]):
 f=F[a:b];parent=int(P[a]);tag=tuple(T[a]);m=len(f)
 if tag[0]>=0 and m>=4 and (f[:,0]==f[0,0]).all()and np.array_equal(f[:,2],np.roll(f[:,1],-1)):
  poly=list(map(int,f[:,1]));ff=optimize(poly);assert len(ff)==m-2
  # Verify exact area vector and boundary of selected triangulation,
  # not just the count of removed fan triangles.
  z=(Q(0),)*3
  for tri in f:z=add(z,ar(*map(int,tri)))
  a0=(Q(0),)*3
  from collections import Counter
  E=Counter()
  for tri in ff:
   a0=add(a0,ar(*tri))
   for j in range(3):E[tuple(sorted((tri[j],tri[(j+1)%3])))]+=1
  assert a0==z and {e for e,v in E.items()if v==1}=={tuple(sorted((poly[j],poly[(j+1)%len(poly)])))for j in range(len(poly))} and all(v in (1,2)for v in E.values())
  faces.extend(ff);parents.extend([parent]*len(ff));tet.extend([tag]*len(ff));reduced+=m-len(ff);groups+=1
 else:faces.extend(f.tolist());parents.extend([parent]*m);tet.extend([tag]*m)
 if groups and groups%10000==0:pass
ff=np.asarray(faces,dtype='<u4');pp=np.asarray(parents,dtype='<u4');tt=np.asarray(tet,dtype='<i4')
used=np.unique(np.r_[np.arange(n),ff.ravel()]);mp=np.full(len(X),-1,dtype=np.int64);mp[used]=np.arange(len(used));ff=mp[ff].astype('<u4');assert np.array_equal(used[:n],np.arange(n))
out=D/'compact-common-partition1200.npz';np.savez_compressed(out,source=X[used],faces=ff,parent=pp,tet=tt,used=used,origin=part['origin'],step=part['step'],sourceShape=part['sourceShape'])
row={'scope':__doc__,'originalVertices':n,'inputVertices':len(X),'outputVertices':len(used),'inputFaces':len(F),'outputFaces':len(ff),'removedRedundantCentroidTriangles':reduced,'optimizedPolygonGroups':groups,'exactAreaAndBoundaryEveryOptimizedGroup':True,'parentsCoverage':int(np.unique(pp).size),'facesSHA':H(ff.tobytes()),'parentSHA':H(pp.tobytes()),'usedSHA':H(used.tobytes()),'releaseReady':False};(D/'compact-common-partition1200.json').write_text(json.dumps(row,indent=2));print(row,'elapsed',time.time()-t0,flush=True)
for mode in ['fixed','slide']:
 raw=np.fromfile(D/f'conforming-common-{mode}1200.f32','<f4').reshape(-1,3)
 assert len(raw)==len(X)
 (D/f'compact-common-{mode}1200.f32').write_bytes(raw[used].tobytes())
