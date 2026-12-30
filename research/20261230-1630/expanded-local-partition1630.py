"""Exact local-block subdivision of prior compact source-contact-conforming triangles
by a common compact Freudenthal lattice. Exact rational source coordinates,
source parent identity and edge partitions are retained. The same source
partition may be evaluated using distinct candidate grid maps. No source
face is deleted; output is a diagnostic, not an acceptance claim."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,time,gzip,io
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter,defaultdict
D=Path('../../work1630');B=Path('../../work1330/registry0');H=lambda b:hashlib.sha256(b).hexdigest()
base=np.load(B/'compact-common-partition1200.npz');X=base['source'];F=base['faces'].astype(int);used=base['used'];rec=json.load(open(B/'common-source-partition1200.json'));n0=rec['sourceVertices'];existing=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
g=np.load(Path('../../work1600/coarse-expanded-guard-fixed-1.npz'));W=g['mapped'];lo=tuple(Q.from_float(float(v))for v in g['origin']);h=Q.from_float(float(g['step']));n=tuple(map(int,g['sourceShape']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3));S=Q(111,20000);zero=(Q(0),)*3
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,s):return tuple(x*s for x in a)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
@lru_cache(None)
def src(i):
 j=int(used[i]);return tuple(Q.from_float(float(x))/S for x in X[j])if j<n0 else tuple(Q(x)for x in existing[j-n0])
def _clean(p):
 out=[]
 for x in p:
  if not out or out[-1]!=x:out.append(x)
 if len(out)>1 and out[-1]==out[0]:out.pop()
 return out
def clip(poly,fun):
 if not poly:return []
 out=[];a=poly[-1];da=fun(a)
 for b in poly:
  db=fun(b)
  if (da<0)!=(db<0):out.append(add(a,sc(sub(b,a),da/(da-db))))
  if db>=0:out.append(b)
  a=b;da=db
 q=_clean(out)
 if len(q)<3 or not any(any(area(q[0],q[i],q[i+1]))for i in range(1,len(q)-1)):return []
 return q
def polygon_key(p):
 # Ignore collinear path vertices ONLY for duplicate polygon identity,
 # not for the geometry or boundary partition itself.
 p=list(p);changed=True
 while changed and len(p)>3:
  changed=False
  for i in range(len(p)):
   if not any(area(p[i-1],p[i],p[(i+1)%len(p)])):
    del p[i];changed=True;break
 return tuple(sorted(p))
def between(u,a,b):
 # Test known source plane segment by exact rational cross/projection.
 v=sub(b,a);k=next(i for i in range(3)if v[i]);t=(u[k]-a[k])/v[k]
 return 0<=t<=1 and add(a,sc(v,t))==u
@lru_cache(None)
def edge_points(i,j):
 a,b=src(i),src(j);assert i<j
 ta=tuple((a[k]-lo[k])/h for k in range(3));tb=tuple((b[k]-lo[k])/h for k in range(3));d=sub(b,a);cuts={Q(0),Q(1)}
 # Global grid coordinate planes and the three Freudenthal diagonal
 # plane families. Only cuts inside the compact lattice are necessary.
 vals0=[*ta,ta[0]-ta[1],ta[0]-ta[2],ta[1]-ta[2]]
 vals1=[*tb,tb[0]-tb[1],tb[0]-tb[2],tb[1]-tb[2]]
 for ax,(x,y) in enumerate(zip(vals0,vals1)):
  if x==y:continue
  mn=min(x,y);mx=max(x,y)
  for k in range(int(mn//1)+1,int(mx//1)+1):
   t=(k-x)/(y-x)
   if not 0<t<1:continue
   q=add(a,sc(d,t))
   if (ax<3 and k in (0,n[ax]-1)) or all(lo[l]<=q[l]<=hi[l]for l in range(3)):cuts.add(t)
 return tuple(add(a,sc(d,t))for t in sorted(cuts))
# Classification of whole uncut triangles with conservative margins.
X64=np.load(B/'conforming-common-fixed1200-diagnostic.npz')['source64'][used];orig=np.array(lo,float);step=float(h);end=np.array(hi,float)
T=X64[F];outside=np.any((T.max(1)<orig-1e-9)|(T.min(1)>end+1e-9),axis=1)
t=(X64-orig)/step;c=np.floor(t).astype(int);u=t-c;order=np.argsort(-u,axis=1);v=np.take_along_axis(u,order,1)
inside=((c>=0)&(c<np.array(n)-1)).all(1);away=(np.minimum(u,1-u).min(1)>1e-10)&((v[:,:2]-v[:,1:]).min(1)>1e-10)
samecell=(c[F]==c[F[:,0,None]]).all((1,2));sameorder=(order[F]==order[F[:,0,None]]).all((1,2));simple=(inside[F]&away[F]).all(1)&samecell&sameorder
# Only propagate exact boundary vertices from faces intersecting local box.
marked={}
for f in F[~outside]:
 for k in range(3):
  e=tuple(sorted(map(int,(f[k],f[(k+1)%3]))));z=edge_points(*e)
  if len(z)>2:marked[e]=z
cut=np.array([(not outside[i] and not simple[i])or any(tuple(sorted(map(int,(f[k],f[(k+1)%3]))))in marked for k in range(3))for i,f in enumerate(F)])
# Exact certify every bypassed interior triangle against its common
# tetra cell and ordering, including all boundary inequalities.
for i in np.flatnonzero(simple & ~cut):
 k=tuple(int(x) for x in c[F[i,0]]);o=tuple(int(x) for x in order[F[i,0]])
 for idx in F[i]:
  q=src(int(idx));u=tuple((q[j]-lo[j])/h-k[j]for j in range(3))
  assert all(0<=x<=1 for x in u) and u[o[0]]>=u[o[1]]>=u[o[2]],(i,idx)
print('source compact parent total',len(F),'outside',int(outside.sum()),'requires exact split',int(cut.sum()),flush=True)
# Coordinates of new source vertices stored as exact rational strings.
# Original vertex IDs remain first and bit-exact. Map original edges by
# endpoint IDs, keeping distinct original sheets/topology distinct.
newcoords=[];edge_ids={};parent_ids={};FF=[];parents=[];tetkeys=[];edge_checked={};edge_counts=Counter();internal_bad=[];deg=[];cutfaces=0;maxchildren=0;dup=0
def getid(q,fid,ids,pts):
 for j,p in enumerate(pts):
  if q==p:return int(ids[j])
 for j in range(3):
  a,b=pts[j],pts[(j+1)%3]
  if between(q,a,b):
   key=(min(ids[j],ids[(j+1)%3]),max(ids[j],ids[(j+1)%3]),q)
   if key not in edge_ids:edge_ids[key]=len(X)+len(newcoords);newcoords.append(q)
   return edge_ids[key]
 key=(fid,q)
 if key not in parent_ids:parent_ids[key]=len(X)+len(newcoords);newcoords.append(q)
 return parent_ids[key]
def tagpoly(p,k,order):
 return (p,k,order)
def partitions(pts,poly):
 # Sequential box clip partitions outside regions into disjoint slabs.
 # Map outside exactly by identity. Interior polygons clip to cells.
 out=[];z=poly
 for j in range(3):
  a=clip(z,lambda x,j=j:lo[j]-x[j]);b=clip(z,lambda x,j=j:x[j]-lo[j])
  # If the full polygon is on bounding plane, assign it to inside.
  if a and not (b and polygon_key(a)==polygon_key(b)):out.append((a,None,None))
  z=b
  if not z:return out
  a=clip(z,lambda x,j=j:x[j]-hi[j]);b=clip(z,lambda x,j=j:hi[j]-x[j])
  if a and not (b and polygon_key(a)==polygon_key(b)):out.append((a,None,None))
  z=b
  if not z:return out
 low=[max(0,min(n[j]-2,int((min(p[j]for p in z)-lo[j])//h)))for j in range(3)]
 high=[max(0,min(n[j]-2,int((max(p[j]for p in z)-lo[j])//h)))for j in range(3)]
 seen={}
 for k in itertools.product(*(range(low[j],high[j]+1)for j in range(3))):
  b=tuple(lo[j]+h*k[j]for j in range(3));q=z
  for j in range(3):
   q=clip(q,lambda x,j=j:x[j]-b[j]);q=clip(q,lambda x,j=j:b[j]+h-x[j])
   if not q:break
  if not q:continue
  for o in itertools.permutations(range(3)):
   a,d,e=o;p=clip(q,lambda x:x[a]-b[a]-x[d]+b[d]);p=clip(p,lambda x:x[d]-b[d]-x[e]+b[e])
   if not p:continue
   key=polygon_key(p)
   if key in seen:
    # Shared-boundary duplicate must have the same exact vertex set.
    assert set(p)==set(seen[key]),('duplicate polygon partition mismatch',p,seen[key])
    continue
   seen[key]=p;out.append((p,k,o))
 return out
start=time.time()
for fid,ids in enumerate(F):
 if not cut[fid]:
  FF.append(tuple(ids));parents.append(fid);tetkeys.append((-1,-1,-1,-1) if outside[fid] else (*tuple(c[ids[0]]),int(np.ravel_multi_index(order[ids[0]],(3,3,3)))));continue
 pts=tuple(src(int(i))for i in ids);a=area(*pts)
 if not any(a):
  # Retain any pre-existing degenerate source triangle.
  FF.append(tuple(ids));parents.append(fid);tetkeys.append((-2,-2,-2,-2));deg.append(fid);continue
 poly=[];ep=[]
 for j in range(3):
  i,k=map(int,(ids[j],ids[(j+1)%3]));edge=tuple(sorted((i,k)));e=marked.get(edge,(src(edge[0]),src(edge[1])));e=e if i<k else e[::-1];assert e[0]==pts[j]and e[-1]==pts[(j+1)%3]
  ep.append(e);poly.extend(e[:-1])
 children=[(poly,None,None)] if outside[fid] else partitions(pts,poly);assert children,(fid,pts)
 # Sequential clipping can split one side of a shared polygon segment
 # later than its neighbor (especially outside the compact box).
 # Insert the union of exact boundary points on every polygon segment
 # before triangulating. This explicitly forbids T-junctions.
 allpoints=set(x for p,_,_ in children for x in p)
 allpoints.update(poly)
 repaired=[]
 for p,k,o in children:
  qq=[]
  for j,a0 in enumerate(p):
   b0=p[(j+1)%len(p)];v0=sub(b0,a0);ax=next(i for i in range(3)if v0[i])
   line=sorted((x for x in allpoints if between(x,a0,b0)),key=lambda x:(x[ax]-a0[ax])/v0[ax]);assert line[0]==a0 and line[-1]==b0
   qq.extend(line[:-1])
  repaired.append((qq,k,o))
 children=repaired
 total=zero;localEdges=Counter();count=0
 for p,k,o in children:
  if len(p)==3:tri=[tuple(p)]
  else:
   # A fan from an interior rational centroid retains every edge split,
   # including collinear boundary vertices. No zero-area child produced.
   mid=tuple(sum(x[j]for x in p)/len(p)for j in range(3));tri=[(mid,p[j],p[(j+1)%len(p)])for j in range(len(p))]
  for ta in tri:
   v=area(*ta);assert any(v),(fid,ta)
   total=add(total,v);ff=tuple(getid(x,fid,ids,pts)for x in ta);assert len(set(ff))==3
   FF.append(ff);parents.append(fid);tetkeys.append((-1,-1,-1,-1) if k is None else (*k,int(np.ravel_multi_index(o,(3,3,3)))));count+=1
   for j in range(3):localEdges[tuple(sorted((ta[j],ta[(j+1)%3])))]+=1
 assert total==a,(fid,'area mismatch',total,a)
 expected=set()
 for e in ep:
  expected.update(tuple(sorted((e[j],e[j+1])))for j in range(len(e)-1))
 actual={k for k,v in localEdges.items()if v==1}
 if actual!=expected or any(v not in [1,2]for v in localEdges.values()):
  internal_bad.append({'parent':fid,'missing':len(expected-actual),'extra':len(actual-expected),'maxMultiplicity':max(localEdges.values())})
  if len(internal_bad)>0:raise ValueError(internal_bad)
 cutfaces+=1;maxchildren=max(maxchildren,count)
 if cutfaces%5000==0:print('split',cutfaces,'children so far',len(FF),'newVertices',len(newcoords),'edge issues',len(internal_bad),'elapsed',round(time.time()-start,1),flush=True)
assert len(parents)==len(FF)==len(tetkeys);assert np.unique(parents).size==len(F)
# All new edge coordinates were indexed by original edge; every clipped
# parent boundary is independently compared to the common exact schedule.
new=np.array([[float(x*S)for x in p]for p in newcoords],dtype='<f4')
faces=np.asarray(FF,dtype='<u4');par=np.asarray(parents,dtype='<u4');tk=np.asarray(tetkeys,dtype='<i4')
stem='expanded-local-partition1630';out=D/(stem+'.npz');np.savez_compressed(out,source=np.concatenate([X,new]),faces=faces,parent=par,tet=tk,origin=np.array(lo,float),step=float(h),sourceShape=n,sourceSHA=H(X.tobytes()))
# Preserve rational source geometry in compact text for exact recertification;
# each coordinate stored as numerator/denominator. Original values not duplicated.
zp=D/(stem+'-exact.json.gz')
with zp.open('wb') as rawz, gzip.GzipFile(filename='',mode='wb',fileobj=rawz,compresslevel=6,mtime=0) as gz, io.TextIOWrapper(gz,encoding='utf-8') as f:json.dump([[str(x)for x in q]for q in newcoords],f,separators=(',',':'))
r={'scope':__doc__,'sourceSHA':H(X.tobytes()),'sourceFacesSHA':H(F.astype('<u4').tobytes()),'sourceVertices':len(X),'sourceFaces':len(F),'simple':int(simple.sum()),'outside':int(outside.sum()),'cutParents':cutfaces,'preexistingDegenerateParents':deg,'newVertices':len(new),'childFaces':len(faces),'maxChildren':maxchildren,'exactAreaConservedAllNondegenerateCutParents':True,'originalVerticesExact':np.array_equal(X,np.concatenate([X,new])[:len(X)]),'parentCoverage':int(np.unique(par).size),'parentEdgePartitionIssues':internal_bad,'edgeVerticesSharedBySourceIndex':len(edge_ids),'newInteriorVertices':len(parent_ids),'facesSHA':H(faces.tobytes()),'parentsSHA':H(par.tobytes()),'tetSHA':H(tk.tobytes()),'exactCoordinatesGzipSHA':H(zp.read_bytes()),'exactCoordinatesDecodedSHA':H(gzip.decompress(zp.read_bytes())),'arraySHA':H(out.read_bytes()),'releaseReady':False}
(D/(stem+'.json')).write_text(json.dumps(r,indent=2));print(r,flush=True)
