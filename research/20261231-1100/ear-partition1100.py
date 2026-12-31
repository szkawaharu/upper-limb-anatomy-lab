"""Exact source convex polygon re-triangulation without centroid vertices.
Within each original parent and material tetra, recover conforming boundary
segments and omit strictly interior fan vertices. All source parent area
vectors, edge partitions, nondegenerate source children and tetra labels
remain exact. Render normals and finite precision shape must be re-tested.
No production or original source modifications.
"""
from pathlib import Path
import sys,json,gzip,io,hashlib,numpy as np,time
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
D=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest();t0=time.time()
p=np.load(D/'mixed.npz');meta=json.load(open(D/'mixed.json'));F=p['faces'];parent=p['parent'];tet=p['tet'];X=p['source'];assert H(F.tobytes())==meta['facesSHA'] and H(parent.tobytes())==meta['parentsSHA'] and H(tet.tobytes())==meta['tetSHA']
raw=gzip.decompress((D/'mixed-exact.json.gz').read_bytes());assert H(raw)==meta['exactCoordinatesDecodedSHA'];new=json.loads(raw);n0=len(X)-len(new);S=Q(111,20000)
@lru_cache(None)
def coord(i):return tuple(Q.from_float(float(x))/S for x in X[i])if i<n0 else tuple(Q(x)for x in new[i-n0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def ar(a,b,c):return cross(sub(coord(b),coord(a)),sub(coord(c),coord(a)))
def norm2(a):return sum(x*x for x in a)
def edges(tri):
 E=Counter()
 for f in tri:
  for k in range(3):E[tuple(sorted((int(f[k]),int(f[(k+1)%3]))))]+=1
 return E
def area(tri):
 q=(Q(0),)*3
 for f in tri:q=add(q,ar(*map(int,f)))
 return q
def reduce(tri):
 # Existing same parent/same tetra polygons are convex due exact clipping.
 # Retriangulate only a single simple oriented boundary where all interior
 # nodes occur exclusively in this polygon and no other parent/tetra.
 E=edges(tri);bound={e for e,k in E.items() if k==1};assert all(k in [1,2] for k in E.values())
 forward={}
 for f in tri:
  for k in range(3):
   a,b=map(int,(f[k],f[(k+1)%3]))
   if tuple(sorted((a,b)))in bound:
    if a in forward:return None
    forward[a]=b
 if len(forward)!=len(bound)or len(bound)<3:return None
 a=next(iter(forward));poly=[a];b=forward[a]
 while b!=a and len(poly)<len(forward):
  if b not in forward or b in poly:return None
  poly.append(b);b=forward[b]
 if b!=a or len(poly)!=len(forward):return None
 # A fan triangulation within a convex polygon but with collinear
 # boundary split nodes can require n-2 nonzero ears. Check oriented
 # convexity first, then use highest-area admissible ear for stability.
 total=area(tri);assert norm2(total)>0
 q=list(poly);out=[]
 def aligned(v):return sum(x*y for x,y in zip(v,total))
 for i in range(len(q)):
  if aligned(ar(q[i-1],q[i],q[(i+1)%len(q)]))<0:return None
 while len(q)>3:
  n=len(q);cand=[]
  # choose an ear whose remaining polygon still has positive area;
  # otherwise the last triangle may be collinear.
  for i in range(n):
   tri0=(q[i-1],q[i],q[(i+1)%n]);a0=ar(*tri0);score=aligned(a0)
   if score<=0:continue
   qq=q[:i]+q[i+1:]
   if len(qq)==3 and not norm2(ar(*qq)):continue
   if not any(norm2(ar(qq[0],qq[j],qq[j+1]))for j in range(1,len(qq)-1)):continue
   # Discourage extremely skinny triangles rather than always largest area.
   lengths=[norm2(sub(coord(tri0[k]),coord(tri0[(k+1)%3]))) for k in range(3)]
   qual=norm2(a0)/max(lengths)**2
   cand.append((qual,i,tri0))
  if not cand:return None
  _,i,tri0=max(cand);out.append(tri0);del q[i]
 if not norm2(ar(*q)):return None
 out.append(tuple(q))
 if len(out)>=len(tri):return None
 e=edges(out)
 assert {k for k,v in e.items()if v==1}==bound and all(v in [1,2]for v in e.values()) and area(out)==total
 return out
# Group by original parent / material tetra. Original ordering retained
# for groups that cannot reduce. No new coordinate introduced.
keys=np.column_stack([parent,tet]);_,inv=np.unique(keys,axis=0,return_inverse=True);order=np.argsort(inv,kind='stable');offset=np.r_[0,np.cumsum(np.bincount(inv))]
# All points that appear in more than one polygon must NOT be removed.
a=np.repeat(inv,3);b=F.ravel();ii=np.argsort(b,kind='stable');bb=b[ii];aa=a[ii];first=np.r_[True,bb[1:]!=bb[:-1]];mx=np.maximum.reduceat(aa,np.flatnonzero(first));mn=np.minimum.reduceat(aa,np.flatnonzero(first));shared=np.zeros(len(X),bool);shared[bb[first]]=mx!=mn;shared[:n0]=True
outF=[];outP=[];outT=[];changed=0;removed=0;fallback=0
for i in range(len(offset)-1):
 ix=order[offset[i]:offset[i+1]];old=F[ix];res=None
 if len(old)>=4:
  got=reduce(old)
  if got is not None:
   deleted=np.setdiff1d(np.unique(old),np.unique(got))
   if not shared[deleted].any():res=np.array(got,dtype='<u4');changed+=1;removed+=len(deleted)
 if res is None:res=old;fallback+=int(len(old)>=4)
 outF.append(res);outP.extend([parent[ix[0]]]*len(res));outT.extend([tet[ix[0]]]*len(res))
 if i and i%100000==0:print(i,'reduced',changed,'sec',round(time.time()-t0),flush=True)
F1=np.concatenate(outF).astype('<u4');P1=np.array(outP,'<u4');T1=np.array(outT,'<i4');used=np.unique(F1[F1>=n0]);idx=np.empty(len(X),int);idx[:n0]=np.arange(n0);idx[used]=np.arange(n0,n0+len(used));F1=idx[F1].astype('<u4');X1=np.concatenate([X[:n0],X[used]]);new1=[new[i-n0]for i in used]
assert np.unique(P1).size==np.unique(parent).size
E=np.sort(F1[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
np.savez_compressed(O/'mixed.npz',source=X1,faces=F1,parent=P1,tet=T1,baseOrigin=p['baseOrigin'],baseStep=p['baseStep'],group7Origin=p['group7Origin'],group7Step=p['group7Step'])
with (O/'mixed-exact.json.gz').open('wb')as f,gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=6,mtime=0)as z,io.TextIOWrapper(z,encoding='utf8')as w:json.dump(new1,w,separators=(',',':'))
q={**meta,'scope':__doc__,'originalGroup7Children':meta['group7Children'],'originalBaseChildren':meta['baseChildren'],'baseMixedFacesSHA':meta['facesSHA'],'children':len(F1),'vertices':len(X1),'faceReduction':len(F)-len(F1),'vertexReduction':len(X)-len(X1),'reducedConvexPolygons':changed,'removedInteriorVertices':removed,'fallbackPolygons':fallback,'facesSHA':H(F1.tobytes()),'parentsSHA':H(P1.tobytes()),'tetSHA':H(T1.tobytes()),'exactCoordinatesDecodedSHA':H(gzip.decompress((O/'mixed-exact.json.gz').read_bytes())),'exactCoordinatesGzipSHA':H((O/'mixed-exact.json.gz').read_bytes()),'seconds':time.time()-t0,'releaseReady':False};labels=np.load('research/20261229-2330/native-lat-source2330.npz');gg=np.where(labels['labels']==9,0,labels['labels']);q['group7Children']=int((gg[labels['F'][P1,0]]==7).sum());q['baseChildren']=len(F1)-q['group7Children'];(O/'mixed.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
