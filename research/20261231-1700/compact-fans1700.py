"""Remove only exact interior centroid fan vertices in a convex polygon
within ONE unchanged source parent and one closed H4/H2 material
tetrahedron. Re-triangulate exact boundary without removing collinear
edge samples; original raw vertices and retained high/low bytes
unchanged. Same exact piecewise-affine surface; rounded decoded
shape/contact/normals require independent checks. No tolerance-based
mesh simplification."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import numpy as np,json,gzip,hashlib,time
D=Path('../grid1400');G=Path('../grid1500');O=Path('../grid1700');H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();S=Q(111,20000)
tag='middle-last-local-h2-1600-combined-adaptive1630';srcTag='middle-last-local-h2-1600-source1630';name='middle-adaptive-fancompact-1700';P=D/(tag+'-part');out=D/(name+'-part');out.mkdir(exist_ok=True);r=json.load(open(P/'receipt.json'));src=G/srcTag;z=np.load(src/'source.npz');sr=json.load(open(src/'receipt.json'));assert sr['allEdgeIncidence2']and sr['allAreaConservedExact']and sr['allFineChildrenNestedExact']
raw=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);assert H(raw.tobytes())==r['sourceAtlasSHA']and H(F0.tobytes())==r['sourceFacesSHA']
def canon(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
b=(src/'new-exact.json.gz').read_bytes();assert H(b)==sr['coordsGzipSHA'];C=[canon(v)for v in raw]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(b))]
F=z['faces'];pa=z['parents'];levels=z['levels'];assert len(C)==len(z['sourceMm']) and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
idx=np.argsort(F.ravel(),kind='stable');counts=np.bincount(F.ravel(),minlength=len(C));bounds=np.r_[0,np.cumsum(counts)];taken=np.zeros(len(F),bool);ff=[];pp=[];ll=[];removed=[];stats=Counter()
H4=np.load(D/'middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630.npz');H2=np.load(G/'middle-last-local-h2-1600.npz')
charts={int(a['step']):(tuple(Q(float(v))for v in a['lo']),tuple(map(int,a['n'])))for a in [H4,H2]}
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sameTet(center,ring,h):
 lo,n=charts[h];u=[(center[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];order=sorted(range(3),key=lambda k:-q[k])
 for v in ring:
  p=C[v];a=[(p[k]-lo[k])/h-cell[k]for k in range(3)]
  if not(all(0<=x<=1 for x in a)and a[order[0]]>=a[order[1]]>=a[order[2]]):return False
 return True
# Ear removal only for a convex, consistently oriented exact ring.
def triangulate(ring,normal,total):
 p=ring[:];tri=[];rest=total
 while len(p)>3:
  found=False
  for i in range(len(p)):
   a,b,c=p[i-1],p[i],p[(i+1)%len(p)];v=area(C[a],C[b],C[c])
   if dot(v,normal)<=0:continue
   rem=sub(rest,v)
   if dot(rem,normal)<=0:continue
   tri.append([a,b,c]);p.pop(i);rest=rem;found=True;break
  if not found:return None
 v=area(*(C[i]for i in p));assert dot(v,normal)>0 and v==rest
 tri.append(p)
 return tri
for i in range(len(raw),len(C)):
 if counts[i]<4:continue
 ii=idx[bounds[i]:bounds[i+1]]//3
 if taken[ii].any()or not np.all(pa[ii]==pa[ii[0]])or not np.all(levels[ii]==levels[ii[0]]):continue
 stats['sameParentLevel']+=1;edges={}
 for j in ii:
  t=F[j];k=int(np.flatnonzero(t==i)[0]);a,b=map(int,[t[(k+1)%3],t[(k+2)%3]])
  if a in edges:break
  edges[a]=b
 else:
  if len(edges)!=len(ii)or len(set(edges.values()))!=len(edges)or set(edges)!=set(edges.values()):continue
  ring=[next(iter(edges))]
  while len(ring)<len(edges):
   q=edges[ring[-1]]
   if q in ring:break
   ring.append(q)
  if len(ring)!=len(edges)or edges[ring[-1]]!=ring[0]:continue
  if any(C[i][k]!=sum(C[v][k]for v in ring)/len(ring)for k in range(3)):continue
  stats['exactCentroid']+=1;h=int(levels[ii[0]])
  if not sameTet(C[i],ring,h):continue
  stats['sameClosedTet']+=1;normal=area(*(C[j]for j in F[ii[0]]));assert any(normal)
  # check convexity including collinear boundary vertices.
  if any(dot(area(C[ring[j-1]],C[ring[j]],C[ring[(j+1)%len(ring)]]),normal)<0 for j in range(len(ring))):continue
  total=(Q(0),)*3
  for j in ii:total=add(total,area(*(C[v]for v in F[j])))
  new=triangulate(ring,normal,total)
  if new is None:continue
  total2=(Q(0),)*3
  for t in new:total2=add(total2,area(*(C[v]for v in t)))
  assert total2==total and len(new)==len(ring)-2
  taken[ii]=True;ff+=new;pp.extend([int(pa[ii[0]])]*len(new));ll.extend([h]*len(new));removed.append(i)
 if i%15000==0:print('centers scanned',i,'removed',len(removed),flush=True)
F1=np.concatenate([F[~taken],np.asarray(ff,'<u4').reshape(-1,3)]);P1=np.r_[pa[~taken],np.array(pp,'<u4')];L1=np.r_[levels[~taken],np.array(ll,'u1')]
assert len(F)-len(F1)==2*len(removed);assert np.array_equal(np.unique(P1),np.arange(len(F0)))
used=np.unique(np.r_[np.arange(len(raw)),F1.ravel()]);assert not np.isin(removed,used).any();remap=np.full(len(C),-1,int);remap[used]=np.arange(len(used));F1=remap[F1].astype('<u4')
E=np.sort(F1[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
def read(file,t,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
X=read('middle-source-mm.bin','<f8',r['sourceMmSHA'])[used];high=read('middle-hi.bin','<f4',r['highSHA'])[used];low=read('middle-lo.bin','<f4',r['lowSHA'])[used];Y=read('middle-decoded.bin','<f8',r['decodedSHA'])[used];assert np.array_equal(high.astype(float)+low.astype(float),Y)
norm=lambda x:np.linalg.norm(x,axis=-1);A=X[F1];B=(Y/float(S))[F1];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E0=norm(A-A[:,[1,2,0]]);E1=norm(B-B[:,[1,2,0]]);assert np.all(E0>0)and np.all(sa>0)and np.all(va>0);er=E1/E0;ar=va/sa;edgeBad=int(((er<.5)|(er>2)).sum());areaBad=int(((ar<.5)|(ar>2)).sum())
for k,v in [('source-mm',X),('hi',high),('lo',low),('decoded',Y),('faces',F1),('parents',P1),('source-original',raw),('source-faces',F0)]:v.tofile(out/f'middle-{k}.bin')
# Exact source coords preserved for independent shared-feature audit.
source=G/(name+'-source');source.mkdir(exist_ok=True);rawq=[[str(q)for q in C[i]]for i in used[len(raw):]];(source/'new-exact.json.gz').write_bytes(gzip.compress(json.dumps(rawq,separators=(',',':')).encode(),mtime=0))
np.savez_compressed(O/'fan-remap1700.npz',keptOriginalVertexIds=used.astype('<u4'),removedCenters=np.array(removed,'<u4'),sourceParent=P1,levels=L1)
rec={**r,'scope':__doc__,'mode':name,'oldMode':tag,'oldChildFaces':len(F),'oldChildVertices':len(C),'childFaces':len(F1),'childVertices':len(used),'removedCentroidFans':len(removed),'faceReductionPercent':100*(1-len(F1)/len(F)),'sourceMmSHA':H(X.tobytes()),'highSHA':H(high.tobytes()),'lowSHA':H(low.tobytes()),'decodedSHA':H(Y.tobytes()),'facesSHA':H(F1.tobytes()),'parentSHA':H(P1.tobytes()),'edgeViolations':edgeBad,'areaViolations':areaBad,'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'allEdgeIncidence2':True,'exactAreaConserved':True,'retainedVertexHighLowByteIdentical':True,'allOriginalParentCoverage':True,'stats':dict(stats),'seconds':time.time()-ts,'releaseReady':False};(out/'receipt.json').write_text(json.dumps(rec,indent=2));(O/'fancompact-receipt1700.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
