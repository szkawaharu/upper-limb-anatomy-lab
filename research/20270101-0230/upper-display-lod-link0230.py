"""Display-only exact retained vertex, pin-face-locking edge collapse.
Closed oriented link condition, no duplicate triangle, local normal
change bound, independent stitched topology and neutral shape audit.
Authoritative raw material remains unchanged; no dynamic/release claim."""
from pathlib import Path
import json,numpy as np,heapq,time,hashlib,importlib.util,os
G=Path('../grid0230');P=Path('../grid1400/trap');k='v59TrapUpper';H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
V=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);w=np.fromfile(P/'trap-owner.u8','u1');pins=np.flatnonzero(w!=0)
r=json.load(open(P/'trap-compare-manifest.json'));assert H(V.tobytes())==r['sourceRestSHA'] and H(F0.tobytes())==r['facesSHA']and H(w.tobytes())==r['classesSHA'];assert len(pins)==10616;freeze=np.isin(F0,pins).any(1);locked=set(np.unique(F0[freeze]).tolist());extra=Path(os.environ.get('QA_LOD_LOCK_FILE','../grid0200/lower-lod-no-extra-lock.json'));ex=[]
if extra.exists():
 r=json.load(open(extra));ex=r['sourceVertices'];locked.update(ex)
F=F0.astype(int).copy();adj=[set()for _ in V];alive=np.ones(len(F),bool);fa={}
for i,f in enumerate(F):
 for v in f:adj[v].add(i)
 key=tuple(sorted(f));assert key not in fa;fa[key]=i
def edges(f):
 e=f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);s=np.sort(e,axis=1);E,ix,c=np.unique(s,axis=0,return_inverse=True,return_counts=True);b=np.bincount(ix,weights=np.where(e[:,0]<e[:,1],1,-1));return E,c,b
E,c,b=edges(F0);assert np.all(c==2) and np.all(b==0)
def neighbors(v):
 return set(F[list(adj[v])].ravel())-{v} if adj[v] else set()
def edcost(a,b):
 d=V[a]-V[b];return float(d@d)
heap=[]
for a,b in E:
 if a not in locked and b not in locked:heapq.heappush(heap,(edcost(a,b),int(a),int(b)))
def trycollapse(a,b):
 common=adj[a]&adj[b]
 if len(common)!=2:return False
 tips=set(F[list(common)].ravel())-{a,b}
 if len(tips)!=2 or neighbors(a)&neighbors(b)!=tips:return False
 ids=sorted(adj[a]-common)
 if not ids:return False
 A=F[ids];B=np.where(A==a,b,A);keys=[tuple(sorted(x))for x in B];oldkeys={tuple(sorted(x))for x in F[list(adj[a])]}
 if len(set(keys))!=len(keys) or any(k in fa and k not in oldkeys for k in keys):return False
 # Reject locally folded/near-zero replacement; compare current and immutable
 # original parent orientation. This is not a self-intersection proof.
 U=V[A];W=V[B];norm=lambda Z:np.cross(Z[:,1]-Z[:,0],Z[:,2]-Z[:,0]);n0=norm(U);n1=norm(W);ns=norm(V[F0[ids]]);s0=np.linalg.norm(n0,axis=1);s1=np.linalg.norm(n1,axis=1);ss=np.linalg.norm(ns,axis=1)
 if np.any(s1<1e-8) or np.any(np.einsum('ij,ij->i',n0,n1)<.85*s0*s1) or np.any(np.einsum('ij,ij->i',ns,n1)<.75*ss*s1):return False
 old=list(adj[a]);affected=set(F[old].ravel())
 for f in old:
  v=F[f].copy()
  del fa[tuple(sorted(v))]
  for q in v:adj[q].remove(f)
  if f in common:alive[f]=False
  else:
   F[f]=np.where(v==a,b,v);fa[tuple(sorted(F[f]))]=f
   for q in F[f]:adj[q].add(f)
 assert not adj[a]
 affected.add(b);affected.discard(a)
 for u in affected:
  if u in locked:continue
  for v in neighbors(u):
   if v not in locked:heapq.heappush(heap,(edcost(u,v),min(u,v),max(u,v)))
 return True
target=int(os.environ.get('QA_LOD_TARGET','80000'));count=len(F);success=0;failed=0
while heap and count>target:
 cost,a,b=heapq.heappop(heap)
 if not adj[a] or not adj[b] or len(adj[a]&adj[b])!=2:continue
 if trycollapse(a,b) or trycollapse(b,a):count-=2;success+=1
 else:failed+=1
 if success and success%2000==0 and count%4000==len(F)%4000:print('progress',success,count,failed,round(time.time()-ts),flush=True)
 if time.time()-ts>115:break
assert int(alive.sum())==count and np.array_equal(F[freeze],F0[freeze]) and alive[freeze].all()
FF=F[alive];ids=np.unique(FF);B=np.searchsorted(ids,FF).astype('<u4');A=V[ids];E2,c2,b2=edges(B);closed=bool(np.all(c2==2)and np.all(b2==0));assert closed and np.isin(pins,ids).all()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
Q=np.vstack([V,V[E].mean(1),V[F0].mean(1)]);Q2=np.vstack([A,A[E2].mean(1),A[B].mean(1)])
with nd.Mesh(A,B)as m:d,_,_,fl,_=m.query(Q,threads=4)
with nd.Mesh(V,F0)as m:d2,_,_,fl2,_=m.query(Q2,threads=4)
tag=os.environ['QA_LOD_TAG'];path=G/(tag+'.npz');np.savez_compressed(path,sourceVertexIds=ids,faces=B,retainedFaceIds=np.flatnonzero(alive))
r=dict(scope=__doc__,sourceFaces=len(F0),resultFaces=len(B),resultVertices=len(A),lockedVertices=len(locked),extraContactLockVertices=len(ex),exactTrueOwnerVertices=len(pins),retainedTrueOwnerVertices=len(pins),unchangedPinIncidentFaces=int(freeze.sum()),targetFaces=target,successfulCollapses=success,failed=failed,edgeIncidence2DirectedBalanced=closed,allVerticesExactSource=True,maxSourceToLodMm=float(abs(d).max()),p95SourceToLodMm=float(np.quantile(abs(d),.95)),maxLodToSourceMm=float(abs(d2).max()),p95LodToSourceMm=float(np.quantile(abs(d2),.95)),uncertain=int((fl!=0).sum()+(fl2!=0).sum()),uncertainNonzero=int(((fl!=0)&(abs(d)>1e-6)).sum()+((fl2!=0)&(abs(d2)>1e-6)).sum()),sha=H(path.read_bytes()),seconds=time.time()-ts,releaseReady=False)
(G/(tag+'.json')).write_text(json.dumps(r,indent=2));print(r,flush=True)
