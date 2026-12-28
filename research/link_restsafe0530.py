"""Research-only endpoint quadric edge collapse with exact manifold link condition,
face uniqueness/orientation protection, and protected original raw vertices belonging
to every existing fixed cluster. Does not change any runtime binding or public code."""
import json,hashlib,heapq,time,struct
import numpy as np
from pathlib import Path as P
src=P('recovery1229-0500/test_topology_decimation0500.py').read_text();exec(compile(src[:src.index('results=[]')],'raw topology helpers','exec'))
OUT=P('recovery1229-0530/link-restsafe');OUT.mkdir(exist_ok=True)
def key(x,grid):
 x,y,z=map(float,x);p=[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08];return tuple(int(np.floor(k/grid+.5))for k in p)
def collapse(V,F,protected,target):
 n=len(V);F=np.array(F,dtype=int);N=len(F);inc=[set()for _ in V];alive=np.ones(n,bool);faceAlive=np.ones(N,bool)
 for i,f in enumerate(F):
  for v in f:inc[v].add(i)
 def nb(u):return set(int(x)for j in inc[u]for x in F[j]if x!=u)
 neighbors=[nb(i)for i in range(n)];ver=np.zeros(n,np.int64)
 d=V[F[:,1]]-V[F[:,0]];e=V[F[:,2]]-V[F[:,0]];normal=np.cross(d,e);area=np.linalg.norm(normal,axis=1);assert (area>0).all();normal/=area[:,None]
 plane=np.c_[normal,-(normal*V[F[:,0]]).sum(1)]
 Q=np.zeros((n,4,4));outer=plane[:,:,None]*plane[:,None,:]*area[:,None,None]
 for j in range(3):np.add.at(Q,F[:,j],outer)
 V4=np.c_[V,np.ones(n)]
 heap=[];count=N;accepted=0;reject={'link':0,'protect':0,'shape':0,'dup':0,'stale':0}
 def push(a,b):
  if a==b or not alive[a] or not alive[b] or (protected[a] and protected[b]):return
  if a>b:a,b=b,a
  q=Q[a]+Q[b];ea=float(V4[a]@q@V4[a]);eb=float(V4[b]@q@V4[b])
  if protected[a] or (not protected[b] and ea<=eb):u,v=a,b;cost=ea
  else:u,v=b,a;cost=eb
  # Tiny positive length term avoids many exactly planar ties.
  cost=max(cost,0.)+1e-7*float(np.dot(V[a]-V[b],V[a]-V[b]))
  heapq.heappush(heap,(cost,u,v,int(ver[u]),int(ver[v])))
 for a in range(n):
  for b in neighbors[a]:
   if a<b:push(a,b)
 while count>target and heap:
  cost,u,v,vu,vv=heapq.heappop(heap)
  if not alive[u]or not alive[v]or ver[u]!=vu or ver[v]!=vv or v not in neighbors[u]:reject['stale']+=1;continue
  if protected[v]:reject['protect']+=1;continue
  both=inc[u]&inc[v]
  if len(both)!=2:reject['link']+=1;continue
  opp={int(z)for j in both for z in F[j]if z!=u and z!=v}
  if len(opp)!=2 or neighbors[u]&neighbors[v]!=opp:reject['link']+=1;continue
  removed=set(inc[v]);replace=sorted(removed-both);existing={tuple(sorted(F[j]))for j in inc[u]-both}
  newFaces=[];bad=False
  for j in replace:
   z=F[j].copy();z[z==v]=u;k=tuple(sorted(z))
   if k in existing or len(set(z))!=3:reject['dup']+=1;bad=True;break
   existing.add(k);old=F[j]
   a=np.cross(V[old[1]]-V[old[0]],V[old[2]]-V[old[0]]);b=np.cross(V[z[1]]-V[z[0]],V[z[2]]-V[z[0]])
   if np.dot(a,b)<=.25*np.linalg.norm(a)*np.linalg.norm(b) or np.linalg.norm(b)<1e-9:reject['shape']+=1;bad=True;break
   newFaces.append((j,z))
  if bad:continue
  affected={u,v}|neighbors[u]|neighbors[v]
  for j in removed:
   for k in F[j]:inc[k].remove(j)
   if j in both:faceAlive[j]=False
  for j,z in newFaces:
   F[j]=z
   for k in z:inc[k].add(j)
  alive[v]=False;Q[u]+=Q[v];count-=2;accepted+=1
  for k in affected:neighbors[k]=nb(k);ver[k]+=1
  pairs=set(tuple(sorted((k,b)))for k in affected if alive[k]for b in neighbors[k]if alive[b])
  for a,b in pairs:push(a,b)
  if accepted%1000==0:print('progress',accepted,count,len(heap),reject,flush=True)
 assert all(alive[protected]);ids=np.flatnonzero(alive);vm=np.full(n,-1,int);vm[ids]=np.arange(len(ids));G=F[faceAlive];assert np.all(vm[G]>=0);return V[ids],vm[G],ids,{'accepted':accepted,'targetFaces':target,'actualFaces':len(G),'reject':reject}
results=[]
for id in ['v60DeltPost']:
 r=next(x for x in R['source'][0]['rows']if x['id']==id);b,tr=raw(AT/M[id]);U,I=np.unique(tr.reshape(-1,3),axis=0,return_inverse=True);F=I.reshape(-1,3);V=np.c_[-(U[:,0].astype(float)+14),1.70/scale+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/scale];orig=poly(V,F);X=read(r,'rest','<f4').reshape(-1,3);G=read(r,'faces','<u4').reshape(-1,3);wt=read(r,'weights','<f4');pin=(wt==0)|(wt==1);grid=scale
 lookup={}
 for t in tr.reshape(-1,3):
  k=key(t,grid)
  if k not in lookup:lookup[k]=len(lookup)
 assert len(lookup)==len(X);mapping=np.array([lookup[key(x,grid)]for x in U]);protected=pin[mapping]
 # Freeze all vertices on nonmanifold edges or exact duplicate faces; no source tiny component removed.
 E,C=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0,return_counts=True);protected[np.unique(E[C!=2])]=True
 dupF,DC=np.unique(np.sort(F,axis=1),axis=0,return_counts=True);protected[np.unique(dupF[DC>1])]=True
 # Protect the raw one connected geometric neighborhood of independently proven new
 # rest cross pairs. Every original fixed raw vertex still protected.
 rr=json.load(open('recovery1229-0530/rest-cross-result.json'))['rows'][1]
 defect=np.unique(np.asarray(rr['rawVertexTriples'],int));local=np.min(np.linalg.norm(V[:,None]-V[defect],axis=2),axis=1)<=4.
 protected|=local
 target=len(G)+(len(F)-len(G))%2;print('START',id,'raw',len(F),'target',target,'raw fixed group',int(pin[mapping].sum()),'protected',int(protected.sum()),flush=True);t=time.time()
 A,B,ids,run=collapse(V,F,protected,target)
 srcTopo=topology(V,F);dstTopo=topology(A,B);topoPass=all(srcTopo[k]==dstTopo[k]for k in ['boundaryEdges','nonManifoldEdges','duplicateFaces','euler','degenerateIndexFaces']) and connected(V,F)['components']==connected(A,B)['components']
 row={'id':id,'sourceTopology':srcTopo,'candidateTopology':dstTopo,'sourceComponents':connected(V,F),'candidateComponents':connected(A,B),'runtimeFaceBudget':len(G),'rawPinGroupVertices':int(pin[mapping].sum()),'protectedVertices':int(protected.sum()),'extraRestCrossRegionVertices':int(local.sum()),'defectRawVertexIds':defect.tolist(),'protectedAllRetained':bool(np.isin(np.flatnonzero(protected),ids).all()),'sourceRawSha':H(b),'restSourceSha':r['rest']['sha'],'weightsSourceSha':r['weights']['sha'],'rawVerticesToCandidateMm':distance(V,poly(A,B)),'candidateVerticesToRawMm':distance(A,orig),'exactTopologyPass':topoPass,'run':run,'seconds':time.time()-t}
 if topoPass:
  f=OUT/f'{id}-link.npz';np.savez_compressed(f,positionsMm=A.astype('<f8'),faces=B.astype('<u4'),rawIndices=ids.astype('<u4'),clusterIndices=mapping[ids].astype('<u4'));row['npzSha']=H(f.read_bytes());row['npzFile']=f.name
 results.append(row);print('RESULT',row,flush=True);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==1,'releaseReady':False},indent=2))
