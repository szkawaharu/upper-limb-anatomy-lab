"""Derived-source topology diagnostic: exact original vertices, preserve source
attachments, test only local edge diagonal swaps; original source immutable."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools,collections,time
from scipy.spatial import cKDTree
from fixed_support1130 import Support
R=P('/tmp/v077-1100/modules');O=P('/tmp/v077-1130/stern-topology');O.mkdir(exist_ok=True)
s=(R/'pec_shared_cone1100.py').read_text();exec(compile(s[:s.index('out={}')],'shared','exec'))
s=(R/'procedural_pair_audit0700.py').read_text();exec(compile(s[:s.index("D=P('recovery1229-0700')")],'nonadj','exec'))
q=np.load('/tmp/v077-1100/tet-rest-repair/v60PecStern-derived-rest-candidate.npz');V=q['candidateMm'];X=q['originalMm'];F=q['faces'];pin=q['pin'];I=q['majorIndices'];mark=np.isin(F,I).all(1)
baseShared=audit(V,F);hits=[tuple(x)for z in baseShared for x in z.get('hits',[])];assert len(hits)==4
baseNon=enumerate_pairs(V[F],V[F],F,F,True);assert not any(mark[i] and mark[j]for i,j in baseNon[0]|baseNon[1])
seed=np.unique(F[np.array(hits).ravel()]);star=np.flatnonzero(np.isin(F,seed).any(1));ring=np.unique(F[star]);local=np.flatnonzero(np.isin(F,ring).any(1));local=local[mark[local]]
# Broad spatial extra faces inside bounding box; shared faces around modified region retained.
Vreg=V[np.unique(F[local])];lo=Vreg.min(0)-.01;hi=Vreg.max(0)+.01
near=np.flatnonzero(((V[F].min(1)<=hi)&(V[F].max(1)>=lo)).all(1));ids=np.unique(np.r_[near,local]);G0=F[ids].copy();fixedRows=set(np.searchsorted(ids,local).tolist())
pairs0=enumerate_pairs(V[G0],V[G0],G0,G0,True);shared0=audit(V,G0);h0=set(tuple(x)for z in shared0 for x in z.get('hits',[]));u0=set(tuple(x)for z in shared0 for x in z.get('uncertain',[]));assert len(h0)==4
print('SETUP',len(ids),len(local),len(h0),len(pairs0[0]),flush=True)
def oriented_edges(G):
 E={}
 for i,t in enumerate(G):
  for a,b,c in [t,t[[1,2,0]],t[[2,0,1]]]:
   k=tuple(sorted((int(a),int(b))));E.setdefault(k,[]).append((i,int(a),int(b),int(c)))
 return E
def area(T):return np.linalg.norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]),axis=1)/2
def sample(T,n=8):
 bary=np.array([(i/n,j/n,1-(i+j)/n)for i in range(n+1)for j in range(n+1-i)])
 return np.einsum('nvk,bv->nbk',T,bary).reshape(-1,3)
def distance_two(A,B):
 sa=Support(A,np.full(len(A),3));sb=Support(B,np.full(len(B),3))
 d=max(sa.query(sample(B)).max(),sb.query(sample(A)).max());sa.close();sb.close();return float(d)
def variants(G):
 E=oriented_edges(G)
 for k,rows in E.items():
  if len(rows)!=2:continue
  i,a,b,c=rows[0];j,bb,aa,d=rows[1]
  if i not in fixedRows or j not in fixedRows or (a,b)!=(aa,bb)or len({a,b,c,d})!=4 or pin[[a,b,c,d]].any() or tuple(sorted((c,d)))in E:continue
  if not set((a,b,c,d))&set(seed.tolist()):continue
  N=G.copy();N[i]=[c,d,b];N[j]=[d,c,a]
  old=V[G[[i,j]]];new=V[N[[i,j]]];oa=area(old);na=area(new)
  if na.min()<1e-7 or na.sum()/oa.sum()<.5 or na.sum()/oa.sum()>2:continue
  delta=distance_two(old,new)
  if delta>.15:continue
  yield N,{'edgeRemoved':[a,b],'edgeAdded':[c,d],'faces':[int(ids[i]),int(ids[j])],'surfaceSampleDeviationMm':delta,'areaRatio':float(na.sum()/oa.sum())}
def inspect(G):
 a=audit(V,G);h=set(tuple(x)for z in a for x in z.get('hits',[]));u=set(tuple(x)for z in a for x in z.get('uncertain',[]));n,nun,_=enumerate_pairs(V[G],V[G],G,G,True)
 return h,u,n,nun
def key(G):return np.sort(np.sort(G,axis=1),axis=0).tobytes() # replaced below with exact lexicographic face rows.
def key(G):
 g=np.sort(G,axis=1);return g[np.lexsort(g.T[::-1])].tobytes()
beam=[(G0,[])];seen={key(G0)};trials=[];best=None
for depth in range(1,5):
 nexts=[]
 for G,path in beam:
  for N,move in variants(G):
   a=key(N)
   if a in seen:continue
   seen.add(a);h,u,n,nu=inspect(N);score=len(h)+len(u)*2+len(n)*2+len(nu)*3
   row={'moves':path+[move],'shared':len(h),'sharedNew':len(h-h0),'uncertain':len(u),'nonadjacent':len(n),'nonadjacentNew':len(n-pairs0[0]),'unresolved':len(nu),'score':score};trials.append(row)
   if n-pairs0[0] or nu-pairs0[1] or u-u0:continue
   if not h:
    B=F.copy();B[ids]=N;full=audit(V,B);fullH=set(tuple(x)for z in full for x in z.get('hits',[]));fullU=set(tuple(x)for z in full for x in z.get('uncertain',[]));nh,nu,_=enumerate_pairs(V[B],V[B],B,B,True)
    if fullH or fullU or nh-baseNon[0] or nu-baseNon[1]:continue
    # Topology: each major edge appears twice with opposite orientation.
    def topo(G):
     ed=oriented_edges(G);return len(ed),sum(len(x)!=2 or (x[0][1],x[0][2])!=(x[1][2],x[1][1]) for x in ed.values()),len(np.unique(G)),len(G)
    assert topo(F[mark])==topo(B[mark]);assert np.array_equal(V[pin],X[pin])
    affected=np.flatnonzero(np.any(B!=F,axis=1));sampleDeviation=distance_two(V[F[affected]],V[B[affected]])
    if sampleDeviation>.15:continue
    row.update({'wholeMeshShared':len(fullH),'wholeMeshUncertain':len(fullU),'wholeMeshNonadjacent':len(nh),'wholeMeshNewNonadjacent':len(nh-baseNon[0]),'wholeMeshNewUncertain':len(nu-baseNon[1]),'majorTopology':topo(B[mark]),'totalSampleDeviationMm':sampleDeviation,'changedFaces':affected.tolist(),'pinsAndVerticesUnchanged':True})
    print('TOPO_ACCEPT',json.dumps(row),flush=True);best=(B,row);break
   if score<=6:nexts.append((score,len(h-h0),sum(x['surfaceSampleDeviationMm']for x in path+[move]),N,path+[move]))
  if best:break
 if best:break
 nexts.sort(key=lambda x:x[:3]);beam=[(x[3],x[4])for x in nexts[:12]]
 print('DEPTH',depth,'trials',len(trials),'beam',len(beam),'best',nexts[0][:3]if nexts else None,flush=True)
 if not beam:break
if best:
 B,row=best;majorFaces=np.searchsorted(I,B[mark]);assert np.array_equal(I[majorFaces],B[mark]);np.savez_compressed(O/'derived-topology-candidate.npz',originalMm=X,candidateMm=V,originalFaces=F,faces=B,majorIndices=I,majorFaces=majorFaces,pin=pin,sourceToCommon=q['sourceToCommon']);row['sha']=H((O/'derived-topology-candidate.npz').read_bytes())
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'trials':trials,'best':best[1]if best else None,'releaseReady':False},indent=2))
