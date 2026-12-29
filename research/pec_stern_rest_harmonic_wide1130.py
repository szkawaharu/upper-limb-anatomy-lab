"""Derived-source topology diagnostic: exact original vertices, preserve source
attachments, test only local edge diagonal swaps; original source immutable."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools,collections,time
from scipy.spatial import cKDTree
from fixed_support1130 import Support
R=P('/tmp/v077-1100/modules');O=P('/tmp/v077-1130/stern-rest-harmonic-wide');O.mkdir(exist_ok=True)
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

from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
# Repair only a connected small source patch and keep the patch boundary and
# all original attachment points fixed. No topology or source byte changes.
norm=lambda x:np.linalg.norm(x,axis=-1)
majorF=F[mark];globalFace=np.flatnonzero(mark)
adj=collections.defaultdict(set)
for t in majorF:
 for i,j in [(t[0],t[1]),(t[1],t[2]),(t[2],t[0])]:adj[int(i)].add(int(j));adj[int(j)].add(int(i))
localSet=set(seed.tolist());rows=[];best=None
for rings in range(1,5):
 localSet|=set().union(*(adj[i]for i in list(localSet)))
 # Patch faces with all vertices in patch, graph boundary determined by
 # oriented topology. Free interior excludes every original pin.
 pf=majorF[np.isin(majorF,list(localSet)).all(1)];ed=oriented_edges(pf);boundary=np.array(sorted(set(v for k,a in ed.items()if len(a)==1 for v in k)),int);inter=np.setdiff1d(np.unique(pf),np.r_[boundary,np.flatnonzero(pin)])
 if not np.isin(seed,inter).all():continue
 if any(len(a)>2 for a in ed.values()):continue
 print('PATCH',rings,'vertices',len(np.unique(pf)),'interior',len(inter),'boundary',len(boundary),'faces',len(pf),flush=True)
 edge=np.array(list(ed),int);alls=np.unique(pf);mp=np.full(len(V),-1,int);mp[alls]=np.arange(len(alls));e=mp[edge];pi=mp[inter];pb=np.setdiff1d(np.arange(len(alls)),pi)
 for power in [0.,.5,1.,2.]:
  w=1/np.maximum(norm(V[edge[:,0]]-V[edge[:,1]]),.005)**power
  K=coo_matrix((np.r_[-w,-w,w,w],(np.r_[e[:,0],e[:,1],e[:,0],e[:,1]],np.r_[e[:,1],e[:,0],e[:,0],e[:,1]])),shape=(len(alls),len(alls))).tocsr()
  Z=V.copy();Z[inter]=spsolve(K[pi][:,pi],-K[pi][:,pb]@V[alls[pb]])
  for frac in [.1,.2,.3,.4,.5,.6,.7,.8,.9,1.]:
   Y=V.copy();Y[inter]+=frac*(Z[inter]-V[inter]);assert np.array_equal(Y[pin],X[pin])
   if norm(Y-X).max()>2.:continue
   aa=audit(Y,G0);sh=sum(len(x.get('hits',[]))for x in aa);un=sum(len(x.get('uncertain',[]))for x in aa);nn,nu,_=enumerate_pairs(Y[G0],Y[G0],G0,G0,True)
   # Relative original patch shape, area and edge distortion.
   ar=area(Y[pf])/np.maximum(area(X[pf]),1e-20);er=norm(Y[edge[:,1]]-Y[edge[:,0]])/np.maximum(norm(X[edge[:,1]]-X[edge[:,0]]),1e-20)
   o=X[pf];n=Y[pf];no=np.cross(o[:,1]-o[:,0],o[:,2]-o[:,0]);n1=np.cross(n[:,1]-n[:,0],n[:,2]-n[:,0]);flips=int((np.einsum('ij,ij->i',no,n1)<=0).sum())
   row={'rings':rings,'power':power,'fraction':frac,'maxMoveMm':float(norm(Y-X).max()),'shared':sh,'unresolvedShared':un,'nonadjacent':len(nn),'unresolvedNonadjacent':len(nu),'areaRatioRange':[float(ar.min()),float(ar.max())],'edgeRatioRange':[float(er.min()),float(er.max())],'flips':flips,'affectedVertices':int((norm(Y-X)>1e-10).sum())};rows.append(row)
   if sh or un or nn-pairs0[0] or nu-pairs0[1] :continue
   full=audit(Y,F);h=set(tuple(x)for z in full for x in z.get('hits',[]));u=set(tuple(x)for z in full for x in z.get('uncertain',[]));n2,u2,_=enumerate_pairs(Y[F],Y[F],F,F,True)
   if h or u or n2-baseNon[0] or u2-baseNon[1]:continue
   row['strictOriginalShape']=bool((ar>=.5).all()and(ar<=2).all()and(er>=.5).all()and(er<=2).all()and not flips);row.update({'wholeMeshShared':len(h),'wholeMeshUnresolved':len(u),'wholeMeshNonadjacentNew':len(n2-baseNon[0]),'pinExact':True});print('HARMONIC_ACCEPT',json.dumps(row),flush=True);best=(Y,row);break
  if best:break
 if best:break
 if rows:print('RING_DONE',rings,'minShared',min(x['shared']for x in rows),'n',len(rows),flush=True)
if best:
 Y,row=best;np.savez_compressed(O/'derived-rest-harmonic.npz',originalMm=X,candidateMm=Y,faces=F,majorIndices=I,majorFaces=q['majorFaces'],pin=pin,sourceToCommon=q['sourceToCommon']);row['sha']=H((O/'derived-rest-harmonic.npz').read_bytes())
(O/'receipt.json').write_text(json.dumps({'scope':'Harmonic local source patch diagnostic, fixed boundary and original attachments; no clinical claim','trials':rows,'best':best[1]if best else None,'releaseReady':False},indent=2))
