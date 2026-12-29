"""Replay original pinned latissimus raw face order and exact sheet split; no
geometry discarded. Compare previous source hashes before reusing endpoints."""
from pathlib import Path
import numpy as np,hashlib,json
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
root=Path('/tmp/latvisualhinge07serr9subset0000');root.mkdir(exist_ok=True);T=root;p=Path('/tmp/upper-limb-atlas/FMA13358.stl');b=p.read_bytes();assert hashlib.sha256(b).hexdigest()=='46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5';s=.00555
n=int(np.fromfile(p,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);d=np.fromfile(p,dt,count=n,offset=84);X,i=np.unique(d['v'].reshape(-1,3),axis=0,return_inverse=True);X=X.astype(float);X=np.c_[-(X[:,0]+14),1.70/s+X[:,2]-1341,.08/s+X[:,1]+72];F=i.reshape(-1,3);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);G=coo_matrix((np.ones(len(E)*2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();nc,lab=connected_components(G,directed=False);

from scipy.optimize import linear_sum_assignment
F0=F;z={"labels":lab};N=lambda x:np.linalg.norm(x,axis=-1)
def reconstruct(remove):
 keep=np.setdiff1d(np.arange(len(F0)),remove);F=F0[keep];nf=len(F);ee=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);order=np.lexsort((np.maximum(ee[:,0],ee[:,1]),np.minimum(ee[:,0],ee[:,1])));se=np.sort(ee[order],1);cut=np.r_[0,np.flatnonzero(np.any(se[1:]!=se[:-1],axis=1))+1,len(se)];count=np.diff(cut)
 assert not (count%2).any();rawNormals=np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]);assert (N(rawNormals)>0).all();norm=rawNormals/N(rawNormals)[:,None]
 # DSU on per-face corners; each original edge pair joins same source
 # vertex corners. No original face coordinate changes.
 parent=np.arange(3*nf,dtype=np.int64);rank=np.zeros(3*nf,dtype=np.uint8)
 def find(a):
  while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
  return a
 def uni(a,b):
  a=find(a);b=find(b)
  if a==b:return
  if rank[a]<rank[b]:a,b=b,a
  parent[b]=a
  if rank[a]==rank[b]:rank[a]+=1
 def pair(a,b):
  fa,la=divmod(int(a),3);fb,lb=divmod(int(b),3)
  assert ee[a,0]==ee[b,1]and ee[a,1]==ee[b,0]
  uni(3*fa+la,3*fb+(lb+1)%3);uni(3*fa+(la+1)%3,3*fb+lb)
 decisions=[]
 for st,en in zip(cut[:-1],cut[1:]):
  ix=order[st:en];pos=ix[ee[ix,0]<ee[ix,1]];neg=ix[ee[ix,0]>ee[ix,1]];assert len(pos)==len(neg)
  if len(pos)==1:pair(pos[0],neg[0]);continue
  c=1-norm[pos//3]@norm[neg//3].T
  rr,cc=linear_sum_assignment(c)
  for i,j in zip(rr,cc):pair(pos[i],neg[j])
  decisions.append(dict(edge=se[st].tolist(),matching=[[int(keep[pos[i]//3]),int(keep[neg[j]//3])]for i,j in zip(rr,cc)],cost=[float(c[i,j])for i,j in zip(rr,cc)]))
 roots=np.array([find(i)for i in range(len(parent))]);unique,iv=np.unique(roots,return_inverse=True);V=F.ravel()[unique];FF=iv.reshape(-1,3);assert np.array_equal(V[FF],F);Y=X[V];assert np.array_equal(Y[FF],X[F])
 ee=FF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);e,i,c=np.unique(np.sort(ee,1),axis=0,return_inverse=True,return_counts=True);bal=np.bincount(i,weights=np.where(ee[:,0]<ee[:,1],1,-1));g=coo_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(V),len(V))).tocsr();n,lab=connected_components(g,directed=False)
 rows=[]
 for k in range(n):
  fi=np.flatnonzero(lab[FF[:,0]]==k);vv=np.flatnonzero(lab==k);f=FF[fi];vol=float(np.einsum('ij,ij->i',Y[f[:,0]],np.cross(Y[f[:,1]],Y[f[:,2]])).sum()/6);rows.append(dict(id=k,vertices=len(vv),faces=len(fi),volume=vol,sourceComp=sorted(set(int(i)for i in z['labels'][V[vv]]))))
 out=dict(removed=remove,vertices=len(V),faces=len(F),sourceVertexIDsUsed=len(np.unique(V)),newSplitCopies=len(V)-len(np.unique(V)),boundary=int((c==1).sum()),nonmanifold=int((c>2).sum()),orientationBad=int((bal!=0).sum()),components=rows,decisions=decisions,exactOriginalFaceXYZ=True)
 return out,Y,FF,V,keep,lab

meta=json.load(open('research/20261230-0000/lat90-hinge07-serr9subset-display0000.json'));r,X,F,ids,fi,labels=reconstruct([]);assert r['vertices']==113999 and r['faces']==227978 and r['newSplitCopies']==70 and r['boundary']==0 and r['nonmanifold']==0
H=lambda b:hashlib.sha256(b).hexdigest()
for name,v in dict(X=X,F=F,sourceVertexIDs=ids,sourceFaceIDs=fi,labels=labels).items():assert H(v.tobytes())==meta['sourceArrays'][name],name
archive=Path('research/20261230-0000/lat90-hinge07-serr9subset-display0000.npz');assert H(archive.read_bytes())==meta['archiveSHA'];p=np.load(archive);Y=(X*s).astype('<f4');
for k in (0,7,8,9):
 v=p[f'positions{k}'];assert H(v.tobytes())==meta['positions'][f'positions{k}'];Y[labels==k]=v
a=np.flatnonzero(labels==0);b=np.flatnonzero(labels==9);common,ia,ib=np.intersect1d(ids[a],ids[b],return_indices=True);assert len(common)==70 and np.array_equal(Y[a[ia]],Y[b[ib]]);f=F.astype('<u4');assert H(Y.tobytes())==meta['fullDisplaySHA'] and H(f.tobytes())==meta['facesSHA'];(root/'lat90.f32').write_bytes(Y.tobytes());(root/'lat90.u32').write_bytes(f.tobytes());(root/'receipt.json').write_text(json.dumps(dict(kind='lat',vertices=len(Y),faces=len(f),v='lat90.f32',f='lat90.u32',vSHA=H(Y.tobytes()),fSHA=H(f.tobytes()),candidateSHA=meta['archiveSHA'],researchOnly=True)));print('NATIVE_LAT90_DIAGNOSTIC',len(Y),len(f),H(Y.tobytes()),flush=True)

