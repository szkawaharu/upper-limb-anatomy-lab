"""Independent audit of full original posterior source geometry and prior fascia proxy binding.
0 and 101 degrees, two conforming discretizations, dense bone samples, self and two raw source peers.
This is a diagnostic, not validated anatomy or publication."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
D=P('recovery1229-0830');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');S=P('recovery1229-0430/p53');C=P('recovery1229-0730');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=json.load(open(D/'map/receipt.json'));Q=json.load(open(S/'receipt.json'));Trec=json.load(open(D/'tetra/receipt.json'))
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
z=np.load(D/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'].astype(int);pin=z['origin']|z['insertion']
a=np.load(D/'tetra/original-source.npz');assert np.array_equal(V,a['positionsMm']) and np.array_equal(F,a['faces'])
edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
sample=lambda X:np.r_[X,X[edge].mean(1),X[F].mean(1)]
ps=sample(V);pn=np.r_[pin,pin[edge].all(1),pin[F].all(1)]
def area(X):return np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2
def edge_len(X):return np.linalg.norm(X[edge[:,1]]-X[edge[:,0]],axis=1)
def grad(X,T):return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
def jdet(X,T):return np.linalg.det(grad(X,T))
def pair(X,F,Y,G,self_=False):
 if not (((X.min(0)<=Y.max(0))&(Y.min(0)<=X.max(0))).all()):return set(),set(),0
 return enumerate_pairs(X[F],Y[G],F,G,self_)
mats=[]
for v in ['boundary','volume20']:
 t=np.load(D/'tetra'/('original-'+v+'-tets.npz'));W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.array_equal(W[I],V[idx]);assert len(np.unique(np.r_[idx,t['surfaceOnlyIndices']]))==len(V)
 d0=jdet(W,T);vol=abs(d0)/6;iv=np.linalg.inv(grad(W,T));g=np.concatenate([-iv.sum(1)[:,None,:],iv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
 it=np.setdiff1d(np.arange(len(W)),I);sol=splu(K[it][:,it].tocsc()) if len(it) else None;mats.append((v,W,T,I,idx,d0,vol,it,K,sol))
rows=[];baseSelf=pair(V,F,V,F,True);baseArea=area(V);baseEdge=edge_len(V)
for rec in R['rows']:
 e=rec['elev'];mode=rec['mode'];raw=(D/'map'/f'posterior-raw-core2-{mode}-{e}.f32').read_bytes();assert H(raw)==rec['sha256'];X=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s
 p=next(x for x in Q['source']if x['elev']==e);out={'elev':e,'mode':mode,'pins':int(pin.sum()),'volume':{},'bone':{},'peers':{}}
 for v,W,T,I,idx,d0,vol,it,K,sol in mats:
  Y=W.copy();Y[I]=X[idx]
  if len(it):Y[it]=sol.solve(-K[it][:,I]@Y[I])
  j=jdet(Y,T)/d0;bad=(j<.95)|(j>1.05);out['volume'][v]={'nonpositive':int((j<=0).sum()),'bandOut':int(bad.sum()),'badVolumeFrac':float(vol[bad].sum()/vol.sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'total':float((j*vol).sum()/vol.sum())}
 r=area(X)/np.maximum(baseArea,1e-20);t=edge_len(X)/np.maximum(baseEdge,1e-20);out['areaBad']=int(((r<.5)|(r>2)).sum());out['edgeBad']=int(((t<.5)|(t>2)).sum());new=pair(X,F,X,F,True);out['self']={k:v for k,v in details(baseSelf,new).items()if not k.endswith('Pairs')}
 for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
  b=Bone(fn,p['meta']['bones'][k]);old=np.maximum(-b.signed(ps,False),0);new=np.maximum(-b.signed(sample(X)),0)-old;out['bone'][k]={'over.1':int((new>.1).sum()),'fixedOver.1':int(((new>.1)&pn).sum()),'maxMm':float(new.max()),'fixedMaxMm':float(new[pn].max())}
 for n in ['teresMinor','infraspinatus']:
  a=np.load(C/f'{n}-source.npz');P0=a['source'];G=a['faces'];P1=np.fromfile(C/f'{e}-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
  d=details(pair(V,F,P0,G),pair(X,F,P1,G));out['peers'][n]={k:v for k,v in d.items()if not k.endswith('Pairs')}
 rows.append(out);print(json.dumps(out),flush=True);(D/'full-posterior-baseline.json').write_text(json.dumps({'scope':'Independent full original posterior baseline at 0 and 101 degrees: two material discretizations, dense bone samples, self and source peers.','rows':rows,'releaseReady':False},indent=2))
