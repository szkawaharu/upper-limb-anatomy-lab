from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
D=P('recovery1229-0530');O=P('recovery1229-0630')
N=np.load(D/'link-restsafe/v60DeltPost-link.npz');V=N['positionsMm'];F=N['faces'];base=np.fromfile(D/'restsafe-actual/101-v60DeltPost-linear.f32','<f4').reshape(-1,3).astype(float)/.00555
def grad(X,T):return np.stack([X[T[:,j]]-X[T[:,0]]for j in [1,2,3]],axis=2)
def det(X,T):return np.linalg.det(grad(X,T))
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
rows=[]
for variant in ['boundary','volume20']:
 q=np.load(D/'restsafe-tetra'/f'{variant}-tets.npz');W=q['nodesMm'];T=q['elements'].astype(int);I=q['tetBoundaryIndices'].astype(int);idx=q['sourceBoundaryIndices'].astype(int);inter=np.setdiff1d(np.arange(len(W)),I);assert np.max(np.linalg.norm(W[I]-V[idx],axis=1))<1e-7;d0=det(W,T);vol=abs(d0)/6;inv=np.linalg.inv(grad(W,T));g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr();solve=splu(K[inter][:,inter].tocsc())if len(inter)else None
 def harmonic(Y):
  X=W.copy();X[I]=Y[idx]
  if len(inter):X[inter]=solve.solve(-K[inter][:,I]@Y[idx])
  return X
 J0=det(harmonic(base),T)/d0;bad=lambda J:np.maximum(.95-J,0)+np.maximum(J-1.05,0)
 for key,f in [('surface55',O/'surface/101-kv55.0.f32'),('refresh85',O/'refresh/101-kv85.0.f32'),('dual15',O/'dual/101-kv15.0.f32'),('local80',P('recovery1229-0600/linear-untangle-contact2/101-kv80.0.f32'))]:
  C=np.fromfile(f,'<f4').reshape(-1,3).astype(float)/.00555;cases=[('harmonic',harmonic(C))]
  if variant=='volume20':
   ip=f.with_name(f.stem+'-interior.npz');S=np.load(ip)['nodesMm'];assert np.array_equal(S[I],C[idx]);cases.append(('exactSaved',S))
  for tag,X in cases:
   J=det(X,T)/d0;reg=bad(J);r={'candidate':key,'sha':h(f),'variant':variant,'case':tag,'tetra':len(T),'nonpositive':int((J<=0).sum()),'baseNonpositive':int((J0<=0).sum()),'newNonpositive':int(((J<=0)&(J0>0)).sum()),'bandOut':int((reg>0).sum()),'bandOutVolumeFrac':float(vol[reg>0].sum()/vol.sum()),'baseBandOutVolumeFrac':float(vol[bad(J0)>0].sum()/vol.sum()),'relativeWorse':int((reg>bad(J0)+1e-5).sum()),'signedTotal':float((J*vol).sum()/vol.sum()),'min':float(J.min()),'max':float(J.max())};rows.append(r);print(json.dumps(r),flush=True)
(O/'volume-compare.json').write_text(json.dumps({'scope':'Static diagnostic using exact source and independent conforming tetra decompositions','rows':rows,'releaseReady':False},indent=2))
