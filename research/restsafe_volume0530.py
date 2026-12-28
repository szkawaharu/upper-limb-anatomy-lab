"""Closed major posterior component, exact rest-safe tetra mesh, actual raw direct/linear boundary.
Mathematical harmonic interior diagnostic (not physical tissue / continuity / release)."""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
W=P('recovery1229-0530');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=json.load(open(W/'restsafe-actual/receipt.json'));N=np.load(W/'link-restsafe/v60DeltPost-link.npz');V=N['positionsMm'];F=N['faces'].astype(int)
def volume(V,F):
 P0=V-V.mean(0);return float(np.einsum('ij,ij->i',P0[F[:,0]],np.cross(P0[F[:,1]],P0[F[:,2]])).sum()/6)
def q(v):return np.quantile(v,[0,.01,.05,.5,.95,.99,1]).tolist()
rows=[]
for name in ['boundary','volume20']:
 T=np.load(W/'restsafe-tetra'/f'{name}-tets.npz');X=T['nodesMm'];E=T['elements'].astype(int);I=T['tetBoundaryIndices'].astype(int);idx=T['sourceBoundaryIndices'].astype(int);assert np.max(np.linalg.norm(X[I]-V[idx],axis=1))<1e-7
 vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[(vm[F]>=0).all(1)]]
 dX=np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2);det0=np.linalg.det(dX);inv=np.linalg.inv(dX);vol=abs(det0)/6;g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(X),len(X))).tocsr();Ii=np.setdiff1d(np.arange(len(X)),I)
 for e in [93,101]:
  row={'variant':name,'elev':e,'tetCount':len(E),'interiorNodes':len(Ii),'majorVertices':len(idx),'majorFaces':len(G),'variants':[]}
  po=next(z for z in R['frames']if z['elev']==e);p=next(z for z in po['local']if z['id']=='v60DeltPost')
  for mode in ['direct','linear']:
   raw=(W/'restsafe-actual'/f'{e}-v60DeltPost-{mode}.f32').read_bytes();assert H(raw)==p[mode+'Sha'];Y=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;P0=Y[idx];Z=X.copy();Z[I]=P0
   if len(Ii):Z[Ii]=spsolve(K[Ii][:,Ii].tocsc(),-K[Ii][:,I]@P0)
   assert np.array_equal(Z[I],P0);dY=np.stack([Z[E[:,i]]-Z[E[:,0]]for i in [1,2,3]],axis=2);det1=np.linalg.det(dY);j=det1/det0;bad=(j<.95)|(j>1.05)
   v={'mode':mode,'poseSha':H(raw),'signedTotalVolumeRatio':float(np.sum(vol*j)/vol.sum()),'surfaceRatio':volume(P0,G)/volume(V[idx],G),'nonpositive':int((j<=0).sum()),'nonpositiveRestVolumeFrac':float(vol[j<=0].sum()/vol.sum()),'outsideBand095105':int(bad.sum()),'outsideBandRestVolumeFrac':float(vol[bad].sum()/vol.sum()),'elementJQuantiles':q(j),'oldBoundaryExact':True,'closureRelativeError':float(abs(np.sum(vol*j)-volume(P0,G))/abs(volume(P0,G)))}
   row['variants'].append(v)
  rows.append(row);print(row,flush=True)
(W/'restsafe-volume-diagnostic.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==4,'releaseReady':False},indent=2))
