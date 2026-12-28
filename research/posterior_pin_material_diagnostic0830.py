"""Locate full-source posterior inverted tetrahedra relative to locked proxy vertices.
No alteration of anatomical masks. Interior harmonic extensions are independent diagnostics."""
from pathlib import Path as P
import numpy as np,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
D=P('recovery1229-0830');s=.00555
z=np.load(D/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'];pin=z['origin']|z['insertion'];o=z['origin'];i=z['insertion']
def grad(X,T):return np.stack([X[T[:,j]]-X[T[:,0]]for j in [1,2,3]],axis=2)
rows=[]
for v in ['boundary','volume20']:
 t=np.load(D/'tetra'/('original-'+v+'-tets.npz'));W=t['nodesMm'];T=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.array_equal(W[I],V[idx])
 d0=np.linalg.det(grad(W,T));vol=abs(d0)/6;iv=np.linalg.inv(grad(W,T));g=np.concatenate([-iv.sum(1)[:,None,:],iv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
 inter=np.setdiff1d(np.arange(len(W)),I);sol=splu(K[inter][:,inter].tocsc()) if len(inter) else None
 pn=np.zeros(len(W),bool);pn[I]=pin[idx];po=np.zeros(len(W),bool);pi=np.zeros(len(W),bool);po[I]=o[idx];pi[I]=i[idx];count=pn[T].sum(1);oc=po[T].sum(1);ic=pi[T].sum(1);distance=cKDTree(V[pin]).query(W[T].mean(1))[0]
 for e in [0,101]:
  for mode in ['linear','DQS']:
   X=np.fromfile(D/'map'/f'posterior-raw-core2-{mode}-{e}.f32','<f4').reshape(-1,3).astype(float)/s;Y=W.copy();Y[I]=X[idx]
   if len(inter):Y[inter]=sol.solve(-K[inter][:,I]@Y[I])
   j=np.linalg.det(grad(Y,T))/d0;bad=j<=0;band=(j<.95)|(j>1.05);both=(oc>0)&(ic>0)
   r={'variant':v,'elev':e,'mode':mode,'allPinCount':np.bincount(count,minlength=5).tolist(),'invertedByPinCount':np.bincount(count[bad],minlength=5).tolist(),'badBandByPinCount':np.bincount(count[band],minlength=5).tolist(),'bothOriginInsertPinElements':int(both.sum()),'bothOriginInsertPinInverted':int((both&bad).sum()),'fullyPinnedInverted':np.flatnonzero(bad&(count==4)).tolist(),'invertedCentroidDistToPinMm':np.quantile(distance[bad],[0,.1,.5,.9,1]).tolist(),'shapeSourcePinToPinDistanceNotAltered':True}
   rows.append(r);print(json.dumps(r),flush=True)
(D/'posterior-pin-material-diagnostic.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
