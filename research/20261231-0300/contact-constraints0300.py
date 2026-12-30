"""Source-relative separating axis feasibility diagnosis for historical upper
trapezius; exact source-separated pair IDs reproduced, static two poses only.
No candidate acceptance. Lengths in model mm."""
from pathlib import Path
import numpy as np,json
from collections import Counter
from scipy.spatial.transform import Rotation
D=Path('work0300');A=D/'payload';S=.00555;R=Path('/tmp/stock-trap0300');F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');r=json.load(open(R/'receipt.json'))
def axes(T,U):
 e=np.roll(T,-1,axis=1)-T;f=np.roll(U,-1,axis=1)-U
 n=np.cross(e[:,0],e[:,1]);m=np.cross(f[:,0],f[:,1])
 arr=np.concatenate((n[:,None,:],m[:,None,:],np.cross(e[:,:,None,:],f[:,None,:,:]).reshape(-1,9,3),np.cross(n[:,None,:],e),np.cross(m[:,None,:],f)),axis=1)
 z=np.linalg.norm(arr,axis=2);arr=np.divide(arr,z[:,:,None],out=np.zeros_like(arr),where=z[:,:,None]>1e-12);return np.concatenate((arr,-arr),axis=1)
def gaps(T,U,A):
 t=T@np.transpose(A,(0,2,1));u=U@np.transpose(A,(0,2,1));return t.min(1)-u.max(1)
def basis(T):
 e=T[:,1]-T[:,0];l=np.linalg.norm(e,axis=1);e=e/l[:,None];n=np.cross(e,T[:,2]-T[:,0]);n=n/np.linalg.norm(n,axis=1)[:,None];v=np.cross(n,e);return np.stack((e,v,n),axis=-1)
def sources(a):
 V=np.fromfile(A/f'trap-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S
 receipt=json.load(open(D/f'contacts-candidate-{a:g}/receipt.json'));out={}
 for row in receipt['rows']:
  k=row['muscle'];p=np.array([[v[0],v[1]]for v in row['newWitnesses']],int).reshape(-1,2)
  if not len(p):continue
  G=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);Y=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;W=np.fromfile(R/f'{k}-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S
  out[k]=(p,G,Y,W)
 return V,out
def choose(T0,U0,T,U,owner,method):
 a0=axes(T0,U0);g0=gaps(T0,U0,a0);valid=g0>1e-10
 # Transform source-direction separation axes by current neighbor local triangle frame.
 q=basis(U)@np.transpose(basis(U0),(0,2,1));ar=a0@np.transpose(q,(0,2,1));gr=gaps(T,U,ar)
 # A raw rest axis is acceptable only if it separated source, transported by neighbor.
 if method=='rest':A=ar;g=np.where(valid,gr,-np.inf)
 elif method=='actual':
  A=axes(T,U);g=gaps(T,U,A);g=np.where(np.linalg.norm(A,axis=2)>0,g,-np.inf)
 elif method=='combined':
  aa=axes(T,U);ga=gaps(T,U,aa)
  # keep actual axes whose direction agrees with a source separating axis (at least cos 45deg)
  dots=aa@np.transpose(ar,(0,2,1));ok=np.max(np.where(valid[:,None,:],dots,-np.inf),axis=2)>.7071
  A=np.concatenate((ar,aa),1);g=np.concatenate((np.where(valid,gr,-np.inf),np.where(ok,ga,-np.inf)),1)
 else:raise ValueError(method)
 proj=T@np.transpose(A,(0,2,1));rhs=(U@np.transpose(A,(0,2,1))).max(1)
 fixedOK=np.all((proj-rhs[:,None,:]>=.002)|(~owner[:,:,None]),axis=1)
 idx=np.argmax(g,1);idxfix=np.argmax(np.where(fixedOK,g,-np.inf),1);i=np.arange(len(T));sel=np.where(np.isfinite(np.where(fixedOK,g,-np.inf)[i,idxfix]),idxfix,idx)
 return A[i,sel],rhs[i,sel],g[i,sel],fixedOK[i,sel],g0.max(1),valid.any(1)
if __name__=='__main__':
 rows=[]
 for a in [30,60]:
  V,data=sources(a)
  for k,(p,G,Y,W) in data.items():
   T0=X[F[p[:,0]]];U0=Y[G[p[:,1]]];T=V[F[p[:,0]]];U=W[G[p[:,1]]];owner=C[F[p[:,0]]]!=0
   for method in ('rest','actual','combined'):
    axis,rhs,g,fix,g0,ok=choose(T0,U0,T,U,owner,method);assert ok.all(),np.flatnonzero(~ok)
    row={'angle':a,'muscle':k,'method':method,'pairs':len(p),'pinnedTriangleCorners':dict(Counter(owner.sum(1).tolist())),'noFeasiblePinnedAxis':int((~fix).sum()),'requiredDisplacementMm':np.quantile(np.maximum(.002-g,0),[0,.25,.5,.75,.95,1]).tolist(),'sourceGapMm':np.quantile(g0,[0,.25,.5,.75,.95,1]).tolist()}
    rows.append(row);print(a,k,method,'pinned',row['pinnedTriangleCorners'],'infeasible',row['noFeasiblePinnedAxis'],'disp',np.round(row['requiredDisplacementMm'],3).tolist(),flush=True)
 (D/'results/contact-constraints0300.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
