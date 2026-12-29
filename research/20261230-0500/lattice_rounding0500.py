"""Exact Float32 one-ULP search around original single failing relative sample.
Audit all adjacent edge/face samples for each proposed two-knot change."""
from pathlib import Path as P
import numpy as np,json,itertools,hashlib
from scipy.spatial.transform import Rotation
S=.00555;H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
p=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');a=np.load(p);c=P('checkpoint0500/ramp87-90-reserve2-shape-only0500.npz');z=np.load(c);A=z['angles'];idx=z['index'];V=z['position'];X=a['rest'];F=a['sourceFaces'];C=a['classes'];B=a['nodesWorldFloat32'][np.searchsorted(a['anglesDeg'],A)];R={round(r['elev']*128):r['bones']for r in json.load(open('replay/rig87-90-128_0500.json'))['rows']}
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);vs=E[186963];assert np.array_equal(vs,[61096,61600]) and not C[vs].any();ei=np.flatnonzero(np.isin(E,vs).any(1));fi=np.flatnonzero(np.isin(F,vs).any(1));ids=np.unique(np.r_[E[ei].ravel(),F[fi].ravel()]);e=np.searchsorted(ids,E[ei]);f=np.searchsorted(ids,F[fi]);iv=np.searchsorted(ids,vs);N=lambda v:np.linalg.norm(v,axis=-1);L=N(X[E[ei,1]]-X[E[ei,0]]);A0=N(np.cross(X[F[fi,1]]-X[F[fi,0]],X[F[fi,2]]-X[F[fi,0]]));severity=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
W=B[:,ids].copy();inter=np.intersect1d(ids,idx);W[:,np.searchsorted(ids,inter)]=V[:,np.searchsorted(idx,inter)];OO=B[:,ids];cm=C[ids];XX=X[ids];ks=[int(np.searchsorted(A,87.0625)),int(np.searchsorted(A,87.09375))]
samples=[(i,j)for i in range(ks[0]-1,ks[-1]+1)for j in range(4)]+[(ks[-1]+1,0)]
def value(W,i,j):
 if j==0:return W[i].astype(float)/S
 t=j/4;v=((1-t)*W[i].astype(float)+t*W[i+1].astype(float))/S;r=R[round((A[i]+t/32)*128)]['clavicle'];v[cm==1]=XX[cm==1];v[cm==2]=Rotation.from_quat(r['q']).apply(XX[cm==2]-np.array(r['rest'])/S)+np.array(r['p'])/S;return (v*S).astype('<f4').astype(float)/S
def metrics(W,i,j):
 v=value(W,i,j);return np.r_[severity(N(v[e[:,1]]-v[e[:,0]])/L),severity(N(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]))/A0)]
base=np.stack([metrics(OO,*p)for p in samples]);start=np.stack([metrics(W,*p)for p in samples]);print('original worse',np.argwhere(start>base+1e-9).tolist(),flush=True)
def scan(changes):
 w=W.copy()
 for k,v,d,s in changes:w[k,v,d]=np.nextafter(w[k,v,d],np.float32(np.inf if s>0 else -np.inf),dtype=np.float32)
 for j,p in enumerate(samples):
  if np.any(metrics(w,*p)>base[j]+1e-9):return None
 return w
choices=[(k,int(v),d,s)for k in ks for v in iv for d in range(3)for s in [-1,1]]
found=None
for n in [1,2,3]:
 for t in itertools.combinations_with_replacement(choices,n):
  r=scan(t)
  if r is not None:found=(t,r);break
 if found:break
assert found,'no acceptable sampled 1–3 ULP correction'
changes,w=found;Z=V.copy()
for k,v,d,s in changes:Z[k,np.searchsorted(idx,ids[v]),d]=w[k,v,d]
o=P('checkpoint0500/ramp87-90-lattice0500.npz');np.savez_compressed(o,index=idx,angles=A,position=Z,sourceSHA=z['sourceSHA']);print('changes',[(float(A[k]),int(ids[v]),d,s)for k,v,d,s in changes],H(o),flush=True);P('checkpoint0500/ramp-lattice-patch0500.json').write_text(json.dumps({'sourceCandidateSHA':H(c),'candidateSHA':H(o),'changes':[(float(A[k]),int(ids[v]),d,s)for k,v,d,s in changes],'affectedSamples':len(samples),'edges':len(e),'faces':len(f),'releaseReady':False},indent=2))
