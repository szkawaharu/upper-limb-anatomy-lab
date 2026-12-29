"""Quarter/midpoint native pose shape audit for the corrected research track,
not directed-rounded continuous certification. Original free interpolation,
analytic fixed pin positions, identical float32 quantization."""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
S=.00555
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
p=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');assert H(p)=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
c=P('checkpoint0500/ramp87-90-lattice0500.npz');z=np.load(c);a=np.load(p);A=z['angles'];ix=z['index'];F=a['sourceFaces'];C=a['classes'];X=a['rest'];B=a['nodesWorldFloat32'][np.searchsorted(a['anglesDeg'],A)];V=z['position'];assert not C[ix].any()
R={round(r['elev']*128):r['bones'] for r in json.load(open('replay/rig87-90-128_0500.json'))['rows']}
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);N=lambda x:np.linalg.norm(x,axis=-1);L=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);x=X[F]-ctr;V0=np.einsum('ij,ij->i',x[:,0],np.cross(x[:,1],x[:,2])).sum()/6
def metric(v):
 e=N(v[E[:,1]]-v[E[:,0]])/L;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0;vv=v[F]-ctr;vol=float(np.einsum('ij,ij->i',vv[:,0],np.cross(vv[:,1],vv[:,2])).sum()/(6*V0));return e,a,vol
severity=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
rows=[]
for i in range(len(A)-1):
 for j in [0,1,2,3]:
  t=j/4;e=A[i]+t/32;b=((1-t)*B[i].astype(float)+t*B[i+1].astype(float))/S
  r=R[round(e*128)]['clavicle'];b[C==1]=X[C==1];b[C==2]=Rotation.from_quat(r['q']).apply(X[C==2]-np.array(r['rest'])/S)+np.array(r['p'])/S
  if j==0:b=B[i].astype(float)/S
  q=b.copy();q[ix]=((1-t)*V[i].astype(float)+t*V[i+1].astype(float))/S;b=(b*S).astype('<f4').astype(float)/S;q=(q*S).astype('<f4').astype(float)/S;assert np.array_equal(q[C!=0],b[C!=0])
  be,ba,bv=metric(b);ce,ca,cv=metric(q);we=np.flatnonzero(severity(ce)>severity(be)+1e-9);wa=np.flatnonzero(severity(ca)>severity(ba)+1e-9);rows.append({'angle':float(e),'worseEdges':we.tolist(),'worseFaces':wa.tolist(),'absoluteEdges':int((severity(ce)>0).sum()),'absoluteFaces':int((severity(ca)>0).sum()),'volume':cv})
 if i%8==0:print(i,'worse samples',sum(bool(x['worseEdges']or x['worseFaces'])for x in rows),flush=True)
r={'scope':__doc__,'frames':len(rows),'sourceSHA':H(p),'candidateSHA':H(c),'worseSampleCount':sum(bool(x['worseEdges'] or x['worseFaces'])for x in rows),'worseEdgeInstances':sum(len(x['worseEdges'])for x in rows),'worseFaceInstances':sum(len(x['worseFaces'])for x in rows),'maxAbsoluteEdges':max(x['absoluteEdges']for x in rows),'maxAbsoluteFaces':max(x['absoluteFaces']for x in rows),'volumeRange':[min(x['volume']for x in rows),max(x['volume']for x in rows)],'releaseReady':False,'rows':rows};P('checkpoint0500/ramp-lattice-sample0500.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='rows'},flush=True)
