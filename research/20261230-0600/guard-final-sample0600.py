"""Independent quarter/midpoint absolute shape audit of new 87–90 candidate.
Planar free chord, analytic pins from original runtime field. Sampled only."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.spatial.transform import Rotation
S=.00555;N=lambda v:np.linalg.norm(v,axis=-1)
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');D=Path('../../work0600/stage/research/20261230-0600');c=D/'absolute-contact-guard-final0600.npz';assert hashlib.file_digest(open(c,'rb'),'sha256').hexdigest()==json.load(open(D/'guard-final-edge0600.json'))['candidateSHA'];z=np.load(c);A=z['angles'];idx=z['index'];X=p['rest'];F=p['sourceFaces'];C=p['classes'];B=p['nodesWorldFloat32'];Z=B.copy();Z[:,idx]=z['position'];R={round(r['elev']*128):r['bones']for r in json.load(open('/tmp/rig1280530.json'))['rows']}
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);v=X[F]-ctr;V0=np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6
rows=[]
for i in range(len(A)-1):
 for j in ([0,1,2,3,4] if i==len(A)-2 else [0,1,2,3]):
  t=j/4;e=A[i]+t/32;v=((1-t)*Z[i].astype(float)+t*Z[i+1].astype(float))/S;r=R[round(e*128)]['clavicle'];v[C==1]=X[C==1];v[C==2]=Rotation.from_quat(r['q']).apply(X[C==2]-np.array(r['rest'])/S)+np.array(r['p'])/S;v=(v*S).astype('<f4').astype(float)/S
  er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;t0=v[F]-ctr;vol=float(np.einsum('ij,ij->i',t0[:,0],np.cross(t0[:,1],t0[:,2])).sum()/6/V0);ee=np.flatnonzero((er<.5)|(er>2));ff=np.flatnonzero((ar<.5)|(ar>2));rows.append({'angle':float(e),'badEdges':ee.tolist(),'badFaces':ff.tolist(),'volume':vol})
 if i%8==0:print(i,'bad',sum(bool(x['badEdges']or x['badFaces'])for x in rows),flush=True)
o={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(c,'rb'),'sha256').hexdigest(),'frames':len(rows),'badFrames':sum(bool(x['badEdges']or x['badFaces'])for x in rows),'badEdgeInstances':sum(len(x['badEdges'])for x in rows),'badFaceInstances':sum(len(x['badFaces'])for x in rows),'volumeRange':[min(x['volume']for x in rows),max(x['volume']for x in rows)],'rows':rows,'releaseReady':False};(D/'guard-final-absolute-samples0600.json').write_text(json.dumps(o,indent=2));print({k:v for k,v in o.items()if k!='rows'},flush=True)
