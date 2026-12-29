"""Exact prior source and candidate surface shape distortion diagnostics; no source edits."""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
D=P('recovery1229-0730');O=P('recovery1229-0830');R=P('recovery1229-0900');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
receipt=json.load(open(R/'three/receipt.json'));rows=[]
for n in ['teresMinor','infraspinatus','posteriorDeltoid']:
 if n=='posteriorDeltoid':
  z=np.load(O/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'].astype(int);o=z['origin'];i=z['insertion'];sheet=np.zeros(len(F),bool);sheet[np.load(O/'tetra/original-boundary-tets.npz')['surfaceOnlyFaces']]=True;Y=np.fromfile(O/'map/posterior-raw-core2-DQS-0.f32','<f4').reshape(-1,3).astype(float)/s
 else:
  z=np.load(D/f'{n}-source.npz');V=z['source'];F=z['faces'].astype(int);q=np.load(D/f'{n}-bindings.npz');o=q['origin'];i=q['insertion'];sheet=np.zeros(len(F),bool);Y=np.fromfile(D/f'0-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
 raw=(R/'three'/f'{n}-coupled-0.f32').read_bytes();assert H(raw)==receipt['sourceSurfaces'][n]['sha256'];C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;pin=o|i;assert np.array_equal(C[pin],Y[pin])
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);edgeSheet=np.zeros(len(E),bool)
 if sheet.any():
  es=np.unique(np.sort(F[sheet][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);edgeSheet=np.isin(E[:,0]*len(V)+E[:,1],es[:,0]*len(V)+es[:,1])
 area=lambda X:np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2
 length=lambda X:np.linalg.norm(X[E[:,1]]-X[E[:,0]],axis=1)
 a0=area(V);e0=length(V);kd=cKDTree(V[pin])
 def stats(X,face):
  idx=F if face else E;rest=a0 if face else e0;cur=area(X)if face else length(X);p=cur/np.maximum(rest,1e-20);bad=(p<.5)|(p>2);s0=sheet if face else edgeSheet;k=pin[idx].sum(1)
  return {'bad':int(bad.sum()),'low':int((p<.5).sum()),'high':int((p>2).sum()),'badByAnatomicalPins':np.bincount(k[bad],minlength=idx.shape[1]+1).tolist(),'sheetBad':int((bad&s0).sum()),'positiveMaterialBad':int((bad&~s0).sum()),'weightedRestBadFraction':float(rest[bad].sum()/rest.sum()),'totalRatio':float(cur.sum()/rest.sum()),'min':float(p.min()),'max':float(p.max()),'badCentroidDistanceToProxyPinMedianMm':float(np.median(kd.query(V[idx[bad]].mean(1))[0]))if bad.any()else None}
 for label,X in [('DQS0',Y),('coupled0',C)]+([('DQS101',np.fromfile(O/'map/posterior-raw-core2-DQS-101.f32','<f4').reshape(-1,3).astype(float)/s)]if n=='posteriorDeltoid'else []):
  r={'name':n,'candidate':label,'area':stats(X,True),'edge':stats(X,False)};rows.append(r);print(json.dumps(r),flush=True)
(R/'surface-shape-diagnostic.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
