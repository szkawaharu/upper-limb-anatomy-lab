"""Whole 17-muscle stock source shape inventory for actual p53 at 0/47/64/93/101.
Not a clinical validator and not a release gate. No source geometry modified."""
import json,hashlib
import numpy as np
from pathlib import Path as P
D=P('recovery1229-0430/p53');R=json.load(open(D/'receipt.json'));out=[];s=.00555
def read(r,k,t):
 f=r[k];b=(D/f['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==f['sha'] and len(b)==f['bytes'];return np.frombuffer(b,t)
def quant(x):
 return [float(y)for y in np.quantile(x,[0,.01,.05,.5,.95,.99,1])]
def norm(v):return np.linalg.norm(v,axis=-1)
def areas(X,F):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2
def vol(X,F):
 X=X-X.mean(0);return float(np.einsum('ij,ij->i',X[F[:,0]],np.cross(X[F[:,1]],X[F[:,2]])).sum()/6)
for pose in R['source']:
 e=pose['elev']
 for r in pose['rows']:
  X=read(r,'rest','<f4').reshape(-1,3).astype(float)/s;Y=read(r,'positions','<f4').reshape(-1,3).astype(float)/s;F=read(r,'faces','<u4').reshape(-1,3).astype(int);wt=read(r,'weights','<f4');pin=(wt==0)|(wt==1)
  a=areas(X,F);b=areas(Y,F);ok=a>1e-20;ratio=b[ok]/a[ok];E,C=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0,return_counts=True);l0=norm(X[E[:,0]]-X[E[:,1]]);l1=norm(Y[E[:,0]]-Y[E[:,1]]);er=l1[l0>1e-20]/l0[l0>1e-20]
  alt=2*a/np.maximum(norm(X[F[:,[1,2,0]]]-X[F]).max(1),1e-20);closed=bool((C==2).all());v=vol(X,F) if closed else None;vn=vol(Y,F) if closed else None
  out.append({'elev':e,'id':r['id'],'vertexCount':len(X),'faceCount':len(F),'fixed':int(pin.sum()),'restSha':r['rest']['sha'],'poseSha':r['positions']['sha'],'facesSha':r['faces']['sha'],'degenerateRestFaces':int((~ok).sum()),'restAltitudeMm':quant(alt),'restAltitudeUnder.03mm':int((alt<.03).sum()),'areaRatioQuantile':quant(ratio),'areaBad':int(((ratio<.5)|(ratio>2)).sum()),'areaBadFrac':float(((ratio<.5)|(ratio>2)).mean()),'edgeRatioQuantile':quant(er),'edgeBad':int(((er<.5)|(er>2)).sum()),'surfaceAreaRatio':float(b.sum()/a.sum()),'meshClosedByEdgeIncidence':closed,'boundaryEdges':int((C==1).sum()),'nonManifoldEdges':int((C>2).sum()),'signedVolumeRatioIfClosed':vn/v if v and vn is not None else None})
P('recovery1229-0500/p53-all-stock-audit.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':len(out)==85,'releaseReady':False},indent=2))
for e in [0,47,64,93,101]:
 print('\nANGLE',e)
 for q in sorted([x for x in out if x['elev']==e],key=lambda x:-x['areaBadFrac'])[:8]:
  print(q['id'],q['areaBad'],q['faceCount'],round(q['areaBadFrac']*100,1),round(q['surfaceAreaRatio'],3),q['signedVolumeRatioIfClosed'])
