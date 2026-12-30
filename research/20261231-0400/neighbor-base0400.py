"""Isolate stock lane chart errors from immutable source weights by applying
original two-anchor base skin or continuous screw interpolation without
changing original source geometry, weights, or exact endpoint identities.
Stock nonmanifold shells: no physical volume/clinical acceptance."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');N=lambda v:np.linalg.norm(v,axis=-1);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];receipt=json.load(open(R/'receipt.json'));rows=[]
for k in ('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'):
 src=next(x for x in receipt['source']if x['id']==k)
 def read(key,dtype):
  q=src['files'][key];p=R/'reference'/q['name'];assert H(p.read_bytes())==q['sha'];return np.fromfile(p,dtype)
 X=read('rest','<f4').reshape(-1,3).astype(float)/S;F=read('faces','<u4').reshape(-1,3);w=read('weights','<f4').astype(float);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);l=N(X[E[:,1]]-X[E[:,0]]);ar=lambda x:N(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]));ar0=ar(X);pin=(w==0)|(w==1)
 for a in (0,30,60,90):
  b=rig[str(a)]['scapula'];rot=Rotation.from_quat(b['q']);p=np.array(b['p'])/S;r=np.array(b['rest'])/S;V=rot.apply(X-r)+p;Q=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3)
  # Anchor-centered interpolated rotations (stable rigid at endpoints).
  rw=Rotation.from_rotvec(w[:,None]*rot.as_rotvec());Y1=(1-w[:,None])*X+w[:,None]*V;Y2=rw.apply(X-r)+r+w[:,None]*(p-r)
  for mode,Y in [('stock',Q.astype(float)/S),('linear',Y1),('anchorrot',Y2)]:
   P=(Y*S).astype('<f4');err=N(P[pin].astype(float)-Q[pin].astype(float))/S
   # Exact original endpoint coordinates from verified stock buffer only;
   # measured roundoff is reported and no additional vertices are fixed.
   assert err.max(initial=0)<1e-4,(k,a,mode,err.max())
   P[pin]=Q[pin];Y=P.astype(float)/S
   e=N(Y[E[:,1]]-Y[E[:,0]])/l;ar1=ar(Y)/ar0;row={'muscle':k,'angle':a,'mode':mode,'sourceGeometrySHA':src['files']['rest']['sha'],'weightsSHA':src['files']['weights']['sha'],'pinCount':int(pin.sum()),'pinBeforeExactMm':float(err.max(initial=0)),'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((ar1<.5)|(ar1>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(ar1.min()),float(ar1.max())],'maxMoveFromStockMm':float(N(Y-Q.astype(float)/S).max()),'candidateSHA':H(P.tobytes())};rows.append(row);print(k,a,mode,row['edgeBad'],row['areaBad'],row['edgeRange'],row['areaRange'],'pin',row['pinBeforeExactMm'],flush=True)
   if mode!='stock':P.tofile(O/f'{k}-{mode}-{a}.f32')
(O/'neighbor-base0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
