"""Extend the existing identical common field to lower trapezius only
when its original exact source pins remain invariant. Serratus owner
coordinates are checked but never replaced or moved in actual candidate.
Research only."""
from pathlib import Path
import numpy as np,json,hashlib
src=Path('work0400/refine-shared0400.py').read_text();exec(compile(src[:src.index('v0=base(X,24)')],'shared map','exec'))
out=[];R=Path('/tmp/stock-trap0330/reference')
for k in ('v59TrapLower','v58Serratus'):
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w1=np.fromfile(R/f'{k}-weights.bin','<f4');f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);pin=(w1==0)|(w1==1);q=np.fromfile(R.parent/f'{k}-30.f32','<f4').reshape(-1,3);Y=local((base(x,24)*S).astype('<f4').astype(float)/S,8,roundEach=True);P32=(Y*S).astype('<f4');pd=N(P32[pin].astype(float)-q[pin].astype(float))/S
 e=np.unique(np.sort(f[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);l=N(x[e[:,1]]-x[e[:,0]]);ar=lambda z:N(np.cross(z[f[:,1]]-z[f[:,0]],z[f[:,2]]-z[f[:,0]]));ar0=ar(x);y=P32.astype(float)/S
 r=N(y[e[:,1]]-y[e[:,0]])/l;v=ar(y)/ar0;qmm=q.astype(float)/S;r0=N(qmm[e[:,1]]-qmm[e[:,0]])/l;v0=ar(qmm)/ar0
 row={'muscle':k,'exactPinCount':int(pin.sum()),'pinChanged':int(np.any(P32[pin]!=q[pin],axis=1).sum()),'maxPinDisplacementMm':float(pd.max(initial=0)),'edgeBad':int(((r<.5)|(r>2)).sum()),'areaBad':int(((v<.5)|(v>2)).sum()),'edgeRange':[float(r.min()),float(r.max())],'areaRange':[float(v.min()),float(v.max())],'stockEdgeBad':int(((r0<.5)|(r0>2)).sum()),'stockAreaBad':int(((v0<.5)|(v0>2)).sum()),'sha':hashlib.sha256(P32.tobytes()).hexdigest(),'accepted':False}
 out.append(row);print(row,flush=True)
 if row['pinChanged']==0 and k=='v59TrapLower':P32.tofile(O/f'{k}-shared-fit-0.5-local0.8-30.f32')
(O/'extend-lower0400.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
